/***********************************************************************
/
/  RUNTIME-ADAPTIVE CRITICAL LEVEL CONTROLLER IMPLEMENTATION (PHASE 3)
/
************************************************************************/

#include "graph/AdaptiveHostFreeController.h"

#include <algorithm>

namespace enzo::graph {

void AdaptiveHostFreeController::configure(const HostFreeConfig &cfg) noexcept {
  cfg_ = cfg;
  if (cfg_.min_level < 1) {
    cfg_.min_level = 1;
  }
  if (cfg_.vram_budget_frac <= 0.0) {
    cfg_.vram_budget_frac = 0.25;
  } else if (cfg_.vram_budget_frac > 0.8) {
    cfg_.vram_budget_frac = 0.8;
  }
  if (cfg_.tune_interval < 1) {
    cfg_.tune_interval = 1;
  }
  if (cfg_.promo_safety_margin < 1.0) {
    cfg_.promo_safety_margin = 1.0;
  }
  if (cfg_.promo_hysteresis_evals < 1) {
    cfg_.promo_hysteresis_evals = 1;
  }
  if (cfg_.mode == 0) {
    reset();
  }
}

void AdaptiveHostFreeController::reset() noexcept {
  active_ = false;
  cur_l_crit_ = -1;
  cur_l_max_ = -1;
  last_eval_cycle_ = -1;
  pending_promo_level_ = -1;
  promo_streak_ = 0;
}

AdaptiveDecision AdaptiveHostFreeController::evaluate(const SubtreeSystemTelemetry &sys) noexcept {
  AdaptiveDecision dec{};
  if (cfg_.mode == 0 || sys.levels == nullptr || sys.l_max < 1 || sys.free_vram_bytes == 0) {
    const bool was_active = active_;
    reset();
    dec.demoted = was_active;
    return dec;
  }

  const int l_max = std::min(sys.l_max, kMaxGraphHierarchyDepth - 1);
  const int l_floor = std::max(1, cfg_.min_level);
  if (l_floor > l_max) {
    const bool was_active = active_;
    reset();
    dec.demoted = was_active;
    return dec;
  }

  const bool l_max_changed = (l_max != cur_l_max_);
  const bool tune_due = (last_eval_cycle_ < 0) || l_max_changed ||
                        ((sys.root_cycle - last_eval_cycle_) >= cfg_.tune_interval);

  const int num_sms = std::max(1, sys.num_sms);
  const double vram_limit = cfg_.vram_budget_frac * static_cast<double>(sys.free_vram_bytes);
  const double promo_vram_limit = vram_limit / cfg_.promo_safety_margin;

  auto level_launch_bound = [&](const LevelTelemetry &lt, double margin) noexcept -> bool {
    if (lt.expected_burst_steps < 2) {
      return false;
    }
    const double cell_thresh =
        (static_cast<double>(cfg_.launch_bound_cells_per_sm) * static_cast<double>(num_sms)) /
        margin;
    if (static_cast<double>(lt.total_active_cells) < cell_thresh) {
      return true;
    }
    if (lt.bw_floor_wall_s > 0.0 && lt.avg_step_wall_s > 0.0) {
      return lt.avg_step_wall_s > (cfg_.bw_overhead_ratio * margin * lt.bw_floor_wall_s);
    }
    return false;
  };

  // Scan upward from l_max to l_floor to find the shallowest valid tail under strict/base gates.
  auto find_shallowest_valid = [&](bool check_launch_gate, double margin, double budget_bytes,
                                   std::size_t &out_bytes) noexcept -> int {
    int best = -1;
    std::size_t cum_bytes = 0;
    std::size_t best_bytes = 0;
    for (int l = l_max; l >= l_floor; --l) {
      const LevelTelemetry &lt = sys.levels[l];
      if (!lt.rank_local || !lt.physics_eligible) {
        break;
      }
      cum_bytes += lt.est_vram_bytes;
      if (static_cast<double>(cum_bytes) > budget_bytes) {
        break;
      }
      if (check_launch_gate && !level_launch_bound(lt, margin)) {
        break;
      }
      best = l;
      best_bytes = cum_bytes;
    }
    out_bytes = best_bytes;
    return best;
  };

  // Mode 2: Fixed at `l_floor` whenever locality, VRAM, and physics gates hold for [l_floor..l_max].
  if (cfg_.mode == 2) {
    std::size_t tail_bytes = 0;
    const int shallowest = find_shallowest_valid(false, 1.0, vram_limit, tail_bytes);
    if (shallowest == l_floor) {
      active_ = true;
      cur_l_crit_ = l_floor;
      cur_l_max_ = l_max;
      last_eval_cycle_ = sys.root_cycle;
      dec.active = true;
      dec.l_crit = cur_l_crit_;
      dec.l_max = cur_l_max_;
      dec.tail_vram_bytes = tail_bytes;
    } else {
      const bool was_active = active_;
      reset();
      dec.demoted = was_active;
    }
    return dec;
  }

  // Mode 1: Runtime-adaptive L_crit(t) with immediate demotion and 2-cycle promotion hysteresis.
  std::size_t base_bytes = 0;
  const int base_shallowest = find_shallowest_valid(true, 1.0, vram_limit, base_bytes);

  if (base_shallowest < 0) {
    const bool was_active = active_;
    reset();
    last_eval_cycle_ = sys.root_cycle;
    dec.demoted = was_active;
    return dec;
  }

  // Immediate demotion check even between tune intervals (VRAM/MPI safety).
  if (active_ && cur_l_crit_ < base_shallowest) {
    cur_l_crit_ = base_shallowest;
    cur_l_max_ = l_max;
    pending_promo_level_ = -1;
    promo_streak_ = 0;
    last_eval_cycle_ = sys.root_cycle;
    dec.active = true;
    dec.l_crit = cur_l_crit_;
    dec.l_max = cur_l_max_;
    dec.tail_vram_bytes = base_bytes;
    dec.demoted = true;
    return dec;
  }

  if (!tune_due && active_) {
    std::size_t cur_bytes = 0;
    for (int l = cur_l_crit_; l <= l_max; ++l) {
      cur_bytes += sys.levels[l].est_vram_bytes;
    }
    dec.active = true;
    dec.l_crit = cur_l_crit_;
    dec.l_max = cur_l_max_;
    dec.tail_vram_bytes = cur_bytes;
    return dec;
  }

  last_eval_cycle_ = sys.root_cycle;

  if (!active_) {
    // Initial activation picks the base-valid shallowest level immediately.
    active_ = true;
    cur_l_crit_ = base_shallowest;
    cur_l_max_ = l_max;
    pending_promo_level_ = -1;
    promo_streak_ = 0;
    dec.active = true;
    dec.l_crit = cur_l_crit_;
    dec.l_max = cur_l_max_;
    dec.tail_vram_bytes = base_bytes;
    return dec;
  }

  cur_l_max_ = l_max;
  if (cur_l_crit_ > l_max) {
    cur_l_crit_ = base_shallowest;
  }

  // Evaluate promotion shallower (L_crit -> L_crit - 1 or shallower) with 1.25x margin & hysteresis.
  std::size_t promo_bytes = 0;
  const int promo_shallowest =
      find_shallowest_valid(true, cfg_.promo_safety_margin, promo_vram_limit, promo_bytes);
  if (promo_shallowest >= 0 && promo_shallowest < cur_l_crit_) {
    const int target_level = cur_l_crit_ - 1;
    if (pending_promo_level_ == target_level) {
      ++promo_streak_;
    } else {
      pending_promo_level_ = target_level;
      promo_streak_ = 1;
    }
    if (promo_streak_ >= cfg_.promo_hysteresis_evals) {
      cur_l_crit_ = target_level;
      pending_promo_level_ = -1;
      promo_streak_ = 0;
      dec.promoted = true;
    }
  } else {
    pending_promo_level_ = -1;
    promo_streak_ = 0;
  }

  std::size_t final_bytes = 0;
  for (int l = cur_l_crit_; l <= l_max; ++l) {
    final_bytes += sys.levels[l].est_vram_bytes;
  }
  dec.active = true;
  dec.l_crit = cur_l_crit_;
  dec.l_max = cur_l_max_;
  dec.tail_vram_bytes = final_bytes;
  return dec;
}

AdaptiveHostFreeController &global_host_free_controller() noexcept {
  static AdaptiveHostFreeController ctrl;
  return ctrl;
}

}  // namespace enzo::graph
