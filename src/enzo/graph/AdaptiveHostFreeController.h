/***********************************************************************
/
/  RUNTIME-ADAPTIVE CRITICAL LEVEL CONTROLLER (PHASE 3)
/
/  PURPOSE:
/    Periodically selects the shallowest AMR level `L_crit(t)` in
/    `[max(1, min_level), L_max]` for host-free GPU subtree execution
/    using four runtime gates (MPI subtree locality, VRAM headroom
/    budget, SM launch-overhead amortization, and physics eligibility)
/    with 2-cycle promotion hysteresis and immediate demotion safety.
/
************************************************************************/

#ifndef ENZO_GRAPH_ADAPTIVE_HOST_FREE_CONTROLLER_H_
#define ENZO_GRAPH_ADAPTIVE_HOST_FREE_CONTROLLER_H_

#include <cstddef>
#include <cstdint>

#include "graph/DeviceSubtreeState.h"

namespace enzo::graph {

struct HostFreeConfig {
  int mode = 0;       // 0 = off, 1 = adaptive, 2 = fixed at min_level
  int min_level = 1;  // floor (>= 1) in adaptive mode, exact level in fixed mode
  double vram_budget_frac =
      0.25;               // Max fraction of free VRAM, clamped to (0.0, 0.8] by configure()
  int tune_interval = 1;  // root cycles between re-evaluations
  std::size_t launch_bound_cells_per_sm = 65536;
  double bw_overhead_ratio = 1.5;
  double promo_safety_margin = 1.25;
  int promo_hysteresis_evals = 2;
};

struct LevelTelemetry {
  int level = 0;
  bool rank_local = false;
  bool physics_eligible = false;
  std::size_t total_active_cells = 0;
  std::size_t est_vram_bytes = 0;
  int expected_burst_steps = 1;
  double avg_step_wall_s = 0.0;
  double bw_floor_wall_s = 0.0;
};

struct SubtreeSystemTelemetry {
  int l_max = 0;
  int num_sms = 1;
  std::size_t free_vram_bytes = 0;
  int root_cycle = 0;
  const LevelTelemetry *levels = nullptr;  // indexed [0 .. l_max]
};

struct AdaptiveDecision {
  bool active = false;
  int l_crit = -1;
  int l_max = -1;
  std::size_t tail_vram_bytes = 0;
  bool promoted = false;
  bool demoted = false;
};

class AdaptiveHostFreeController {
 public:
  AdaptiveHostFreeController() = default;

  void configure(const HostFreeConfig &cfg) noexcept;
  const HostFreeConfig &config() const noexcept { return cfg_; }

  // Re-evaluates `L_crit(t)` at root-grid cycle boundaries or when `l_max` changes.
  AdaptiveDecision evaluate(const SubtreeSystemTelemetry &sys) noexcept;

  bool is_active() const noexcept { return active_; }
  int current_l_crit() const noexcept { return cur_l_crit_; }
  int current_l_max() const noexcept { return cur_l_max_; }
  bool is_active_at(int level) const noexcept { return active_ && level == cur_l_crit_; }

  void reset() noexcept;

 private:
  HostFreeConfig cfg_{};
  bool active_ = false;
  int cur_l_crit_ = -1;
  int cur_l_max_ = -1;
  int last_eval_cycle_ = -1;
  int pending_promo_level_ = -1;
  int promo_streak_ = 0;
};

// Process-global controller instance for subtree scheduling & diagnostics.
AdaptiveHostFreeController &global_host_free_controller() noexcept;

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_ADAPTIVE_HOST_FREE_CONTROLLER_H_
