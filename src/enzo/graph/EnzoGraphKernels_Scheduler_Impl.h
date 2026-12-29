/***********************************************************************
/
/  STACKLESS BERGER-COLELLA AMR SUBTREE SCHEDULER KERNELS (PHASE 3)
/
/  PURPOSE:
/    Drives recursive multi-level Berger-Colella W-cycle subcycling over
/    any contiguous level window `[l_crit, l_max]` inside a single GPU
/    command graph with exact host bailout semantics:
/      - Tier A (NVIDIA CUDA 12.4+): outer `CU_GRAPH_COND_TYPE_WHILE` +
/        depth-2 `CU_GRAPH_COND_TYPE_IF` per level.
/      - Tier B+ (Intel Level Zero): hardware `IndirectGroupCount`
/        (`{0,1,1}` skips inactive levels with 0 EU workgroups).
/      - Tier B (AMD ROCm / pre-12.4 CUDA): not supported by
/        `HostFreeSubtreeEngine::build_epoch()` (returns `false` for clean
/        host fallback).
/
************************************************************************/

#ifndef ENZO_GRAPH_KERNELS_SCHEDULER_IMPL_H_
#define ENZO_GRAPH_KERNELS_SCHEDULER_IMPL_H_

#include "graph/DeviceMorayState.h"
#include "graph/DeviceSubtreeState.h"
#include "graph/EnzoGraphKernelCompat.h"
#include "graph/MgDeviceKernels.h"
#include "ppm/PpmStageHelpers.h"

namespace enzo::graph::sched_detail {

struct IndirectGroupCountDev {
  std::uint32_t gx;
  std::uint32_t gy;
  std::uint32_t gz;
};
static_assert(sizeof(IndirectGroupCountDev) == 12,
              "IndirectGroupCountDev must match 12-byte IndirectGroupCount");

struct IndirectNodeSpecDev {
  std::int32_t level;
  std::int32_t is_ufg;  // 0 = Step(level), 1 = Ufg(level)
  std::uint32_t active_gx;
};

inline constexpr std::int32_t kActionExit = 0;
inline constexpr std::int32_t kActionStep = 1;
inline constexpr std::int32_t kActionUfg = 2;

struct SchedulerDecision {
  std::int32_t action = kActionExit;
  std::int32_t level = -1;
};

// Pure-value single-source stackless Berger-Colella state machine step.
// Advances `st` by one W-cycle decision (Step(L), Ufg(L), or exact host bailout).
ENZO_HD inline SchedulerDecision subtree_scheduler_tick(DeviceSubtreeState &st) noexcept {
  SchedulerDecision out{};

  // 1. Honor any active bailout or numerical error immediately.
  if (st.ppm_err != 0 || st.mg_unconverged != 0) {
    st.bailout_mask |= kBailoutNumeric;
    if (st.bailout_level < 0) {
      st.bailout_level = st.cur_level;
    }
  }
  if (st.bailout_mask != kBailoutNone) {
    st.active_step_level = -1;
    st.active_ufg_level = -1;
    return out;
  }

  // Loop at most (l_max - l_crit + 2) internal leaf-pop transitions without wasting a GPU tick.
  for (int guard = 0; guard < kMaxGraphHierarchyDepth + 2; ++guard) {
    const std::int32_t L = st.cur_level;
    if (L < st.l_crit || L > st.l_max) {
      st.bailout_mask |= kBailoutNumeric;
      st.bailout_level = L;
      st.active_step_level = -1;
      st.active_ufg_level = -1;
      return out;
    }

    if (st.phase == kPhaseStepUp) {
      // Check RT bailout right after a finest-level subcycle completes.
      if (st.rt_enabled != 0 && L == st.l_max && st.time[L] > st.photon_time) {
        st.bailout_mask |= kBailoutRT;
        st.bailout_level = L;
        st.active_step_level = -1;
        st.active_ufg_level = -1;
        return out;
      }

      if (L < st.l_max && st.has_finer[L] != 0) {
        // Parent level returned from finer level: execute UFG(L), then continue StepDown on L.
        st.phase = kPhaseStepDown;
        st.active_step_level = -1;
        st.active_ufg_level = L;
        out.action = kActionUfg;
        out.level = L;
        return out;
      }

      // Leaf level (L == l_max or no finer grids): increment rebuild counter and switch to StepDown.
      st.steps_since_rebuild[L] += 1;
      st.phase = kPhaseStepDown;
      continue;
    }

    // phase == kPhaseStepDown:
    // Check if level L finished spanning its parent timestep.
    if (st.dt_so_far[L] >= st.dt_parent[L]) {
      if (L == st.l_crit) {
        st.bailout_mask |= kBailoutDone;
        st.bailout_level = L;
        st.active_step_level = -1;
        st.active_ufg_level = -1;
        return out;
      }
      // Pop back up to parent level L - 1 in kPhaseStepUp to run UFG(L - 1).
      st.cur_level = L - 1;
      st.phase = kPhaseStepUp;
      continue;
    }

    // Check rebuild bailout before starting the next subcycle at level L.
    if (st.rebuild_cycle_skip[L] > 0 && st.steps_since_rebuild[L] >= st.rebuild_cycle_skip[L]) {
      st.bailout_mask |= kBailoutRebuild;
      st.bailout_level = L;
      st.active_step_level = -1;
      st.active_ufg_level = -1;
      return out;
    }

    // Check star formation / death / accretion bailout (Phase 4A timestamp tracking).
    if (st.star_accretion_active[L] != 0 || st.star_candidate_flag[L] != 0 ||
        st.time[L] >= st.min_next_star_event_time[L]) {
      st.bailout_mask |= kBailoutStarEvent;
      st.bailout_level = L;
      st.active_step_level = -1;
      st.active_ufg_level = -1;
      return out;
    }

    // Check output / StopTime bailout.
    if (st.time[L] >= st.next_output_time || st.time[L] >= st.stop_time) {
      st.bailout_mask |= kBailoutOutput;
      st.bailout_level = L;
      st.active_step_level = -1;
      st.active_ufg_level = -1;
      return out;
    }

    // Dispatch Step(L)! Prepare post-step transition (descend to L+1 if finer exists, else StepUp).
    st.active_step_level = L;
    st.active_ufg_level = -1;
    out.action = kActionStep;
    out.level = L;
    return out;
  }

  st.bailout_mask |= kBailoutNumeric;
  st.active_step_level = -1;
  st.active_ufg_level = -1;
  return out;
}

// Executed immediately after Step(L) finishes: hands off `dt[L]` to `dt_parent[L+1]`
// and transitions FSM to `(L+1, StepDown)` or `(L, StepUp)`.
ENZO_HD inline void subtree_post_step_handoff(DeviceSubtreeState &st, std::int32_t L) noexcept {
  if (st.active_step_level != L || st.bailout_mask != kBailoutNone) {
    return;
  }
  if (L < st.l_max && st.has_finer[L] != 0) {
    st.dt_parent[L + 1] = st.dt[L];
    st.dt_so_far[L + 1] = Coord(0.0);
    st.cur_level = L + 1;
    st.phase = kPhaseStepDown;
  } else {
    st.phase = kPhaseStepUp;
  }
  st.burst_ticks_done += 1;
}

}  // namespace enzo::graph::sched_detail

// Tier B+ (Intel Level Zero) scheduler: computes the next W-cycle action and writes
// hardware IndirectGroupCount entries (`{grid_x, 1, 1}` for active level, `{0, 1, 1}` for
// all inactive levels) so inactive levels launch 0 EU workgroups in hardware.
// `n_levels = l_max - l_crit + 1`.
// `d_step_gc[0 .. n_levels - 1]`: indirect group count for per-grid step kernels on slot `s`.
// `d_step_1_gc[0 .. n_levels - 1]`: indirect group count (`{1,1,1}` or `{0,1,1}`) for 1-thread
// clock/advance/handoff kernels on slot `s`.
// `d_ufg_gc[0 .. n_levels - 1]`: indirect group count for UFG restriction on slot `s`.
// `d_ufg_1_gc[0 .. n_levels - 1]`: indirect group count (`{1,1,1}` or `{0,1,1}`) for UFG finalize.
ENZO_GRAPH_GLOBAL void enzo_subtree_scheduler_indirect(
    ENZO_GRAPH_PTR(enzo::graph::DeviceSubtreeState) d_state,
    ENZO_GRAPH_CPTR(std::uint32_t) d_step_gx, ENZO_GRAPH_CPTR(std::uint32_t) d_ufg_gx,
    ENZO_GRAPH_PTR(enzo::graph::sched_detail::IndirectGroupCountDev) d_step_gc,
    ENZO_GRAPH_PTR(enzo::graph::sched_detail::IndirectGroupCountDev) d_step_1_gc,
    ENZO_GRAPH_PTR(enzo::graph::sched_detail::IndirectGroupCountDev) d_ufg_gc,
    ENZO_GRAPH_PTR(enzo::graph::sched_detail::IndirectGroupCountDev) d_ufg_1_gc,
    std::int32_t l_crit, std::int32_t n_levels) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  const enzo::graph::sched_detail::SchedulerDecision dec =
      enzo::graph::sched_detail::subtree_scheduler_tick(*d_state);

  for (std::int32_t s = 0; s < n_levels; ++s) {
    const std::int32_t lvl = l_crit + s;
    const bool do_step = (dec.action == enzo::graph::sched_detail::kActionStep && dec.level == lvl);
    const bool do_ufg = (dec.action == enzo::graph::sched_detail::kActionUfg && dec.level == lvl);
    d_step_gc[s].gx = do_step ? d_step_gx[s] : 0u;
    d_step_gc[s].gy = 1u;
    d_step_gc[s].gz = 1u;
    d_step_1_gc[s].gx = do_step ? 1u : 0u;
    d_step_1_gc[s].gy = 1u;
    d_step_1_gc[s].gz = 1u;
    d_ufg_gc[s].gx = do_ufg ? d_ufg_gx[s] : 0u;
    d_ufg_gc[s].gy = 1u;
    d_ufg_gc[s].gz = 1u;
    d_ufg_1_gc[s].gx = do_ufg ? 1u : 0u;
    d_ufg_1_gc[s].gy = 1u;
    d_ufg_1_gc[s].gz = 1u;
  }
}

// Generic table-driven Tier B+ scheduler: sets every registered indirect node's
// `IndirectGroupCount` to `{active_gx, 1, 1}` when its `(level, is_ufg)` matches the
// current Berger-Colella W-cycle decision, or `{0, 1, 1}` otherwise (0 EU launches).
ENZO_GRAPH_GLOBAL void enzo_subtree_scheduler_indirect_table(
    ENZO_GRAPH_PTR(enzo::graph::DeviceSubtreeState) d_state,
    ENZO_GRAPH_CPTR(enzo::graph::sched_detail::IndirectNodeSpecDev) d_specs,
    ENZO_GRAPH_PTR(enzo::graph::sched_detail::IndirectGroupCountDev) d_gcs, std::int32_t n_specs) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  const enzo::graph::sched_detail::SchedulerDecision dec =
      enzo::graph::sched_detail::subtree_scheduler_tick(*d_state);
  for (std::int32_t i = 0; i < n_specs; ++i) {
    const enzo::graph::sched_detail::IndirectNodeSpecDev sp = d_specs[i];
    const bool active = ((dec.action == enzo::graph::sched_detail::kActionStep && sp.is_ufg == 0 &&
                          dec.level == sp.level) ||
                         (dec.action == enzo::graph::sched_detail::kActionUfg && sp.is_ufg != 0 &&
                          dec.level == sp.level));
    d_gcs[i].gx = active ? sp.active_gx : 0u;
    d_gcs[i].gy = 1u;
    d_gcs[i].gz = 1u;
  }
}

// Post-step handoff kernel (1 thread) advancing FSM after Step(L) computes `dt[L]`.
ENZO_GRAPH_GLOBAL void enzo_subtree_post_step_handoff(
    ENZO_GRAPH_PTR(enzo::graph::DeviceSubtreeState) d_state, std::int32_t level) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  enzo::graph::sched_detail::subtree_post_step_handoff(*d_state, level);
}

#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__)
#if defined(CUDART_VERSION) && (CUDART_VERSION >= 12040)
// Tier A (NVIDIA CUDA 12.4+) scheduler: drives outer CU_GRAPH_COND_TYPE_WHILE + depth-2 IF nodes.
ENZO_GRAPH_GLOBAL void enzo_subtree_scheduler_cond(enzo::graph::DeviceSubtreeState *d_state,
                                                   unsigned long long while_handle,
                                                   const unsigned long long *d_if_step_handles,
                                                   const unsigned long long *d_if_ufg_handles,
                                                   std::int32_t l_crit, std::int32_t n_levels) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  const enzo::graph::sched_detail::SchedulerDecision dec =
      enzo::graph::sched_detail::subtree_scheduler_tick(*d_state);

  const unsigned int keep_going = (dec.action != enzo::graph::sched_detail::kActionExit) ? 1u : 0u;
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), keep_going);

  for (std::int32_t s = 0; s < n_levels; ++s) {
    const std::int32_t lvl = l_crit + s;
    const unsigned int do_step =
        (dec.action == enzo::graph::sched_detail::kActionStep && dec.level == lvl) ? 1u : 0u;
    const unsigned int do_ufg =
        (dec.action == enzo::graph::sched_detail::kActionUfg && dec.level == lvl) ? 1u : 0u;
    if (d_if_step_handles[s] != 0ULL) {
      cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(d_if_step_handles[s]),
                              do_step);
    }
    if (d_if_ufg_handles[s] != 0ULL) {
      cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(d_if_ufg_handles[s]), do_ufg);
    }
  }
}
// Tier A CUDA 12.4+ 1-thread Moray WHILE controller hosted in the RDC scheduler
// blob so `enzo_moray_blob` compiles whole-program without `-fgpu-rdc`.
ENZO_GRAPH_GLOBAL void enzo_moray_hop_control_cond(enzo::graph::DeviceMorayState *d_state,
                                                   unsigned long long while_handle) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  const bool run = enzo::graph::moray_hop_control_tick_shared(*d_state);
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), run ? 1u : 0u);
}

// Tier A CUDA 12.4+ 1-thread PPM Stage 3b IF controller hosted in the RDC scheduler
// blob so `enzo_ppm_blob` compiles whole-program without `-fgpu-rdc`.
ENZO_GRAPH_GLOBAL void enzo_ppm_gate_fallback_cond(enzo::ppm::PpmStepControl *d_ctrl,
                                                   unsigned long long cond_handle) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  const unsigned int active = (d_ctrl->fb_flag != 0) ? 1u : 0u;
  if (active != 0u) {
    d_ctrl->fb_used = 1;
    if (d_ctrl->d_fb_used_ext != nullptr) {
      *d_ctrl->d_fb_used_ext = 1;
    }
  }
  d_ctrl->fb_flag = 0;
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(cond_handle), active);
}

ENZO_GRAPH_GLOBAL void enzo_ppm_gate_fallback_cond_ind(
    const enzo::ppm::PpmGraphLiveBind *d_bind, unsigned long long cond_handle) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  enzo::ppm::PpmStepControl *const d_ctrl = d_bind->d_ctrl;
  const unsigned int active = (d_ctrl != nullptr && d_ctrl->fb_flag != 0) ? 1u : 0u;
  if (active != 0u) {
    d_ctrl->fb_used = 1;
    if (d_ctrl->d_fb_used_ext != nullptr) {
      *d_ctrl->d_fb_used_ext = 1;
    }
  }
  if (d_ctrl != nullptr) {
    d_ctrl->fb_flag = 0;
  }
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(cond_handle), active);
}

// Tier A CUDA 12.4+ 1-thread MG Schwarz WHILE controllers hosted in the RDC
// scheduler blob so `enzo_mg_blob` compiles whole-program without `-fgpu-rdc`.
ENZO_GRAPH_GLOBAL void enzo_mg_schwarz_ctrl_cond(enzo::grav::MGPersistentCtrl *d_ctrl,
                                                 unsigned long long while_handle) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  const int next_it = d_ctrl->any_shell_changed[1] + 1;
  d_ctrl->any_shell_changed[1] = next_it;
  const unsigned int cont =
      (d_ctrl->any_shell_changed[0] != 0 && next_it < d_ctrl->num_pot_iters) ? 1u : 0u;
  d_ctrl->any_shell_changed[0] = 0;
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), cont);
}

ENZO_GRAPH_GLOBAL void enzo_mg_schwarz_ctrl_cond_ind(const enzo::grav::MgGraphLiveBind *d_bind,
                                                     unsigned long long while_handle) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  enzo::grav::MGPersistentCtrl *const d_ctrl = d_bind->d_ctrl;
  const int next_it = d_ctrl->any_shell_changed[1] + 1;
  d_ctrl->any_shell_changed[1] = next_it;
  const unsigned int cont =
      (d_ctrl->any_shell_changed[0] != 0 && next_it < d_ctrl->num_pot_iters) ? 1u : 0u;
  d_ctrl->any_shell_changed[0] = 0;
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), cont);
}
#endif
#endif

#endif  // ENZO_GRAPH_KERNELS_SCHEDULER_IMPL_H_
