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

#include "cooling/RateCoolKernels.h"
#include "graph/DeviceMorayState.h"
#include "graph/DeviceSubtreeState.h"
#include "graph/EnzoGraphKernelCompat.h"
#include "graph/HfLevelCacheSnapshots.h"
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

// Tier A CUDA 12.4+ 1-thread nested-WHILE Moray wavefront + SuperSource merge controllers.
// Keeps inner wavefront hops in a lean 2-node WHILE loop (0 IF nodes per hop!) while
// running SuperSource frontier merges inside the outer WHILE with zero host round-trips.
ENZO_GRAPH_GLOBAL void enzo_moray_super_init_cond(enzo::graph::DeviceMorayState *d_state,
                                                  unsigned long long outer_while_handle,
                                                  unsigned long long hop_while_handle,
                                                  unsigned long long merge_if_handle) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  const unsigned int run = enzo::graph::moray_super_init_tick_shared(*d_state) ? 1u : 0u;
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(outer_while_handle), run);
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(hop_while_handle), run);
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(merge_if_handle), 0u);
}

ENZO_GRAPH_GLOBAL void enzo_moray_super_hop_cond(enzo::graph::DeviceMorayState *d_state,
                                                 const enzo::graph::DeviceMorayBindings *d_bind,
                                                 unsigned long long outer_while_handle,
                                                 unsigned long long hop_while_handle,
                                                 unsigned long long merge_if_handle) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  const std::int32_t *const d_mc = (d_bind != nullptr) ? d_bind->d_merge_counts : nullptr;
  const std::int32_t act = enzo::graph::moray_super_hop_tick_shared(*d_state, d_mc);
  if (act == enzo::graph::kMorayActionHop) {
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(hop_while_handle), 1u);
  } else if (act == enzo::graph::kMorayActionMerge) {
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(hop_while_handle), 0u);
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(merge_if_handle), 1u);
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(outer_while_handle), 1u);
  } else {
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(hop_while_handle), 0u);
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(merge_if_handle), 0u);
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(outer_while_handle), 0u);
  }
}

ENZO_GRAPH_GLOBAL void enzo_moray_super_merge_cond(enzo::graph::DeviceMorayState *d_state,
                                                   const enzo::graph::DeviceMorayBindings *d_bind,
                                                   unsigned long long outer_while_handle,
                                                   unsigned long long hop_while_handle,
                                                   unsigned long long merge_if_handle) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  const std::int32_t *const d_mc = (d_bind != nullptr) ? d_bind->d_merge_counts : nullptr;
  const unsigned int cont =
      enzo::graph::moray_super_post_merge_tick_shared(*d_state, d_mc) ? 1u : 0u;
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(outer_while_handle), cont);
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(hop_while_handle), cont);
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(merge_if_handle), 0u);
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

// ---------------------------------------------------------------------------
// Tier A CUDA 12.4+ Full-Physics Leaf Burst Controllers (L12 host-free loop)
// ---------------------------------------------------------------------------

ENZO_GRAPH_GLOBAL void enzo_hf_leaf_init_cfl(enzo::graph::HfLeafLiveState *st) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  enzo::Coord a_c = enzo::Coord(1.0);
  enzo::Coord dadt_c = enzo::Coord(0.0);
  if (st->cosmo.comoving_coordinates != 0) {
    enzo::cosmo::cosmo_compute_expansion_factor(st->cosmo, st->t_cur, a_c, dadt_c);
  }
  st->a_cur = static_cast<enzo::Real>(a_c);
  st->dt_min_scratch = st->huge_val;
  if (st->d_sbc_err != nullptr) {
    *st->d_sbc_err = 0;
  }
  if (st->d_sab_err != nullptr) {
    *st->d_sab_err = 0;
  }
}

template <typename T>
__device__ inline void hf_parallel_copy_struct(T *dst, const T *src, int tid, int bdim) noexcept {
  if constexpr (alignof(T) >= 8 && (sizeof(T) % 8u) == 0u) {
    auto *d = reinterpret_cast<std::uint64_t *>(dst);
    const auto *s = reinterpret_cast<const std::uint64_t *>(src);
    constexpr int n = static_cast<int>(sizeof(T) / sizeof(std::uint64_t));
    for (int i = tid; i < n; i += bdim) {
      d[i] = s[i];
    }
  } else if constexpr (alignof(T) >= 4 && (sizeof(T) % 4u) == 0u) {
    auto *d = reinterpret_cast<std::uint32_t *>(dst);
    const auto *s = reinterpret_cast<const std::uint32_t *>(src);
    constexpr int n = static_cast<int>(sizeof(T) / sizeof(std::uint32_t));
    for (int i = tid; i < n; i += bdim) {
      d[i] = s[i];
    }
  } else {
    auto *d = reinterpret_cast<unsigned char *>(dst);
    const auto *s = reinterpret_cast<const unsigned char *>(src);
    constexpr int n = static_cast<int>(sizeof(T));
    for (int i = tid; i < n; i += bdim) {
      d[i] = s[i];
    }
  }
}

ENZO_GRAPH_GLOBAL void enzo_hf_leaf_clock_and_patch(enzo::graph::HfLeafLiveState *st,
                                                    unsigned long long while_handle,
                                                    unsigned long long step_handle,
                                                    unsigned long long tail_handle) {
  if (ENZO_GRAPH_BID_X() != 0) {
    return;
  }
  struct ClockPatchSh {
    std::int32_t proceed;
    std::int32_t cool_active;
    std::int32_t comov_active;
    std::int32_t rad_field_type;
    std::int32_t ppm_ixyz;
    enzo::Real dt;
    enzo::Real drift_half;
    enzo::Real inv_ah;
    enzo::Real ah;
    double d_xbase1;
    enzo::Real aye_r;
    enzo::Real a3_r;
    enzo::Real inv_a3_r;
    enzo::Real zr_r;
    enzo::Real dom_r;
    enzo::Real dom_inv_r;
    enzo::Real coolunit_r;
    enzo::Real chunit_r;
    enzo::Real rtunits_r;
    enzo::Real gasgr_r;
    enzo::Real xbase1_r;
    enzo::Real k24_f;
    enzo::Real k26_f;
    enzo::Real koy_f;
    enzo::Real koy_s;
    enzo::Real comp1;
    enzo::Real comp2;
    enzo::Real k31_val;
    enzo::Real tiny_val;
    enzo::Real c_coef;
    enzo::Real efac;
    enzo::Real vfac;
    enzo::Real crfac;
  };
  __shared__ ClockPatchSh sh;

  const std::int32_t tid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t bdim = static_cast<std::int32_t>(ENZO_GRAPH_BDIM_X());

  if (tid == 0) {
    sh.proceed = 0;
    sh.cool_active = 0;
    sh.comov_active = 0;
    sh.ppm_ixyz = -1;
    auto stop_all = [&](std::uint32_t bit) noexcept {
      st->bailout_mask |= bit;
      cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(step_handle), 0u);
      cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(tail_handle), 0u);
      cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), 0u);
    };

    bool ok = true;
    if (st->bailout_mask != enzo::graph::kBailoutNone) {
      stop_all(enzo::graph::kBailoutNone);
      ok = false;
    } else if (st->fixed_dt_mode == 0 && st->dt_so_far >= st->dt_parent) {
      stop_all(enzo::graph::kBailoutDone);
      ok = false;
    } else if (st->subcycles_done >= st->max_burst_steps) {
      stop_all(enzo::graph::kBailoutBurstLimit);
      ok = false;
    } else if (st->t_cur >= st->stop_time) {
      stop_all(enzo::graph::kBailoutOutput);
      ok = false;
    }

    enzo::Real dt = st->dt_min_scratch;
    enzo::Coord next_so_far = st->dt_so_far;
    if (st->fixed_dt_mode != 0) {
      dt = st->dt_cur;
      next_so_far = st->next_dt_so_far;
      if (ok && (!(dt > enzo::Real(0.0)) || !(dt < st->huge_val * enzo::Real(0.5)))) {
        stop_all(enzo::graph::kBailoutNumeric);
        ok = false;
      }
    } else {
      if (ok && st->cosmo.comoving_coordinates != 0) {
        enzo::Real dt_exp = st->huge_val;
        if (!enzo::cosmo::cosmo_compute_expansion_dt(st->cosmo, st->t_cur, dt_exp)) {
          stop_all(enzo::graph::kBailoutNumeric);
          ok = false;
        } else if (dt_exp < dt) {
          dt = dt_exp;
        }
      }
      if (ok && (!(dt > enzo::Real(0.0)) || !(dt < st->huge_val * enzo::Real(0.5)))) {
        stop_all(enzo::graph::kBailoutNumeric);
        ok = false;
      }

      if (ok) {
        // Exact SetLevelTimeStep 1.05x snap to parent window.
        const enzo::Coord dt_c = static_cast<enzo::Coord>(dt);
        next_so_far = st->dt_so_far + dt_c;
        if (st->dt_so_far + dt_c * enzo::Coord(1.05) >= st->dt_parent) {
          dt = static_cast<enzo::Real>(st->dt_parent - st->dt_so_far);
          next_so_far = st->dt_parent;
        }
        if (!(dt > enzo::Real(0.0))) {
          stop_all(enzo::graph::kBailoutDone);
          ok = false;
        }
      }
    }

    const enzo::Coord t_new = st->t_cur + static_cast<enzo::Coord>(dt);
    if (ok && st->fixed_dt_mode == 0 && st->rt_enabled != 0 && t_new > st->photon_time) {
      // Check RT bailout BEFORE modifying baryon/particle state (matches EvolvePhotons check).
      st->dt_cur = dt;
      stop_all(enzo::graph::kBailoutRT);
      ok = false;
    }

    enzo::Coord a_half = enzo::Coord(1.0);
    enzo::Coord dadt_half = enzo::Coord(0.0);
    enzo::Coord a_qtr = enzo::Coord(1.0);
    enzo::Coord dadt_qtr = enzo::Coord(0.0);
    enzo::cosmo::CosmologyUnitsOut u_cur{};
    if (ok && st->cosmo.comoving_coordinates != 0) {
      const enzo::Coord t_half = st->t_cur + enzo::Coord(0.5) * static_cast<enzo::Coord>(dt);
      const enzo::Coord t_qtr = st->t_cur + enzo::Coord(0.25) * static_cast<enzo::Coord>(dt);
      if (!enzo::cosmo::cosmo_compute_expansion_factor(st->cosmo, t_half, a_half, dadt_half) ||
          !enzo::cosmo::cosmo_compute_expansion_factor(st->cosmo, t_qtr, a_qtr, dadt_qtr) ||
          !enzo::cosmo::cosmo_compute_units(st->cosmo, st->t_cur, u_cur)) {
        stop_all(enzo::graph::kBailoutNumeric);
        ok = false;
      }
    }

    if (ok) {
      st->dt_cur = dt;
      st->next_dt_so_far = next_so_far;
      st->a_half = static_cast<enzo::Real>(a_half);
      st->dadt_half = static_cast<enzo::Real>(dadt_half);

      sh.dt = dt;
      sh.drift_half = (enzo::Real(0.5) * dt) / static_cast<enzo::Real>(a_qtr);
      sh.ah = static_cast<enzo::Real>(a_half);
      sh.inv_ah = enzo::Real(1.0) / sh.ah;
      sh.tiny_val = st->tiny_val;
      sh.rad_field_type = st->rad_field_type;

      // 3b. Patch persistent Schwarz MG rhs_scale_mult = (raw_c0 / a_half) / base_c0
      // (use_persistent == 1 only; use_persistent == 2 uses per-patch d_mg_rhs_c directly).
      if (st->d_mg_bind != nullptr && st->d_mg_bind->use_persistent == 1 &&
          st->mg_persist_rhs_base_c0 != enzo::Real(0.0)) {
        st->d_mg_bind->rhs_scale_mult =
            (st->mg_persist_rhs_raw_c0 * sh.inv_ah) / st->mg_persist_rhs_base_c0;
      }

      // 4. Patch SAB/SBC parent temporal interpolation weights.
      auto set_interp_coefs = [&](enzo::Real *d_ov, enzo::Coord t_ch) noexcept {
        if (d_ov == nullptr) {
          return;
        }
        enzo::Real c1 = enzo::Real(0.0);
        enzo::Real c2 = enzo::Real(1.0);
        if (t_ch != st->parent_time && st->parent_time > st->parent_old_time) {
          const enzo::Real frac = static_cast<enzo::Real>((st->parent_time - t_ch) /
                                                          (st->parent_time - st->parent_old_time));
          c1 = (frac > enzo::Real(0.0)) ? frac : enzo::Real(0.0);
          c2 = enzo::Real(1.0) - c1;
        }
        d_ov[0] = c1;
        d_ov[1] = c2;
      };
      set_interp_coefs(st->d_sab_ov_coefs, st->t_cur);
      set_interp_coefs(st->d_sbc_ov_coefs, t_new);

      // 5. Record Strang permutation for parallel coalesced PPM live binding copy below.
      if (st->d_ppm_bind != nullptr && st->d_ppm_perm_binds != nullptr) {
        sh.ppm_ixyz = static_cast<std::int32_t>(st->level_cycle_count % 3);
      }
      if (st->d_ppm_ctrl != nullptr) {
        st->d_ppm_ctrl->err_flag = 0;
        st->d_ppm_ctrl->fb_flag = 0;
        st->d_ppm_ctrl->fb_used = 0;
        st->d_ppm_ctrl->d_err_ext = nullptr;
        st->d_ppm_ctrl->d_fb_used_ext = nullptr;
        st->d_ppm_ctrl->dt_override = dt;
        st->d_ppm_ctrl->use_dt_override = 1;
      }

      // 6. Patch KDK particle advance scalars (centered at t + 0.5 * dt).
      st->part_half_dt = enzo::Real(0.5) * dt;
      st->part_pos_coef = static_cast<enzo::Real>(static_cast<enzo::Coord>(dt) / a_half);
      if (st->cosmo.comoving_coordinates != 0) {
        const enzo::Coord pcoef =
            enzo::Coord(0.5) * dadt_half / a_half * static_cast<enzo::Coord>(st->part_half_dt);
        st->part_c1 = enzo::Coord(1.0) - pcoef;
        st->part_c2 = enzo::Coord(1.0) / (enzo::Coord(1.0) + pcoef);
      } else {
        st->part_c1 = enzo::Coord(1.0);
        st->part_c2 = enzo::Coord(1.0);
      }

      // 7. Compute RateCool scalars for parallel item patching.
      if (st->d_cool_items != nullptr && st->n_cool_items > 0) {
        const double d_aye = static_cast<double>(a_half);
        const double d_uaye = static_cast<double>(st->uaye);
        const double d_urho = static_cast<double>(u_cur.density_units);
        const double d_uxyz = static_cast<double>(u_cur.length_units);
        const double d_utim = static_cast<double>(u_cur.time_units);
        const double d_utem = static_cast<double>(u_cur.temperature_units);
        const double d_mh = static_cast<double>(enzo::phys::mh);
        const double d_erg_ev = static_cast<double>(enzo::phys::erg_eV);
        const double d_kboltz = static_cast<double>(enzo::phys::kboltz);
        const double d_a3 = d_aye * d_aye * d_aye;
        const double d_dom = d_urho * d_a3 / d_mh;
        const double d_xbase1 = d_uxyz / (d_aye * d_uaye);
        const double d_dbase1 = d_urho * (d_aye * d_uaye) * (d_aye * d_uaye) * (d_aye * d_uaye);
        const double d_uaye5 = d_uaye * d_uaye * d_uaye * d_uaye * d_uaye;
        const double d_coolunit =
            (d_uaye5 * d_xbase1 * d_xbase1 * d_mh * d_mh) / (d_utim * d_utim * d_utim * d_dbase1);
        const double d_uvel = d_uxyz / d_utim;
        const double d_chunit = d_erg_ev / (2.0 * d_uvel * d_uvel * d_mh);
        const double d_rtunits = d_erg_ev / d_utim / d_coolunit / d_dom;
        const double d_zr =
            (st->cosmo.comoving_coordinates != 0) ? (1.0 / (d_aye * d_uaye) - 1.0) : 0.0;
        enzo::Real comp1 = enzo::Real(1.0e-35);
        enzo::Real comp2 = st->tiny_val;
        if (st->cosmo.comoving_coordinates != 0) {
          const double opz = 1.0 + d_zr;
          const double opz2 = opz * opz;
          comp1 = static_cast<enzo::Real>(static_cast<double>(st->cool_comp_coeff) * opz2 * opz2);
          comp2 = static_cast<enzo::Real>(2.73 * opz);
        } else if (st->rad_field_redshift >= enzo::Real(0.0)) {
          const double opz = 1.0 + static_cast<double>(st->rad_field_redshift);
          const double opz2 = opz * opz;
          comp1 = static_cast<enzo::Real>(static_cast<double>(st->cool_comp_coeff) * opz2 * opz2);
          comp2 = static_cast<enzo::Real>(2.73 * opz);
        }
        enzo::Real k31_val = st->d_cool_items[0].params.k31;
        if (st->rad_field_type == 14) {
          if (d_zr > 50.0) {
            k31_val = st->tiny_val;
          } else if (d_zr > 6.0) {
            const double opz = 1.0 + d_zr;
            const double opz2 = opz * opz;
            const double logJ = -23.56688 + 4.56213e-1 * opz - 2.67982e-2 * opz2 +
                                5.88234e-4 * opz2 * opz - 5.05576e-6 * opz2 * opz2;
            k31_val = static_cast<enzo::Real>(1.13e8 * enzo::pow(10.0, logJ) * d_utim);
          } else {
            k31_val =
                static_cast<enzo::Real>(1.13e8 * static_cast<double>(st->cool_f3) * d_utim);
          }
        }
        sh.d_xbase1 = d_xbase1;
        sh.aye_r = static_cast<enzo::Real>(d_aye);
        sh.a3_r = static_cast<enzo::Real>(d_a3);
        sh.inv_a3_r = static_cast<enzo::Real>(1.0 / d_a3);
        sh.zr_r = static_cast<enzo::Real>(d_zr);
        sh.dom_r = static_cast<enzo::Real>(d_dom);
        sh.dom_inv_r = static_cast<enzo::Real>(1.0 / d_dom);
        sh.coolunit_r = static_cast<enzo::Real>(d_coolunit);
        sh.chunit_r = static_cast<enzo::Real>(d_chunit);
        sh.rtunits_r = static_cast<enzo::Real>(d_rtunits);
        sh.gasgr_r = static_cast<enzo::Real>(d_coolunit / d_mh);
        sh.xbase1_r = static_cast<enzo::Real>(d_xbase1);
        sh.k24_f = static_cast<enzo::Real>(d_coolunit * d_utim / (13.6 * d_erg_ev));
        sh.k26_f = static_cast<enzo::Real>(d_coolunit * d_utim / (24.6 * d_erg_ev));
        sh.koy_f = static_cast<enzo::Real>(d_urho / (d_mh * d_mh));
        sh.koy_s = static_cast<enzo::Real>(d_utim / (d_utem * d_kboltz) * d_mh);
        sh.comp1 = comp1;
        sh.comp2 = comp2;
        sh.k31_val = k31_val;
        sh.cool_active = 1;
      }
      if (st->d_cool_stiff_cnt != nullptr) {
        *st->d_cool_stiff_cnt = 0;
      }

      // 8. Patch star pre-filter threshold (at t_cur).
      {
        const enzo::Real du = u_cur.density_units;
        const double d_mh = static_cast<double>(enzo::phys::mh);
        enzo::Real thresh = st->pop3_od_thresh;
        if (st->pop3_od_thresh < enzo::Real(0.0)) {
          thresh = static_cast<enzo::Real>(-static_cast<double>(st->pop3_od_thresh) * d_mh /
                                           static_cast<double>(du));
          if (thresh < enzo::Real(1.0)) {
            thresh = st->huge_val;
          }
        }
        if (st->has_indiv_star != 0) {
          const enzo::Real indiv_th =
              (st->sm_od_thresh > enzo::Real(0.0))
                  ? static_cast<enzo::Real>(0.45 * static_cast<double>(st->sm_od_thresh) * d_mh /
                                            static_cast<double>(du))
                  : enzo::Real(0.0);
          thresh = (st->has_pop3_or_cl != 0) ? enzo::min(thresh, indiv_th) : indiv_th;
        }
        st->star_rho_thresh = thresh;
      }

      // 9. Compute ComovingExpansionTerms Pade factors at t_half.
      if (st->d_comov_descs != nullptr && st->n_comov_descs > 0) {
        const enzo::Real c_coef =
            static_cast<enzo::Real>(static_cast<enzo::Coord>(dt) * dadt_half / a_half);
        sh.c_coef = c_coef;
        sh.efac = (enzo::Real(1.0) - c_coef) / (enzo::Real(1.0) + c_coef);
        sh.vfac = (enzo::Real(1.0) - enzo::Real(0.5) * c_coef) /
                  (enzo::Real(1.0) + enzo::Real(0.5) * c_coef);
        sh.crfac = (enzo::Real(2.0) - c_coef) / (enzo::Real(2.0) + c_coef);
        sh.comov_active = 1;
      }

      sh.proceed = 1;
    }
  }
  __syncthreads();
  if (sh.proceed == 0) {
    return;
  }

  // Parallel stride-patching across all threads in the block.
  if (sh.ppm_ixyz >= 0) {
    hf_parallel_copy_struct(st->d_ppm_bind, &st->d_ppm_perm_binds[sh.ppm_ixyz], tid, bdim);
    __syncthreads();
    if (tid == 0) {
      st->d_ppm_bind->dt_override = sh.dt;
      st->d_ppm_bind->use_dt_override = 1;
    }
  }
  if (st->d_dep_sd != nullptr) {
    for (std::int32_t i = tid; i < st->n_dep_sd; i += bdim) {
      st->d_dep_sd[i].dp.drift_coef = sh.drift_half;
    }
  }
  if (st->d_mg_rhs_c != nullptr && st->d_mg_rhs_c_base != nullptr) {
    for (std::int32_t p = tid; p < st->n_mg_patches; p += bdim) {
      st->d_mg_rhs_c[p] = st->d_mg_rhs_c_base[p] * sh.inv_ah;
    }
  }
  if (st->d_acc_gather != nullptr) {
    for (std::int32_t i = tid; i < st->n_acc_gather; i += bdim) {
      st->d_acc_gather[i].half_coef = sh.drift_half;
    }
  }
  if (st->d_ppm_cw != nullptr && st->d_ppm_cw_base != nullptr) {
    for (std::int32_t i = tid; i < st->n_ppm_cw; i += bdim) {
      st->d_ppm_cw[i] = sh.ah * st->d_ppm_cw_base[i];
    }
  }
  if (sh.cool_active != 0) {
    for (std::int32_t i = tid; i < st->n_cool_items; i += bdim) {
      auto &p = st->d_cool_items[i].params;
      const double old_xbase1 = static_cast<double>(p.xbase1);
      const double dx_scale = (old_xbase1 > 0.0) ? (sh.d_xbase1 / old_xbase1) : 1.0;
      p.dt = sh.dt;
      p.aye = sh.aye_r;
      p.a3 = sh.a3_r;
      p.inv_a3 = sh.inv_a3_r;
      p.zr = sh.zr_r;
      p.dom = sh.dom_r;
      p.dom_inv = sh.dom_inv_r;
      p.coolunit = sh.coolunit_r;
      p.chunit = sh.chunit_r;
      p.rtunits = sh.rtunits_r;
      p.gasgr_tdust_fac = sh.gasgr_r;
      p.dx_cgs = static_cast<enzo::Real>(static_cast<double>(p.dx_cgs) * dx_scale);
      p.xbase1 = sh.xbase1_r;
      p.k24_sec_fac = sh.k24_f;
      p.k26_sec_fac = sh.k26_f;
      p.koyama_fac = sh.koy_f;
      p.koyama_scale = sh.koy_s;
      p.comp1 = sh.comp1;
      p.comp2 = sh.comp2;
      if (sh.rad_field_type == 14) {
        p.k31 = sh.k31_val;
      }
      if (p.n_xe > 1 && p.dlogtem > enzo::Real(0.0)) {
        const enzo::Real ltc = enzo::min(
            enzo::max(enzo::log(enzo::max(sh.comp2, sh.tiny_val)), p.logtem0), p.logtem9);
        int tidx = static_cast<int>((ltc - p.logtem0) / p.dlogtem);
        if (tidx < 0) {
          tidx = 0;
        }
        if (tidx > p.nratec - 2) {
          tidx = p.nratec - 2;
        }
        p.logtcmb = ltc;
        p.tcmb_idx = tidx;
        p.dlogTcmb = (ltc - (p.logtem0 + static_cast<enzo::Real>(tidx) * p.dlogtem)) / p.dlogtem;
      }
    }
  }
  if (st->d_star_flags != nullptr) {
    for (std::int32_t i = tid; i < st->n_star_grids; i += bdim) {
      st->d_star_flags[i] = 0u;
    }
  }
  if (sh.comov_active != 0) {
    for (std::int32_t i = tid; i < st->n_comov_descs; i += bdim) {
      st->d_comov_descs[i].coef = sh.c_coef;
      st->d_comov_descs[i].efac = sh.efac;
      st->d_comov_descs[i].vfac = sh.vfac;
      st->d_comov_descs[i].crfac = sh.crfac;
    }
  }

  __syncthreads();
  if (tid == 0) {
    if (sh.cool_active != 0 && st->d_cool_tv != nullptr && st->d_cool_gc != nullptr) {
      *st->d_cool_gc =
          enzo::cooling::rc_init_cloudy_grid_cache(*st->d_cool_tv, st->d_cool_items[0].params);
    }
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(step_handle), 1u);
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(tail_handle), 0u);
  }
}

ENZO_GRAPH_GLOBAL void enzo_hf_leaf_star_gate(enzo::graph::HfLeafLiveState *st,
                                              unsigned long long while_handle,
                                              unsigned long long tail_handle) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  st->comov_done_in_step = 0;
  const bool num_err =
      (st->d_ppm_ctrl != nullptr && st->d_ppm_ctrl->err_flag != 0) ||
      (st->d_mg_ctrl != nullptr && st->d_mg_ctrl->unconverged != 0) ||
      (st->d_sab_err != nullptr && *st->d_sab_err != 0);
  if (num_err) {
    st->bailout_mask |= enzo::graph::kBailoutNumeric;
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(tail_handle), 0u);
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), 0u);
    return;
  }
  bool star_hit = false;
  if (st->d_star_flags != nullptr) {
    for (std::int32_t i = 0; i < st->n_star_grids; ++i) {
      if (st->d_star_flags[i] != 0u) {
        star_hit = true;
        break;
      }
    }
  }
  if (star_hit || st->force_star_tail != 0) {
    if (!star_hit && st->force_star_tail != 0) {
      st->comov_done_in_step = 1;
    }
    st->bailout_mask |= enzo::graph::kBailoutStarEvent;
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(tail_handle), 0u);
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), 0u);
    return;
  }
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(tail_handle), 1u);
}

ENZO_GRAPH_GLOBAL void enzo_hf_leaf_advance_clock(enzo::graph::HfLeafLiveState *st,
                                                  unsigned long long while_handle) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  if (st->d_sbc_err != nullptr && *st->d_sbc_err != 0) {
    st->bailout_mask |= enzo::graph::kBailoutNumeric;
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), 0u);
    return;
  }
  st->old_time = st->t_cur;
  st->t_cur += static_cast<enzo::Coord>(st->dt_cur);
  st->dt_so_far = st->next_dt_so_far;
  st->dt_last_completed = st->dt_cur;
  st->level_cycle_count += 1;
  st->steps_since_rebuild += 1;
  st->subcycles_done += 1;

  if (st->dt_so_far >= st->dt_parent) {
    st->bailout_mask |= enzo::graph::kBailoutDone;
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), 0u);
    return;
  }
  if (st->subcycles_done >= st->max_burst_steps) {
    st->bailout_mask |= enzo::graph::kBailoutBurstLimit;
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), 0u);
    return;
  }
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), 1u);
}

// ---------------------------------------------------------------------------
// Tier A Multi-Level Host-Free W-Cycle Scheduler (`[l_top..l_max]` + On-Device UFG)
// ---------------------------------------------------------------------------

ENZO_GRAPH_GLOBAL void enzo_hf_wcycle_dispatch(enzo::graph::HfWCycleState *w,
                                               unsigned long long while_handle,
                                               unsigned long long init_handle,
                                               unsigned long long cfl_handle,
                                               unsigned long long step_handle,
                                               unsigned long long tail_handle,
                                               unsigned long long ufg_handle) {
  const int tid = static_cast<int>(threadIdx.x);
  const int bdim = static_cast<int>(blockDim.x);
  auto stop_wc = [&](std::uint32_t bit) noexcept {
    if (tid == 0) {
      w->bailout_mask |= bit;
      w->bailout_level = w->cur_lvl;
      cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(init_handle), 0u);
      cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(cfl_handle), 0u);
      cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(step_handle), 0u);
      cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(tail_handle), 0u);
      cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(ufg_handle), 0u);
      cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), 0u);
    }
  };

  if (w->bailout_mask != enzo::graph::kBailoutNone) {
    stop_wc(enzo::graph::kBailoutNone);
    return;
  }
  const int L = static_cast<int>(w->cur_lvl);
  if (L < w->l_top || L > w->l_max || L < 0 || L >= enzo::graph::kHfWCycleMaxLevels ||
      w->d_lvl_bind[L] == nullptr || w->d_lvl_live[L] == nullptr) {
    stop_wc(enzo::graph::kBailoutNumeric);
    return;
  }

  // Parallel coalesced bind copy across all threads in the block (replaces 1-thread scalar copy).
  const std::int32_t phase = w->phase;
  hf_parallel_copy_struct(w->d_active_bind, w->d_lvl_bind[L], tid, bdim);
  if (phase == 1) {
    hf_parallel_copy_struct(w->d_active_live, w->d_lvl_live[L], tid, bdim);
    if (w->d_lvl_mg_bind[L] != nullptr) {
      hf_parallel_copy_struct(w->d_active_mg_bind, w->d_lvl_mg_bind[L], tid, bdim);
    }
    if (w->d_lvl_cool_bind[L] != nullptr) {
      hf_parallel_copy_struct(w->d_active_cool_bind, w->d_lvl_cool_bind[L], tid, bdim);
    }
  }
  __syncthreads();

  if (tid != 0) {
    return;
  }
  w->d_active_bind->d_live = w->d_active_live;

  if (phase == 0) {
    // Phase 0 (ENTER_SBC): Step-2 ClearLevelBoundaryFluxes + SetBoundaryConditions on `L`.
    const enzo::Coord pt = (L > w->l_top) ? w->t_cur[L - 1] : w->top_parent_time;
    const enzo::Coord pot = (L > w->l_top) ? w->old_time[L - 1] : w->top_parent_old_time;
    enzo::Real *d_ov = w->d_lvl_live[L]->d_sbc_ov_coefs;
    if (d_ov != nullptr) {
      enzo::Real c1 = enzo::Real(0.0);
      enzo::Real c2 = enzo::Real(1.0);
      if (w->t_cur[L] != pt && pt > pot) {
        const enzo::Real frac = static_cast<enzo::Real>((pt - w->t_cur[L]) / (pt - pot));
        c1 = (frac > enzo::Real(0.0)) ? frac : enzo::Real(0.0);
        c2 = enzo::Real(1.0) - c1;
      }
      d_ov[0] = c1;
      d_ov[1] = c2;
    }
    if (w->d_lvl_live[L]->d_sbc_err != nullptr) {
      *w->d_lvl_live[L]->d_sbc_err = 0;
    }
    w->phase = 1;
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(init_handle), 1u);
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(cfl_handle), 0u);
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(step_handle), 0u);
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(tail_handle), 0u);
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(ufg_handle), 0u);
    return;
  }

  if (phase == 1) {
    // Phase 1 (PRE_STEP): Patch scalar fields of level L live state and run CFL -> Step -> Tail.
    enzo::graph::HfLeafLiveState *const lv = w->d_active_live;
    lv->d_ppm_bind = w->d_active_ppm_bind;
    lv->d_mg_bind = w->d_active_mg_bind;
    lv->fixed_dt_mode = 0;
    lv->t_cur = w->t_cur[L];
    lv->old_time = w->old_time[L];
    lv->dt_so_far = w->dt_so_far[L];
    lv->next_dt_so_far = w->dt_so_far[L];
    lv->dt_parent = w->dt_parent[L];
    lv->parent_time = (L > w->l_top) ? w->t_cur[L - 1] : w->top_parent_time;
    lv->parent_old_time = (L > w->l_top) ? w->old_time[L - 1] : w->top_parent_old_time;
    lv->photon_time = w->photon_time;
    lv->stop_time = w->stop_time;
    lv->rt_enabled = w->rt_enabled;
    lv->level_cycle_count = w->level_cycle_count[L];
    lv->steps_since_rebuild = w->steps_since_rebuild[L];
    lv->subcycles_done = 0;
    lv->max_burst_steps = 1;
    lv->bailout_mask = enzo::graph::kBailoutNone;
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(init_handle), 0u);
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(cfl_handle), 1u);
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(step_handle), 0u);
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(tail_handle), 0u);
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(ufg_handle), 0u);
    return;
  }

  // Phase 2 (POST_UFG): Step 7 UFG_Flux -> UFG_Proj -> FluxAdd -> after_ufg.
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(init_handle), 0u);
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(cfl_handle), 0u);
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(step_handle), 0u);
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(tail_handle), 0u);
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(ufg_handle), 1u);
}

ENZO_GRAPH_GLOBAL void enzo_hf_wcycle_after_tail(enzo::graph::HfWCycleState *w,
                                                 unsigned long long while_handle) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  const int L = static_cast<int>(w->cur_lvl);
  const enzo::graph::HfLeafLiveState *st = w->d_active_live;
  if (st->d_sbc_err != nullptr && *st->d_sbc_err != 0) {
    w->bailout_mask |= enzo::graph::kBailoutNumeric;
    w->bailout_level = L;
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), 0u);
    return;
  }
  w->old_time[L] = st->t_cur;
  w->t_cur[L] = st->t_cur + static_cast<enzo::Coord>(st->dt_cur);
  w->dt_so_far[L] = st->next_dt_so_far;
  w->dt_last[L] = st->dt_cur;
  w->subcycles_done[L] += 1;
  w->total_ticks += 1;

  if (L < w->l_max) {
    // Descend into `L + 1` for its entire subcycle loop over `dt_last[L]`.
    w->cur_lvl = L + 1;
    w->dt_parent[L + 1] = static_cast<enzo::Coord>(st->dt_cur);
    w->dt_so_far[L + 1] = enzo::Coord(0.0);
    w->phase = 0;
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), 1u);
    return;
  }

  // Leaf level `l_max`: update counters and either continue leaf subcycling or ascend to UFG.
  w->level_cycle_count[L] += 1;
  w->steps_since_rebuild[L] += 1;
  if (w->dt_so_far[L] >= w->dt_parent[L]) {
    w->cur_lvl = L - 1;
    w->phase = 2;
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), 1u);
    return;
  }
  if (w->total_ticks >= w->max_ticks) {
    w->bailout_mask |= enzo::graph::kBailoutBurstLimit;
    w->bailout_level = L;
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), 0u);
    return;
  }
  w->phase = 1;
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), 1u);
}

ENZO_GRAPH_GLOBAL void enzo_hf_wcycle_after_ufg(enzo::graph::HfWCycleState *w,
                                                unsigned long long while_handle) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  const int L = static_cast<int>(w->cur_lvl);
  w->level_cycle_count[L] += 1;
  w->steps_since_rebuild[L] += 1;

  if (L == w->l_top) {
    w->top_steps_done += 1;
    if (w->dt_so_far[L] >= w->dt_parent[L]) {
      w->bailout_mask |= enzo::graph::kBailoutDone;
      w->bailout_level = L;
      cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), 0u);
      return;
    }
    if (w->top_steps_done >= w->max_top_steps || w->steps_since_rebuild[L] >= w->rebuild_skip[L] ||
        w->total_ticks >= w->max_ticks) {
      w->bailout_mask |= enzo::graph::kBailoutRebuild;
      w->bailout_level = L;
      cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), 0u);
      return;
    }
    w->phase = 1;
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), 1u);
    return;
  }

  // Intermediate level `l_top < L < l_max`: either run next subcycle or ascend to `L - 1` UFG.
  if (w->dt_so_far[L] < w->dt_parent[L]) {
    if (w->total_ticks >= w->max_ticks) {
      w->bailout_mask |= enzo::graph::kBailoutBurstLimit;
      w->bailout_level = L;
      cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), 0u);
      return;
    }
    w->phase = 1;
    cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), 1u);
    return;
  }

  w->cur_lvl = L - 1;
  w->phase = 2;
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), 1u);
}
#endif
#endif

#endif  // ENZO_GRAPH_KERNELS_SCHEDULER_IMPL_H_
