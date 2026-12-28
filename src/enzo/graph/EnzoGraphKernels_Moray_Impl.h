/***********************************************************************
/
/  MORAY RT MULTI-HOP WAVEFRONT GPU GRAPH KERNELS (PHASE 4B)
/
/  PURPOSE:
/    Single-source GPU Command Graph entrypoints executing Moray adaptive
/    ray-tracing wavefront hops completely inside VRAM without per-hop
/    CPU round-trips:
/      - `enzo_moray_hop_control_indirect` (Tier B+ Intel Level Zero):
/        flips ping-pong `parity`, checks `n_active` / headroom / lazy
/        grid miss / error / paused-flush bailouts, resets `kCntNext = 0`
/        in VRAM, and dynamically sizes `d_hop_gc = {ceil_div(n_active, 64), 1, 1}`
/        (or `{0, 1, 1}` once done/bailed out so remaining burst hops skip
/        with 0 EU launches).
/      - `enzo_moray_hop_control_cond` (Tier A NVIDIA CUDA 12.4+):
/        drives a single `CU_GRAPH_COND_TYPE_WHILE` looping hops until
/        done or exact host bailout.
/      - `enzo_moray_wavefront_hi_only_hop`: grid-stride SPMD kernel
/        calling the exact single-source `enzo_rt::MorayWalkSingleRayHIOnly`
/        from `src/enzo/rt/MorayDeviceKernels.h` (zero equation duplication).
/
************************************************************************/

#ifndef ENZO_GRAPH_KERNELS_MORAY_IMPL_H_
#define ENZO_GRAPH_KERNELS_MORAY_IMPL_H_

#include "graph/DeviceMorayState.h"
#include "graph/EnzoGraphKernelCompat.h"
#include "rt/MorayDeviceKernels.h"

namespace enzo::graph::moray_detail {

struct IndirectGroupCountDev {
  std::uint32_t gx;
  std::uint32_t gy;
  std::uint32_t gz;
};
static_assert(sizeof(IndirectGroupCountDev) == 12,
              "IndirectGroupCountDev must match 12-byte IndirectGroupCount");

inline constexpr std::uint32_t kMorayBlockSize = 64u;

// Pure-value single-source ping-pong wavefront hop control transition.
// Returns `true` iff the next wavefront hop should execute with `st.n_active` rays.
ENZO_HD inline bool moray_hop_control_tick(DeviceMorayState &st) noexcept {
  if (st.bailout_mask != kMorayBailoutNone) {
    return false;
  }

  if (st.started != 0) {
    // Process completion of the hop that just finished.
    const std::int32_t nxt = st.counters[enzo_rt::kCntNext];
    const std::int32_t rem = st.counters[enzo_rt::kCntRemote];
    const std::int32_t fin = st.counters[enzo_rt::kCntFinished];
    const std::int32_t pau = st.counters[enzo_rt::kCntPaused];
    const std::int32_t err = st.counters[enzo_rt::kCntErr];
    const std::int32_t need = st.counters[enzo_rt::kCntNeedGrid];

    st.hop_count += 1;

    if (err != 0) {
      st.bailout_mask |= kMorayBailoutErr;
      return false;
    }
    if (need > 0) {
      // Preserve `nxt` rays in the written queue and swap parity so host services missing grids
      // and resumes from the swapped active queue cleanly.
      st.parity ^= 1;
      st.n_active = nxt;
      st.bailout_mask |= kMorayBailoutNeedGrid;
      return false;
    }

    // Swap ping-pong queues and adopt newly generated active ray count.
    st.parity ^= 1;
    st.n_active = nxt;

    if (nxt <= 0) {
      st.bailout_mask |= kMorayBailoutDone;
      return false;
    }
    if (st.source_clustering != 0 && pau > 0) {
      st.bailout_mask |= kMorayBailoutPausedFlush;
      return false;
    }
    if (st.hop_count >= st.max_hops) {
      st.bailout_mask |= kMorayBailoutMaxHops;
      return false;
    }

    // Verify worst-case 1->4 split & aux queue headroom before launching next hop.
    const bool next_short = (4 * static_cast<std::int64_t>(nxt) > st.q_cap);
    const bool rem_short =
        (st.remote_cap > 0 && static_cast<std::int64_t>(rem) + nxt > st.remote_cap);
    const bool fin_short =
        (st.finished_cap > 0 && static_cast<std::int64_t>(fin) + nxt > st.finished_cap);
    const bool pau_short =
        (st.paused_cap > 0 && static_cast<std::int64_t>(pau) + nxt > st.paused_cap);
    if (next_short || rem_short || fin_short || pau_short) {
      st.bailout_mask |= kMorayBailoutCapacity;
      return false;
    }
  } else {
    // First hop of this graph launch: check active count, hop budget, and split/aux headroom
    // before running hop 0.
    if (st.n_active <= 0) {
      st.bailout_mask |= kMorayBailoutDone;
      return false;
    }
    if (st.hop_count >= st.max_hops) {
      st.bailout_mask |= kMorayBailoutMaxHops;
      return false;
    }
    const std::int32_t rem = st.counters[enzo_rt::kCntRemote];
    const std::int32_t fin = st.counters[enzo_rt::kCntFinished];
    const std::int32_t pau = st.counters[enzo_rt::kCntPaused];
    const bool next_short = (4 * static_cast<std::int64_t>(st.n_active) > st.q_cap);
    const bool rem_short =
        (st.remote_cap > 0 && static_cast<std::int64_t>(rem) + st.n_active > st.remote_cap);
    const bool fin_short =
        (st.finished_cap > 0 && static_cast<std::int64_t>(fin) + st.n_active > st.finished_cap);
    const bool pau_short =
        (st.paused_cap > 0 && static_cast<std::int64_t>(pau) + st.n_active > st.paused_cap);
    if (next_short || rem_short || fin_short || pau_short) {
      st.bailout_mask |= kMorayBailoutCapacity;
      return false;
    }
    st.started = 1;
  }

  // Clear per-hop next-queue and lazy-need counters directly in VRAM before next hop!
  st.counters[enzo_rt::kCntNext] = 0;
  st.counters[enzo_rt::kCntErr] = 0;
  st.counters[enzo_rt::kCntNeedGrid] = 0;
  return true;
}

}  // namespace enzo::graph::moray_detail

// Tier B+ (Intel Level Zero) 1-thread hop controller: evaluates ping-pong state and
// writes exact dynamic workgroup count `{ceil_div(n_active, 64), 1, 1}` (or `{0, 1, 1}`
// to hardware-skip remaining burst hops once done or bailed out).
// When `post_hop_only != 0` (trailing burst finalizer), commits the last hop's counters,
// swaps parity, checks bailout conditions, and resets `started = 0` so a subsequent burst
// launch resumes cleanly without double-counting.
ENZO_GRAPH_GLOBAL void enzo_moray_hop_control_indirect(
    ENZO_GRAPH_PTR(enzo::graph::DeviceMorayState) d_state,
    ENZO_GRAPH_PTR(enzo::graph::moray_detail::IndirectGroupCountDev) d_hop_gc,
    std::int32_t post_hop_only) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  if (post_hop_only != 0) {
    if (d_state->started != 0 && d_state->bailout_mask == enzo::graph::kMorayBailoutNone) {
      const bool cont = enzo::graph::moray_detail::moray_hop_control_tick(*d_state);
      if (cont) {
        d_state->started = 0;
      }
    }
    d_hop_gc->gx = 0u;
    d_hop_gc->gy = 1u;
    d_hop_gc->gz = 1u;
    return;
  }
  const bool run = enzo::graph::moray_detail::moray_hop_control_tick(*d_state);
  if (run && d_state->n_active > 0) {
    const std::uint32_t na = static_cast<std::uint32_t>(d_state->n_active);
    const std::uint32_t blk = enzo::graph::moray_detail::kMorayBlockSize;
    d_hop_gc->gx = (na + blk - 1u) / blk;
    d_hop_gc->gy = 1u;
    d_hop_gc->gz = 1u;
  } else {
    d_hop_gc->gx = 0u;
    d_hop_gc->gy = 1u;
    d_hop_gc->gz = 1u;
  }
}

// Single-source HI-only Moray wavefront hop kernel reading `d_state->parity` and
// `d_state->n_active` directly from VRAM (supports both fixed grid-stride Tier A WHILE
// and dynamic indirect Tier B+ dispatch!).
ENZO_GRAPH_GLOBAL void enzo_moray_wavefront_hi_only_hop(
    ENZO_GRAPH_PTR(enzo::graph::DeviceMorayState) d_state,
    ENZO_GRAPH_CPTR(enzo_rt::MorayStepParams) d_prm,
    ENZO_GRAPH_CPTR(enzo_rt::RTDeviceGridCtx) d_grid_ctx, ENZO_GRAPH_CPTR(PhotonSoAView) d_q0,
    ENZO_GRAPH_CPTR(PhotonSoAView) d_q1, ENZO_GRAPH_CPTR(PhotonSoAView) d_remote,
    ENZO_GRAPH_CPTR(PhotonSoAView) d_finished, ENZO_GRAPH_PTR(std::uint8_t) d_grid_touched,
    ENZO_GRAPH_PTR(std::uint8_t) d_need_grid,
    ENZO_GRAPH_PTR(unsigned long long) d_grid_ray_segments) {
  const std::int32_t n_active = d_state->n_active;
  if (n_active <= 0 || d_state->bailout_mask != enzo::graph::kMorayBailoutNone) {
    return;
  }
  const std::int32_t parity = d_state->parity;
  const PhotonSoAConstView cur_cv = enzo_rt::make_const_view((parity == 0) ? *d_q0 : *d_q1);
  const PhotonSoAView nxt_v = (parity == 0) ? *d_q1 : *d_q0;
  const PhotonSoAView rem_v = *d_remote;
  const PhotonSoAView fin_v = *d_finished;

  const std::int32_t q_cap = d_state->q_cap;
  const std::int32_t rem_cap = d_state->remote_cap;
  const std::int32_t fin_cap = d_state->finished_cap;
  std::int32_t *const d_cnt = &d_state->counters[0];

  const std::int32_t tid = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  const std::int32_t stride = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X() * ENZO_GRAPH_BDIM_X());

  for (std::int32_t ri = tid; ri < n_active; ri += stride) {
    enzo_rt::MorayWalkSingleRayHIOnly(d_prm, d_grid_ctx, ri, cur_cv, nxt_v, q_cap, rem_v, rem_cap,
                                      fin_v, fin_cap, d_cnt, d_grid_touched, d_need_grid,
                                      d_grid_ray_segments);
  }
}

#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__)
#if defined(CUDART_VERSION) && (CUDART_VERSION >= 12040)
// Tier A (NVIDIA CUDA 12.4+) 1-thread hop controller driving `CU_GRAPH_COND_TYPE_WHILE`.
ENZO_GRAPH_GLOBAL void enzo_moray_hop_control_cond(enzo::graph::DeviceMorayState *d_state,
                                                   unsigned long long while_handle) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  const bool run = enzo::graph::moray_detail::moray_hop_control_tick(*d_state);
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(while_handle), run ? 1u : 0u);
}
#endif
#endif

#endif  // ENZO_GRAPH_KERNELS_MORAY_IMPL_H_
