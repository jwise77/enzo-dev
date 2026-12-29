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
#include "rt/LwDeviceKernels.h"
#include "rt/MorayDeviceKernels.h"
#include "rt/PausedRayDeviceKernels.h"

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
      const bool thresh_hit =
          (st.paused_flush_threshold <= 0 || pau >= st.paused_flush_threshold);
      const bool hop_probe_hit =
          (st.eager_hop_limit > 0 && (st.hop_count % st.eager_hop_limit) == 0);
      if (thresh_hit || hop_probe_hit) {
        st.bailout_mask |= kMorayBailoutPausedFlush;
        return false;
      }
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

  // Clear per-hop next-queue, lazy-need, and dynamic ray work-stealing counters in VRAM!
  st.counters[enzo_rt::kCntNext] = 0;
  st.counters[enzo_rt::kCntErr] = 0;
  st.counters[enzo_rt::kCntNeedGrid] = 0;
  st.ray_cursor = 0;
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

#if defined(ENZO_GPU_GRAPH_CUDA)
#define ENZO_MORAY_LAUNCH_BOUNDS(max_t, min_b) __launch_bounds__(max_t, min_b)
#else
#define ENZO_MORAY_LAUNCH_BOUNDS(max_t, min_b)
#endif

// Single-source HI-only Moray wavefront hop kernel reading `d_state->parity`,
// `d_state->n_active`, and live runtime bindings directly from persistent VRAM.
ENZO_MORAY_LAUNCH_BOUNDS(64, 4)
ENZO_GRAPH_GLOBAL void enzo_moray_wavefront_hi_only_hop(
    ENZO_GRAPH_PTR(enzo::graph::DeviceMorayState) d_state,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayBindings) d_bind,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayViews) d_views) {
  const std::int32_t n_active = d_state->n_active;
  if (n_active <= 0 || d_state->bailout_mask != enzo::graph::kMorayBailoutNone) {
    return;
  }
  const auto *d_prm = static_cast<const enzo_rt::MorayStepParams *>(d_bind->d_prm);
  const auto *d_grid_ctx = static_cast<const enzo_rt::RTDeviceGridCtx *>(d_bind->d_grid_ctx);
  const std::int32_t parity = d_state->parity;
  const PhotonSoAConstView &cur_cv = (parity == 0) ? d_views->cur_cv[0] : d_views->cur_cv[1];
  const PhotonSoAView &nxt_v = (parity == 0) ? d_views->v[1] : d_views->v[0];
  const PhotonSoAView &rem_v = d_views->v[2];
  const PhotonSoAView &fin_v = d_views->v[3];

  const std::int32_t q_cap = d_state->q_cap;
  const std::int32_t rem_cap = d_state->remote_cap;
  const std::int32_t fin_cap = d_state->finished_cap;
  std::int32_t *const d_cnt = &d_state->counters[0];

  const std::int32_t tid = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  const std::int32_t stride = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X() * ENZO_GRAPH_BDIM_X());

#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__)
  const bool direct = (n_active <= stride);
  const unsigned int lane = static_cast<unsigned int>(ENZO_GRAPH_LID_X()) & 31u;
  for (;;) {
    std::int32_t ri = tid;
    if (!direct) {
      std::int32_t base = 0;
      if (lane == 0u) {
        base = atomicAdd(&d_state->ray_cursor, 32);
      }
      base = __shfl_sync(0xffffffffu, base, 0);
      if (base >= n_active) {
        break;
      }
      ri = base + static_cast<std::int32_t>(lane);
    }
    if (ri < n_active) {
      enzo_rt::MorayWalkSingleRayHIOnly(d_prm, d_grid_ctx, ri, cur_cv, nxt_v, q_cap, rem_v, rem_cap,
                                        fin_v, fin_cap, d_cnt, d_bind->d_grid_touched,
                                        d_bind->d_need_grid, d_bind->d_grid_ray_segments);
    }
    if (direct) {
      break;
    }
  }
#else
  for (std::int32_t ri = tid; ri < n_active; ri += stride) {
    enzo_rt::MorayWalkSingleRayHIOnly(d_prm, d_grid_ctx, ri, cur_cv, nxt_v, q_cap, rem_v, rem_cap,
                                      fin_v, fin_cap, d_cnt, d_bind->d_grid_touched,
                                      d_bind->d_need_grid, d_bind->d_grid_ray_segments);
  }
#endif
}

namespace enzo::graph::moray_detail {

template <bool SingleRankAdaptive, bool TrackRaySegs>
[[gnu::always_inline]] ENZO_HD inline void moray_wavefront_ionizing_hop_body(
    DeviceMorayState *d_state, const DeviceMorayBindings *d_bind,
    const DeviceMorayViews *d_views) noexcept {
  const std::int32_t n_active = d_state->n_active;
  if (n_active <= 0 || d_state->bailout_mask != kMorayBailoutNone) {
    return;
  }
  const std::int32_t tid = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  const std::int32_t stride = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X() * ENZO_GRAPH_BDIM_X());

#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__)
  const bool direct = (n_active <= stride);
  const unsigned int lane = static_cast<unsigned int>(ENZO_GRAPH_LID_X()) & 31u;
  for (;;) {
    std::int32_t ri = tid;
    if (!direct) {
      std::int32_t base = 0;
      if (lane == 0u) {
        base = atomicAdd(&d_state->ray_cursor, 32);
      }
      base = __shfl_sync(0xffffffffu, base, 0);
      if (base >= n_active) {
        break;
      }
      ri = base + static_cast<std::int32_t>(lane);
    }
    if (ri < n_active) {
      const auto *d_prm = static_cast<const enzo_rt::MorayStepParams *>(d_bind->d_prm);
      const auto *d_grid_ctx = static_cast<const enzo_rt::RTDeviceGridCtx *>(d_bind->d_grid_ctx);
      const std::int32_t parity = d_state->parity;
      const PhotonSoAConstView &cur_cv = (parity == 0) ? d_views->cur_cv[0] : d_views->cur_cv[1];
      const PhotonSoAView &nxt_v = (parity == 0) ? d_views->v[1] : d_views->v[0];
      enzo_rt::MorayWalkSingleRayIonizing<SingleRankAdaptive, TrackRaySegs>(
          d_prm, d_grid_ctx, ri, cur_cv, nxt_v, d_state->q_cap, d_views->v[2], d_state->remote_cap,
          d_views->v[3], d_state->finished_cap, d_views->v[4], d_state->paused_cap,
          &d_state->counters[0], d_bind->d_grid_touched, d_bind->d_need_grid,
          d_bind->d_grid_ray_segments);
    }
    if (direct) {
      break;
    }
  }
#else
  const auto *d_prm = static_cast<const enzo_rt::MorayStepParams *>(d_bind->d_prm);
  const auto *d_grid_ctx = static_cast<const enzo_rt::RTDeviceGridCtx *>(d_bind->d_grid_ctx);
  const std::int32_t parity = d_state->parity;
  const PhotonSoAConstView &cur_cv = (parity == 0) ? d_views->cur_cv[0] : d_views->cur_cv[1];
  const PhotonSoAView &nxt_v = (parity == 0) ? d_views->v[1] : d_views->v[0];
  for (std::int32_t ri = tid; ri < n_active; ri += stride) {
    enzo_rt::MorayWalkSingleRayIonizing<SingleRankAdaptive, TrackRaySegs>(
        d_prm, d_grid_ctx, ri, cur_cv, nxt_v, d_state->q_cap, d_views->v[2], d_state->remote_cap,
        d_views->v[3], d_state->finished_cap, d_views->v[4], d_state->paused_cap,
        &d_state->counters[0], d_bind->d_grid_touched, d_bind->d_need_grid,
        d_bind->d_grid_ray_segments);
  }
#endif
}

}  // namespace enzo::graph::moray_detail

// Multi-species ionizing (HI/HeI/HeII) wavefront hop — SingleRankAdaptive with ray-segment stats.
// 4 blocks/SM x 128 threads = 512 threads/SM (REG <= 128, matching Hopper occupancy sweet spot).
ENZO_MORAY_LAUNCH_BOUNDS(128, 4)
ENZO_GRAPH_GLOBAL void enzo_moray_wavefront_ionizing_sra_hop(
    ENZO_GRAPH_PTR(enzo::graph::DeviceMorayState) d_state,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayBindings) d_bind,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayViews) d_views) {
  enzo::graph::moray_detail::moray_wavefront_ionizing_hop_body<true, true>(d_state, d_bind,
                                                                           d_views);
}

// Multi-species ionizing (HI/HeI/HeII) wavefront hop — SingleRankAdaptive without segment stats.
ENZO_MORAY_LAUNCH_BOUNDS(128, 4)
ENZO_GRAPH_GLOBAL void enzo_moray_wavefront_ionizing_sra_noseg_hop(
    ENZO_GRAPH_PTR(enzo::graph::DeviceMorayState) d_state,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayBindings) d_bind,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayViews) d_views) {
  enzo::graph::moray_detail::moray_wavefront_ionizing_hop_body<true, false>(d_state, d_bind,
                                                                            d_views);
}

// Multi-species ionizing (HI/HeI/HeII) wavefront hop — General (multi-rank / non-adaptive).
ENZO_MORAY_LAUNCH_BOUNDS(128, 2)
ENZO_GRAPH_GLOBAL void enzo_moray_wavefront_ionizing_hop(
    ENZO_GRAPH_PTR(enzo::graph::DeviceMorayState) d_state,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayBindings) d_bind,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayViews) d_views) {
  enzo::graph::moray_detail::moray_wavefront_ionizing_hop_body<false, true>(d_state, d_bind,
                                                                            d_views);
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

// Auxiliary Moray paused-ray & SuperSource direct-launch kernels compiled into `enzo_moray_blob`.
ENZO_MORAY_LAUNCH_BOUNDS(256, 2)
ENZO_GRAPH_GLOBAL void enzo_moray_regrid_paused(
    ENZO_GRAPH_CPTR(enzo_rt::MorayStepParams) d_prm,
    ENZO_GRAPH_CPTR(enzo_rt::RTDeviceGridCtx) d_grid_ctx, PhotonSoAView paused_v,
    std::int32_t n_begin, std::int32_t count, ENZO_GRAPH_PTR(std::int32_t) d_counters) {
  const std::int32_t k = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (k < count) {
    enzo::rt::detail::regrid_paused_ray_item(d_prm, d_grid_ctx, paused_v, n_begin, k, d_counters);
  }
}

ENZO_MORAY_LAUNCH_BOUNDS(256, 2)
ENZO_GRAPH_GLOBAL void enzo_moray_hash_accum_paused(
    PhotonSoAConstView paused_cv, std::int32_t chunk_beg, std::int32_t chunk_len,
    std::int32_t hash_mask, ENZO_GRAPH_PTR(std::int32_t) d_head_ray,
    ENZO_GRAPH_PTR(std::int32_t) d_touched_slots, ENZO_GRAPH_PTR(double) d_sum_photons,
    ENZO_GRAPH_PTR(double) d_sum_w_edti, ENZO_GRAPH_PTR(double) d_sum_w_col,
    ENZO_GRAPH_PTR(std::int32_t) d_counts, ENZO_GRAPH_CPTR(std::uint8_t) d_ready_mask,
    std::int32_t ss_count, PhotonSoAView unready_v, std::int32_t unready_cap) {
  const std::int32_t k = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (k < chunk_len) {
    enzo::rt::detail::hash_accum_paused_item(paused_cv, chunk_beg, k, hash_mask, d_head_ray,
                                             d_touched_slots, d_sum_photons, d_sum_w_edti,
                                             d_sum_w_col, d_counts, d_ready_mask, ss_count,
                                             unready_v, unready_cap);
  }
}

ENZO_MORAY_LAUNCH_BOUNDS(256, 2)
ENZO_GRAPH_GLOBAL void enzo_moray_compact_merged(
    PhotonSoAConstView paused_cv, PhotonSoAView out_v, std::int32_t out_offset,
    std::int32_t n_unique, ENZO_GRAPH_CPTR(std::int32_t) d_touched_slots,
    ENZO_GRAPH_PTR(std::int32_t) d_head_ray, ENZO_GRAPH_PTR(double) d_sum_photons,
    ENZO_GRAPH_PTR(double) d_sum_w_edti, ENZO_GRAPH_PTR(double) d_sum_w_col,
    ENZO_GRAPH_CPTR(std::int32_t) d_ss_parent, ENZO_GRAPH_CPTR(std::uint8_t) d_ss_valid,
    std::int32_t ss_count, std::int32_t adv_flag) {
  const std::int32_t u = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (u < n_unique) {
    enzo::rt::detail::compact_merged_item(paused_cv, out_v, out_offset, u, d_touched_slots,
                                          d_head_ray, d_sum_photons, d_sum_w_edti, d_sum_w_col,
                                          d_ss_parent, d_ss_valid, ss_count, adv_flag);
  }
}

// Device-indirect grid-stride compaction reading `n_unique = d_counts[0]` directly on GPU
// so `enzo_moray_hash_accum_paused` and `enzo_moray_compact_merged_ind` execute back-to-back
// on one stream with zero intervening host D2H(8) synchronization stall.
ENZO_MORAY_LAUNCH_BOUNDS(256, 2)
ENZO_GRAPH_GLOBAL void enzo_moray_compact_merged_ind(
    PhotonSoAConstView paused_cv, PhotonSoAView out_v, std::int32_t out_offset,
    ENZO_GRAPH_CPTR(std::int32_t) d_counts, ENZO_GRAPH_CPTR(std::int32_t) d_touched_slots,
    ENZO_GRAPH_PTR(std::int32_t) d_head_ray, ENZO_GRAPH_PTR(double) d_sum_photons,
    ENZO_GRAPH_PTR(double) d_sum_w_edti, ENZO_GRAPH_PTR(double) d_sum_w_col,
    ENZO_GRAPH_CPTR(std::int32_t) d_ss_parent, ENZO_GRAPH_CPTR(std::uint8_t) d_ss_valid,
    std::int32_t ss_count, std::int32_t adv_flag) {
  const std::int32_t n_unique = d_counts[0];
  if (n_unique <= 0) {
    return;
  }
  const std::int32_t stride =
      static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X()) *
      static_cast<std::int32_t>(ENZO_GRAPH_BDIM_X());
  for (std::int32_t u = static_cast<std::int32_t>(ENZO_GRAPH_GID_X()); u < n_unique; u += stride) {
    enzo::rt::detail::compact_merged_item(paused_cv, out_v, out_offset, u, d_touched_slots,
                                          d_head_ray, d_sum_photons, d_sum_w_edti, d_sum_w_col,
                                          d_ss_parent, d_ss_valid, ss_count, adv_flag);
  }
}

ENZO_MORAY_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_moray_ss_hist(ENZO_GRAPH_CPTR(std::int32_t) d_ssid,
                                          std::int32_t n_rays, std::int32_t n_ss,
                                          ENZO_GRAPH_PTR(std::int32_t) d_hist) {
  const std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (i < n_rays) {
    const std::int32_t sid = d_ssid[i];
    if (sid >= 0 && sid < n_ss && d_hist[sid] == 0) {
      d_hist[sid] = 1;
    }
  }
}

ENZO_MORAY_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_moray_ss_hist_pair(ENZO_GRAPH_CPTR(std::int32_t) d_act_sid,
                                               std::int32_t n_act,
                                               ENZO_GRAPH_CPTR(std::int32_t) d_pau_sid,
                                               std::int32_t n_ss, std::int32_t total,
                                               ENZO_GRAPH_PTR(std::int32_t) d_hist) {
  const std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (i < total) {
    if (i < n_act) {
      const std::int32_t sid = d_act_sid[i];
      if (sid >= 0 && sid < n_ss && d_hist[sid] == 0) {
        d_hist[sid] = 1;
      }
    } else {
      const std::int32_t sid = d_pau_sid[i - n_act];
      if (sid >= 0 && sid < n_ss && d_hist[n_ss + sid] == 0) {
        d_hist[n_ss + sid] = 1;
      }
    }
  }
}

ENZO_MORAY_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_moray_copy_slots(PhotonSoAView dst_v, std::int32_t dst_off,
                                             PhotonSoAConstView src_v, std::int32_t count) {
  const std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (i < count) {
    enzo_rt::copy_photon_slot(dst_v, static_cast<std::size_t>(dst_off + i), src_v,
                              static_cast<std::size_t>(i));
  }
}

ENZO_MORAY_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rt_zero_vec16(
    ENZO_GRAPH_CPTR(enzo::rt::detail::RTZeroGridJob) d_jobs,
    ENZO_GRAPH_CPTR(std::int32_t) d_toffs, std::int32_t n_jobs, std::int32_t total_tiles) {
  const std::int32_t tile0 = static_cast<std::int32_t>(ENZO_GRAPH_BID_X()) * 4;
  if (tile0 >= total_tiles) {
    return;
  }
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  std::int32_t lo = 0;
#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__)
  if ((lid & 31) == 0) {
    std::int32_t hi = n_jobs;
    while (lo + 1 < hi) {
      const std::int32_t mid = lo + ((hi - lo) >> 1);
      if (d_toffs[mid] <= tile0) {
        lo = mid;
      } else {
        hi = mid;
      }
    }
  }
  lo = __shfl_sync(0xffffffffu, lo, 0);
#else
  std::int32_t hi = n_jobs;
  while (lo + 1 < hi) {
    const std::int32_t mid = lo + ((hi - lo) >> 1);
    if (d_toffs[mid] <= tile0) {
      lo = mid;
    } else {
      hi = mid;
    }
  }
#endif
  std::int32_t cur_base = d_toffs[lo];
  std::int32_t next_base = (lo + 1 < n_jobs) ? d_toffs[lo + 1] : total_tiles;
  const std::int32_t t_end = (tile0 + 4 < total_tiles) ? (tile0 + 4) : total_tiles;
  for (std::int32_t tile = tile0; tile < t_end; ++tile) {
    while (tile >= next_base && lo + 1 < n_jobs) {
      ++lo;
      cur_base = next_base;
      next_base = (lo + 1 < n_jobs) ? d_toffs[lo + 1] : total_tiles;
    }
    const std::int32_t v = (tile - cur_base) * 256 + lid;
    enzo::rt::detail::rt_zero_vec16_item(d_jobs, lo, v);
  }
}

ENZO_MORAY_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rt_finalize_slim(
    ENZO_GRAPH_CPTR(enzo::rt::detail::RTFinalizeSlimDesc) d_descs,
    ENZO_GRAPH_CPTR(std::int32_t) d_toffs, ENZO_GRAPH_PTR(enzo::Real) d_hi_max,
    std::int32_t n_grids, std::int32_t total_tiles) {
  const std::int32_t tile0 = static_cast<std::int32_t>(ENZO_GRAPH_BID_X()) * 4;
  if (tile0 >= total_tiles) {
    return;
  }
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  std::int32_t lo = 0;
#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__)
  if ((lid & 31) == 0) {
    std::int32_t hi = n_grids;
    while (lo + 1 < hi) {
      const std::int32_t mid = lo + ((hi - lo) >> 1);
      if (d_toffs[mid] <= tile0) {
        lo = mid;
      } else {
        hi = mid;
      }
    }
  }
  lo = __shfl_sync(0xffffffffu, lo, 0);
#else
  std::int32_t hi = n_grids;
  while (lo + 1 < hi) {
    const std::int32_t mid = lo + ((hi - lo) >> 1);
    if (d_toffs[mid] <= tile0) {
      lo = mid;
    } else {
      hi = mid;
    }
  }
#endif
  std::int32_t cur_base = d_toffs[lo];
  std::int32_t next_base = (lo + 1 < n_grids) ? d_toffs[lo + 1] : total_tiles;
  const std::int32_t t_end = (tile0 + 4 < total_tiles) ? (tile0 + 4) : total_tiles;
  for (std::int32_t tile = tile0; tile < t_end; ++tile) {
    while (tile >= next_base && lo + 1 < n_grids) {
      ++lo;
      cur_base = next_base;
      next_base = (lo + 1 < n_grids) ? d_toffs[lo + 1] : total_tiles;
    }
    const std::int32_t rem = (tile - cur_base) * 256 + lid;
    enzo::rt::detail::rt_finalize_slim_item(d_descs, d_hi_max, lo, rem);
  }
}

#if defined(ENZO_GPU_GRAPH_LEVEL_ZERO) && \
    (defined(__OPENCL_VERSION__) || defined(__OPENCL_CPP_VERSION__))
#define ENZO_LW_SHARED local
#define ENZO_LW_BARRIER() work_group_barrier(CLK_LOCAL_MEM_FENCE)
#elif defined(__CUDACC__) || defined(__HIP__)
#define ENZO_LW_SHARED __shared__
#define ENZO_LW_BARRIER() __syncthreads()
#else
#define ENZO_LW_SHARED
#define ENZO_LW_BARRIER()
#endif

ENZO_MORAY_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_lw_octree_walk(
    ENZO_GRAPH_CPTR(enzo::rt::lw_dev::LWGridDesc) d_grids,
    ENZO_GRAPH_CPTR(enzo::rt::lw_dev::LWGpuGridBox) d_boxes,
    ENZO_GRAPH_CPTR(enzo::rt::lw_dev::LETGpuOctreeNode) d_nodes,
    ENZO_GRAPH_CPTR(enzo::rt::lw_dev::LWStarDesc) d_unique,
    ENZO_GRAPH_PTR(enzo::rt::lw_dev::LWGpuRelProxy) d_rel,
    ENZO_GRAPH_PTR(std::int32_t) d_proxy_cnts, std::int32_t ng_i32, std::int32_t mpg_i32,
    enzo::Coord dw0, enzo::Coord dw1, enzo::Coord dw2, std::uint8_t p0, std::uint8_t p1,
    std::uint8_t p2, double theta_sq) {
  const std::int32_t gi = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (gi >= ng_i32) {
    return;
  }
  enzo::rt::lw_dev::lw_octree_walk_rel_item(gi, d_grids, d_boxes, d_nodes, d_unique, d_rel,
                                            d_proxy_cnts, mpg_i32, dw0, dw1, dw2, p0, p1, p2,
                                            theta_sq);
}

ENZO_MORAY_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_lw_eval_rel_x4(
    ENZO_GRAPH_CPTR(enzo::rt::lw_dev::LWGridDesc) d_grids,
    ENZO_GRAPH_CPTR(std::int32_t) d_toffs_x4, ENZO_GRAPH_CPTR(std::uint8_t) d_ow,
    ENZO_GRAPH_CPTR(enzo::rt::lw_dev::LWGpuRelProxy) d_rel,
    ENZO_GRAPH_CPTR(std::int32_t) d_proxy_cnts, std::int32_t n_grids, std::int32_t total_tiles_x4,
    std::int32_t mpg_i32, float dil_r2_f, float dw0_f, float dw1_f, float dw2_f, std::uint8_t p0,
    std::uint8_t p1, std::uint8_t p2) {
  constexpr std::int32_t kShChunk = 256;
  ENZO_LW_SHARED std::int32_t sh_gi;
  ENZO_LW_SHARED enzo::rt::lw_dev::LWGpuRelProxy sh_rps[kShChunk];

  const std::int32_t tile = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile >= total_tiles_x4) {
    return;
  }
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  if (lid == 0) {
    std::int32_t lo = 0;
    std::int32_t hi = n_grids;
    while (lo + 1 < hi) {
      const std::int32_t mid = lo + ((hi - lo) >> 1);
      if (d_toffs_x4[mid] <= tile) {
        lo = mid;
      } else {
        hi = mid;
      }
    }
    sh_gi = lo;
  }
  ENZO_LW_BARRIER();

  const std::int32_t grid_idx = sh_gi;
  const enzo::rt::lw_dev::LWGridDesc gd = d_grids[grid_idx];
  const std::int32_t raw_cnt = d_proxy_cnts[grid_idx];
  const bool do_ow = (d_ow != nullptr) ? (d_ow[grid_idx] != 0u) : (gd.overwrite != 0);
  const std::int32_t nx4 = (gd.nx + 3) >> 2;
  const std::int32_t plane4 = nx4 * gd.ny;
  const std::int32_t np = plane4 * gd.nz;
  const std::int32_t pidx = (tile - d_toffs_x4[grid_idx]) * 256 + lid;
  const bool active = (pidx < np);

  int ii0 = 0, jj = 0, kk = 0;
  std::size_t cell0 = 0;
  if (active) {
    kk = pidx / plane4;
    const std::int32_t rem = pidx - kk * plane4;
    jj = rem / nx4;
    ii0 = (rem - jj * nx4) << 2;
    cell0 = (static_cast<std::size_t>(kk + gd.gs2) * static_cast<std::size_t>(gd.gd1) +
             static_cast<std::size_t>(jj + gd.gs1)) *
                static_cast<std::size_t>(gd.gd0) +
            static_cast<std::size_t>(ii0 + gd.gs0);
  }

  if (raw_cnt == 0) {
    if (active && do_ow) {
      gd.d_kdiss[cell0] = enzo::Real(0.0);
      if (ii0 + 1 < gd.nx) {
        gd.d_kdiss[cell0 + 1u] = enzo::Real(0.0);
      }
      if (ii0 + 2 < gd.nx) {
        gd.d_kdiss[cell0 + 2u] = enzo::Real(0.0);
      }
      if (ii0 + 3 < gd.nx) {
        gd.d_kdiss[cell0 + 3u] = enzo::Real(0.0);
      }
    }
    return;
  }

  const float cw0_f = static_cast<float>(gd.cw0);
  const float x0 =
      active ? ((static_cast<float>(ii0) - 0.5f * static_cast<float>(gd.nx - 1)) * cw0_f) : 0.0f;
  const float y_rel =
      active ? ((static_cast<float>(jj) - 0.5f * static_cast<float>(gd.ny - 1)) *
                static_cast<float>(gd.cw1))
             : 0.0f;
  const float z_rel =
      active ? ((static_cast<float>(kk) - 0.5f * static_cast<float>(gd.nz - 1)) *
                static_cast<float>(gd.cw2))
             : 0.0f;

  float acc0 = 0.0f, acc1 = 0.0f, acc2 = 0.0f, acc3 = 0.0f;
  if (active && !do_ow) {
    acc0 = static_cast<float>(gd.d_kdiss[cell0]);
    if (ii0 + 1 < gd.nx) {
      acc1 = static_cast<float>(gd.d_kdiss[cell0 + 1u]);
    }
    if (ii0 + 2 < gd.nx) {
      acc2 = static_cast<float>(gd.d_kdiss[cell0 + 2u]);
    }
    if (ii0 + 3 < gd.nx) {
      acc3 = static_cast<float>(gd.d_kdiss[cell0 + 3u]);
    }
  }

  const enzo::rt::lw_dev::LWGpuRelProxy *rps =
      d_rel + static_cast<std::size_t>(grid_idx) * static_cast<std::size_t>(mpg_i32);
  const std::int32_t cnt = (raw_cnt > 0) ? raw_cnt : -raw_cnt;
  const bool nowrap = (raw_cnt > 0);
  for (std::int32_t base_k = 0; base_k < cnt; base_k += kShChunk) {
    const std::int32_t chunk = (cnt - base_k < kShChunk) ? (cnt - base_k) : kShChunk;
    if (lid < chunk) {
      sh_rps[lid] = rps[base_k + lid];
    }
    ENZO_LW_BARRIER();
    if (active) {
      if (nowrap) {
        enzo::rt::lw_dev::lw_accum_x4_chunk_nowrap(sh_rps, chunk, x0, y_rel, z_rel, cw0_f,
                                                   dil_r2_f, acc0, acc1, acc2, acc3);
      } else {
        enzo::rt::lw_dev::lw_accum_x4_chunk_wrap(sh_rps, chunk, x0, y_rel, z_rel, cw0_f, dil_r2_f,
                                                 dw0_f, dw1_f, dw2_f, p0 != 0u, p1 != 0u, p2 != 0u,
                                                 acc0, acc1, acc2, acc3);
      }
    }
    ENZO_LW_BARRIER();
  }

  if (active) {
    gd.d_kdiss[cell0] = static_cast<enzo::Real>(acc0);
    if (ii0 + 1 < gd.nx) {
      gd.d_kdiss[cell0 + 1u] = static_cast<enzo::Real>(acc1);
    }
    if (ii0 + 2 < gd.nx) {
      gd.d_kdiss[cell0 + 2u] = static_cast<enzo::Real>(acc2);
    }
    if (ii0 + 3 < gd.nx) {
      gd.d_kdiss[cell0 + 3u] = static_cast<enzo::Real>(acc3);
    }
  }
}

#endif  // ENZO_GRAPH_KERNELS_MORAY_IMPL_H_
