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

static_assert(kMorayCntNext == enzo_rt::kCntNext && kMorayCntRemote == enzo_rt::kCntRemote &&
                  kMorayCntFinished == enzo_rt::kCntFinished &&
                  kMorayCntPaused == enzo_rt::kCntPaused && kMorayCntErr == enzo_rt::kCntErr &&
                  kMorayCntNeedGrid == enzo_rt::kCntNeedGrid,
              "Moray counter indices must match enzo_rt::kCnt*");

// Pure-value single-source ping-pong wavefront hop control transition.
// Returns `true` iff the next wavefront hop should execute with `st.n_active` rays.
ENZO_HD inline bool moray_hop_control_tick(DeviceMorayState &st) noexcept {
  return moray_hop_control_tick_shared(st);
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
        base = enzo_rt::DeviceAtomicFetchAddInt(&d_state->ray_cursor, 32);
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

template <bool SingleRankAdaptive, bool TrackRaySegs, bool MultiRankAdaptive = false>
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
  const auto *d_prm = static_cast<const enzo_rt::MorayStepParams *>(d_bind->d_prm);
  const auto *d_grid_ctx = static_cast<const enzo_rt::RTDeviceGridCtx *>(d_bind->d_grid_ctx);
  const std::int32_t parity = d_state->parity;
  const PhotonSoAConstView &cur_cv = (parity == 0) ? d_views->cur_cv[0] : d_views->cur_cv[1];
  const PhotonSoAView &nxt_v = (parity == 0) ? d_views->v[1] : d_views->v[0];
  const PhotonSoAView &pau_v = (d_state->paused_parity == 0) ? d_views->v[4] : d_views->v[5];
  const bool direct = (n_active <= stride);
  const unsigned int lane = static_cast<unsigned int>(ENZO_GRAPH_LID_X()) & 31u;
  for (;;) {
    std::int32_t ri = tid;
    if (!direct) {
      std::int32_t base = 0;
      if (lane == 0u) {
        base = enzo_rt::DeviceAtomicFetchAddInt(&d_state->ray_cursor, 32);
      }
      base = __shfl_sync(0xffffffffu, base, 0);
      if (base >= n_active) {
        break;
      }
      ri = base + static_cast<std::int32_t>(lane);
    }
    if (ri < n_active) {
      std::int32_t *const d_psc = (!SingleRankAdaptive) ? &d_state->peer_send_cnt[0] : nullptr;
      const std::int32_t ipc_n = (!SingleRankAdaptive) ? d_state->inline_peer_count : 0;
      enzo_rt::MorayWalkSingleRayIonizing<SingleRankAdaptive, TrackRaySegs, MultiRankAdaptive>(
          d_prm, d_grid_ctx, ri, cur_cv, nxt_v, d_state->q_cap, d_views->v[2], d_state->remote_cap,
          d_views->v[3], d_state->finished_cap, pau_v, d_state->paused_cap,
          &d_state->counters[0], d_bind->d_grid_touched, d_bind->d_need_grid,
          d_bind->d_grid_ray_segments, d_psc, ipc_n);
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
  const PhotonSoAView &pau_v = (d_state->paused_parity == 0) ? d_views->v[4] : d_views->v[5];
  for (std::int32_t ri = tid; ri < n_active; ri += stride) {
    enzo_rt::MorayWalkSingleRayIonizing<SingleRankAdaptive, TrackRaySegs, MultiRankAdaptive>(
        d_prm, d_grid_ctx, ri, cur_cv, nxt_v, d_state->q_cap, d_views->v[2], d_state->remote_cap,
        d_views->v[3], d_state->finished_cap, pau_v, d_state->paused_cap,
        &d_state->counters[0], d_bind->d_grid_touched, d_bind->d_need_grid,
        d_bind->d_grid_ray_segments);
  }
#endif
}

}  // namespace enzo::graph::moray_detail

// Multi-species ionizing (HI/HeI/HeII) wavefront hop — SingleRankAdaptive with ray-segment stats.
// 10 blocks/SM x 64 threads = 640 threads/SM (20 warps/SM, 2 warps/block) is the measured
// Hopper L1/HBM sweet spot (beats 12, 16, and 24 warps/SM on random 3D AMR ray walks).
ENZO_MORAY_LAUNCH_BOUNDS(64, 6)
ENZO_GRAPH_GLOBAL void enzo_moray_wavefront_ionizing_sra_hop(
    ENZO_GRAPH_PTR(enzo::graph::DeviceMorayState) d_state,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayBindings) d_bind,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayViews) d_views) {
  enzo::graph::moray_detail::moray_wavefront_ionizing_hop_body<true, true>(d_state, d_bind,
                                                                           d_views);
}

// Multi-species ionizing (HI/HeI/HeII) wavefront hop — SingleRankAdaptive without segment stats.
ENZO_MORAY_LAUNCH_BOUNDS(64, 6)
ENZO_GRAPH_GLOBAL void enzo_moray_wavefront_ionizing_sra_noseg_hop(
    ENZO_GRAPH_PTR(enzo::graph::DeviceMorayState) d_state,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayBindings) d_bind,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayViews) d_views) {
  enzo::graph::moray_detail::moray_wavefront_ionizing_hop_body<true, false>(d_state, d_bind,
                                                                            d_views);
}

// Multi-species ionizing (HI/HeI/HeII) wavefront hop — MultiRankAdaptive with ray-segment stats.
// Used on ATPHR breakout-check steps so they keep deferred paused-ray regridding and avoid
// falling back to the heavier General kernel.
ENZO_MORAY_LAUNCH_BOUNDS(64, 6)
ENZO_GRAPH_GLOBAL void enzo_moray_wavefront_ionizing_mra_hop(
    ENZO_GRAPH_PTR(enzo::graph::DeviceMorayState) d_state,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayBindings) d_bind,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayViews) d_views) {
  enzo::graph::moray_detail::moray_wavefront_ionizing_hop_body<false, true, true>(d_state, d_bind,
                                                                                  d_views);
}

// Multi-species ionizing (HI/HeI/HeII) wavefront hop — MultiRankAdaptive without segment stats.
// Defers paused-ray HEALPix regridding to `enzo_moray_regrid_paused_mra` and compiles out
// non-adaptive finished-ray queues and ray-segment atomics to eliminate local-memory spills.
ENZO_MORAY_LAUNCH_BOUNDS(64, 6)
ENZO_GRAPH_GLOBAL void enzo_moray_wavefront_ionizing_mra_noseg_hop(
    ENZO_GRAPH_PTR(enzo::graph::DeviceMorayState) d_state,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayBindings) d_bind,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayViews) d_views) {
  enzo::graph::moray_detail::moray_wavefront_ionizing_hop_body<false, false, true>(d_state, d_bind,
                                                                                   d_views);
}

// Multi-species ionizing (HI/HeI/HeII) wavefront hop — General (multi-rank / non-adaptive).
// Match Hopper's 64-thread x 8-block/SM L1/HBM sweet spot used by SingleRankAdaptive.
ENZO_MORAY_LAUNCH_BOUNDS(64, 6)
ENZO_GRAPH_GLOBAL void enzo_moray_wavefront_ionizing_hop(
    ENZO_GRAPH_PTR(enzo::graph::DeviceMorayState) d_state,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayBindings) d_bind,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayViews) d_views) {
  enzo::graph::moray_detail::moray_wavefront_ionizing_hop_body<false, true>(d_state, d_bind,
                                                                            d_views);
}

#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__) && !defined(ENZO_GPU_GRAPH_NO_RDC)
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
ENZO_GRAPH_GLOBAL void enzo_moray_regrid_paused_mra(
    ENZO_GRAPH_CPTR(enzo_rt::MorayStepParams) d_prm,
    ENZO_GRAPH_CPTR(enzo_rt::RTDeviceGridCtx) d_grid_ctx, PhotonSoAView paused_v,
    std::int32_t n_begin, std::int32_t count, PhotonSoAView remote_v, std::int32_t remote_cap,
    ENZO_GRAPH_PTR(std::int32_t) d_counters) {
  const std::int32_t k = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (k < count) {
    enzo::rt::detail::regrid_paused_ray_item<true>(d_prm, d_grid_ctx, paused_v, n_begin, k,
                                                   d_counters, &remote_v, remote_cap);
  }
}

ENZO_MORAY_LAUNCH_BOUNDS(256, 2)
ENZO_GRAPH_GLOBAL void enzo_moray_hash_accum_paused(
    PhotonSoAConstView paused_cv, std::int32_t chunk_beg, std::int32_t chunk_len,
    std::int32_t hash_mask, ENZO_GRAPH_PTR(std::int32_t) d_head_ray,
    ENZO_GRAPH_PTR(std::int32_t) d_touched_slots, ENZO_GRAPH_PTR(double) d_sum_photons,
    ENZO_GRAPH_PTR(double) d_sum_w_edti, ENZO_GRAPH_PTR(double) d_sum_w_col,
    ENZO_GRAPH_PTR(std::int32_t) d_counts, ENZO_GRAPH_CPTR(std::uint8_t) d_ready_mask,
    std::int32_t ss_count, PhotonSoAView unready_v, std::int32_t unready_cap,
    ENZO_GRAPH_PTR(enzo::Real) d_paused_phot_rw) {
  const std::int32_t k = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (k < chunk_len) {
    if (d_paused_phot_rw != nullptr) {
      enzo::rt::detail::hash_accum_paused_item<true>(
          paused_cv, chunk_beg, k, hash_mask, d_head_ray, d_touched_slots, d_sum_photons,
          d_sum_w_edti, d_sum_w_col, d_counts, d_ready_mask, ss_count, unready_v, unready_cap,
          d_paused_phot_rw);
    } else {
      enzo::rt::detail::hash_accum_paused_item<false>(
          paused_cv, chunk_beg, k, hash_mask, d_head_ray, d_touched_slots, d_sum_photons,
          d_sum_w_edti, d_sum_w_col, d_counts, d_ready_mask, ss_count, unready_v, unready_cap);
    }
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
                                          ENZO_GRAPH_CPTR(enzo::Real) d_phot,
                                          std::int32_t n_rays, std::int32_t n_ss,
                                          ENZO_GRAPH_PTR(std::int32_t) d_hist) {
  const std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (i < n_rays) {
    if (d_phot != nullptr && d_phot[i] <= enzo::Real(0.0)) {
      return;
    }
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
                                               ENZO_GRAPH_CPTR(enzo::Real) d_pau_phot,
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
      const std::int32_t pi = i - n_act;
      if (d_pau_phot != nullptr && d_pau_phot[pi] <= enzo::Real(0.0)) {
        return;
      }
      const std::int32_t sid = d_pau_sid[pi];
      if (sid >= 0 && sid < n_ss && d_hist[n_ss + sid] == 0) {
        d_hist[n_ss + sid] = 1;
      }
    }
  }
}

// Computes frontier-ready SuperSource mask directly in VRAM from `d_hist[0..n_ss-1]`
// (using `d_hist[n_ss..2*n_ss-1]` as zeroed descendant-pending flags), eliminating
// per-frontier ss_hist D2H syncs and ready_mask H2D uploads on single-rank GPU runs.
ENZO_MORAY_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_moray_compute_frontier_ready(
    ENZO_GRAPH_PTR(std::int32_t) d_hist, ENZO_GRAPH_CPTR(std::int32_t) d_ss_parent,
    ENZO_GRAPH_CPTR(std::uint8_t) d_ss_valid, ENZO_GRAPH_PTR(std::uint8_t) d_ready_mask,
    std::int32_t n_ss) {
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  std::int32_t *const d_desc = d_hist + n_ss;
  for (std::int32_t sid = lid; sid < n_ss; sid += 256) {
    if (d_ss_valid[sid] != 0u && d_hist[sid] > 0) {
      std::int32_t p = d_ss_parent[sid];
      std::int32_t guard = 0;
      while (p >= 0 && p < n_ss && ++guard <= n_ss) {
        if (d_desc[p] == 0) {
          d_desc[p] = 1;
        }
        p = d_ss_parent[p];
      }
    }
  }
#if defined(ENZO_GPU_GRAPH_LEVEL_ZERO) && \
    (defined(__OPENCL_VERSION__) || defined(__OPENCL_CPP_VERSION__))
  work_group_barrier(CLK_GLOBAL_MEM_FENCE);
#elif defined(__CUDACC__) || defined(__HIP__)
  __syncthreads();
#endif
  for (std::int32_t sid = lid; sid < n_ss; sid += 256) {
    d_ready_mask[sid] = (d_ss_valid[sid] != 0u && d_hist[sid] > 0 && d_desc[sid] == 0) ? 1u : 0u;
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
ENZO_GRAPH_GLOBAL void enzo_moray_count_remote_peers(
    PhotonSoAConstView src_v, std::int32_t count,
    ENZO_GRAPH_CPTR(enzo_rt::RTDeviceGridCtx) d_grid_ctx, std::int32_t total_grids,
    std::int32_t num_procs, ENZO_GRAPH_PTR(std::int32_t) d_peer_cnts) {
  const std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (i >= count) {
    return;
  }
  const std::int32_t raw_fid = src_v.GridFlatID[i];
  const std::int32_t fid = (raw_fid >= 0) ? raw_fid : (-1 - raw_fid);
  if (fid >= 0 && fid < total_grids) {
    const std::int32_t dst_p = d_grid_ctx[fid].proc;
    if (dst_p >= 0 && dst_p < num_procs) {
#if defined(__CUDACC__) && defined(__CUDA_ARCH__) && (__CUDA_ARCH__ >= 700)
      const unsigned active = __activemask();
      const unsigned peer_mask = __match_any_sync(active, dst_p);
      const unsigned lane = static_cast<unsigned>(threadIdx.x) & 31u;
      const unsigned leader = static_cast<unsigned>(__ffs(static_cast<int>(peer_mask)) - 1);
      if (lane == leader) {
        enzo::device::atomic_fetch_add_i32(&d_peer_cnts[dst_p],
                                           static_cast<std::int32_t>(__popc(peer_mask)));
      }
#else
      enzo::device::atomic_fetch_add_i32(&d_peer_cnts[dst_p], 1);
#endif
    }
  }
}

ENZO_MORAY_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_moray_emit_rays(
    ENZO_GRAPH_CPTR(enzo::graph::MorayGpuEmitBinPOD) d_bins, std::int32_t n_bins,
    std::int32_t total_rays, PhotonSoAView dst_v) {
  const std::int32_t ridx = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (ridx >= total_rays || n_bins <= 0) {
    return;
  }
  std::int32_t lo = 0;
  std::int32_t hi = n_bins;
  while (lo + 1 < hi) {
    const std::int32_t mid = lo + ((hi - lo) >> 1);
    if (d_bins[mid].out_offset <= ridx) {
      lo = mid;
    } else {
      hi = mid;
    }
  }
  const enzo::graph::MorayGpuEmitBinPOD eb = d_bins[lo];
  const std::int64_t ipix = static_cast<std::int64_t>(ridx - eb.out_offset);
  dst_v.Photons[ridx] = eb.photons_per_pkg;
  dst_v.Radius[ridx] = enzo::Coord(0);
  dst_v.SourcePositionX[ridx] = eb.src_x;
  dst_v.SourcePositionY[ridx] = eb.src_y;
  dst_v.SourcePositionZ[ridx] = eb.src_z;
  dst_v.ipix[ridx] = ipix;
  dst_v.level[ridx] = eb.min_level;
  dst_v.Type[ridx] = eb.type;
  dst_v.Energy[ridx] = eb.energy;
  dst_v.CrossSection[ridx] = eb.cross_section;
  dst_v.ColumnDensity[ridx] = enzo::Real(0);
  dst_v.SourcePositionDiff[ridx] = enzo::Real(0);
  dst_v.EmissionTimeInterval[ridx] = eb.dt_photon;
  dst_v.EmissionTime[ridx] = eb.photon_time;
  dst_v.CurrentTime[ridx] = eb.photon_time;
  dst_v.SuperSourceID[ridx] = eb.super_source_id;
  dst_v.GridFlatID[ridx] = eb.grid_flat_id;
}

ENZO_MORAY_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_moray_scatter_remote_peers(
    PhotonSoAConstView src_v, std::int32_t count,
    ENZO_GRAPH_CPTR(enzo_rt::RTDeviceGridCtx) d_grid_ctx, std::int32_t total_grids,
    std::int32_t num_procs, ENZO_GRAPH_CPTR(PhotonSoAView) d_peer_views,
    ENZO_GRAPH_PTR(std::int32_t) d_peer_cursors) {
  const std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (i >= count) {
    return;
  }
  const std::int32_t raw_fid = src_v.GridFlatID[i];
  const std::int32_t fid = (raw_fid >= 0) ? raw_fid : (-1 - raw_fid);
  if (fid >= 0 && fid < total_grids) {
    const std::int32_t dst_p = d_grid_ctx[fid].proc;
    if (dst_p >= 0 && dst_p < num_procs && d_peer_views[dst_p].Photons != nullptr) {
#if defined(__CUDACC__) && defined(__CUDA_ARCH__) && (__CUDA_ARCH__ >= 700)
      const unsigned active = __activemask();
      const unsigned peer_mask = __match_any_sync(active, dst_p);
      const unsigned lane = static_cast<unsigned>(threadIdx.x) & 31u;
      const unsigned leader = static_cast<unsigned>(__ffs(static_cast<int>(peer_mask)) - 1);
      const std::int32_t rank =
          static_cast<std::int32_t>(__popc(peer_mask & ((1u << lane) - 1u)));
      std::int32_t base = 0;
      if (lane == leader) {
        base = enzo::device::atomic_fetch_add_i32(&d_peer_cursors[dst_p],
                                                  static_cast<std::int32_t>(__popc(peer_mask)));
      }
      base = __shfl_sync(peer_mask, base, static_cast<int>(leader));
      const std::int32_t pos = base + rank;
#else
      const std::int32_t pos = enzo::device::atomic_fetch_add_i32(&d_peer_cursors[dst_p], 1);
#endif
      enzo_rt::copy_photon_slot(d_peer_views[dst_p], static_cast<std::size_t>(pos), src_v,
                                static_cast<std::size_t>(i));
    }
  }
}

ENZO_MORAY_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_moray_unpack_ipc_rays(
    PhotonSoAConstView src_v, std::int32_t count, PhotonSoAView cur_v, std::int32_t cur_off,
    PhotonSoAView pau_v, std::int32_t pau_off,
    ENZO_GRAPH_CPTR(enzo_rt::RTDeviceGridCtx) d_grid_ctx,
    ENZO_GRAPH_PTR(std::uint8_t) d_need_grid, std::int32_t total_grids, std::int32_t hi_type,
    std::int32_t heii_type, ENZO_GRAPH_PTR(std::int32_t) d_out_cnts) {
  const std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (i >= count) {
    return;
  }
  const std::int32_t raw_fid = src_v.GridFlatID[i];
  if (raw_fid >= 0) {
    if (raw_fid < total_grids) {
#if defined(__CUDACC__) && defined(__CUDA_ARCH__) && (__CUDA_ARCH__ >= 700)
      const unsigned active = __activemask();
      const unsigned lane = static_cast<unsigned>(threadIdx.x) & 31u;
      const unsigned leader = static_cast<unsigned>(__ffs(static_cast<int>(active)) - 1);
      const std::int32_t rank = static_cast<std::int32_t>(__popc(active & ((1u << lane) - 1u)));
      std::int32_t base = 0;
      if (lane == leader) {
        base = enzo::device::atomic_fetch_add_i32(&d_out_cnts[0],
                                                  static_cast<std::int32_t>(__popc(active)));
      }
      const std::int32_t pos = __shfl_sync(active, base, static_cast<int>(leader)) + rank;
#else
      const std::int32_t pos = enzo::device::atomic_fetch_add_i32(&d_out_cnts[0], 1);
#endif
      enzo_rt::copy_photon_slot(cur_v, static_cast<std::size_t>(cur_off + pos), src_v,
                                static_cast<std::size_t>(i));
      const std::int32_t rtype = src_v.Type[i];
      if (rtype != hi_type && d_out_cnts[2] == 0) {
        d_out_cnts[2] = 1;
      }
      if ((rtype < hi_type || rtype > heii_type) && d_out_cnts[3] == 0) {
        d_out_cnts[3] = 1;
      }
      if (d_grid_ctx != nullptr && d_need_grid != nullptr) {
        const enzo_rt::RTDeviceGridCtx &ctx = d_grid_ctx[raw_fid];
        if (ctx.is_local != 0 && ctx.valid != 0 &&
            (ctx.d_baryon_slab == nullptr ||
             ctx.all_self_marker == enzo_rt::kSubgridMarkerUnknownLazy)) {
          if (d_need_grid[raw_fid] == 0) {
            d_need_grid[raw_fid] = 1;
          }
          if (d_out_cnts[4] == 0) {
            d_out_cnts[4] = 1;
          }
        }
      }
    }
  } else {
    const std::int32_t dfid = -1 - raw_fid;
    if (dfid >= 0 && dfid < total_grids) {
#if defined(__CUDACC__) && defined(__CUDA_ARCH__) && (__CUDA_ARCH__ >= 700)
      const unsigned active = __activemask();
      const unsigned lane = static_cast<unsigned>(threadIdx.x) & 31u;
      const unsigned leader = static_cast<unsigned>(__ffs(static_cast<int>(active)) - 1);
      const std::int32_t rank = static_cast<std::int32_t>(__popc(active & ((1u << lane) - 1u)));
      std::int32_t base = 0;
      if (lane == leader) {
        base = enzo::device::atomic_fetch_add_i32(&d_out_cnts[1],
                                                  static_cast<std::int32_t>(__popc(active)));
      }
      const std::int32_t pos = __shfl_sync(active, base, static_cast<int>(leader)) + rank;
#else
      const std::int32_t pos = enzo::device::atomic_fetch_add_i32(&d_out_cnts[1], 1);
#endif
      const std::size_t dst_idx = static_cast<std::size_t>(pau_off + pos);
      enzo_rt::copy_photon_slot(pau_v, dst_idx, src_v, static_cast<std::size_t>(i));
      pau_v.GridFlatID[dst_idx] = dfid;
    }
  }
}

// ---------------------------------------------------------------------------
// In-graph device-indirect SuperSource frontier merge kernels (grid-stride,
// reading live counts, parity, and pointers from DeviceMorayState/Bindings/Views).
// ---------------------------------------------------------------------------

ENZO_MORAY_LAUNCH_BOUNDS(256, 2)
ENZO_GRAPH_GLOBAL void enzo_moray_regrid_paused_ind(
    ENZO_GRAPH_PTR(enzo::graph::DeviceMorayState) d_state,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayBindings) d_bind,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayViews) d_views) {
  const std::int32_t count = d_state->merge_regrid_count;
  if (count <= 0) {
    return;
  }
  const std::int32_t n_begin = d_state->merge_regrid_begin;
  const auto *d_prm = static_cast<const enzo_rt::MorayStepParams *>(d_bind->d_prm);
  const auto *d_grid_ctx = static_cast<const enzo_rt::RTDeviceGridCtx *>(d_bind->d_grid_ctx);
  const PhotonSoAView &paused_v =
      (d_state->paused_parity == 0) ? d_views->v[4] : d_views->v[5];
  std::int32_t *const d_cnt = &d_state->counters[0];
  const std::int32_t stride =
      static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X() * ENZO_GRAPH_BDIM_X());
  if (d_state->remote_cap > 0) {
    for (std::int32_t k = static_cast<std::int32_t>(ENZO_GRAPH_GID_X()); k < count; k += stride) {
      enzo::rt::detail::regrid_paused_ray_item<true>(d_prm, d_grid_ctx, paused_v, n_begin, k, d_cnt,
                                                     &d_views->v[2], d_state->remote_cap);
    }
  } else {
    for (std::int32_t k = static_cast<std::int32_t>(ENZO_GRAPH_GID_X()); k < count; k += stride) {
      enzo::rt::detail::regrid_paused_ray_item(d_prm, d_grid_ctx, paused_v, n_begin, k, d_cnt);
    }
  }
}

ENZO_MORAY_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_moray_zero_merge_scratch(
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayState) d_state,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayBindings) d_bind) {
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t total = 2 * d_state->ss_count;
  std::int32_t *const d_hist = d_bind->d_ss_hist;
  for (std::int32_t i = lid; i < total; i += 256) {
    d_hist[i] = 0;
  }
  if (lid < 2 && d_bind->d_merge_counts != nullptr) {
    d_bind->d_merge_counts[lid] = 0;
  }
}

ENZO_MORAY_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_moray_ss_hist_ind(
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayState) d_state,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayBindings) d_bind,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayViews) d_views) {
  const std::int32_t n_rays = d_state->merge_n_paused;
  const std::int32_t n_ss = d_state->ss_count;
  if (n_rays <= 0 || n_ss <= 0) {
    return;
  }
  const std::int32_t *const d_ssid =
      (d_state->paused_parity == 0) ? d_views->pau_cv[0].SuperSourceID
                                    : d_views->pau_cv[1].SuperSourceID;
  const enzo::Real *const d_phot =
      (d_state->paused_parity == 0) ? d_views->pau_cv[0].Photons : d_views->pau_cv[1].Photons;
  std::int32_t *const d_hist = d_bind->d_ss_hist;
  const std::int32_t stride =
      static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X() * ENZO_GRAPH_BDIM_X());
  for (std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X()); i < n_rays; i += stride) {
    if (d_phot[i] <= enzo::Real(0.0)) {
      continue;
    }
    const std::int32_t sid = d_ssid[i];
    if (sid >= 0 && sid < n_ss && d_hist[sid] == 0) {
      d_hist[sid] = 1;
    }
  }
}

ENZO_MORAY_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_moray_compute_frontier_ready_ind(
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayState) d_state,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayBindings) d_bind) {
  const std::int32_t n_ss = d_state->ss_count;
  if (n_ss <= 0) {
    return;
  }
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  std::int32_t *const d_hist = d_bind->d_ss_hist;
  std::int32_t *const d_desc = d_hist + n_ss;
  const std::int32_t *const d_ss_parent = d_bind->d_ss_parent;
  const std::uint8_t *const d_ss_valid = d_bind->d_ss_valid;
  std::uint8_t *const d_ready_mask = d_bind->d_ready_mask;
  for (std::int32_t sid = lid; sid < n_ss; sid += 256) {
    if (d_ss_valid[sid] != 0u && d_hist[sid] > 0) {
      std::int32_t p = d_ss_parent[sid];
      std::int32_t guard = 0;
      while (p >= 0 && p < n_ss && ++guard <= n_ss) {
        if (d_desc[p] == 0) {
          d_desc[p] = 1;
        }
        p = d_ss_parent[p];
      }
    }
  }
#if defined(ENZO_GPU_GRAPH_LEVEL_ZERO) && \
    (defined(__OPENCL_VERSION__) || defined(__OPENCL_CPP_VERSION__))
  work_group_barrier(CLK_GLOBAL_MEM_FENCE);
#elif defined(__CUDACC__) || defined(__HIP__)
  __syncthreads();
#endif
  for (std::int32_t sid = lid; sid < n_ss; sid += 256) {
    d_ready_mask[sid] = (d_ss_valid[sid] != 0u && d_hist[sid] > 0 && d_desc[sid] == 0) ? 1u : 0u;
  }
}

ENZO_MORAY_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_moray_hash_accum_paused_ind(
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayState) d_state,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayBindings) d_bind,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayViews) d_views) {
  const std::int32_t n_paused = d_state->merge_n_paused;
  if (n_paused <= 0) {
    return;
  }
  const std::int32_t pp = d_state->paused_parity;
  const PhotonSoAConstView &paused_cv = (pp == 0) ? d_views->pau_cv[0] : d_views->pau_cv[1];
  const PhotonSoAView &unready_v = (pp == 0) ? d_views->v[5] : d_views->v[4];
  const std::int32_t hash_mask = d_state->active_hash_mask;
  const std::int32_t ss_count = d_state->ss_count;
  const std::int32_t unready_cap = d_state->unready_cap;
  std::int32_t *const d_head_ray = d_bind->d_head_ray;
  std::int32_t *const d_touched_slots = d_bind->d_touched_slots;
  double *const d_sum_photons = d_bind->d_sum_photons;
  double *const d_sum_w_edti = d_bind->d_sum_w_edti;
  double *const d_sum_w_col = d_bind->d_sum_w_col;
  std::int32_t *const d_merge_counts = d_bind->d_merge_counts;
  const std::uint8_t *const d_ready_mask = d_bind->d_ready_mask;
  const std::int32_t stride =
      static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X() * ENZO_GRAPH_BDIM_X());
  if (d_state->merge_inplace != 0) {
    enzo::Real *const d_phot_rw =
        (pp == 0) ? d_views->v[4].Photons : d_views->v[5].Photons;
    for (std::int32_t k = static_cast<std::int32_t>(ENZO_GRAPH_GID_X()); k < n_paused;
         k += stride) {
      enzo::rt::detail::hash_accum_paused_item<true>(
          paused_cv, 0, k, hash_mask, d_head_ray, d_touched_slots, d_sum_photons, d_sum_w_edti,
          d_sum_w_col, d_merge_counts, d_ready_mask, ss_count, unready_v, unready_cap, d_phot_rw);
    }
  } else {
    for (std::int32_t k = static_cast<std::int32_t>(ENZO_GRAPH_GID_X()); k < n_paused;
         k += stride) {
      enzo::rt::detail::hash_accum_paused_item<false>(
          paused_cv, 0, k, hash_mask, d_head_ray, d_touched_slots, d_sum_photons, d_sum_w_edti,
          d_sum_w_col, d_merge_counts, d_ready_mask, ss_count, unready_v, unready_cap);
    }
  }
}

ENZO_MORAY_LAUNCH_BOUNDS(256, 2)
ENZO_GRAPH_GLOBAL void enzo_moray_compact_merged_ind_state(
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayState) d_state,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayBindings) d_bind,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceMorayViews) d_views) {
  const std::int32_t n_unique = d_bind->d_merge_counts[0];
  if (n_unique <= 0) {
    return;
  }
  const std::int32_t pp = d_state->paused_parity;
  const PhotonSoAConstView &paused_cv = (pp == 0) ? d_views->pau_cv[0] : d_views->pau_cv[1];
  const PhotonSoAView &out_v = (d_state->parity == 0) ? d_views->v[0] : d_views->v[1];
  const std::int32_t ss_count = d_state->ss_count;
  const std::int32_t *const d_touched_slots = d_bind->d_touched_slots;
  std::int32_t *const d_head_ray = d_bind->d_head_ray;
  double *const d_sum_photons = d_bind->d_sum_photons;
  double *const d_sum_w_edti = d_bind->d_sum_w_edti;
  double *const d_sum_w_col = d_bind->d_sum_w_col;
  const std::int32_t *const d_ss_parent = d_bind->d_ss_parent;
  const std::uint8_t *const d_ss_valid = d_bind->d_ss_valid;
  const std::int32_t stride =
      static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X() * ENZO_GRAPH_BDIM_X());
  for (std::int32_t u = static_cast<std::int32_t>(ENZO_GRAPH_GID_X()); u < n_unique; u += stride) {
    enzo::rt::detail::compact_merged_item(paused_cv, out_v, 0, u, d_touched_slots, d_head_ray,
                                          d_sum_photons, d_sum_w_edti, d_sum_w_col, d_ss_parent,
                                          d_ss_valid, ss_count, /*adv_flag=*/1);
  }
}

ENZO_MORAY_LAUNCH_BOUNDS(256, 8)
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
  enzo::rt::detail::RTZeroGridJob cur_job = d_jobs[lo];
  const std::int32_t t_end = (tile0 + 4 < total_tiles) ? (tile0 + 4) : total_tiles;
  for (std::int32_t tile = tile0; tile < t_end; ++tile) {
    if (tile >= next_base && lo + 1 < n_jobs) {
      do {
        ++lo;
        cur_base = next_base;
        next_base = (lo + 1 < n_jobs) ? d_toffs[lo + 1] : total_tiles;
      } while (tile >= next_base && lo + 1 < n_jobs);
      cur_job = d_jobs[lo];
    }
    const std::int32_t v = (tile - cur_base) * 256 + lid;
    enzo::rt::detail::rt_zero_vec16_item_job(cur_job, v);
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
  enzo::rt::detail::RTFinalizeSlimDesc cur_d = d_descs[lo];
  const std::int32_t t_end = (tile0 + 4 < total_tiles) ? (tile0 + 4) : total_tiles;
  for (std::int32_t tile = tile0; tile < t_end; ++tile) {
    if (tile >= next_base && lo + 1 < n_grids) {
      do {
        ++lo;
        cur_base = next_base;
        next_base = (lo + 1 < n_grids) ? d_toffs[lo + 1] : total_tiles;
      } while (tile >= next_base && lo + 1 < n_grids);
      cur_d = d_descs[lo];
    }
    const std::int32_t rem = (tile - cur_base) * 256 + lid;
    enzo::rt::detail::rt_finalize_slim_item_desc(cur_d, d_hi_max, lo, rem);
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

ENZO_MORAY_LAUNCH_BOUNDS(256, 5)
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
  const bool safe_mont2 = (dw0_f <= 1.0e5f && dw1_f <= 1.0e5f && dw2_f <= 1.0e5f);
  for (std::int32_t base_k = 0; base_k < cnt; base_k += kShChunk) {
    const std::int32_t chunk = (cnt - base_k < kShChunk) ? (cnt - base_k) : kShChunk;
    if (lid < chunk) {
      sh_rps[lid] = rps[base_k + lid];
    }
    ENZO_LW_BARRIER();
    if (active) {
      if (nowrap) {
        enzo::rt::lw_dev::lw_accum_x4_chunk_nowrap(sh_rps, chunk, x0, y_rel, z_rel, cw0_f,
                                                   dil_r2_f, acc0, acc1, acc2, acc3, safe_mont2);
      } else {
        enzo::rt::lw_dev::lw_accum_x4_chunk_wrap(sh_rps, chunk, x0, y_rel, z_rel, cw0_f, dil_r2_f,
                                                 dw0_f, dw1_f, dw2_f, p0 != 0u, p1 != 0u, p2 != 0u,
                                                 acc0, acc1, acc2, acc3);
      }
    }
    if (base_k + kShChunk < cnt) {
      ENZO_LW_BARRIER();
    }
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
