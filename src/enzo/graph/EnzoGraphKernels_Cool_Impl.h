/***********************************************************************
/
/  SHARED GPU GRAPH KERNEL WRAPPERS FOR BATCHED RATE & COOLING
/
/  PURPOSE:
/    Offline-compiled direct/graph kernels for two-regime batched
/    `solve_rate_cool` (`kSpecCloudyRank` in {0, 3, 4, 5}), sharing
/    single-source `rc_run_rate_cool_cell` from `cooling/RateCoolKernels.h`.
/
************************************************************************/

#ifndef ENZO_GRAPH_KERNELS_COOL_IMPL_H_
#define ENZO_GRAPH_KERNELS_COOL_IMPL_H_

#include "cooling/RateCoolKernels.h"
#include "graph/EnzoGraphKernelCompat.h"

namespace enzo::cooling::graph_detail {

ENZO_HD inline std::int32_t find_tile_item(const std::int32_t *d_toffs, std::int32_t n_items,
                                           std::int32_t tile_id) noexcept {
  std::int32_t lo = 0;
#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__)
  if ((static_cast<std::int32_t>(ENZO_GRAPH_LID_X()) & 31) == 0) {
    std::int32_t hi = n_items;
    while (lo + 1 < hi) {
      const std::int32_t mid = lo + ((hi - lo) >> 1);
      if (d_toffs[mid] <= tile_id) {
        lo = mid;
      } else {
        hi = mid;
      }
    }
  }
  lo = __shfl_sync(0xffffffffu, lo, 0);
#else
  std::int32_t hi = n_items;
  while (lo + 1 < hi) {
    const std::int32_t mid = lo + ((hi - lo) >> 1);
    if (d_toffs[mid] <= tile_id) {
      lo = mid;
    } else {
      hi = mid;
    }
  }
#endif
  return lo;
}

template <int kSpecCloudyRank>
ENZO_RC_ALWAYS_INLINE void run_r1_tile(const RateCoolTableView *d_tv,
                                       const RateCoolBatchItem *d_items,
                                       const CloudyGridCache *d_gc, std::int32_t gc_uniform,
                                       const std::int32_t *d_toffs, std::int32_t chunk_n,
                                       std::int32_t ntiles, StiffBatchWorkItem *d_queue,
                                       std::int32_t *d_stiff_cnt, std::uint32_t *d_wsub) noexcept {
  constexpr int kBatchFastMaxIters = 4;
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= ntiles) {
    return;
  }
  const std::int32_t li = find_tile_item(d_toffs, chunk_n, tile_id);
  const std::int32_t aidx_i32 =
      (tile_id - d_toffs[li]) * 128 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const RateCoolBatchItem &it = d_items[li];
  const RateCoolParams &dp = it.params;
  const CloudyGridCache *gc_ptr =
      (d_gc != nullptr) ? ((gc_uniform != 0) ? &d_gc[0] : &d_gc[li]) : nullptr;
  int ax = 0, ay = 0, az = 0;
  const std::size_t n_act = rc_active_dims(dp, ax, ay, az);
  std::uint32_t lane_iters = 0u;
  if (aidx_i32 >= 0 && static_cast<std::size_t>(aidx_i32) < n_act) {
    StiffCellWorkItem st{};
    st.cell = rc_active_cell_coords(static_cast<std::size_t>(aidx_i32), dp, ax, ay, st.ix, st.iy,
                                    st.iz);
    const bool conv = rc_run_rate_cool_cell<kSpecCloudyRank>(
        *d_tv, dp, it.fidx, it.bslab, it.fstride, st, true, 1, kBatchFastMaxIters, gc_ptr);
    lane_iters = static_cast<std::uint32_t>((st.iter > 0) ? st.iter : 1);
    if (!conv) {
      const std::int32_t slot = enzo::device::atomic_fetch_add_i32(d_stiff_cnt, 1);
      d_queue[slot].item_idx = li;
      d_queue[slot].st = st;
    }
  }
  if (d_wsub != nullptr) {
    rc_accumulate_tile_warp_max_iters(d_wsub, li, lane_iters);
  }
}

template <int kSpecCloudyRank>
ENZO_RC_ALWAYS_INLINE void run_r2_stiff(const RateCoolTableView *d_tv,
                                        const RateCoolBatchItem *d_items,
                                        const CloudyGridCache *d_gc, std::int32_t gc_uniform,
                                        StiffBatchWorkItem *d_queue, std::uint32_t *d_wsub,
                                        std::int32_t n_stiff, std::int32_t ns_padded) noexcept {
  constexpr int kBatchFastMaxIters = 4;
  const std::int32_t sidx = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (sidx >= ns_padded) {
    return;
  }
  std::int32_t li = -1;
  std::uint32_t extra_iters = 0u;
  if (sidx < n_stiff) {
    li = d_queue[sidx].item_idx;
    const RateCoolBatchItem &it = d_items[li];
    const CloudyGridCache *gc_ptr =
        (d_gc != nullptr) ? ((gc_uniform != 0) ? &d_gc[0] : &d_gc[li]) : nullptr;
    StiffCellWorkItem st = d_queue[sidx].st;
    rc_run_rate_cool_cell<kSpecCloudyRank>(*d_tv, it.params, it.fidx, it.bslab, it.fstride, st,
                                           false, kBatchFastMaxIters + 1, kMaxSubcycleIters,
                                           gc_ptr);
    if (st.iter > kBatchFastMaxIters) {
      extra_iters = static_cast<std::uint32_t>(st.iter - kBatchFastMaxIters);
    }
  }
  if (d_wsub != nullptr) {
    rc_accumulate_stiff_warp_max_iters(d_wsub, li, extra_iters);
  }
}

template <int kSpecCloudyRank>
ENZO_RC_ALWAYS_INLINE void run_r2_stiff_indirect(
    const RateCoolTableView *d_tv, const RateCoolBatchItem *d_items, const CloudyGridCache *d_gc,
    std::int32_t gc_uniform, StiffBatchWorkItem *d_queue, std::uint32_t *d_wsub,
    const std::int32_t *d_stiff_cnt) noexcept {
  const std::int32_t n_stiff = *d_stiff_cnt;
  if (n_stiff <= 0) {
    return;
  }
  constexpr int kBatchFastMaxIters = 4;
  const std::int32_t ns_padded = ((n_stiff + 31) / 32) * 32;
  const std::int32_t stride =
      static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X()) * static_cast<std::int32_t>(ENZO_GRAPH_BDIM_X());
  for (std::int32_t sidx = static_cast<std::int32_t>(ENZO_GRAPH_GID_X()); sidx < ns_padded;
       sidx += stride) {
    std::int32_t li = -1;
    std::uint32_t extra_iters = 0u;
    if (sidx < n_stiff) {
      li = d_queue[sidx].item_idx;
      const RateCoolBatchItem &it = d_items[li];
      const CloudyGridCache *gc_ptr =
          (d_gc != nullptr) ? ((gc_uniform != 0) ? &d_gc[0] : &d_gc[li]) : nullptr;
      StiffCellWorkItem st = d_queue[sidx].st;
      rc_run_rate_cool_cell<kSpecCloudyRank>(*d_tv, it.params, it.fidx, it.bslab, it.fstride, st,
                                             false, kBatchFastMaxIters + 1, kMaxSubcycleIters,
                                             gc_ptr);
      if (st.iter > kBatchFastMaxIters) {
        extra_iters = static_cast<std::uint32_t>(st.iter - kBatchFastMaxIters);
      }
    }
    if (d_wsub != nullptr) {
      rc_accumulate_stiff_warp_max_iters(d_wsub, li, extra_iters);
    }
  }
}

template <int kSpecCloudyRank>
ENZO_RC_ALWAYS_INLINE void run_r1_tile_grid_stride(const HfCoolBind *b) noexcept {
  if (b == nullptr || b->ntiles <= 0 || b->n_items <= 0 || b->d_tv == nullptr ||
      b->d_items == nullptr || b->d_toffs == nullptr) {
    return;
  }
  constexpr int kBatchFastMaxIters = 4;
  const RateCoolTableView *d_tv = b->d_tv;
  const RateCoolBatchItem *d_items = b->d_items;
  const CloudyGridCache *d_gc = b->d_gc;
  const std::int32_t *d_toffs = b->d_toffs;
  const std::int32_t chunk_n = b->n_items;
  const std::int32_t ntiles = b->ntiles;
  StiffBatchWorkItem *d_queue = b->d_queue;
  std::int32_t *d_stiff_cnt = b->d_stiff_cnt;
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X()); tile_id < ntiles;
       tile_id += gdim) {
    const std::int32_t li = find_tile_item(d_toffs, chunk_n, tile_id);
    const std::int32_t aidx_i32 = (tile_id - d_toffs[li]) * 128 + lid;
    const RateCoolBatchItem &it = d_items[li];
    const RateCoolParams &dp = it.params;
    const CloudyGridCache *gc_ptr = (d_gc != nullptr) ? &d_gc[0] : nullptr;
    int ax = 0, ay = 0, az = 0;
    const std::size_t n_act = rc_active_dims(dp, ax, ay, az);
    if (aidx_i32 >= 0 && static_cast<std::size_t>(aidx_i32) < n_act) {
      StiffCellWorkItem st{};
      st.cell = rc_active_cell_coords(static_cast<std::size_t>(aidx_i32), dp, ax, ay, st.ix, st.iy,
                                      st.iz);
      const bool conv = rc_run_rate_cool_cell<kSpecCloudyRank>(
          *d_tv, dp, it.fidx, it.bslab, it.fstride, st, true, 1, kBatchFastMaxIters, gc_ptr);
      if (!conv) {
        const std::int32_t slot = enzo::device::atomic_fetch_add_i32(d_stiff_cnt, 1);
        d_queue[slot].item_idx = li;
        d_queue[slot].st = st;
      }
    }
  }
}

template <int kSpecCloudyRank>
ENZO_RC_ALWAYS_INLINE void run_r1_compact(
    const RateCoolTableView *d_tv, const RateCoolBatchItem *d_items, const CloudyGridCache *d_gc,
    std::int32_t gc_uniform, const RcActiveCell *d_active_cells,
    const std::int32_t *d_active_cnt, StiffBatchWorkItem *d_queue,
    std::int32_t *d_stiff_cnt) noexcept {
  if (d_active_cnt == nullptr) {
    return;
  }
  const std::int32_t n_act_kph = *d_active_cnt;
  if (n_act_kph <= 0) {
    return;
  }
  constexpr int kBatchFastMaxIters = 4;
  const std::int32_t stride =
      static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X()) * static_cast<std::int32_t>(ENZO_GRAPH_BDIM_X());
  for (std::int32_t idx = static_cast<std::int32_t>(ENZO_GRAPH_GID_X()); idx < n_act_kph;
       idx += stride) {
    const RcActiveCell ac = d_active_cells[idx];
    const std::int32_t li = ac.item_idx;
    const RateCoolBatchItem &it = d_items[li];
    const RateCoolParams &dp = it.params;
    const CloudyGridCache *gc_ptr =
        (d_gc != nullptr) ? ((gc_uniform != 0) ? &d_gc[0] : &d_gc[li]) : nullptr;
    int ax = 0, ay = 0, az = 0;
    rc_active_dims(dp, ax, ay, az);
    StiffCellWorkItem st{};
    st.cell = rc_active_cell_coords(static_cast<std::size_t>(ac.aidx), dp, ax, ay, st.ix, st.iy,
                                    st.iz);
    const bool conv = rc_run_rate_cool_cell<kSpecCloudyRank>(
        *d_tv, dp, it.fidx, it.bslab, it.fstride, st, true, 1, kBatchFastMaxIters, gc_ptr);
    if (!conv) {
      const std::int32_t slot = enzo::device::atomic_fetch_add_i32(d_stiff_cnt, 1);
      d_queue[slot].item_idx = li;
      d_queue[slot].st = st;
    }
  }
}

}  // namespace enzo::cooling::graph_detail

#if defined(ENZO_GPU_GRAPH_CUDA)
#define ENZO_COOL_COMPACT_LAUNCH_BOUNDS __launch_bounds__(256, 4)
#define ENZO_COOL_LAUNCH_BOUNDS __launch_bounds__(128, 3)
#define ENZO_COOL_R2_LAUNCH_BOUNDS __launch_bounds__(128, 2)
#else
#define ENZO_COOL_COMPACT_LAUNCH_BOUNDS
#define ENZO_COOL_LAUNCH_BOUNDS
#define ENZO_COOL_R2_LAUNCH_BOUNDS
#endif

// Ultra-lightweight RT_Coupled active-cell compaction pass: scans kphHI > 0 across
// all 128-cell tiles (2 tiles per 256-thread block) and emits a dense RcActiveCell list
// so REG:168 Regime-1 cooling executes at 100% warp utilization with zero skipped cells.
// Computes tile lookup, kphHI pointer, and FastDiv32 multipliers once per 128-cell tile
// in shared memory (eliminating 4x redundant binary searches, 128x d_items loads, and
// 2x integer divisions per cell).
ENZO_COOL_COMPACT_LAUNCH_BOUNDS
ENZO_GRAPH_GLOBAL void enzo_rc_compact_kph_pos(
    ENZO_GRAPH_CPTR(enzo::cooling::RateCoolBatchItem) d_items,
    ENZO_GRAPH_CPTR(std::int32_t) d_toffs, std::int32_t chunk_n, std::int32_t ntiles,
    ENZO_GRAPH_PTR(enzo::cooling::RcActiveCell) d_active_cells,
    ENZO_GRAPH_PTR(std::int32_t) d_active_cnt) {
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t half = lid >> 7;
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X()) * 2 + half;
#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__)
  struct CompactTileMeta {
    const enzo::Real *d_kph;
    std::int32_t li;
    std::int32_t base_aidx;
    std::int32_t n_act;
    std::int32_t ax;
    std::int32_t nxy;
    std::int32_t d0;
    std::int32_t d01;
    std::int32_t base_off;
    std::uint32_t ax_mag;
    std::uint32_t ax_sh;
    std::uint32_t nxy_mag;
    std::uint32_t nxy_sh;
  };
  __shared__ CompactTileMeta sh_meta[2];
  if ((lid & 127) == 0) {
    CompactTileMeta &m = sh_meta[half];
    if (tile_id < ntiles) {
      std::int32_t lo = 0;
      std::int32_t hi = chunk_n;
      while (lo + 1 < hi) {
        const std::int32_t mid = lo + ((hi - lo) >> 1);
        if (d_toffs[mid] <= tile_id) {
          lo = mid;
        } else {
          hi = mid;
        }
      }
      const enzo::cooling::RateCoolBatchItem &it = d_items[lo];
      const enzo::cooling::RateCoolParams &dp = it.params;
      int ax = 0, ay = 0, az = 0;
      const std::size_t n_act = enzo::cooling::rc_active_dims(dp, ax, ay, az);
      const std::int32_t nxy = ax * ay;
      auto make_fd_dev = [](std::int32_t d_in, std::uint32_t &mag_out,
                            std::uint32_t &sh_out) noexcept {
        const std::uint32_t d = (d_in > 1) ? static_cast<std::uint32_t>(d_in) : 1u;
        const std::uint32_t sh =
            (d <= 1u) ? 0u : static_cast<std::uint32_t>(32 - __clz(static_cast<int>(d - 1u)));
        if ((1u << sh) == d) {
          mag_out = 0u;
          sh_out = sh;
        } else {
          const std::uint64_t mag = ((1ULL << (32u + sh - 1u)) / d) + 1ULL;
          mag_out = static_cast<std::uint32_t>(mag);
          sh_out = sh - 1u;
        }
      };
      m.d_kph = (it.fidx.kphHI >= 0)
                    ? (it.bslab + static_cast<std::size_t>(it.fidx.kphHI) * it.fstride)
                    : nullptr;
      m.li = lo;
      m.base_aidx = (tile_id - d_toffs[lo]) * 128;
      m.n_act = static_cast<std::int32_t>(n_act);
      m.ax = ax;
      m.nxy = nxy;
      m.d0 = dp.dims[0];
      m.d01 = dp.dims[0] * dp.dims[1];
      m.base_off = dp.start[2] * m.d01 + dp.start[1] * dp.dims[0] + dp.start[0];
      make_fd_dev(ax, m.ax_mag, m.ax_sh);
      make_fd_dev(nxy, m.nxy_mag, m.nxy_sh);
    } else {
      m.d_kph = nullptr;
      m.n_act = 0;
    }
  }
  __syncthreads();
  const CompactTileMeta &m = sh_meta[half];
  const std::int32_t aidx_i32 = m.base_aidx + (lid & 127);
  bool hit = false;
  if (m.d_kph != nullptr && aidx_i32 >= 0 && aidx_i32 < m.n_act) {
    int ii = 0, jj = 0, kk = 0;
    const enzo::device::FastDiv32 fd_ax{m.ax_mag, m.ax_sh};
    const enzo::device::FastDiv32 fd_nxy{m.nxy_mag, m.nxy_sh};
    enzo::device::unflatten_3d_fast(aidx_i32, m.ax, m.nxy, fd_ax, fd_nxy, ii, jj, kk);
    const std::size_t cell = static_cast<std::size_t>(m.base_off + kk * m.d01 + jj * m.d0 + ii);
    hit = (m.d_kph[cell] > enzo::Real(0.0));
  }
  const unsigned int mask = __ballot_sync(0xffffffffu, hit ? 1 : 0);
  if (mask != 0u) {
    const int lane = lid & 31;
    const int leader = __ffs(static_cast<int>(mask)) - 1;
    const int rank = __popc(mask & ((1u << lane) - 1u));
    std::int32_t base = 0;
    if (lane == leader) {
      base = enzo::device::atomic_fetch_add_i32(d_active_cnt, __popc(mask));
    }
    base = __shfl_sync(0xffffffffu, base, leader);
    if (hit) {
      d_active_cells[base + rank] = enzo::cooling::RcActiveCell{m.li, aidx_i32};
    }
  }
#else
  if (tile_id >= ntiles) {
    return;
  }
  const std::int32_t li = enzo::cooling::graph_detail::find_tile_item(d_toffs, chunk_n, tile_id);
  const std::int32_t aidx_i32 = (tile_id - d_toffs[li]) * 128 + (lid & 127);
  const enzo::cooling::RateCoolBatchItem &it = d_items[li];
  const enzo::cooling::RateCoolParams &dp = it.params;
  int ax = 0, ay = 0, az = 0;
  const std::size_t n_act = enzo::cooling::rc_active_dims(dp, ax, ay, az);
  bool hit = false;
  if (aidx_i32 >= 0 && static_cast<std::size_t>(aidx_i32) < n_act && it.fidx.kphHI >= 0) {
    int ix = 0, iy = 0, iz = 0;
    const std::size_t cell = enzo::cooling::rc_active_cell_coords(
        static_cast<std::size_t>(aidx_i32), dp, ax, ay, ix, iy, iz);
    const enzo::Real kph =
        it.bslab[static_cast<std::size_t>(it.fidx.kphHI) * it.fstride + cell];
    hit = (kph > enzo::Real(0.0));
  }
  if (hit) {
    const std::int32_t pos = enzo::device::atomic_fetch_add_i32(d_active_cnt, 1);
    d_active_cells[pos] = enzo::cooling::RcActiveCell{li, aidx_i32};
  }
#endif
}

#define ENZO_DEFINE_COOL_KERNELS(RANK)                                                            \
  ENZO_COOL_LAUNCH_BOUNDS                                                                         \
  ENZO_GRAPH_GLOBAL void enzo_rc_r1_rank##RANK(                                                   \
      ENZO_GRAPH_CPTR(enzo::cooling::RateCoolTableView) d_tv,                                     \
      ENZO_GRAPH_CPTR(enzo::cooling::RateCoolBatchItem) d_items,                                  \
      ENZO_GRAPH_CPTR(enzo::cooling::CloudyGridCache) d_gc, std::int32_t gc_uniform,              \
      ENZO_GRAPH_CPTR(std::int32_t) d_toffs, std::int32_t chunk_n, std::int32_t ntiles,           \
      ENZO_GRAPH_PTR(enzo::cooling::StiffBatchWorkItem) d_queue,                                  \
      ENZO_GRAPH_PTR(std::int32_t) d_stiff_cnt, ENZO_GRAPH_PTR(std::uint32_t) d_wsub) {           \
    enzo::cooling::graph_detail::run_r1_tile<RANK>(d_tv, d_items, d_gc, gc_uniform, d_toffs,      \
                                                   chunk_n, ntiles, d_queue, d_stiff_cnt,         \
                                                   d_wsub);                                       \
  }                                                                                               \
  ENZO_COOL_R2_LAUNCH_BOUNDS                                                                      \
  ENZO_GRAPH_GLOBAL void enzo_rc_r2_rank##RANK(                                                   \
      ENZO_GRAPH_CPTR(enzo::cooling::RateCoolTableView) d_tv,                                     \
      ENZO_GRAPH_CPTR(enzo::cooling::RateCoolBatchItem) d_items,                                  \
      ENZO_GRAPH_CPTR(enzo::cooling::CloudyGridCache) d_gc, std::int32_t gc_uniform,              \
      ENZO_GRAPH_PTR(enzo::cooling::StiffBatchWorkItem) d_queue,                                  \
      ENZO_GRAPH_PTR(std::uint32_t) d_wsub, std::int32_t n_stiff, std::int32_t ns_padded) {       \
    enzo::cooling::graph_detail::run_r2_stiff<RANK>(d_tv, d_items, d_gc, gc_uniform, d_queue,     \
                                                    d_wsub, n_stiff, ns_padded);                  \
  }                                                                                               \
  ENZO_COOL_R2_LAUNCH_BOUNDS                                                                      \
  ENZO_GRAPH_GLOBAL void enzo_rc_r2_ind_rank##RANK(                                               \
      ENZO_GRAPH_CPTR(enzo::cooling::RateCoolTableView) d_tv,                                     \
      ENZO_GRAPH_CPTR(enzo::cooling::RateCoolBatchItem) d_items,                                  \
      ENZO_GRAPH_CPTR(enzo::cooling::CloudyGridCache) d_gc, std::int32_t gc_uniform,              \
      ENZO_GRAPH_PTR(enzo::cooling::StiffBatchWorkItem) d_queue,                                  \
      ENZO_GRAPH_PTR(std::uint32_t) d_wsub, ENZO_GRAPH_CPTR(std::int32_t) d_stiff_cnt) {          \
    enzo::cooling::graph_detail::run_r2_stiff_indirect<RANK>(d_tv, d_items, d_gc, gc_uniform,     \
                                                             d_queue, d_wsub, d_stiff_cnt);       \
  }                                                                                               \
  ENZO_COOL_LAUNCH_BOUNDS                                                                         \
  ENZO_GRAPH_GLOBAL void enzo_rc_r1_compact_rank##RANK(                                           \
      ENZO_GRAPH_CPTR(enzo::cooling::RateCoolTableView) d_tv,                                     \
      ENZO_GRAPH_CPTR(enzo::cooling::RateCoolBatchItem) d_items,                                  \
      ENZO_GRAPH_CPTR(enzo::cooling::CloudyGridCache) d_gc, std::int32_t gc_uniform,              \
      ENZO_GRAPH_CPTR(enzo::cooling::RcActiveCell) d_active_cells,                                \
      ENZO_GRAPH_CPTR(std::int32_t) d_active_cnt,                                                 \
      ENZO_GRAPH_PTR(enzo::cooling::StiffBatchWorkItem) d_queue,                                  \
      ENZO_GRAPH_PTR(std::int32_t) d_stiff_cnt) {                                                 \
    enzo::cooling::graph_detail::run_r1_compact<RANK>(d_tv, d_items, d_gc, gc_uniform,            \
                                                      d_active_cells, d_active_cnt, d_queue,      \
                                                      d_stiff_cnt);                               \
  }                                                                                               \
  ENZO_COOL_LAUNCH_BOUNDS                                                                         \
  ENZO_GRAPH_GLOBAL void enzo_rc_r1_hf_rank##RANK(                                                \
      ENZO_GRAPH_CPTR(enzo::cooling::HfCoolBind) d_bind) {                                        \
    enzo::cooling::graph_detail::run_r1_tile_grid_stride<RANK>(d_bind);                           \
  }                                                                                               \
  ENZO_COOL_R2_LAUNCH_BOUNDS                                                                      \
  ENZO_GRAPH_GLOBAL void enzo_rc_r2_hf_rank##RANK(                                                \
      ENZO_GRAPH_CPTR(enzo::cooling::HfCoolBind) d_bind) {                                        \
    if (d_bind == nullptr || d_bind->ntiles <= 0 || d_bind->d_stiff_cnt == nullptr) {             \
      return;                                                                                     \
    }                                                                                             \
    enzo::cooling::graph_detail::run_r2_stiff_indirect<RANK>(                                     \
        d_bind->d_tv, d_bind->d_items, d_bind->d_gc, 1, d_bind->d_queue, nullptr,                 \
        d_bind->d_stiff_cnt);                                                                     \
  }

ENZO_DEFINE_COOL_KERNELS(0)
ENZO_DEFINE_COOL_KERNELS(3)
ENZO_DEFINE_COOL_KERNELS(4)
ENZO_DEFINE_COOL_KERNELS(5)

#undef ENZO_DEFINE_COOL_KERNELS
#undef ENZO_COOL_R2_LAUNCH_BOUNDS
#undef ENZO_COOL_LAUNCH_BOUNDS
#undef ENZO_COOL_COMPACT_LAUNCH_BOUNDS

#endif  // ENZO_GRAPH_KERNELS_COOL_IMPL_H_
