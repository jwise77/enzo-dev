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
#include "graph/GraphKernelUtils.h"

namespace enzo::cooling::graph_detail {

template <int kSpecCloudyRank>
ENZO_RC_ALWAYS_INLINE void run_r1_tile(const RateCoolTableView *d_tv,
                                       const RateCoolBatchItem *d_items,
                                       const CloudyGridCache *d_gc, std::int32_t gc_uniform,
                                       const std::int32_t *d_toffs, std::int32_t chunk_n,
                                       std::int32_t ntiles, StiffBatchWorkItem *d_queue,
                                       std::int32_t *d_stiff_cnt, std::uint32_t *d_wsub) noexcept {
  const std::int32_t tile_id = ENZO_GRAPH_BID_X();
  if (tile_id >= ntiles) {
    return;
  }
  std::int32_t li = 0;
  std::int32_t aidx_i32 = 0;
  enzo::graph_kern::decode_tiled_work<128>(d_toffs, chunk_n, tile_id, ENZO_GRAPH_LID_X(), li,
                                           aidx_i32);
  rc_exec_r1_cell_item<kSpecCloudyRank>(d_tv, d_items, d_gc, gc_uniform != 0, li, aidx_i32, d_queue,
                                        d_stiff_cnt, d_wsub);
}

template <int kSpecCloudyRank>
ENZO_RC_ALWAYS_INLINE void run_r2_stiff(const RateCoolTableView *d_tv,
                                        const RateCoolBatchItem *d_items,
                                        const CloudyGridCache *d_gc, std::int32_t gc_uniform,
                                        StiffBatchWorkItem *d_queue, std::uint32_t *d_wsub,
                                        std::int32_t n_stiff, std::int32_t ns_padded) noexcept {
  const std::int32_t sidx = ENZO_GRAPH_GID_X();
  if (sidx >= ns_padded) {
    return;
  }
  rc_exec_r2_stiff_cell_item<kSpecCloudyRank>(d_tv, d_items, d_gc, gc_uniform != 0, d_queue, d_wsub,
                                              sidx, n_stiff);
}

template <int kSpecCloudyRank>
ENZO_RC_ALWAYS_INLINE void run_r2_stiff_indirect(const RateCoolTableView *d_tv,
                                                 const RateCoolBatchItem *d_items,
                                                 const CloudyGridCache *d_gc,
                                                 std::int32_t gc_uniform,
                                                 StiffBatchWorkItem *d_queue, std::uint32_t *d_wsub,
                                                 const std::int32_t *d_stiff_cnt) noexcept {
  const std::int32_t n_stiff = *d_stiff_cnt;
  if (n_stiff <= 0) {
    return;
  }
  const std::int32_t ns_padded = ((n_stiff + 31) / 32) * 32;
  const std::int32_t stride = ENZO_GRAPH_GDIM_X() * ENZO_GRAPH_BDIM_X();
  for (std::int32_t sidx = ENZO_GRAPH_GID_X(); sidx < ns_padded; sidx += stride) {
    rc_exec_r2_stiff_cell_item<kSpecCloudyRank>(d_tv, d_items, d_gc, gc_uniform != 0, d_queue,
                                                d_wsub, sidx, n_stiff);
  }
}

template <int kSpecCloudyRank>
ENZO_RC_ALWAYS_INLINE void run_r1_tile_grid_stride(const HfCoolBind *b) noexcept {
  if (b == nullptr || b->ntiles <= 0 || b->n_items <= 0 || b->d_tv == nullptr ||
      b->d_items == nullptr || b->d_toffs == nullptr) {
    return;
  }
  const std::int32_t lid = ENZO_GRAPH_LID_X();
  const std::int32_t gdim = ENZO_GRAPH_GDIM_X();
  for (std::int32_t tile_id = ENZO_GRAPH_BID_X(); tile_id < b->ntiles; tile_id += gdim) {
    std::int32_t li = 0;
    std::int32_t aidx_i32 = 0;
    enzo::graph_kern::decode_tiled_work<128>(b->d_toffs, b->n_items, tile_id, lid, li, aidx_i32);
    rc_exec_r1_cell_item<kSpecCloudyRank>(b->d_tv, b->d_items, b->d_gc, true, li, aidx_i32,
                                          b->d_queue, b->d_stiff_cnt, nullptr);
  }
}

}  // namespace enzo::cooling::graph_detail

#define ENZO_DEFINE_COOL_KERNELS(RANK)                                                             \
  ENZO_GRAPH_LAUNCH_BOUNDS(128, 3)                                                                 \
  ENZO_GRAPH_GLOBAL void enzo_rc_r1_rank##RANK(                                                    \
      ENZO_GRAPH_CPTR(enzo::cooling::RateCoolTableView) d_tv,                                      \
      ENZO_GRAPH_CPTR(enzo::cooling::RateCoolBatchItem) d_items,                                   \
      ENZO_GRAPH_CPTR(enzo::cooling::CloudyGridCache) d_gc, std::int32_t gc_uniform,               \
      ENZO_GRAPH_CPTR(std::int32_t) d_toffs, std::int32_t chunk_n, std::int32_t ntiles,            \
      ENZO_GRAPH_PTR(enzo::cooling::StiffBatchWorkItem) d_queue,                                   \
      ENZO_GRAPH_PTR(std::int32_t) d_stiff_cnt, ENZO_GRAPH_PTR(std::uint32_t) d_wsub) {            \
    enzo::cooling::graph_detail::run_r1_tile<RANK>(d_tv, d_items, d_gc, gc_uniform, d_toffs,       \
                                                   chunk_n, ntiles, d_queue, d_stiff_cnt, d_wsub); \
  }                                                                                                \
  ENZO_GRAPH_LAUNCH_BOUNDS(128, 2)                                                                 \
  ENZO_GRAPH_GLOBAL void enzo_rc_r2_rank##RANK(                                                    \
      ENZO_GRAPH_CPTR(enzo::cooling::RateCoolTableView) d_tv,                                      \
      ENZO_GRAPH_CPTR(enzo::cooling::RateCoolBatchItem) d_items,                                   \
      ENZO_GRAPH_CPTR(enzo::cooling::CloudyGridCache) d_gc, std::int32_t gc_uniform,               \
      ENZO_GRAPH_PTR(enzo::cooling::StiffBatchWorkItem) d_queue,                                   \
      ENZO_GRAPH_PTR(std::uint32_t) d_wsub, std::int32_t n_stiff, std::int32_t ns_padded) {        \
    enzo::cooling::graph_detail::run_r2_stiff<RANK>(d_tv, d_items, d_gc, gc_uniform, d_queue,      \
                                                    d_wsub, n_stiff, ns_padded);                   \
  }                                                                                                \
  ENZO_GRAPH_LAUNCH_BOUNDS(128, 2)                                                                 \
  ENZO_GRAPH_GLOBAL void enzo_rc_r2_ind_rank##RANK(                                                \
      ENZO_GRAPH_CPTR(enzo::cooling::RateCoolTableView) d_tv,                                      \
      ENZO_GRAPH_CPTR(enzo::cooling::RateCoolBatchItem) d_items,                                   \
      ENZO_GRAPH_CPTR(enzo::cooling::CloudyGridCache) d_gc, std::int32_t gc_uniform,               \
      ENZO_GRAPH_PTR(enzo::cooling::StiffBatchWorkItem) d_queue,                                   \
      ENZO_GRAPH_PTR(std::uint32_t) d_wsub, ENZO_GRAPH_CPTR(std::int32_t) d_stiff_cnt) {           \
    enzo::cooling::graph_detail::run_r2_stiff_indirect<RANK>(d_tv, d_items, d_gc, gc_uniform,      \
                                                             d_queue, d_wsub, d_stiff_cnt);        \
  }                                                                                                \
  ENZO_GRAPH_LAUNCH_BOUNDS(128, 3)                                                                 \
  ENZO_GRAPH_GLOBAL void enzo_rc_r1_hf_rank##RANK(ENZO_GRAPH_CPTR(enzo::cooling::HfCoolBind)       \
                                                      d_bind) {                                    \
    enzo::cooling::graph_detail::run_r1_tile_grid_stride<RANK>(d_bind);                            \
  }                                                                                                \
  ENZO_GRAPH_LAUNCH_BOUNDS(128, 2)                                                                 \
  ENZO_GRAPH_GLOBAL void enzo_rc_r2_hf_rank##RANK(ENZO_GRAPH_CPTR(enzo::cooling::HfCoolBind)       \
                                                      d_bind) {                                    \
    if (d_bind == nullptr || d_bind->ntiles <= 0 || d_bind->d_stiff_cnt == nullptr) {              \
      return;                                                                                      \
    }                                                                                              \
    enzo::cooling::graph_detail::run_r2_stiff_indirect<RANK>(d_bind->d_tv, d_bind->d_items,        \
                                                             d_bind->d_gc, 1, d_bind->d_queue,     \
                                                             nullptr, d_bind->d_stiff_cnt);        \
  }

ENZO_DEFINE_COOL_KERNELS(0)
ENZO_DEFINE_COOL_KERNELS(3)
ENZO_DEFINE_COOL_KERNELS(4)
ENZO_DEFINE_COOL_KERNELS(5)

#undef ENZO_DEFINE_COOL_KERNELS

#endif  // ENZO_GRAPH_KERNELS_COOL_IMPL_H_
