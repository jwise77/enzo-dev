/***********************************************************************
/
/  SHARED GPU GRAPH KERNEL DISPATCH & WARP SEGMENT-LOOKUP UTILITIES
/
/  PURPOSE:
/    Eliminates duplicate warp-0 binary search (`find_sub_idx` /
/    `find_tile_item`), scalar `upper_bound` segment loops, and repeated
/    tiled block/lane decoding preambles across Enzo's offline device
/    kernel blobs (`SBC`, `Cool`, `Moray`, `PPM`, `MG`).
/
************************************************************************/

#ifndef ENZO_GRAPH_GRAPH_KERNEL_UTILS_H_
#define ENZO_GRAPH_GRAPH_KERNEL_UTILS_H_

#include "EnzoDeviceIntrinsics.h"
#include "EnzoTypes.h"
#include "graph/EnzoGraphKernelCompat.h"

namespace enzo::graph_kern {

ENZO_BEGIN_DECLARE_TARGET

// Scalar binary search in monotonically non-decreasing `prefix[0..n_items]` returning
// segment `s` in `[0, n_items)` with `prefix[s] <= idx < prefix[s + 1]`.
template <typename OffsetT>
ENZO_DEV_ALWAYS_INLINE std::int32_t find_segment_scalar(const OffsetT *prefix,
                                                        std::int32_t n_items,
                                                        OffsetT idx) noexcept {
  std::int32_t lo = 0;
  std::int32_t hi = n_items;
  while (lo + 1 < hi) {
    const std::int32_t mid = lo + ((hi - lo) >> 1);
    if (prefix[mid] <= idx) {
      lo = mid;
    } else {
      hi = mid;
    }
  }
  return lo;
}

// Warp-cooperative tile-offset lookup: when all 32 lanes of a warp share the same
// `tile_idx` (e.g., 1 block per tile), only lane 0 performs the O(log N) binary search
// and broadcasts `lo` via `warp_broadcast_i32` (zero redundant L1/L2 traffic per warp).
ENZO_DEV_ALWAYS_INLINE std::int32_t warp_find_tile_segment(const std::int32_t *toffs,
                                                           std::int32_t n_items,
                                                           std::int32_t tile_idx) noexcept {
#if defined(__NVPTX__)
  std::int32_t lo = 0;
  if (enzo::device::warp_lane_id() == 0) {
    lo = find_segment_scalar(toffs, n_items, tile_idx);
  }
  return enzo::device::warp_broadcast_i32(lo, 0);
#else
  return find_segment_scalar(toffs, n_items, tile_idx);
#endif
}

// Decodes a 1-block-per-tile thread `(bid, lid)` using exclusive tile-offset table
// `toffs[0..n_items]` and tile width `kTileSize` into `(out_item, out_elem)`.
template <std::int32_t kTileSize>
ENZO_DEV_ALWAYS_INLINE void decode_tiled_work(const std::int32_t *toffs, std::int32_t n_items,
                                              std::int32_t bid, std::int32_t lid,
                                              std::int32_t &out_item,
                                              std::int32_t &out_elem) noexcept {
  out_item = warp_find_tile_segment(toffs, n_items, bid);
  out_elem = (bid - toffs[out_item]) * kTileSize + lid;
}

// Grid-stride loop over `total_tiles` blocks of `kTileSize` threads, invoking
// `fn(item_idx, elem_idx)` for every tile/lane pair. Used by indirect `_hf`/`_ind` kernels
// whose fixed launch `gridDim.x` may be smaller than `total_tiles`.
template <std::int32_t kTileSize, typename Fn>
ENZO_DEV_ALWAYS_INLINE void for_each_grid_stride_tile(const std::int32_t *toffs,
                                                      std::int32_t n_items,
                                                      std::int32_t total_tiles, Fn &&fn) noexcept {
  if (toffs == nullptr || n_items <= 0 || total_tiles <= 0) {
    return;
  }
  const std::int32_t lid = ENZO_GRAPH_LID_X();
  const std::int32_t gdim = ENZO_GRAPH_GDIM_X();
  for (std::int32_t bid = ENZO_GRAPH_BID_X(); bid < total_tiles; bid += gdim) {
    std::int32_t item_idx = 0;
    std::int32_t elem_idx = 0;
    decode_tiled_work<kTileSize>(toffs, n_items, bid, lid, item_idx, elem_idx);
    fn(item_idx, elem_idx);
  }
}

// Direct 1-block-per-tile dispatch (`bid < total_tiles`) invoking `fn(item_idx, elem_idx)`.
template <std::int32_t kTileSize, typename Fn>
ENZO_DEV_ALWAYS_INLINE void dispatch_single_tile(const std::int32_t *toffs, std::int32_t n_items,
                                                 std::int32_t total_tiles, Fn &&fn) noexcept {
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= total_tiles || toffs == nullptr || n_items <= 0) {
    return;
  }
  std::int32_t item_idx = 0;
  std::int32_t elem_idx = 0;
  decode_tiled_work<kTileSize>(toffs, n_items, bid, ENZO_GRAPH_LID_X(), item_idx, elem_idx);
  fn(item_idx, elem_idx);
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::graph_kern

#endif  // ENZO_GRAPH_GRAPH_KERNEL_UTILS_H_
