/***********************************************************************
/
/  BATCH EXECUTION PRIMITIVES: TILES, SEGMENTS, COMPACTION, BITMASKS
/  (LAYER 2)
/
/  PURPOSE:
/    Eliminates duplicate flat 256-thread tile structs and launch loops,
/    prefix-sum binary-search segment dispatchers, atomic two-pass
/    compaction queues, and atomic 32-bit bitmask helpers across Enzo's
/    GPU/OpenMP batched kernels.
/
************************************************************************/

#ifndef ENZO_BATCH_EXEC_H_
#define ENZO_BATCH_EXEC_H_

#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <vector>

#include "EnzoExec.h"
#include "EnzoTarget.h"
#include "macros_and_parameters.h"

namespace enzo::batch {

struct BatchTile {
  std::int32_t item_idx = 0;
  std::int64_t elem_start = 0;
};

inline void append_batch_tiles(std::vector<BatchTile> &tiles, std::int32_t item_idx,
                               std::int64_t elem_count, std::int64_t tile_size = 256) {
  for (std::int64_t start = 0; start < elem_count; start += tile_size) {
    tiles.push_back(BatchTile{item_idx, start});
  }
}

template <typename CountFn>
inline std::vector<BatchTile> build_batch_tiles(std::size_t num_items, CountFn &&count_fn,
                                                std::int64_t tile_size = 256) {
  std::vector<BatchTile> tiles;
  std::size_t est_tiles = num_items;
  for (std::size_t i = 0; i < num_items; ++i) {
    const std::int64_t cnt = static_cast<std::int64_t>(count_fn(i));
    if (cnt > 0) {
      est_tiles += static_cast<std::size_t>((cnt - 1) / tile_size);
    }
  }
  tiles.reserve(est_tiles);
  for (std::size_t i = 0; i < num_items; ++i) {
    const std::int64_t cnt = static_cast<std::int64_t>(count_fn(i));
    append_batch_tiles(tiles, static_cast<std::int32_t>(i), cnt, tile_size);
  }
  return tiles;
}

// Flat tiled dispatch: maps each thread `wi` in `[0, num_tiles * kTile)` to
// `(tile.item_idx, tile.elem_start + tid)`. Captures in `kernel` must be POD
// structs / raw device pointers (passed firstprivate to offload regions).
template <std::int32_t kTile = 256, typename KernelT>
inline void for_each_tiled_batch(const BatchTile *d_tiles, std::size_t num_tiles, KernelT kernel) {
  static_assert(kTile > 0, "Tile size must be positive");
  static_assert(std::is_trivially_copyable_v<KernelT>,
                "Offloadable tiled batch kernels must be TriviallyCopyable");
  if (num_tiles == 0 || d_tiles == nullptr) {
    return;
  }
  const std::size_t nthr = num_tiles * static_cast<std::size_t>(kTile);
  const BatchTile *dt = d_tiles;

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active()) {
    const int dev = enzo::target::target_device();
    const auto fn = enzo::exec::detail::wrap_offload_callable(kernel);
#pragma omp target teams distribute parallel for thread_limit(kTile) device(dev) is_device_ptr(dt) \
    firstprivate(fn, nthr)
    for (std::size_t wi = 0; wi < nthr; ++wi) {
      const std::size_t bid = wi / static_cast<std::size_t>(kTile);
      const std::int32_t tid =
          static_cast<std::int32_t>(wi - bid * static_cast<std::size_t>(kTile));
      const BatchTile tile = dt[bid];
      fn.get()(tile.item_idx, tile.elem_start + tid);
    }
    return;
  }
#endif

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (std::size_t wi = 0; wi < nthr; ++wi) {
    const std::size_t bid = wi / static_cast<std::size_t>(kTile);
    const std::int32_t tid = static_cast<std::int32_t>(wi - bid * static_cast<std::size_t>(kTile));
    const BatchTile tile = dt[bid];
    kernel(tile.item_idx, tile.elem_start + tid);
  }
}

ENZO_BEGIN_DECLARE_TARGET

// Binary search in monotonically non-decreasing `prefix[0..n_seg]` to locate
// segment `s` in `[0, n_seg)` satisfying `prefix[s] <= idx < prefix[s + 1]`.
template <typename OffsetT>
inline std::size_t upper_bound_segment(const OffsetT *prefix, std::size_t n_seg,
                                       OffsetT idx) noexcept {
  std::size_t lo = 0;
  std::size_t hi = n_seg;
  while (lo + 1 < hi) {
    const std::size_t mid = lo + ((hi - lo) >> 1);
    if (prefix[mid] <= idx) {
      lo = mid;
    } else {
      hi = mid;
    }
  }
  return lo;
}

// Target-safe atomic slot claim for two-pass or single-pass work-queue compaction.
template <typename CountT>
inline CountT atomic_claim_slot(CountT *counter) noexcept {
  CountT slot = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
  slot = (*counter)++;
  return slot;
}

// Target-safe 32-bit word bitmask primitives.
inline void bitmask_set_atomic(std::uint32_t *words, std::size_t bit_idx) noexcept {
  const std::uint32_t mask = std::uint32_t(1u) << (bit_idx & std::size_t(31u));
#ifdef _OPENMP
#pragma omp atomic update
#endif
  words[bit_idx >> 5] |= mask;
}

inline bool bitmask_test(const std::uint32_t *words, std::size_t bit_idx) noexcept {
  return ((words[bit_idx >> 5] >> (bit_idx & std::size_t(31u))) & std::uint32_t(1u)) != 0u;
}

inline std::uint32_t popcount32(std::uint32_t x) noexcept {
  x = x - ((x >> 1) & 0x55555555u);
  x = (x & 0x33333333u) + ((x >> 2) & 0x33333333u);
  return (((x + (x >> 4)) & 0x0F0F0F0Fu) * 0x01010101u) >> 24;
}

ENZO_END_DECLARE_TARGET

// Segmented prefix-sum dispatch: maps each global work item `w` in `[0, total_work)`
// to `(seg_idx, w - prefix[seg_idx])` via `upper_bound_segment`.
template <typename OffsetT, typename KernelT>
inline void for_each_segmented(const OffsetT *d_prefix, std::size_t n_seg, OffsetT total_work,
                               KernelT kernel) {
  static_assert(std::is_trivially_copyable_v<KernelT>,
                "Offloadable segmented batch kernels must be TriviallyCopyable");
  if (n_seg == 0 || total_work <= OffsetT(0) || d_prefix == nullptr) {
    return;
  }
  const OffsetT *dp = d_prefix;

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active()) {
    const int dev = enzo::target::target_device();
    const auto fn = enzo::exec::detail::wrap_offload_callable(kernel);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) is_device_ptr(dp) \
    firstprivate(fn, n_seg, total_work)
    for (OffsetT w = 0; w < total_work; ++w) {
      const std::size_t seg = upper_bound_segment(dp, n_seg, w);
      fn.get()(seg, w - dp[seg]);
    }
    return;
  }
#endif

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (OffsetT w = 0; w < total_work; ++w) {
    const std::size_t seg = upper_bound_segment(dp, n_seg, w);
    kernel(seg, w - dp[seg]);
  }
}

}  // namespace enzo::batch

#endif  // ENZO_BATCH_EXEC_H_
