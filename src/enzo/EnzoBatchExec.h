/***********************************************************************
/
/  BATCH EXECUTION PRIMITIVES: TILES, SEGMENTS, COMPACTION, BITMASKS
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

#include "EnzoDeviceStaging.h"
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

// Builds a flat vector of `(item_idx, elem_start)` tiles of width `tile_size` covering
// `[0, count_fn(i))` for each item in `[0, num_items)`. Pre-reserves estimated capacity to
// minimize reallocations; items with `count_fn(i) <= 0` emit no tiles.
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

// Appends the cumulative `int32_t` tile count for one item of length `elem_count` (ceiling
// division by `tile_size`), seeding the leading `0` offset when `tile_offs` is empty.
inline void append_tile_offset(std::vector<std::int32_t> &tile_offs, std::int64_t elem_count,
                               std::int64_t tile_size = 256) {
  if (tile_offs.empty()) {
    tile_offs.push_back(0);
  }
  const std::int32_t prev = tile_offs.back();
  const std::int32_t nt =
      (elem_count > 0) ? static_cast<std::int32_t>((elem_count + tile_size - 1) / tile_size) : 0;
  tile_offs.push_back(prev + nt);
}

// Builds the length-`(num_items + 1)` exclusive prefix-sum array of `int32_t` tile counts
// across `count_fn(0..num_items-1)` using tile width `tile_size`.
template <typename CountFn>
inline std::vector<std::int32_t> build_tile_offsets(std::size_t num_items, CountFn &&count_fn,
                                                    std::int64_t tile_size = 256) {
  std::vector<std::int32_t> offs;
  offs.reserve(num_items + 1);
  offs.push_back(0);
  for (std::size_t i = 0; i < num_items; ++i) {
    append_tile_offset(offs, static_cast<std::int64_t>(count_fn(i)), tile_size);
  }
  return offs;
}

// Device-callable prefix-sum segment lookup helper.
ENZO_BEGIN_DECLARE_TARGET

// Binary search in monotonically non-decreasing `prefix[0..n_seg]` to locate segment `s`
// in `[0, n_seg)` satisfying `prefix[s] <= idx < prefix[s + 1]`. Precondition: `n_seg >= 1`
// and `prefix[0] <= idx < prefix[n_seg]`; target-safe for OpenMP offload regions.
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

ENZO_END_DECLARE_TARGET

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
namespace detail {
template <std::int32_t kTile, std::int64_t kTileStride, std::int32_t kRegCapTL, typename WrapFn>
[[gnu::noinline]] void launch_tile_offsets_regcap(const std::int32_t *toffs, std::size_t num_items,
                                                  std::int32_t total_tiles, WrapFn fn, int dev,
                                                  int launch_nth = kTile) {
  const std::size_t nthr = static_cast<std::size_t>(total_tiles) * static_cast<std::size_t>(kTile);
  enzo::device_pool::sync_async_stream_if_dirty();
#pragma omp target teams distribute parallel for num_teams(total_tiles) num_threads(launch_nth) \
    thread_limit(kRegCapTL) dist_schedule(static, kTile) device(dev) is_device_ptr(toffs)       \
    firstprivate(fn, nthr, num_items)
  for (std::size_t wi = 0; wi < nthr; ++wi) {
    const std::int32_t bid = static_cast<std::int32_t>(wi / static_cast<std::size_t>(kTile));
    const std::int32_t tid = static_cast<std::int32_t>(wi - static_cast<std::size_t>(bid) *
                                                                static_cast<std::size_t>(kTile));
    const std::int32_t item = static_cast<std::int32_t>(upper_bound_segment(toffs, num_items, bid));
    const std::int64_t elem_start = static_cast<std::int64_t>(bid - toffs[item]) * kTileStride;
    fn.get()(item, static_cast<std::int32_t>(elem_start + tid));
  }
}
}  // namespace detail
#endif

// Compact prefix-offset tiled dispatch: replaces O(N_cells/kTile) BatchTile arrays (16 B/tile)
// with an O(N_items) int32_t tile-offset array (4 B/item, ~250x smaller CPU & H2D footprint).
// Every warp executes the same `tile_id`, so the O(log N_items) binary search is 100% uniform.
// Setting `kRegCapTL > kTile` emits `.maxntid kRegCapTL` while launching `kTile` threads/block,
// enforcing `REG <= floor(65536 / kRegCapTL)` for higher Hopper SM occupancy.
template <std::int32_t kTile = 256, std::int64_t kTileStride = kTile,
          std::int32_t kRegCapTL = kTile, typename KernelT>
inline void for_each_tile_offsets_batch(const std::int32_t *d_tile_offs, std::size_t num_items,
                                        std::int32_t total_tiles, KernelT kernel) {
  static_assert(kTile > 0 && kTileStride > 0 && kRegCapTL >= kTile,
                "Tile size, stride, and reg-cap thread_limit must be positive and >= kTile");
  static_assert(std::is_trivially_copyable_v<KernelT>,
                "Offloadable tiled batch kernels must be TriviallyCopyable");
  if (num_items == 0 || total_tiles <= 0 || d_tile_offs == nullptr) {
    return;
  }
  const std::size_t nthr = static_cast<std::size_t>(total_tiles) * static_cast<std::size_t>(kTile);
  const std::int32_t *toffs = d_tile_offs;

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active()) {
    const int dev = enzo::target::target_device();
    const auto fn = enzo::exec::detail::wrap_offload_callable(kernel);
    if constexpr (kRegCapTL > kTile) {
      detail::launch_tile_offsets_regcap<kTile, kTileStride, kRegCapTL>(toffs, num_items,
                                                                        total_tiles, fn, dev);
    } else {
      enzo::device_pool::sync_async_stream_if_dirty();
#pragma omp target teams distribute parallel for num_teams(total_tiles) thread_limit(kTile) \
    dist_schedule(static, kTile) device(dev) is_device_ptr(toffs)                           \
    firstprivate(fn, nthr, num_items)
      for (std::size_t wi = 0; wi < nthr; ++wi) {
        const std::int32_t bid = static_cast<std::int32_t>(wi / static_cast<std::size_t>(kTile));
        const std::int32_t tid = static_cast<std::int32_t>(
            wi - static_cast<std::size_t>(bid) * static_cast<std::size_t>(kTile));
        const std::int32_t item =
            static_cast<std::int32_t>(upper_bound_segment(toffs, num_items, bid));
        const std::int64_t elem_start = static_cast<std::int64_t>(bid - toffs[item]) * kTileStride;
        fn.get()(item, static_cast<std::int32_t>(elem_start + tid));
      }
    }
    return;
  }
#endif

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (std::size_t wi = 0; wi < nthr; ++wi) {
    const std::int32_t bid = static_cast<std::int32_t>(wi / static_cast<std::size_t>(kTile));
    const std::int32_t tid = static_cast<std::int32_t>(wi - static_cast<std::size_t>(bid) *
                                                                static_cast<std::size_t>(kTile));
    const std::int32_t item = static_cast<std::int32_t>(upper_bound_segment(toffs, num_items, bid));
    const std::int64_t elem_start = static_cast<std::int64_t>(bid - toffs[item]) * kTileStride;
    kernel(item, static_cast<std::int32_t>(elem_start + tid));
  }
}

// High-level staged tiled launcher: builds `int32_t` tile offsets using the
// device-safe POD functor `count_of(desc)`, packs descriptors + offsets into
// one pooled StagingPack, uploads once, and invokes `kernel(desc, item, local)`
// only for active elements `0 <= local < count_of(desc)`.
template <std::int32_t kTile = 256, std::int64_t kTileStride = kTile, typename DescT,
          typename ItemCountFn, typename ItemKernelT>
inline void launch_tiled_items(const std::vector<DescT> &h_descs, ItemCountFn count_of,
                               ItemKernelT kernel, int level = 0) {
  static_assert(std::is_trivially_copyable_v<DescT>, "Descriptors must be TriviallyCopyable");
  static_assert(std::is_trivially_copyable_v<ItemCountFn>, "ItemCountFn must be TriviallyCopyable");
  static_assert(std::is_trivially_copyable_v<ItemKernelT>, "ItemKernelT must be TriviallyCopyable");
  if (h_descs.empty()) {
    return;
  }
  const std::vector<std::int32_t> h_toffs = build_tile_offsets(
      h_descs.size(), [&](std::size_t i) -> std::int64_t { return count_of(h_descs[i]); },
      kTileStride);
  const std::int32_t total_tiles = h_toffs.back();
  if (total_tiles <= 0) {
    return;
  }
  enzo::staging::StagingPack pack;
  const auto sl_descs = pack.reserve(h_descs);
  const auto sl_toffs = pack.reserve(h_toffs);
  pack.allocate();
  pack.copy_in(sl_descs, h_descs);
  pack.copy_in(sl_toffs, h_toffs);
  pack.upload(level, enzo::target::FieldGroupIndex::kCount);

  const DescT *d_descs = pack.device_ptr(sl_descs);
  const std::int32_t *d_toffs = pack.device_ptr(sl_toffs);
  for_each_tile_offsets_batch<kTile, kTileStride>(
      d_toffs, h_descs.size(), total_tiles,
      [d_descs, count_of, kernel](std::int32_t item, std::int32_t local) noexcept {
        const DescT &d = d_descs[item];
        if (local >= 0 && local < static_cast<std::int32_t>(count_of(d))) {
          kernel(d, item, local);
        }
      });
}

// Device-resident tiled min-reduction over already-staged (d_descs, d_toffs) in VRAM.
// Single-source backend shared by reduce_min_tiled_items and persistent VRAM epoch caches.
template <std::int32_t kTile = 256, typename ScalarT, typename DescT, typename ItemCountFn,
          typename EvalFn>
inline ScalarT reduce_min_tiled_device(const DescT *d_descs, const std::int32_t *d_toffs,
                                       std::size_t num_items, std::int32_t total_tiles,
                                       ItemCountFn count_of, ScalarT identity_val, EvalFn eval_fn) {
  static_assert(kTile > 0, "Tile size must be positive");
  static_assert(std::is_arithmetic_v<ScalarT>, "Reduction scalar must be arithmetic");
  static_assert(std::is_trivially_copyable_v<DescT>, "Descriptors must be TriviallyCopyable");
  static_assert(std::is_trivially_copyable_v<ItemCountFn>, "ItemCountFn must be TriviallyCopyable");
  static_assert(std::is_trivially_copyable_v<EvalFn>, "EvalFn must be TriviallyCopyable");
  ScalarT acc = identity_val;
  if (num_items == 0 || total_tiles <= 0 || d_descs == nullptr || d_toffs == nullptr) {
    return acc;
  }
  const std::size_t nthr = static_cast<std::size_t>(total_tiles) * static_cast<std::size_t>(kTile);

  // Offload path: binary-search tile offsets per thread and reduce min across teams.
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active()) {
    const int dev = enzo::target::target_device();
    const auto fn_cnt = enzo::exec::detail::wrap_offload_callable(count_of);
    const auto fn_eval = enzo::exec::detail::wrap_offload_callable(eval_fn);
    enzo::device_pool::sync_async_stream_if_dirty();
#pragma omp target teams distribute parallel for num_teams(total_tiles) thread_limit(kTile)       \
    dist_schedule(static, kTile) device(dev) is_device_ptr(d_descs, d_toffs) reduction(min : acc) \
    firstprivate(fn_cnt, fn_eval, nthr, num_items)
    for (std::size_t wi = 0; wi < nthr; ++wi) {
      const std::int32_t bid = static_cast<std::int32_t>(wi / static_cast<std::size_t>(kTile));
      const std::int32_t tid = static_cast<std::int32_t>(wi - static_cast<std::size_t>(bid) *
                                                                  static_cast<std::size_t>(kTile));
      const std::int32_t item =
          static_cast<std::int32_t>(upper_bound_segment(d_toffs, num_items, bid));
      const std::int32_t local = (bid - d_toffs[item]) * kTile + tid;
      const DescT &d = d_descs[item];
      if (local >= 0 && local < static_cast<std::int32_t>(fn_cnt.get()(d))) {
        const ScalarT v = fn_eval.get()(d, item, local);
        if (v < acc) {
          acc = v;
        }
      }
    }
    return acc;
  }
#endif

  // Host OpenMP fallback executing the same tiled binary-search min-reduction.
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(min : acc)
#endif
  for (std::size_t wi = 0; wi < nthr; ++wi) {
    const std::int32_t bid = static_cast<std::int32_t>(wi / static_cast<std::size_t>(kTile));
    const std::int32_t tid = static_cast<std::int32_t>(wi - static_cast<std::size_t>(bid) *
                                                                static_cast<std::size_t>(kTile));
    const std::int32_t item =
        static_cast<std::int32_t>(upper_bound_segment(d_toffs, num_items, bid));
    const std::int32_t local = (bid - d_toffs[item]) * kTile + tid;
    const DescT &d = d_descs[item];
    if (local >= 0 && local < static_cast<std::int32_t>(count_of(d))) {
      const ScalarT v = eval_fn(d, item, local);
      if (v < acc) {
        acc = v;
      }
    }
  }
  return acc;
}

// High-level staged tiled min-reduction across heterogeneous item counts.
template <std::int32_t kTile = 256, typename ScalarT, typename DescT, typename ItemCountFn,
          typename EvalFn>
inline ScalarT reduce_min_tiled_items(const std::vector<DescT> &h_descs, ItemCountFn count_of,
                                      ScalarT identity_val, EvalFn eval_fn, int level = 0) {
  if (h_descs.empty()) {
    return identity_val;
  }
  const std::vector<std::int32_t> h_toffs = build_tile_offsets(
      h_descs.size(), [&](std::size_t i) -> std::int64_t { return count_of(h_descs[i]); }, kTile);
  const std::int32_t total_tiles = h_toffs.back();
  if (total_tiles <= 0) {
    return identity_val;
  }
  enzo::staging::StagingPack pack;
  const auto sl_descs = pack.reserve(h_descs);
  const auto sl_toffs = pack.reserve(h_toffs);
  pack.allocate();
  pack.copy_in(sl_descs, h_descs);
  pack.copy_in(sl_toffs, h_toffs);
  pack.upload(level, enzo::target::FieldGroupIndex::kCount);

  return reduce_min_tiled_device<kTile>(pack.device_ptr(sl_descs), pack.device_ptr(sl_toffs),
                                        h_descs.size(), total_tiles, count_of, identity_val,
                                        eval_fn);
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
    const int nteams =
        static_cast<int>((num_tiles < static_cast<std::size_t>(INT32_MAX)) ? num_tiles : INT32_MAX);
    const auto fn = enzo::exec::detail::wrap_offload_callable(kernel);
    enzo::device_pool::sync_async_stream_if_dirty();
#pragma omp target teams distribute parallel for num_teams(nteams) thread_limit(kTile) \
    dist_schedule(static, kTile) device(dev) is_device_ptr(dt) firstprivate(fn, nthr)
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

// High-level staged dispatch helper eliminating repeated `#ifdef ENZO_GPU_GRAPHS`
// direct-launch + `pack.upload()` + OpenMP fallback boilerplate across `Grid_*.C`.
// Invokes `try_direct_fn(pack.device_base(), pack.host_base(), pack.total_bytes())` on GPU
// before uploading `pack`; if direct launch is unavailable or returns false, uploads `pack`
// and invokes `omp_fallback_fn()`.
template <typename DirectFn, typename FallbackFn>
inline void dispatch_with_staging(
    enzo::staging::StagingPack &pack, [[maybe_unused]] DirectFn &&try_direct_fn,
    FallbackFn &&omp_fallback_fn, int level = 0,
    enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) {
#if defined(ENZO_GPU_GRAPHS)
  if (enzo::target::gpu_active() &&
      try_direct_fn(pack.device_base(), pack.host_base(), pack.total_bytes())) {
    return;
  }
#endif
  pack.upload(level, group);
  omp_fallback_fn();
}

// Device-callable atomic queue-compaction and 32-bit bitmask helpers.
ENZO_BEGIN_DECLARE_TARGET

// Target-safe atomic post-increment slot claim returning the unique 0-based index for
// two-pass or single-pass work-queue compaction across concurrent CPU or GPU threads.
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

// End device-callable queue-compaction and bitmask region.
ENZO_END_DECLARE_TARGET

// Segmented prefix-sum dispatch mapping each global work item `w` in `[0, total_work)` to
// `(seg_idx, w - prefix[seg_idx])` via `upper_bound_segment`. `d_prefix[0..n_seg]` must be
// device-resident when GPU offload is active; `KernelT` must be `TriviallyCopyable`.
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
    enzo::device_pool::sync_async_stream_if_dirty();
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
