/***********************************************************************
/
/  BATCHED GPU TWO-REGIME RATE/COOLING DRIVER
/
/  PURPOSE:
/    Compiles the batched GPU tile-offset solve_rate_cool driver in its
/    own translation unit so single-grid GPU, batched GPU, and host CPU
/    drivers compile concurrently across cores.
/
************************************************************************/

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "EnzoBatchExec.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoTarget.h"
#include "cooling/RateCoolDriverInternal.h"

namespace enzo::cooling {

using detail::rc_active_cell_coords;
using detail::rc_active_dims;
using detail::rc_ros_weighted_substeps;
using detail::rc_run_rate_cool_cell;
using detail::rc_run_rate_cool_rosenbrock_cell;
using detail::RosBatchCellRef;
using detail::RosCellRunResult;
using detail::select_cloudy_9species_rank_batch;

namespace {

struct StiffBatchWorkItem {
  std::int32_t item_idx;
  StiffCellWorkItem st;
};

// Launches the batched two-regime GPU solve_rate_cool kernels for one VRAM
// chunk of grids using 128-cell tiles (kTile = 128) and Cloudy specialization
// kSpecCloudyRank in {0, 3, 4, 5}. Regime 1 runs up to kFastMaxIters = 16
// subcycles across all tiled active cells, atomically compacts unconverged
// items into d_queue, and records warp-max Regime 1 iterations in d_wsub.
// After downloading n_stiff, Regime 2 launches only when n_stiff > 0 with
// 32-thread warp padding (ns_padded) to finish subcycles [17, kMaxSubcycleIters]
// and accumulate warp-max excess iterations into d_wsub.
template <int kSpecCloudyRank>
[[gnu::noinline]] void dispatch_rate_cool_batch_regimes(
    const RateCoolTableView *d_tv, const RateCoolBatchItem *d_items, const CloudyGridCache *d_gc,
    bool gc_uniform, const std::int32_t *d_toffs, std::size_t chunk_n, std::int32_t ntiles,
    StiffBatchWorkItem *d_queue, std::int32_t *d_stiff_cnt, std::uint32_t *d_wsub,
    enzo::staging::StagingPack &meta_pack, const enzo::staging::Slice<std::int32_t> &sl_cnt,
    int chem_solver, int n_sw, [[maybe_unused]] int launch_nth_stiff = 128) {
  constexpr std::int32_t kTile = 128;

  /* Pure Rosenbrock mode: skip BDF Regime 1 & stiff queue completely. */
  if (chem_solver == kChemSolverRosenbrock) {
    enzo::batch::for_each_tile_offsets_batch<kTile, kTile, 128>(
        d_toffs, chunk_n, ntiles,
        [d_tv, d_items, d_gc, gc_uniform, d_wsub](std::int32_t li, std::int32_t aidx_i32)
#if defined(__clang__)
            __attribute__((always_inline)) noexcept
#elif defined(__GNUC__)
            noexcept __attribute__((always_inline))
#else
            noexcept
#endif
        {
          const RateCoolBatchItem &it = d_items[li];
          const RateCoolParams &dp = it.params;
          const CloudyGridCache *gc_ptr =
              (d_gc != nullptr) ? (gc_uniform ? &d_gc[0] : &d_gc[li]) : nullptr;
          int ax = 0, ay = 0, az = 0;
          const std::size_t n_act = rc_active_dims(dp, ax, ay, az);
          std::uint32_t lane_iters = 0u;
          if (aidx_i32 >= 0 && static_cast<std::size_t>(aidx_i32) < n_act) {
            StiffCellWorkItem st{};
            st.cell = rc_active_cell_coords(static_cast<std::size_t>(aidx_i32), dp, ax, ay, st.ix,
                                            st.iy, st.iz);
            const RosCellRunResult res = rc_run_rate_cool_rosenbrock_cell<kSpecCloudyRank>(
                *d_tv, dp, it.fidx, it.bslab, it.fstride, st, gc_ptr);
            lane_iters = rc_ros_weighted_substeps(dp, res);
          }
          if (d_wsub != nullptr) {
            rc_accumulate_tile_warp_max_iters(d_wsub, li, lane_iters);
          }
        });
    return;
  }

  // Compact stiff cells after 4 subcycles instead of 16 so 31 converged threads in a warp
  // do not stall for 12 idle Cloudy/BDF iterations waiting on 1 moderately stiff cell;
  // unconverged cells resume bit-identically in compacted Regime 2.
  constexpr int kBatchFastMaxIters = 4;
  const bool hybrid_mode = (chem_solver == kChemSolverHybrid);
  const int r1_end = hybrid_mode ? enzo::min(kBatchFastMaxIters, n_sw) : kBatchFastMaxIters;
  /* Regime 1: fast BDF subcycles over all tiled active cells;
     thread_limit(384) caps REG <= 168 for 3 blocks/SM (+50% occupancy on Hopper). */
  enzo::batch::for_each_tile_offsets_batch<kTile, kTile, 384>(
      d_toffs, chunk_n, ntiles,
      [d_tv, d_items, d_gc, gc_uniform, d_queue, d_stiff_cnt, d_wsub, r1_end, hybrid_mode](
          std::int32_t li, std::int32_t aidx_i32)
#if defined(__clang__)
          __attribute__((always_inline)) noexcept
#elif defined(__GNUC__)
          noexcept __attribute__((always_inline))
#else
          noexcept
#endif
      {
        const RateCoolBatchItem &it = d_items[li];
        const RateCoolParams &dp = it.params;
        const CloudyGridCache *gc_ptr =
            (d_gc != nullptr) ? (gc_uniform ? &d_gc[0] : &d_gc[li]) : nullptr;
        int ax = 0, ay = 0, az = 0;
        const std::size_t n_act = rc_active_dims(dp, ax, ay, az);
        std::uint32_t lane_iters = 0u;
        if (aidx_i32 >= 0 && static_cast<std::size_t>(aidx_i32) < n_act) {
          StiffCellWorkItem st{};
          st.cell = rc_active_cell_coords(static_cast<std::size_t>(aidx_i32), dp, ax, ay, st.ix,
                                          st.iy, st.iz);
          const bool conv = rc_run_rate_cool_cell<kSpecCloudyRank>(
              *d_tv, dp, it.fidx, it.bslab, it.fstride, st, true, 1, r1_end, gc_ptr, !hybrid_mode);
          lane_iters = static_cast<std::uint32_t>((st.iter > 0) ? st.iter : 1);
          if (!conv) {
            const std::int32_t slot = enzo::batch::atomic_claim_slot(d_stiff_cnt);
            d_queue[slot].item_idx = li;
            d_queue[slot].st = st;
          }
        }
        if (d_wsub != nullptr) {
          rc_accumulate_tile_warp_max_iters(d_wsub, li, lane_iters);
        }
      });

  const std::int32_t n_stiff =
      meta_pack.download_scalar(sl_cnt, 0, enzo::target::FieldGroupIndex::kCount);

  /* Regime 2: compacted pure-SPMD over ONLY stiff cells across all batched grids */
  if (n_stiff > 0) {
    const std::size_t ns = static_cast<std::size_t>(n_stiff);
    const std::size_t ns_padded = ((ns + 31u) / 32u) * 32u;
    [[maybe_unused]] const int n_teams_stiff = static_cast<int>((ns_padded + 127u) / 128u);
    if (!hybrid_mode) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for num_teams(n_teams_stiff) \
    num_threads(launch_nth_stiff) thread_limit(384)                       \
    is_device_ptr(d_tv, d_items, d_gc, d_queue, d_wsub) firstprivate(gc_uniform, r1_end)
#endif
      for (std::size_t sidx = 0; sidx < ns_padded; ++sidx) {
        std::int32_t li = -1;
        std::uint32_t extra_iters = 0u;
        if (sidx < ns) {
          li = d_queue[sidx].item_idx;
          const RateCoolBatchItem &it = d_items[li];
          const CloudyGridCache *gc_ptr =
              (d_gc != nullptr) ? (gc_uniform ? &d_gc[0] : &d_gc[li]) : nullptr;
          StiffCellWorkItem st = d_queue[sidx].st;
          rc_run_rate_cool_cell<kSpecCloudyRank>(*d_tv, it.params, it.fidx, it.bslab, it.fstride,
                                                 st, false, r1_end + 1, kMaxSubcycleIters, gc_ptr);
          if (st.iter > r1_end) {
            extra_iters = static_cast<std::uint32_t>(st.iter - r1_end);
          }
        }
        if (d_wsub != nullptr) {
          rc_accumulate_stiff_warp_max_iters(d_wsub, li, extra_iters);
        }
      }
    } else if (n_sw <= r1_end) {
      /* Regime 1 already reached n_sw: launch dedicated Rosenbrock kernel over d_queue[0..ns). */
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for num_teams(n_teams_stiff) \
    num_threads(launch_nth_stiff) thread_limit(128)                       \
    is_device_ptr(d_tv, d_items, d_gc, d_queue, d_wsub) firstprivate(gc_uniform)
#endif
      for (std::size_t sidx = 0; sidx < ns_padded; ++sidx) {
        std::int32_t li = -1;
        std::uint32_t extra_iters = 0u;
        if (sidx < ns) {
          li = d_queue[sidx].item_idx;
          const RateCoolBatchItem &it = d_items[li];
          const CloudyGridCache *gc_ptr =
              (d_gc != nullptr) ? (gc_uniform ? &d_gc[0] : &d_gc[li]) : nullptr;
          StiffCellWorkItem st{};
          st.cell = d_queue[sidx].st.cell;
          st.ix = d_queue[sidx].st.ix;
          st.iy = d_queue[sidx].st.iy;
          st.iz = d_queue[sidx].st.iz;
          const RosCellRunResult res = rc_run_rate_cool_rosenbrock_cell<kSpecCloudyRank>(
              *d_tv, it.params, it.fidx, it.bslab, it.fstride, st, gc_ptr, true);
          extra_iters = rc_ros_weighted_substeps(it.params, res);
        }
        if (d_wsub != nullptr) {
          rc_accumulate_stiff_warp_max_iters(d_wsub, li, extra_iters);
        }
      }
    } else {
      /* Regime 2a: BDF tail (r1_end+1..n_sw) without Rosenbrock local arrays, compacting
         only truly stiff cells (> n_sw) into lightweight d_ros_q[0..n_ros). */
      const std::size_t rq_bytes = ns * sizeof(RosBatchCellRef);
      RosBatchCellRef *d_ros_q =
          static_cast<RosBatchCellRef *>(enzo::device_pool::alloc_device_slab(rq_bytes));
      std::int32_t *d_ros_cnt =
          static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(sizeof(std::int32_t)));
      const std::int32_t zero_i32 = 0;
      enzo::device_pool::memcpy_h2d(d_ros_cnt, &zero_i32, sizeof(std::int32_t), 0,
                                    enzo::target::FieldGroupIndex::kCount);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for num_teams(n_teams_stiff)   \
    num_threads(launch_nth_stiff) thread_limit(384)                         \
    is_device_ptr(d_tv, d_items, d_gc, d_queue, d_ros_q, d_ros_cnt, d_wsub) \
    firstprivate(gc_uniform, r1_end, n_sw)
#endif
      for (std::size_t sidx = 0; sidx < ns_padded; ++sidx) {
        std::int32_t li = -1;
        std::uint32_t extra_iters = 0u;
        if (sidx < ns) {
          li = d_queue[sidx].item_idx;
          const RateCoolBatchItem &it = d_items[li];
          const CloudyGridCache *gc_ptr =
              (d_gc != nullptr) ? (gc_uniform ? &d_gc[0] : &d_gc[li]) : nullptr;
          StiffCellWorkItem st = d_queue[sidx].st;
          const bool conv = rc_run_rate_cool_cell<kSpecCloudyRank>(*d_tv, it.params, it.fidx,
                                                                   it.bslab, it.fstride, st, false,
                                                                   r1_end + 1, n_sw, gc_ptr, false);
          if (st.iter > r1_end) {
            extra_iters = static_cast<std::uint32_t>(st.iter - r1_end);
          }
          if (!conv) {
            const std::int32_t slot = enzo::batch::atomic_claim_slot(d_ros_cnt);
            d_ros_q[slot] = RosBatchCellRef{li, st.cell, st.ix, st.iy, st.iz};
          }
        }
        if (d_wsub != nullptr) {
          rc_accumulate_stiff_warp_max_iters(d_wsub, li, extra_iters);
        }
      }

      /* Regime 2b: download compacted count and launch 32-lane warp-padded Rosenbrock kernel
         over d_ros_q[0..nr), accumulating RHS-weighted ROS2 cost into d_wsub. */
      std::int32_t n_ros = 0;
      enzo::device_pool::memcpy_d2h(&n_ros, d_ros_cnt, sizeof(std::int32_t), 0,
                                    enzo::target::FieldGroupIndex::kCount);
      if (n_ros > 0) {
        const std::size_t nr = static_cast<std::size_t>(n_ros);
        const std::size_t nr_padded = ((nr + 31u) / 32u) * 32u;
        [[maybe_unused]] const int n_teams_ros = static_cast<int>((nr_padded + 127u) / 128u);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for num_teams(n_teams_ros) \
    num_threads(launch_nth_stiff) thread_limit(128)                     \
    is_device_ptr(d_tv, d_items, d_gc, d_ros_q, d_wsub) firstprivate(gc_uniform)
#endif
        for (std::size_t ridx = 0; ridx < nr_padded; ++ridx) {
          std::int32_t li = -1;
          std::uint32_t ros_iters = 0u;
          if (ridx < nr) {
            li = d_ros_q[ridx].item_idx;
            const RateCoolBatchItem &it = d_items[li];
            const CloudyGridCache *gc_ptr =
                (d_gc != nullptr) ? (gc_uniform ? &d_gc[0] : &d_gc[li]) : nullptr;
            StiffCellWorkItem st{};
            st.cell = d_ros_q[ridx].cell;
            st.ix = d_ros_q[ridx].ix;
            st.iy = d_ros_q[ridx].iy;
            st.iz = d_ros_q[ridx].iz;
            const RosCellRunResult res = rc_run_rate_cool_rosenbrock_cell<kSpecCloudyRank>(
                *d_tv, it.params, it.fidx, it.bslab, it.fstride, st, gc_ptr, true);
            ros_iters = rc_ros_weighted_substeps(it.params, res);
          }
          if (d_wsub != nullptr) {
            rc_accumulate_stiff_warp_max_iters(d_wsub, li, ros_iters);
          }
        }
      }
      enzo::device_pool::free_device_slab(d_ros_cnt, sizeof(std::int32_t));
      enzo::device_pool::free_device_slab(d_ros_q, rq_bytes);
    }
  }
}

}  // namespace

// Batches solve_rate_cool across n_items grids for CPU or GPU execution.
// On CPU, loops sequentially over run_solve_rate_cool(on_device = false); on
// GPU, processes grids in VRAM-bounded chunks so each chunk's pooled
// StiffBatchWorkItem queue stays within 1/8 of free VRAM (or 1/10 of total
// VRAM when free_vram == 0), clamped to [65536, 4194304] active cells.
//
// Algorithm steps:
//   Step 1: Compute VRAM-bounded max_chunk_active and greedily pack grids
//           into the current chunk [start_item, end_item).
//   Step 2: Build 128-cell tile-offset table (h_toffs) over chunk grids.
//   Step 3: Stage view, batch descriptors, tile offsets, atomic counter, and
//           warp substep array in one StagingPack H2D upload; allocate d_queue.
//   Step 4: Select shared Cloudy 9-species rank (0 if heterogeneous) and
//           invoke dispatch_rate_cool_batch_regimes<rank>.
//   Step 5: Download optional warp_substeps_out slice and free d_queue.
//
// Residency / invariants: all item bslab pointers must be device-resident
// when on_device is true. Optionally populates warp_substeps_out (zeroed on
// entry) with per-grid warp-max substep telemetry. Returns SUCCESS on GPU or
// propagates FAIL from CPU fallback.
int run_solve_rate_cool_batch(const RateCoolBatchItem *items, std::size_t n_items, bool on_device,
                              std::uint32_t *warp_substeps_out) {
  if (n_items == 0 || items == nullptr)
    return SUCCESS;

  if (warp_substeps_out != nullptr) {
    std::fill_n(warp_substeps_out, n_items, 0u);
  }

  if (!on_device) {
    const RateCoolTableView tv = get_table_view(false);
    detail::run_solve_rate_cool_batch_cpu_dispatch(tv, items, n_items);
    return SUCCESS;
  }

  const RateCoolTableView tv = get_table_view(true);
  const RateCoolTableView tv_host = get_table_view(false);
  static thread_local std::vector<CloudyGridCache> h_gc;

  // Step 1: Bound chunk active-cell budget from VRAM (at most 1/8 free or 1/10
  // total when free_vram == 0, clamped to [65536, 33554432] cells) so the pooled
  // stiff-cell queue stays safe on small-VRAM GPUs while minimizing chunk launches
  // and D2H stiff-count stalls on high-VRAM GPUs (e.g., H200 141 GiB).
  constexpr std::size_t kMinChunkActive = 65536;
  constexpr std::size_t kMaxChunkActiveCap = 33554432;
  std::size_t max_chunk_active = kMaxChunkActiveCap;
  std::size_t free_vram = 0;
  std::size_t total_vram = 0;
  if (enzo::device_pool::query_vram_info_cached(0, &free_vram, &total_vram) &&
      (free_vram > 0 || total_vram > 0)) {
    const std::size_t budget_bytes = (free_vram > 0) ? (free_vram / 8u) : (total_vram / 10u);
    const std::size_t by_vram = budget_bytes / sizeof(StiffBatchWorkItem);
    max_chunk_active = enzo::min(kMaxChunkActiveCap, enzo::max(kMinChunkActive, by_vram));
  }
  constexpr std::int32_t kTile = 128;

  // Greedily pack consecutive grids until adding one exceeds max_chunk_active.
  std::size_t start_item = 0;
  while (start_item < n_items) {
    std::size_t end_item = start_item;
    std::size_t chunk_active = 0;
    while (end_item < n_items) {
      const RateCoolParams &p = items[end_item].params;
      const int ax = p.end[0] - p.start[0] + 1;
      const int ay = p.end[1] - p.start[1] + 1;
      const int az = p.end[2] - p.start[2] + 1;
      const std::size_t na = (ax > 0 && ay > 0 && az > 0)
                                 ? (static_cast<std::size_t>(ax) * static_cast<std::size_t>(ay) *
                                    static_cast<std::size_t>(az))
                                 : 0;
      if (end_item > start_item &&
          (chunk_active + na > max_chunk_active ||
           p.chem_solver != items[start_item].params.chem_solver ||
           p.rosenbrock_switch_iters != items[start_item].params.rosenbrock_switch_iters))
        break;
      chunk_active += na;
      end_item++;
    }

    const std::size_t chunk_n = end_item - start_item;
    if (chunk_active == 0) {
      start_item = end_item;
      continue;
    }

    // Step 2: Build 128-cell tile-offset map for uniform GPU tile dispatch.
    const std::vector<std::int32_t> h_toffs = enzo::batch::build_tile_offsets(
        chunk_n,
        [&](std::size_t li) -> std::int32_t {
          const RateCoolParams &p = items[start_item + li].params;
          const int ax = p.end[0] - p.start[0] + 1;
          const int ay = p.end[1] - p.start[1] + 1;
          const int az = p.end[2] - p.start[2] + 1;
          if (ax <= 0 || ay <= 0 || az <= 0) {
            return 0;
          }
          return static_cast<std::int32_t>(ax) * static_cast<std::int32_t>(ay) *
                 static_cast<std::int32_t>(az);
        },
        kTile);
    const std::int32_t ntiles = h_toffs.back();
    if (ntiles <= 0) {
      start_item = end_item;
      continue;
    }

    // Precompute grid-constant Cloudy table quantities once per unique (imcool, comp2, tiny_val,
    // zr); when all grids in the chunk share one CloudyGridCache (standard on AMR levels & RT),
    // stage only 1 scalar entry instead of chunk_n copies.
    bool gc_uniform = true;
    const RateCoolParams &p0 = items[start_item].params;
    const CloudyGridCache gc0 = rc_init_cloudy_grid_cache(tv_host, p0);
    for (std::size_t li = 1; li < chunk_n; ++li) {
      const RateCoolParams &p = items[start_item + li].params;
      if (p.imcool != p0.imcool || p.comp2 != p0.comp2 || p.tiny_val != p0.tiny_val ||
          p.zr != p0.zr) {
        gc_uniform = false;
        break;
      }
    }
    if (!gc_uniform) {
      h_gc.resize(chunk_n);
      h_gc[0] = gc0;
      int prev_imcool = p0.imcool;
      Real prev_comp2 = p0.comp2;
      Real prev_tiny = p0.tiny_val;
      Real prev_zr = p0.zr;
      CloudyGridCache prev_gc = gc0;
      for (std::size_t li = 1; li < chunk_n; ++li) {
        const RateCoolParams &p = items[start_item + li].params;
        if (p.imcool == prev_imcool && p.comp2 == prev_comp2 && p.tiny_val == prev_tiny &&
            p.zr == prev_zr) {
          h_gc[li] = prev_gc;
        } else {
          prev_gc = rc_init_cloudy_grid_cache(tv_host, p);
          prev_imcool = p.imcool;
          prev_comp2 = p.comp2;
          prev_tiny = p.tiny_val;
          prev_zr = p.zr;
          h_gc[li] = prev_gc;
        }
      }
    }

    // Step 3: Upload chunk metadata via one StagingPack (reusing persistent cached d_tv_dev
    // and skipping sl_wsub allocation/H2D when warp_substeps_out is null).
    const RateCoolTableView *d_tv_cached = detail::get_cached_device_table_view_ptr();
    enzo::staging::StagingPack meta_pack;
    enzo::staging::Slice<RateCoolTableView> sl_tv{};
    if (d_tv_cached == nullptr) {
      sl_tv = meta_pack.reserve<RateCoolTableView>(1);
    }
    const auto sl_items = meta_pack.reserve<RateCoolBatchItem>(chunk_n);
    const auto sl_gc = meta_pack.reserve<CloudyGridCache>(gc_uniform ? std::size_t(1) : chunk_n);
    const auto sl_toffs = meta_pack.reserve(h_toffs);
    const auto sl_cnt = meta_pack.reserve<std::int32_t>(1);
    enzo::staging::Slice<std::uint32_t> sl_wsub{};
    if (warp_substeps_out != nullptr) {
      sl_wsub = meta_pack.reserve<std::uint32_t>(chunk_n);
    }
    meta_pack.allocate();
    if (d_tv_cached == nullptr) {
      meta_pack.copy_in_scalar(sl_tv, tv);
    }
    meta_pack.copy_in(sl_items, items + start_item, chunk_n);
    if (gc_uniform) {
      meta_pack.copy_in_scalar(sl_gc, gc0);
    } else {
      meta_pack.copy_in(sl_gc, h_gc);
    }
    meta_pack.copy_in(sl_toffs, h_toffs);
    meta_pack.zero_in(sl_cnt);
    if (warp_substeps_out != nullptr) {
      meta_pack.zero_in(sl_wsub);
    }
    meta_pack.upload(0, enzo::target::FieldGroupIndex::kCount);

    // Bind staged device pointers and allocate stiff queue only when BDF/Hybrid is active.
    const RateCoolTableView *d_tv =
        (d_tv_cached != nullptr) ? d_tv_cached : meta_pack.device_ptr(sl_tv);
    const RateCoolBatchItem *d_items = meta_pack.device_ptr(sl_items);
    const CloudyGridCache *d_gc = meta_pack.device_ptr(sl_gc);
    const std::int32_t *d_toffs = meta_pack.device_ptr(sl_toffs);
    std::int32_t *d_stiff_cnt = meta_pack.device_ptr(sl_cnt);
    std::uint32_t *d_wsub =
        (warp_substeps_out != nullptr) ? meta_pack.device_ptr(sl_wsub) : nullptr;

    const int chunk_chem_solver = p0.chem_solver;
    const int chunk_n_sw =
        (p0.rosenbrock_switch_iters > 0) ? p0.rosenbrock_switch_iters : kFastMaxIters;
    const std::size_t q_bytes = (chunk_chem_solver == kChemSolverRosenbrock)
                                    ? std::size_t(0)
                                    : (chunk_active * sizeof(StiffBatchWorkItem));
    StiffBatchWorkItem *d_queue =
        (q_bytes > 0)
            ? static_cast<StiffBatchWorkItem *>(enzo::device_pool::alloc_device_slab(q_bytes))
            : nullptr;

    // Step 4: Specialize Cloudy 9-species rank only when all chunk items match.
    const int cloudy_9species_rank =
        select_cloudy_9species_rank_batch(tv, items + start_item, chunk_n);

    switch (cloudy_9species_rank) {
      case 3:
        dispatch_rate_cool_batch_regimes<3>(d_tv, d_items, d_gc, gc_uniform, d_toffs, chunk_n,
                                            ntiles, d_queue, d_stiff_cnt, d_wsub, meta_pack, sl_cnt,
                                            chunk_chem_solver, chunk_n_sw);
        break;
      case 4:
        dispatch_rate_cool_batch_regimes<4>(d_tv, d_items, d_gc, gc_uniform, d_toffs, chunk_n,
                                            ntiles, d_queue, d_stiff_cnt, d_wsub, meta_pack, sl_cnt,
                                            chunk_chem_solver, chunk_n_sw);
        break;
      case 5:
        dispatch_rate_cool_batch_regimes<5>(d_tv, d_items, d_gc, gc_uniform, d_toffs, chunk_n,
                                            ntiles, d_queue, d_stiff_cnt, d_wsub, meta_pack, sl_cnt,
                                            chunk_chem_solver, chunk_n_sw);
        break;
      default:
        dispatch_rate_cool_batch_regimes<0>(d_tv, d_items, d_gc, gc_uniform, d_toffs, chunk_n,
                                            ntiles, d_queue, d_stiff_cnt, d_wsub, meta_pack, sl_cnt,
                                            chunk_chem_solver, chunk_n_sw);
        break;
    }

    // Step 5: Download optional per-grid warp-max substeps and free queue.
    if (warp_substeps_out != nullptr) {
      meta_pack.download_into(sl_wsub, warp_substeps_out + start_item, chunk_n, 0,
                              enzo::target::FieldGroupIndex::kCount);
    }

    if (d_queue != nullptr) {
      enzo::device_pool::free_device_slab(d_queue, q_bytes);
    }
    start_item = end_item;
  }

  return SUCCESS;
}

}  // namespace enzo::cooling
