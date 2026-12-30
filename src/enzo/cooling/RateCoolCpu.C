/***********************************************************************
/
/  HOST CPU OPENMP DRIVERS FOR SOLVE_RATE_COOL (SINGLE-GRID & BATCH)
/
/  PURPOSE:
/    Compiles the host-only Cloudy-rank-specialized OpenMP CPU loops for
/    solve_rate_cool in a separate translation unit (excluded from GPU
/    OpenMP offload targets) for faster parallel compilation.
/
************************************************************************/

#include <algorithm>
#include <cstddef>
#include <vector>

#include "EnzoOpenMP.h"
#include "cooling/RateCoolDriverInternal.h"

namespace enzo::cooling::detail {

namespace {

// Executes solve_rate_cool on CPU across all active cells partitioned into
// 64-cell segments with OpenMP dynamic(1) scheduling when not nested inside an
// outer parallel region. Specializes kSpecCloudyRank in {0, 3, 4, 5}, runs up
// to kMaxSubcycleIters per cell, and returns the count of cells exceeding
// kFastMaxIters (reduced cleanly across threads).
template <int kSpecCloudyRank>
int run_solve_rate_cool_cpu_ranked(const RateCoolTableView &tv, Real *bslab, std::size_t fstride,
                                   const RateCoolFieldIdx &fidx, const RateCoolParams &params,
                                   std::size_t n_active, int ax, int ay) {
#ifdef _OPENMP
  const int nt = enzo_omp::in_parallel() ? 1 : enzo_omp::inner_threads();
#endif
  constexpr std::size_t kSeg = 64;
  const std::size_t nsegs = (n_active + kSeg - 1) / kSeg;
  const CloudyGridCache grid_cloudy_cache = rc_init_cloudy_grid_cache(tv, params);
  const int chem_solver = params.chem_solver;
  const int n_sw =
      (params.rosenbrock_switch_iters > 0) ? params.rosenbrock_switch_iters : kFastMaxIters;
  const bool is_hybrid = (chem_solver == kChemSolverHybrid);
  const int max_bdf_iters = is_hybrid ? n_sw : kMaxSubcycleIters;
  int stiff_total = 0;
  // Dispatch 64-cell segments dynamically across OpenMP threads for selected solver mode.
#ifdef _OPENMP
#pragma omp parallel for if (nt > 1 && nsegs >= 4) num_threads(nt) schedule(dynamic, 1) \
    reduction(+ : stiff_total)
#endif
  for (std::size_t seg = 0; seg < nsegs; ++seg) {
    const std::size_t lo = seg * kSeg;
    const std::size_t hi = enzo::min(lo + kSeg, n_active);
    for (std::size_t aidx = lo; aidx < hi; ++aidx) {
      StiffCellWorkItem st{};
      st.cell = rc_active_cell_coords(aidx, params, ax, ay, st.ix, st.iy, st.iz);
      if (chem_solver == kChemSolverRosenbrock) {
        rc_run_rate_cool_rosenbrock_cell<kSpecCloudyRank>(tv, params, fidx, bslab, fstride, st,
                                                          &grid_cloudy_cache);
        if (st.iter > kFastMaxIters) {
          stiff_total += 1;
        }
      } else {
        const bool conv =
            rc_run_rate_cool_cell<kSpecCloudyRank>(tv, params, fidx, bslab, fstride, st, true, 1,
                                                   max_bdf_iters, &grid_cloudy_cache, !is_hybrid);
        if (is_hybrid) {
          if (!conv) {
            rc_run_rate_cool_rosenbrock_cell<kSpecCloudyRank>(tv, params, fidx, bslab, fstride, st,
                                                              &grid_cloudy_cache, true);
            stiff_total += 1;
          }
        } else if (st.iter > kFastMaxIters) {
          stiff_total += 1;
        }
      }
    }
  }
  return stiff_total;
}

// Executes solve_rate_cool on CPU across a multi-grid batch partitioned into
// 32-cell segments with ONE OpenMP dynamic(1) parallel region so stiff I-front
// or cooling-core grids never starve peer threads and CloudyGridCache / table
// setup is amortized across the entire batch.
template <int kSpecCloudyRank>
void run_solve_rate_cool_batch_cpu_ranked(const RateCoolTableView &tv,
                                          const RateCoolBatchItem *items, std::size_t n_items) {
  constexpr std::size_t kSeg = 32;
  std::vector<std::size_t> seg_offsets(n_items + 1, 0);
  std::vector<std::size_t> item_nact(n_items, 0);
  std::vector<int> item_ax(n_items, 0);
  std::vector<int> item_ay(n_items, 0);
  std::vector<CloudyGridCache> item_gc(n_items);

  bool have_gc = false;
  for (std::size_t i = 0; i < n_items; ++i) {
    int ax = 0, ay = 0, az = 0;
    const std::size_t na = rc_active_dims(items[i].params, ax, ay, az);
    item_nact[i] = na;
    item_ax[i] = ax;
    item_ay[i] = ay;
    seg_offsets[i + 1] = seg_offsets[i] + ((na + kSeg - 1) / kSeg);
    if (na > 0) {
      if (have_gc && items[i].params.imcool == items[i - 1].params.imcool &&
          items[i].params.comp2 == items[i - 1].params.comp2 &&
          items[i].params.zr == items[i - 1].params.zr) {
        item_gc[i] = item_gc[i - 1];
      } else {
        item_gc[i] = rc_init_cloudy_grid_cache(tv, items[i].params);
        have_gc = true;
      }
    } else {
      have_gc = false;
    }
  }
  // Dispatch 32-cell segments dynamically across OpenMP threads to balance stiff cells.
  const std::size_t total_segs = seg_offsets[n_items];
  if (total_segs == 0) {
    return;
  }
#ifdef _OPENMP
  const int nt = enzo_omp::in_parallel() ? 1 : enzo_omp::max_threads();
#pragma omp parallel for if (nt > 1 && total_segs >= 4) num_threads(nt) schedule(dynamic, 1)
#endif
  for (std::size_t seg = 0; seg < total_segs; ++seg) {
    const auto it_ub = std::upper_bound(seg_offsets.begin() + 1, seg_offsets.end(), seg);
    const std::size_t gi = static_cast<std::size_t>(it_ub - seg_offsets.begin() - 1);
    const std::size_t lseg = seg - seg_offsets[gi];
    const std::size_t lo = lseg * kSeg;
    const std::size_t hi = enzo::min(lo + kSeg, item_nact[gi]);
    const RateCoolBatchItem &item = items[gi];
    const int ax = item_ax[gi];
    const int ay = item_ay[gi];
    const CloudyGridCache *gc_ptr = &item_gc[gi];
    const int chem_solver = item.params.chem_solver;
    const int n_sw = (item.params.rosenbrock_switch_iters > 0) ? item.params.rosenbrock_switch_iters
                                                               : kFastMaxIters;
    const bool is_hybrid = (chem_solver == kChemSolverHybrid);
    const int max_bdf_iters = is_hybrid ? n_sw : kMaxSubcycleIters;
    for (std::size_t aidx = lo; aidx < hi; ++aidx) {
      StiffCellWorkItem st{};
      st.cell = rc_active_cell_coords(aidx, item.params, ax, ay, st.ix, st.iy, st.iz);
      if (chem_solver == kChemSolverRosenbrock) {
        rc_run_rate_cool_rosenbrock_cell<kSpecCloudyRank>(tv, item.params, item.fidx, item.bslab,
                                                          item.fstride, st, gc_ptr);
      } else {
        const bool conv = rc_run_rate_cool_cell<kSpecCloudyRank>(
            tv, item.params, item.fidx, item.bslab, item.fstride, st, true, 1, max_bdf_iters,
            gc_ptr, !is_hybrid);
        if (is_hybrid && !conv) {
          rc_run_rate_cool_rosenbrock_cell<kSpecCloudyRank>(tv, item.params, item.fidx, item.bslab,
                                                            item.fstride, st, gc_ptr, true);
        }
      }
    }
  }
}

}  // namespace

int run_solve_rate_cool_cpu_dispatch(const RateCoolTableView &tv, Real *bslab, std::size_t fstride,
                                     const RateCoolFieldIdx &fidx, const RateCoolParams &params,
                                     std::size_t n_active, int ax, int ay) {
  const int cloudy_9species_rank = select_cloudy_9species_rank(tv, params);
  switch (cloudy_9species_rank) {
    case 3:
      return run_solve_rate_cool_cpu_ranked<3>(tv, bslab, fstride, fidx, params, n_active, ax, ay);
    case 4:
      return run_solve_rate_cool_cpu_ranked<4>(tv, bslab, fstride, fidx, params, n_active, ax, ay);
    case 5:
      return run_solve_rate_cool_cpu_ranked<5>(tv, bslab, fstride, fidx, params, n_active, ax, ay);
    default:
      return run_solve_rate_cool_cpu_ranked<0>(tv, bslab, fstride, fidx, params, n_active, ax, ay);
  }
}

void run_solve_rate_cool_batch_cpu_dispatch(const RateCoolTableView &tv,
                                            const RateCoolBatchItem *items, std::size_t n_items) {
  const int cloudy_9species_rank = select_cloudy_9species_rank_batch(tv, items, n_items);
  switch (cloudy_9species_rank) {
    case 3:
      run_solve_rate_cool_batch_cpu_ranked<3>(tv, items, n_items);
      break;
    case 4:
      run_solve_rate_cool_batch_cpu_ranked<4>(tv, items, n_items);
      break;
    case 5:
      run_solve_rate_cool_batch_cpu_ranked<5>(tv, items, n_items);
      break;
    default:
      run_solve_rate_cool_batch_cpu_ranked<0>(tv, items, n_items);
      break;
  }
}

}  // namespace enzo::cooling::detail

#if !defined(ENZO_OMP_OFFLOAD)
namespace enzo::cooling {
template bool rc_rosenbrock_solve_cell<6, true, 0>(const RateCoolTableView &,
                                                   const RateCoolParams &, StiffCellWorkItem &,
                                                   Real, Real, Real, Real, Real, Real, double, Real,
                                                   Real, const CloudyGridCache *, Real) noexcept;
template bool rc_rosenbrock_solve_cell<9, true, 0>(const RateCoolTableView &,
                                                   const RateCoolParams &, StiffCellWorkItem &,
                                                   Real, Real, Real, Real, Real, Real, double, Real,
                                                   Real, const CloudyGridCache *, Real) noexcept;
template bool rc_rosenbrock_solve_cell<12, true, 0>(const RateCoolTableView &,
                                                    const RateCoolParams &, StiffCellWorkItem &,
                                                    Real, Real, Real, Real, Real, Real, double,
                                                    Real, Real, const CloudyGridCache *,
                                                    Real) noexcept;
template bool rc_rosenbrock_solve_cell<9, true, 3>(const RateCoolTableView &,
                                                   const RateCoolParams &, StiffCellWorkItem &,
                                                   Real, Real, Real, Real, Real, Real, double, Real,
                                                   Real, const CloudyGridCache *, Real) noexcept;
template bool rc_rosenbrock_solve_cell<9, true, 4>(const RateCoolTableView &,
                                                   const RateCoolParams &, StiffCellWorkItem &,
                                                   Real, Real, Real, Real, Real, Real, double, Real,
                                                   Real, const CloudyGridCache *, Real) noexcept;
template bool rc_rosenbrock_solve_cell<9, true, 5>(const RateCoolTableView &,
                                                   const RateCoolParams &, StiffCellWorkItem &,
                                                   Real, Real, Real, Real, Real, Real, double, Real,
                                                   Real, const CloudyGridCache *, Real) noexcept;
template bool rc_rosenbrock_solve_cell<6, false, 0>(const RateCoolTableView &,
                                                    const RateCoolParams &, StiffCellWorkItem &,
                                                    Real, Real, Real, Real, Real, Real, double,
                                                    Real, Real, const CloudyGridCache *,
                                                    Real) noexcept;
template bool rc_rosenbrock_solve_cell<9, false, 0>(const RateCoolTableView &,
                                                    const RateCoolParams &, StiffCellWorkItem &,
                                                    Real, Real, Real, Real, Real, Real, double,
                                                    Real, Real, const CloudyGridCache *,
                                                    Real) noexcept;
template bool rc_rosenbrock_solve_cell<12, false, 0>(const RateCoolTableView &,
                                                     const RateCoolParams &, StiffCellWorkItem &,
                                                     Real, Real, Real, Real, Real, Real, double,
                                                     Real, Real, const CloudyGridCache *,
                                                     Real) noexcept;
template bool rc_run_rate_cool_cell<0>(const RateCoolTableView &, const RateCoolParams &,
                                       const RateCoolFieldIdx &, Real *, std::size_t,
                                       StiffCellWorkItem &, bool, int, int, const CloudyGridCache *,
                                       bool) noexcept;
template bool rc_run_rate_cool_cell<3>(const RateCoolTableView &, const RateCoolParams &,
                                       const RateCoolFieldIdx &, Real *, std::size_t,
                                       StiffCellWorkItem &, bool, int, int, const CloudyGridCache *,
                                       bool) noexcept;
template bool rc_run_rate_cool_cell<4>(const RateCoolTableView &, const RateCoolParams &,
                                       const RateCoolFieldIdx &, Real *, std::size_t,
                                       StiffCellWorkItem &, bool, int, int, const CloudyGridCache *,
                                       bool) noexcept;
template bool rc_run_rate_cool_cell<5>(const RateCoolTableView &, const RateCoolParams &,
                                       const RateCoolFieldIdx &, Real *, std::size_t,
                                       StiffCellWorkItem &, bool, int, int, const CloudyGridCache *,
                                       bool) noexcept;
namespace detail {
template RosCellRunResult rc_run_rate_cool_rosenbrock_cell<0>(
    const RateCoolTableView &, const RateCoolParams &, const RateCoolFieldIdx &, Real *,
    std::size_t, StiffCellWorkItem &, const CloudyGridCache *, bool) noexcept;
template RosCellRunResult rc_run_rate_cool_rosenbrock_cell<3>(
    const RateCoolTableView &, const RateCoolParams &, const RateCoolFieldIdx &, Real *,
    std::size_t, StiffCellWorkItem &, const CloudyGridCache *, bool) noexcept;
template RosCellRunResult rc_run_rate_cool_rosenbrock_cell<4>(
    const RateCoolTableView &, const RateCoolParams &, const RateCoolFieldIdx &, Real *,
    std::size_t, StiffCellWorkItem &, const CloudyGridCache *, bool) noexcept;
template RosCellRunResult rc_run_rate_cool_rosenbrock_cell<5>(
    const RateCoolTableView &, const RateCoolParams &, const RateCoolFieldIdx &, Real *,
    std::size_t, StiffCellWorkItem &, const CloudyGridCache *, bool) noexcept;
}  // namespace detail
}  // namespace enzo::cooling
#endif
