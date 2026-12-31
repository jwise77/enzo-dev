/***********************************************************************
/
/  INTERNAL SHARED CELL RUNNERS FOR RATE/COOLING CPU & GPU DRIVERS
/
/  PURPOSE:
/    Private header shared only by RateCoolDeviceTables.C, RateCoolCpu.C,
/    and RateCoolBatchDevice.C so CPU-only loops, single-grid GPU regimes,
/    and batched GPU regimes compile in parallel across separate TUs.
/
************************************************************************/

#ifndef ENZO_RATE_COOL_DRIVER_INTERNAL_H_
#define ENZO_RATE_COOL_DRIVER_INTERNAL_H_

#include <cmath>
#include <cstddef>
#include <cstdint>

#include "EnzoTarget.h"
#include "cooling/CoupledDust.h"
#include "cooling/PhotoelectricHeating.h"
#include "cooling/RateCoolKernels.h"
#include "cooling/RosenbrockSolver.h"
#include "macros_and_parameters.h"
#include "typedefs.h"

namespace enzo::cooling::detail {

ENZO_BEGIN_DECLARE_TARGET

struct RateCoolDeviceArgs {
  RateCoolTableView tv;
  RateCoolParams params;
  RateCoolFieldIdx fidx;
};

struct RosCellRef {
  std::size_t cell = 0;
  int ix = 0;
  int iy = 0;
  int iz = 0;
};

struct RosBatchCellRef {
  std::int32_t item_idx = 0;
  std::size_t cell = 0;
  int ix = 0;
  int iy = 0;
  int iz = 0;
};

/* Per-cell iteration breakdown returned by value from Rosenbrock cell runners so
   LoadBalancing == 5 telemetry weights ROS2 substeps separately from BDF fallback tail
   iterations without pointer escapes on NVPTX. */
struct RosCellRunResult {
  bool converged = false;
  int ros_iters = 0;
  int bdf_iters = 0;
};

// Returns true iff all active species densities in st (for p.ispecies in 1..3)
// are finite and non-negative, guarding partial Rosenbrock -> BDF handoffs.
inline bool rc_species_state_finite(const RateCoolParams &p, const StiffCellWorkItem &st) noexcept {
  const auto ok_species = [](Real v) noexcept {
    const double dv = static_cast<double>(v);
    return std::isfinite(dv) && dv >= 0.0;
  };
  bool ok = ok_species(st.de) && ok_species(st.HI) && ok_species(st.HII) && ok_species(st.HeI) &&
            ok_species(st.HeII) && ok_species(st.HeIII);
  if (p.ispecies > 1) {
    ok = ok && ok_species(st.HM) && ok_species(st.H2I) && ok_species(st.H2II);
  }
  if (p.ispecies > 2) {
    ok = ok && ok_species(st.DI) && ok_species(st.DII) && ok_species(st.HDI);
  }
  return ok;
}

// Scales Rosenbrock substeps by per-substep RHS evaluation cost (kM + 2 = 3*ispecies + 6)
// while adding any unweighted BDF fallback tail iterations for LoadBalancing == 5 telemetry.
inline std::uint32_t rc_ros_weighted_substeps(const RateCoolParams &p,
                                              const RosCellRunResult &res) noexcept {
  const std::uint32_t ros_weight = static_cast<std::uint32_t>(3 * p.ispecies + 6);
  const std::uint32_t weighted =
      static_cast<std::uint32_t>((res.ros_iters > 0) ? res.ros_iters : 0) * ros_weight +
      static_cast<std::uint32_t>((res.bdf_iters > 0) ? res.bdf_iters : 0);
  return (weighted > 0u) ? weighted : 1u;
}

// Solves one cell of solve_rate_cool from its clean initial bslab state using the
// Jacobian-based L-stable Rosenbrock-23 (ROS2) solver over full p.dt, falling back
// cleanly to BDF if ROS2 exhausts rosenbrock_max_subcycles or produces invalid state.
// Marked ENZO_NOINLINE so hybrid CPU fast paths keep minimal register pressure.
template <int kSpecCloudyRank = 0>
ENZO_NOINLINE
#if defined(ENZO_OMP_OFFLOAD)
    inline
#endif
    RosCellRunResult rc_run_rate_cool_rosenbrock_cell(const RateCoolTableView &tv,
                                                      const RateCoolParams &p,
                                                      const RateCoolFieldIdx &fidx, Real *bslab,
                                                      std::size_t fstride, StiffCellWorkItem &st,
                                                      const CloudyGridCache *gc = nullptr,
                                                      bool dust_pre_stepped = false) noexcept {
  static_assert(kSpecCloudyRank == 0 || (kSpecCloudyRank >= 3 && kSpecCloudyRank <= 5),
                "kSpecCloudyRank must be 0 (general) or 3, 4, 5");
  constexpr bool kCloudy9Species = (kSpecCloudyRank != 0);
  const RcCellRTInput rt = rc_load_rt_rates(bslab, fstride, fidx, p, st.cell, true);
  if (rt.skip) {
    return RosCellRunResult{true, 0, 0};
  }
  rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, true, st);
  const Real ke_spec =
      kCloudy9Species ? Real(0.0) : rc_compute_ke_spec(bslab, fstride, fidx, p.rank, st.cell);
  if constexpr (!kCloudy9Species) {
    if (p.dust_params.enabled != 0) {
      if (dust_pre_stepped) {
        rc_eval_dust_diagnostics_cell(bslab, fstride, fidx, p, st.cell, st.dust_nd_sigma_d,
                                      st.dust_d_to_g);
      } else {
        rc_step_coupled_dust_cell(bslab, fstride, fidx, p, st, ke_spec,
                                  Real(0.5) * p.dt * p.time_units_s, st.dust_nd_sigma_d,
                                  st.dust_d_to_g);
      }
    }
  }
  const Real dust_g0_cell =
      (!kCloudy9Species && p.dust_params.enabled != 0 && p.dust_params.couple_pe_heat != 0)
          ? rc_compute_dust_g0_cell(bslab, fstride, fidx, p, st.cell, st.dust_nd_sigma_d)
          : Real(0.0);
  const Real *d_arr = bslab + static_cast<std::size_t>(fidx.dens) * fstride;
  const Real k31_raw = (p.iradtrans == 0) ? p.k31 : (p.k31 + rt.kdissH2I);
  const Real divrho =
      (k31_raw > Real(0.0) &&
       (kCloudy9Species || (p.ispecies > 1 && (p.iradshield == 2 || p.iradshield == 3))))
          ? rc_sobolev_divrho(d_arr, p, st.ix, st.iy, st.iz, st.d)
          : p.tiny_val;

  const Real saved_nd_sigma_d = st.dust_nd_sigma_d;
  const Real saved_d_to_g = st.dust_d_to_g;
  const bool conv = rc_dispatch_rosenbrock_rate_cool<kSpecCloudyRank>(
      tv, p, st, ke_spec, rt.kphHI, rt.kphHeI, rt.kphHeII, rt.kdissH2I, rt.photogamma_hi,
      rt.edot_he, divrho, gc, dust_g0_cell);
  const int ros_iters = st.iter;
  int bdf_iters = 0;
  if (!conv) {
    const bool partial_ok =
        (st.ttot > Real(0.0)) && (st.ttot < p.dt) && std::isfinite(static_cast<double>(st.e)) &&
        std::isfinite(static_cast<double>(st.ge)) && rc_species_state_finite(p, st);
    if (!partial_ok) {
      rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, true, st);
      st.dust_nd_sigma_d = saved_nd_sigma_d;
      st.dust_d_to_g = saved_d_to_g;
    }
    rc_advance_rate_cool_cell<kSpecCloudyRank>(tv, p, st, ke_spec, rt.kphHI, rt.kphHeI, rt.kphHeII,
                                               rt.kdissH2I, rt.photogamma_hi, rt.edot_he, divrho, 1,
                                               kMaxSubcycleIters, gc, dust_g0_cell);
    bdf_iters = st.iter;
    st.iter = ros_iters + bdf_iters;
  }
  rc_make_consistent(p, st);
  rc_store_rate_cool_state(bslab, fstride, fidx, p, st);
  if constexpr (!kCloudy9Species) {
    if (p.dust_params.enabled != 0) {
      Real post_nd = Real(0.0);
      Real post_dg = Real(0.0);
      rc_step_coupled_dust_cell(bslab, fstride, fidx, p, st, ke_spec,
                                Real(0.5) * p.dt * p.time_units_s, post_nd, post_dg);
    }
  }
  return RosCellRunResult{conv, ros_iters, bdf_iters};
}

// Advances one cell of multi_cool (fixed species, energy-only update) over
// subcycles [iter_start, iter_end], loading optional RT photogamma and PE
// heating from bslab (stride fstride). Stores energy only on convergence or
// when iter_end reaches kMaxSubcycleIters. Device/host callable.
inline bool rc_run_multi_cool_cell(const RateCoolTableView &tv, const RateCoolParams &p,
                                   const RateCoolFieldIdx &fidx, Real *bslab, std::size_t fstride,
                                   StiffCellWorkItem &st, bool load_initial, int iter_start,
                                   int iter_end) noexcept {
  const Real photogamma_v = (p.iradtrans == 1 && fidx.photogamma >= 0)
                                ? rc_load_field(bslab, fstride, fidx.photogamma, st.cell)
                                : Real(0.0);
  const double edot_pe = rc_load_pe_edot(bslab, fstride, fidx, p, st.cell);
  if (load_initial) {
    rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, false, st);
  }
  const Real ke_spec = rc_compute_ke_spec(bslab, fstride, fidx, p.rank, st.cell);
  const bool conv =
      rc_advance_multi_cool_cell(tv, p, st, ke_spec, photogamma_v, edot_pe, iter_start, iter_end);
  if (conv || iter_end >= kMaxSubcycleIters) {
    rc_store_energy_only(bslab, fstride, fidx, p, st);
  }
  return conv;
}

// Advances one cell of equilibrium solve_cool over subcycles
// [iter_start, iter_end] using photoelectric heating from bslab (stride
// fstride). Stores energy only on convergence or at kMaxSubcycleIters.
inline bool rc_run_solve_cool_cell(const RateCoolTableView &tv, const RateCoolParams &p,
                                   const RateCoolFieldIdx &fidx, Real *bslab, std::size_t fstride,
                                   StiffCellWorkItem &st, bool load_initial, int iter_start,
                                   int iter_end) noexcept {
  if (load_initial) {
    rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, false, st);
  }
  const Real ke_spec = rc_compute_ke_spec(bslab, fstride, fidx, p.rank, st.cell);
  const Real edot_pe = static_cast<Real>(rc_load_pe_edot(bslab, fstride, fidx, p, st.cell));
  const bool conv = rc_advance_solve_cool_cell(tv, p, st, ke_spec, edot_pe, iter_start, iter_end);
  if (conv || iter_end >= kMaxSubcycleIters) {
    rc_store_energy_only(bslab, fstride, fidx, p, st);
  }
  return conv;
}

// Advances one cell of fixed-temperature solve_rate over subcycles
// [iter_start, iter_end] using host/device tgas_field and RT photo-rates
// (no heating). Finalizes and writes species at convergence or cap (unless
// store_on_fail is false to keep bslab pristine for Rosenbrock rollback).
inline bool rc_run_solve_rate_cell(const RateCoolTableView &tv, const RateCoolParams &p,
                                   const RateCoolFieldIdx &fidx, Real *bslab, std::size_t fstride,
                                   const Real *tgas_field, StiffCellWorkItem &st, bool load_initial,
                                   int iter_start, int iter_end,
                                   bool store_on_fail = true) noexcept {
  const RcCellRTInput rt = rc_load_rt_rates(bslab, fstride, fidx, p, st.cell, false);
  if (load_initial) {
    rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, false, st);
  }
  const bool conv = rc_advance_solve_rate_cell(tv, p, st, tgas_field[st.cell], rt.kphHI, rt.kphHeI,
                                               rt.kphHeII, rt.kdissH2I, iter_start, iter_end);
  if (conv || (store_on_fail && iter_end >= kMaxSubcycleIters)) {
    rc_finalize_solve_rate_cell(bslab, fstride, fidx, p, st);
  }
  return conv;
}

// Solves one cell of fixed-temperature solve_rate from its clean initial bslab state
// using the Jacobian-based L-stable Rosenbrock-23 (ROS2) solver over full p.dt, with
// defensive BDF fallback if ROS2 exhausts rosenbrock_max_subcycles.
ENZO_NOINLINE inline RosCellRunResult rc_run_solve_rate_rosenbrock_cell(
    const RateCoolTableView &tv, const RateCoolParams &p, const RateCoolFieldIdx &fidx, Real *bslab,
    std::size_t fstride, const Real *tgas_field, StiffCellWorkItem &st) noexcept {
  const RcCellRTInput rt = rc_load_rt_rates(bslab, fstride, fidx, p, st.cell, false);
  rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, false, st);
  const Real tgas_fixed = tgas_field[st.cell];
  const bool conv = rc_dispatch_rosenbrock_solve_rate(tv, p, st, tgas_fixed, rt.kphHI, rt.kphHeI,
                                                      rt.kphHeII, rt.kdissH2I);
  const int ros_iters = st.iter;
  int bdf_iters = 0;
  if (!conv) {
    const bool partial_ok =
        (st.ttot > Real(0.0)) && (st.ttot < p.dt) && rc_species_state_finite(p, st);
    if (!partial_ok) {
      rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, false, st);
    }
    rc_advance_solve_rate_cell(tv, p, st, tgas_fixed, rt.kphHI, rt.kphHeI, rt.kphHeII, rt.kdissH2I,
                               1, kMaxSubcycleIters);
    bdf_iters = st.iter;
    st.iter = ros_iters + bdf_iters;
  }
  rc_finalize_solve_rate_cell(bslab, fstride, fidx, p, st);
  return RosCellRunResult{conv, ros_iters, bdf_iters};
}

// Single-source BDF cell dispatcher shared by single-grid GPU solve_rate_cool and solve_rate.
template <bool kSolveRateOnly, int kSpecCloudyRank>
ENZO_RC_ALWAYS_INLINE bool rc_run_single_grid_bdf_cell(
    const RateCoolTableView &tv, const RateCoolParams &p, const RateCoolFieldIdx &fidx, Real *bslab,
    std::size_t fstride, [[maybe_unused]] const Real *tgas_field, StiffCellWorkItem &st,
    bool load_initial, int iter_start, int iter_end, bool store_on_fail) noexcept {
  if constexpr (kSolveRateOnly) {
    return rc_run_solve_rate_cell(tv, p, fidx, bslab, fstride, tgas_field, st, load_initial,
                                  iter_start, iter_end, store_on_fail);
  } else {
    return rc_run_rate_cool_cell<kSpecCloudyRank>(tv, p, fidx, bslab, fstride, st, load_initial,
                                                  iter_start, iter_end, nullptr, store_on_fail);
  }
}

// Single-source Rosenbrock-23 cell dispatcher shared by single-grid GPU solve_rate_cool and
// solve_rate so both paths share one queue-compaction implementation.
template <bool kSolveRateOnly, int kSpecCloudyRank>
ENZO_RC_ALWAYS_INLINE RosCellRunResult rc_run_single_grid_ros_cell(
    const RateCoolTableView &tv, const RateCoolParams &p, const RateCoolFieldIdx &fidx, Real *bslab,
    std::size_t fstride, [[maybe_unused]] const Real *tgas_field, StiffCellWorkItem &st,
    bool dust_pre_stepped = false) noexcept {
  if constexpr (kSolveRateOnly) {
    return rc_run_solve_rate_rosenbrock_cell(tv, p, fidx, bslab, fstride, tgas_field, st);
  } else {
    return rc_run_rate_cool_rosenbrock_cell<kSpecCloudyRank>(tv, p, fidx, bslab, fstride, st,
                                                             nullptr, dust_pre_stepped);
  }
}

ENZO_END_DECLARE_TARGET

#if !defined(ENZO_OMP_OFFLOAD)
extern template RosCellRunResult rc_run_rate_cool_rosenbrock_cell<0>(
    const RateCoolTableView &, const RateCoolParams &, const RateCoolFieldIdx &, Real *,
    std::size_t, StiffCellWorkItem &, const CloudyGridCache *, bool) noexcept;
extern template RosCellRunResult rc_run_rate_cool_rosenbrock_cell<3>(
    const RateCoolTableView &, const RateCoolParams &, const RateCoolFieldIdx &, Real *,
    std::size_t, StiffCellWorkItem &, const CloudyGridCache *, bool) noexcept;
extern template RosCellRunResult rc_run_rate_cool_rosenbrock_cell<4>(
    const RateCoolTableView &, const RateCoolParams &, const RateCoolFieldIdx &, Real *,
    std::size_t, StiffCellWorkItem &, const CloudyGridCache *, bool) noexcept;
extern template RosCellRunResult rc_run_rate_cool_rosenbrock_cell<5>(
    const RateCoolTableView &, const RateCoolParams &, const RateCoolFieldIdx &, Real *,
    std::size_t, StiffCellWorkItem &, const CloudyGridCache *, bool) noexcept;
#endif

inline bool is_cloudy_9species_eligible_params(const RateCoolParams &cp) noexcept {
  const bool rt_ok = (cp.iradtrans == 0) || (cp.iradtrans == 1 && cp.irt_honly == 0);
  return (cp.dust_params.enabled == 0 && cp.ispecies == 2 && cp.imcool == 3 && cp.imetal == 1 &&
          cp.idust == 0 && cp.idual == 1 && cp.imethod != static_cast<int>(Zeus_Hydro) &&
          cp.use_mhd == 0 && cp.iradtype != 8 && cp.iradshield == 2 && rt_ok && cp.ithreebody == 0);
}

inline int select_cloudy_9species_rank(const RateCoolTableView &tv,
                                       const RateCoolParams &cp) noexcept {
  if (tv.cl_cooling == nullptr || tv.cl_rank < 3 || tv.cl_rank > 5) {
    return 0;
  }
  return is_cloudy_9species_eligible_params(cp) ? tv.cl_rank : 0;
}

// Returns Cloudy rank (3, 4, or 5) only when the table is valid and every
// item in the batch satisfies is_cloudy_9species_eligible_params; else 0.
inline int select_cloudy_9species_rank_batch(const RateCoolTableView &tv,
                                             const RateCoolBatchItem *items,
                                             std::size_t n_items) noexcept {
  if (tv.cl_cooling == nullptr || tv.cl_rank < 3 || tv.cl_rank > 5 || n_items == 0) {
    return 0;
  }
  for (std::size_t li = 0; li < n_items; ++li) {
    if (!is_cloudy_9species_eligible_params(items[li].params)) {
      return 0;
    }
  }
  return tv.cl_rank;
}

const RateCoolTableView *get_cached_device_table_view_ptr() noexcept;

int run_solve_rate_cool_cpu_dispatch(const RateCoolTableView &tv, Real *bslab, std::size_t fstride,
                                     const RateCoolFieldIdx &fidx, const RateCoolParams &params,
                                     std::size_t n_active, int ax, int ay);

void run_solve_rate_cool_batch_cpu_dispatch(const RateCoolTableView &tv,
                                            const RateCoolBatchItem *items, std::size_t n_items);

}  // namespace enzo::cooling::detail

#if !defined(ENZO_OMP_OFFLOAD)
namespace enzo::cooling {
extern template bool rc_run_rate_cool_cell<0>(const RateCoolTableView &, const RateCoolParams &,
                                              const RateCoolFieldIdx &, Real *, std::size_t,
                                              StiffCellWorkItem &, bool, int, int,
                                              const CloudyGridCache *, bool) noexcept;
extern template bool rc_run_rate_cool_cell<3>(const RateCoolTableView &, const RateCoolParams &,
                                              const RateCoolFieldIdx &, Real *, std::size_t,
                                              StiffCellWorkItem &, bool, int, int,
                                              const CloudyGridCache *, bool) noexcept;
extern template bool rc_run_rate_cool_cell<4>(const RateCoolTableView &, const RateCoolParams &,
                                              const RateCoolFieldIdx &, Real *, std::size_t,
                                              StiffCellWorkItem &, bool, int, int,
                                              const CloudyGridCache *, bool) noexcept;
extern template bool rc_run_rate_cool_cell<5>(const RateCoolTableView &, const RateCoolParams &,
                                              const RateCoolFieldIdx &, Real *, std::size_t,
                                              StiffCellWorkItem &, bool, int, int,
                                              const CloudyGridCache *, bool) noexcept;
}  // namespace enzo::cooling
#endif

#endif  // ENZO_RATE_COOL_DRIVER_INTERNAL_H_
