/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU RATE & RADIATIVE COOLING KERNELS
/
/  PURPOSE:
/    Pure-value, target-offloadable single-source C++ implementation of
/    Enzo's non-equilibrium chemistry & radiative cooling solvers:
/      - solve_rate_cool (6/9/12-species + Glover-Abel H2 + CIE + HD +
/        calc_tdust + UV/RT photo-rates & Sobolev H2 shielding + JHW 2D
/        metals + unified N-D Cloudy 1D..5D + Omukai H2 formation heating
/        + 3-body H2 equilibrium limiter + make_consistent)
/      - multi_cool (cooling-only with fixed multi-species abundances)
/      - solve_cool (equilibrium cooling: cool_method = 1 and 3 Koyama)
/      - solve_rate (rate-only BDF at fixed temperature field)
/
/    All ENZO_BEGIN_DECLARE_TARGET functions pass and return small POD
/    structs by value (zero reference escapes -> ZERO_DEVICE_MALLOC_FREE
/    and STACK: 0 on NVPTX/AMDGCN/SPIR-V).
/
************************************************************************/

#ifndef ENZO_RATE_COOL_KERNELS_H_
#define ENZO_RATE_COOL_KERNELS_H_

#include <cmath>
#include <cstddef>
#include <cstdint>

#include "EnzoEOS.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"
#include "cooling/RateCoolTypes.h"
#include "macros_and_parameters.h"
#include "phys_constants.h"
#include "typedefs.h"

namespace enzo::cooling {

/* Compact per-cell state persisted between Regime 1 and Regime 2 on GPU for stiff cells. */
struct StiffCellWorkItem {
  std::size_t cell = 0;
  int ix = 0;
  int iy = 0;
  int iz = 0;
  int iter = 0;
  Real ttot = Real(0.0);
  Real tgasold = Real(0.0);
  Real dtit = Real(0.0);
  Real dedot_prev = Real(0.0);
  Real HIdot_prev = Real(0.0);
  Real d = Real(0.0);
  Real e = Real(0.0);
  Real ge = Real(0.0);
  Real metal = Real(0.0);
  Real de = Real(0.0);
  Real HI = Real(0.0);
  Real HII = Real(0.0);
  Real HeI = Real(0.0);
  Real HeII = Real(0.0);
  Real HeIII = Real(0.0);
  Real HM = Real(0.0);
  Real H2I = Real(0.0);
  Real H2II = Real(0.0);
  Real DI = Real(0.0);
  Real DII = Real(0.0);
  Real HDI = Real(0.0);
};

struct CoolStepOut {
  double edot;
  Real p2d;
  Real tgas;
  Real tdust;
  Real metallicity;
  Real rhoH;
  Real logtem;
  Real t1;
  Real t2;
  Real tdef;
  int idx;
};

ENZO_BEGIN_DECLARE_TARGET

template <typename TabT>
inline Real rc_interp1d(const TabT *tab, int idx, Real tdef) noexcept {
  return static_cast<Real>(tab[idx] + static_cast<TabT>(tdef) * (tab[idx + 1] - tab[idx]));
}

struct LogTempBin {
  Real logtem;
  Real t1;
  Real t2;
  Real tdef;
  int idx;
};

inline LogTempBin rc_log_temp_bin(Real temp, Real logtem0, Real logtem9, Real dlogtem, int nbins,
                                  bool exact_span = false) noexcept {
  const Real logtem = enzo::min(enzo::max(enzo::log(temp), logtem0), logtem9);
  int idx = static_cast<int>((logtem - logtem0) / dlogtem);
  if (idx < 0) {
    idx = 0;
  }
  if (idx > nbins - 2) {
    idx = nbins - 2;
  }
  const Real t1 = logtem0 + static_cast<Real>(idx) * dlogtem;
  const Real t2 = logtem0 + static_cast<Real>(idx + 1) * dlogtem;
  const Real tdef = exact_span ? ((logtem - t1) / (t2 - t1)) : ((logtem - t1) / dlogtem);
  return LogTempBin{logtem, t1, t2, tdef, idx};
}

template <typename TabT>
inline Real interp_log_temp_rate(const TabT *tab, Real temp, Real logtem0, Real logtem9,
                                 Real dlogtem, int nbins) noexcept {
  const LogTempBin bin = rc_log_temp_bin(temp, logtem0, logtem9, dlogtem, nbins, false);
  return rc_interp1d(tab, bin.idx, bin.tdef);
}

inline double rc_kappa_gr(double td, double t_subl, double tiny_v) noexcept {
  if (td < 200.0) {
    return 4.0e-4 * td * td;
  }
  if (td < t_subl) {
    return 16.0;
  }
  const double ratio = td / 1500.0;
  const double r2 = ratio * ratio;
  const double r4 = r2 * r2;
  const double r12 = r4 * r4 * r4;
  const double val = 16.0 / r12;
  return (val > tiny_v) ? val : tiny_v;
}

[[gnu::noinline]] inline Real rc_calc_tdust(Real tgas_r, Real nh_r, Real gasgr_tdust_r, Real trad_r,
                                            Real tiny_r) noexcept {
  const double radf = 4.0 * 5.670373e-5;
  const double t_subl = 1.5e3;
  const double tol = 1.0e-5;
  const double bi_tol = 1.0e-3;
  const double minpert = 1.0e-10;
  const double tgas = static_cast<double>(tgas_r);
  const double nh = static_cast<double>(nh_r);
  const double gasgr = static_cast<double>(gasgr_tdust_r);
  const double trad = (static_cast<double>(trad_r) > 1.0) ? static_cast<double>(trad_r) : 1.0;
  const double trad4 = trad * trad * trad * trad;
  const double tiny_v = static_cast<double>(tiny_r);

  if (trad >= tgas) {
    return static_cast<Real>(trad);
  }

  double tdustnow = 0.5 * (trad + tgas);
  bool converged = false;

  if (tgas <= t_subl) {
    double pert = 1.0e-3;
    for (int it = 0; it < 50; ++it) {
      const double tdplus = ((1.0 + pert) * tdustnow > 1.0e-3) ? ((1.0 + pert) * tdustnow) : 1.0e-3;
      const double kgr = rc_kappa_gr(tdustnow, t_subl, tiny_v);
      const double kgrplus = rc_kappa_gr(tdplus, t_subl, tiny_v);
      const double td4 = tdustnow * tdustnow * tdustnow * tdustnow;
      const double tdp4 = tdplus * tdplus * tdplus * tdplus;
      const double sol = radf * kgr * (trad4 - td4) + gasgr * nh * (tgas - tdustnow);
      const double solplus = radf * kgrplus * (trad4 - tdp4) + gasgr * nh * (tgas - tdplus);
      const double slope = (solplus - sol) / (pert * tdustnow);
      const double tdustold = tdustnow;
      tdustnow = tdustnow - sol / slope;
      const double dpert = 0.5 * enzo::abs(tdustnow - tdustold) / tdustnow;
      pert = (dpert < pert) ? dpert : pert;
      if (pert < minpert) {
        pert = minpert;
      }
      if (tdustnow < trad) {
        break;
      }
      if (enzo::abs(sol / solplus) < tol) {
        converged = true;
        break;
      }
    }
  }

  if (!converged) {
    tdustnow = trad;
    double t_high = tgas;
    for (int it = 0; it < 30; ++it) {
      double t_mid = 0.5 * (tdustnow + t_high);
      if (it == 0 && t_mid > t_subl) {
        t_mid = t_subl;
      }
      const double kgr = rc_kappa_gr(t_mid, t_subl, tiny_v);
      const double tm4 = t_mid * t_mid * t_mid * t_mid;
      const double sol = radf * kgr * (trad4 - tm4) + gasgr * nh * (tgas - t_mid);
      if (sol > 0.0) {
        tdustnow = t_mid;
      } else {
        t_high = t_mid;
      }
      if (enzo::abs(t_high - tdustnow) / tdustnow <= bi_tol) {
        break;
      }
    }
  }

  return static_cast<Real>((tdustnow > 0.0) ? tdustnow : trad);
}

/* Scalar helper for a single uniform Cloudy table axis (zero local arrays) */
inline void rc_cloudy_axis(Real val, const Real *par, int dim, Real dpar, int &idx_out,
                           Real &w_out) noexcept {
  if (dim < 2) {
    idx_out = 0;
    w_out = Real(0.0);
    return;
  }
  const Real lo = par[0];
  const Real hi = par[dim - 1];
  Real clamped = (val >= lo) ? val : lo;
  if (clamped > hi) {
    clamped = hi;
  }
  int ii = static_cast<int>((clamped - lo) / dpar);
  if (ii < 0) {
    ii = 0;
  }
  if (ii > dim - 2) {
    ii = dim - 2;
  }
  idx_out = ii;
  w_out = (clamped - par[ii]) / (par[ii + 1] - par[ii]);
}

/* Bisection helper for non-uniform Cloudy axis 4 (redshift) matching cool1d_cloudy.F */
inline void rc_cloudy_axis_bisect(Real val, const Real *par, int dim, int &idx_out,
                                  Real &w_out) noexcept {
  int ii = 0;
  if (val <= par[0]) {
    ii = 0;
  } else if (val >= par[dim - 2]) {
    ii = dim - 2;
  } else {
    int lo = 0;
    int hi = dim - 1;
    while ((hi - lo) > 1) {
      const int mid = (lo + hi) / 2;
      if (val >= par[mid]) {
        lo = mid;
      } else {
        hi = mid;
      }
    }
    ii = lo;
  }
  idx_out = ii;
  w_out = (val - par[ii]) / (par[ii + 1] - par[ii]);
}

inline Real rc_pow10(Real x) noexcept {
  constexpr Real kLn10 = static_cast<Real>(2.30258509299404568402);
  return enzo::exp(x * kLn10);
}

inline Real rc_log10(Real x) noexcept {
  constexpr Real kInvLn10 = static_cast<Real>(0.43429448190325182765);
  return enzo::log(x) * kInvLn10;
}

inline Real rc_lerp(Real a, Real b, Real w) noexcept {
  return a + w * (b - a);
}

/* Nested 1D..5D multilinear Cloudy evaluator using precomputed axis indices/weights. */
inline Real rc_cloudy_eval_nd(const RateCoolTableView &tv, const Real *data, int i0, int i1, int i2,
                              int i3, int i4, Real w0, Real w1, Real w2, Real w3,
                              Real w4) noexcept {
  const int rank = tv.cl_rank;
  if (rank == 1) {
    const std::size_t b0 = static_cast<std::size_t>(i0);
    return rc_lerp(data[b0], data[b0 + 1], w0);
  }
  if (rank == 2) {
    const std::size_t d1 = static_cast<std::size_t>(tv.cl_dim[1]);
    const std::size_t b0 = static_cast<std::size_t>(i0) * d1 + static_cast<std::size_t>(i1);
    const Real v0 = rc_lerp(data[b0], data[b0 + 1], w1);
    const Real v1 = rc_lerp(data[b0 + d1], data[b0 + d1 + 1], w1);
    return rc_lerp(v0, v1, w0);
  }
  if (rank == 3) {
    const std::size_t d1 = static_cast<std::size_t>(tv.cl_dim[1]);
    const std::size_t d2 = static_cast<std::size_t>(tv.cl_dim[2]);
    const std::size_t s0 = d1 * d2;
    const std::size_t b0 = static_cast<std::size_t>(i0) * s0 + static_cast<std::size_t>(i1) * d2 +
                           static_cast<std::size_t>(i2);
    auto l2 = [&](std::size_t o) noexcept -> Real {
      const Real a = rc_lerp(data[o], data[o + 1], w2);
      const Real b = rc_lerp(data[o + d2], data[o + d2 + 1], w2);
      return rc_lerp(a, b, w1);
    };
    return rc_lerp(l2(b0), l2(b0 + s0), w0);
  }
  if (rank == 4) {
    const std::size_t d1 = static_cast<std::size_t>(tv.cl_dim[1]);
    const std::size_t d2 = static_cast<std::size_t>(tv.cl_dim[2]);
    const std::size_t d3 = static_cast<std::size_t>(tv.cl_dim[3]);
    const std::size_t s1 = d2 * d3;
    const std::size_t s0 = d1 * s1;
    const std::size_t b0 = static_cast<std::size_t>(i0) * s0 + static_cast<std::size_t>(i1) * s1 +
                           static_cast<std::size_t>(i2) * d3 + static_cast<std::size_t>(i3);
    auto l3 = [&](std::size_t o) noexcept -> Real { return rc_lerp(data[o], data[o + 1], w3); };
    auto l2 = [&](std::size_t o) noexcept -> Real { return rc_lerp(l3(o), l3(o + d3), w2); };
    auto l1 = [&](std::size_t o) noexcept -> Real { return rc_lerp(l2(o), l2(o + s1), w1); };
    return rc_lerp(l1(b0), l1(b0 + s0), w0);
  }
  const std::size_t d1 = static_cast<std::size_t>(tv.cl_dim[1]);
  const std::size_t d2 = static_cast<std::size_t>(tv.cl_dim[2]);
  const std::size_t d3 = static_cast<std::size_t>(tv.cl_dim[3]);
  const std::size_t d4 = static_cast<std::size_t>(tv.cl_dim[4]);
  const std::size_t s2 = d3 * d4;
  const std::size_t s1 = d2 * s2;
  const std::size_t s0 = d1 * s1;
  const std::size_t b0 = static_cast<std::size_t>(i0) * s0 + static_cast<std::size_t>(i1) * s1 +
                         static_cast<std::size_t>(i2) * s2 + static_cast<std::size_t>(i3) * d4 +
                         static_cast<std::size_t>(i4);
  auto l4 = [&](std::size_t o) noexcept -> Real { return rc_lerp(data[o], data[o + 1], w4); };
  auto l3 = [&](std::size_t o) noexcept -> Real { return rc_lerp(l4(o), l4(o + d4), w3); };
  auto l2 = [&](std::size_t o) noexcept -> Real { return rc_lerp(l3(o), l3(o + s2), w2); };
  auto l1 = [&](std::size_t o) noexcept -> Real { return rc_lerp(l2(o), l2(o + s1), w1); };
  return rc_lerp(l1(b0), l1(b0 + s0), w0);
}

/* Unified 1D..5D multilinear Cloudy table interpolator (C-order flat index, register-only) */
[[gnu::noinline]] inline Real rc_cloudy_interp_nd(const RateCoolTableView &tv, const Real *data,
                                                  Real x0, Real x1, Real x2, Real x3,
                                                  Real x4) noexcept {
  const int rank = tv.cl_rank;
  int i0 = 0, i1 = 0, i2 = 0, i3 = 0, i4 = 0;
  Real w0 = Real(0.0), w1 = Real(0.0), w2 = Real(0.0), w3 = Real(0.0), w4 = Real(0.0);
  if (rank >= 1)
    rc_cloudy_axis(x0, tv.cl_par[0], tv.cl_dim[0], tv.cl_dpar[0], i0, w0);
  if (rank >= 2)
    rc_cloudy_axis(x1, tv.cl_par[1], tv.cl_dim[1], tv.cl_dpar[1], i1, w1);
  if (rank >= 3)
    rc_cloudy_axis(x2, tv.cl_par[2], tv.cl_dim[2], tv.cl_dpar[2], i2, w2);
  if (rank == 4) {
    rc_cloudy_axis(x3, tv.cl_par[3], tv.cl_dim[3], tv.cl_dpar[3], i3, w3);
  } else if (rank >= 5) {
    rc_cloudy_axis_bisect(x3, tv.cl_par[3], tv.cl_dim[3], i3, w3);
    rc_cloudy_axis(x4, tv.cl_par[4], tv.cl_dim[4], tv.cl_dpar[4], i4, w4);
  }
  return rc_cloudy_eval_nd(tv, data, i0, i1, i2, i3, i4, w0, w1, w2, w3, w4);
}

struct CloudyCellCache {
  Real log10_tCMB = Real(0.0);
  Real met_safe = Real(0.0);
  Real metallicity = Real(0.0);
  int i1_Z = 0;
  Real w1_Z = Real(0.0);
  int i3_z = 0;
  Real w3_z = Real(0.0);
  int ci_cmb = 0;
  Real cw_cmb = Real(0.0);
  Real last_rhoH = Real(-1.0);
  int i0_nh = 0;
  Real w0_nh = Real(0.0);
  bool has_cmb = false;
  bool valid = false;
};

inline void rc_init_cloudy_cell_cache(const RateCoolTableView &tv, const RateCoolParams &p, Real d,
                                      Real metal, CloudyCellCache &c) noexcept {
  c.metallicity = (p.imetal == 1) ? (metal / d / p.z_solar) : Real(0.0);
  if (p.imcool != 3 || tv.cl_cooling == nullptr || tv.cl_rank < 1) {
    c.valid = false;
    return;
  }
  const int rank = tv.cl_rank;
  c.log10_tCMB = rc_log10(enzo::max(p.comp2, p.tiny_val));
  c.met_safe = enzo::max(c.metallicity, p.tiny_val);
  if (rank > 2) {
    const Real log_Z = rc_log10(c.met_safe);
    rc_cloudy_axis(log_Z, tv.cl_par[1], tv.cl_dim[1], tv.cl_dpar[1], c.i1_Z, c.w1_Z);
  }
  if (rank >= 5) {
    rc_cloudy_axis_bisect(p.zr, tv.cl_par[3], tv.cl_dim[3], c.i3_z, c.w3_z);
  }
  c.has_cmb = false;
  c.last_rhoH = Real(-1.0);
  c.valid = true;
}

/* Specialized 4D multilinear Cloudy evaluator (zero rank dispatch overhead for kSpec9Cloudy4D). */
inline Real rc_cloudy_eval_4d(const RateCoolTableView &tv, const Real *data, int i0, int i1, int i2,
                              int i3, Real w0, Real w1, Real w2, Real w3) noexcept {
  const std::size_t d1 = static_cast<std::size_t>(tv.cl_dim[1]);
  const std::size_t d2 = static_cast<std::size_t>(tv.cl_dim[2]);
  const std::size_t d3 = static_cast<std::size_t>(tv.cl_dim[3]);
  const std::size_t s1 = d2 * d3;
  const std::size_t s0 = d1 * s1;
  const std::size_t b0 = static_cast<std::size_t>(i0) * s0 + static_cast<std::size_t>(i1) * s1 +
                         static_cast<std::size_t>(i2) * d3 + static_cast<std::size_t>(i3);
  auto l3 = [&](std::size_t o) noexcept -> Real { return rc_lerp(data[o], data[o + 1], w3); };
  auto l2 = [&](std::size_t o) noexcept -> Real { return rc_lerp(l3(o), l3(o + d3), w2); };
  auto l1 = [&](std::size_t o) noexcept -> Real { return rc_lerp(l2(o), l2(o + s1), w1); };
  return rc_lerp(l1(b0), l1(b0 + s0), w0);
}

/* Specialized inlined 4D Cloudy cooling evaluator (eliminates NVPTX noinline ABI spill
   and 1D/2D/3D/5D switch branches on the kSpec9Cloudy4D hot path). */
inline Real rc_cloudy_edot_4d(const RateCoolTableView &tv, const RateCoolParams &p, Real d, Real de,
                              Real rhoH, Real logtem, CloudyCellCache &cache) noexcept {
  constexpr Real kInvLn10 = static_cast<Real>(0.43429448190325182765);
  const Real log10tem = logtem * kInvLn10;
  const Real fh_c = rhoH / d;
  const Real e_frac = enzo::max(Real(2.0) * de / (d * (Real(1.0) + fh_c)), p.tiny_val);
  const Real log_e_frac = enzo::min(rc_log10(e_frac), Real(0.0));
  const Real cl_e_frac =
      e_frac * (Real(1.0) + (Real(2.0) * p.clEleFra * cache.met_safe * fh_c) / (Real(1.0) + fh_c));

  int i0 = cache.i0_nh;
  Real w0 = cache.w0_nh;
  if (rhoH != cache.last_rhoH) {
    const Real log_n_h = rc_log10(enzo::max(rhoH * p.dom, p.tiny_val));
    rc_cloudy_axis(log_n_h, tv.cl_par[0], tv.cl_dim[0], tv.cl_dpar[0], i0, w0);
    cache.last_rhoH = rhoH;
    cache.i0_nh = i0;
    cache.w0_nh = w0;
  }
  const int i1 = cache.i1_Z;
  const Real w1 = cache.w1_Z;
  int i2 = 0, i3 = 0;
  Real w2 = Real(0.0), w3 = Real(0.0);
  rc_cloudy_axis(log_e_frac, tv.cl_par[2], tv.cl_dim[2], tv.cl_dpar[2], i2, w2);
  rc_cloudy_axis(log10tem, tv.cl_par[3], tv.cl_dim[3], tv.cl_dpar[3], i3, w3);

  Real edot_met = -rc_pow10(rc_cloudy_eval_4d(tv, tv.cl_cooling, i0, i1, i2, i3, w0, w1, w2, w3));
  if (p.iClHeat == 1 && tv.cl_heating != nullptr) {
    edot_met += rc_pow10(rc_cloudy_eval_4d(tv, tv.cl_heating, i0, i1, i2, i3, w0, w1, w2, w3));
  }
  if (p.icmbTfloor == 1 && (log10tem - cache.log10_tCMB) < Real(2.0)) {
    if (!cache.has_cmb) {
      rc_cloudy_axis(cache.log10_tCMB, tv.cl_par[3], tv.cl_dim[3], tv.cl_dpar[3], cache.ci_cmb,
                     cache.cw_cmb);
      cache.has_cmb = true;
    }
    edot_met += rc_pow10(
        rc_cloudy_eval_4d(tv, tv.cl_cooling, i0, i1, i2, cache.ci_cmb, w0, w1, w2, cache.cw_cmb));
  }
  edot_met *= cl_e_frac;
  return edot_met * rhoH * d;
}

[[gnu::noinline]] inline Real rc_cloudy_edot(const RateCoolTableView &tv, const RateCoolParams &p,
                                             Real d, Real de, Real rhoH, Real metallicity,
                                             Real logtem,
                                             CloudyCellCache *cache = nullptr) noexcept {
  constexpr Real kInvLn10 = static_cast<Real>(0.43429448190325182765);
  const bool use_cache = (cache != nullptr && cache->valid);
  const Real log10tem = logtem * kInvLn10;
  const Real log10_tCMB = use_cache ? cache->log10_tCMB : rc_log10(enzo::max(p.comp2, p.tiny_val));
  const Real fh_c = rhoH / d;
  const Real met_safe = use_cache ? cache->met_safe : enzo::max(metallicity, p.tiny_val);
  const int rank = tv.cl_rank;
  Real log_e_frac = Real(0.0);
  Real cl_e_frac = Real(1.0);
  if (rank > 3) {
    const Real e_frac = enzo::max(Real(2.0) * de / (d * (Real(1.0) + fh_c)), p.tiny_val);
    log_e_frac = enzo::min(rc_log10(e_frac), Real(0.0));
    cl_e_frac =
        e_frac * (Real(1.0) + (Real(2.0) * p.clEleFra * met_safe * fh_c) / (Real(1.0) + fh_c));
  }

  int i0 = 0, i1 = 0, i2 = 0, i3 = 0, i4 = 0;
  Real w0 = Real(0.0), w1 = Real(0.0), w2 = Real(0.0), w3 = Real(0.0), w4 = Real(0.0);
  if (rank == 1) {
    rc_cloudy_axis(log10tem, tv.cl_par[0], tv.cl_dim[0], tv.cl_dpar[0], i0, w0);
  } else {
    if (use_cache && rhoH == cache->last_rhoH) {
      i0 = cache->i0_nh;
      w0 = cache->w0_nh;
    } else {
      const Real log_n_h = rc_log10(enzo::max(rhoH * p.dom, p.tiny_val));
      rc_cloudy_axis(log_n_h, tv.cl_par[0], tv.cl_dim[0], tv.cl_dpar[0], i0, w0);
      if (use_cache) {
        cache->last_rhoH = rhoH;
        cache->i0_nh = i0;
        cache->w0_nh = w0;
      }
    }
    if (rank == 2) {
      rc_cloudy_axis(log10tem, tv.cl_par[1], tv.cl_dim[1], tv.cl_dpar[1], i1, w1);
    } else {
      if (use_cache) {
        i1 = cache->i1_Z;
        w1 = cache->w1_Z;
      } else {
        const Real log_Z = rc_log10(met_safe);
        rc_cloudy_axis(log_Z, tv.cl_par[1], tv.cl_dim[1], tv.cl_dpar[1], i1, w1);
      }
      if (rank == 3) {
        rc_cloudy_axis(log10tem, tv.cl_par[2], tv.cl_dim[2], tv.cl_dpar[2], i2, w2);
      } else if (rank == 4) {
        rc_cloudy_axis(log_e_frac, tv.cl_par[2], tv.cl_dim[2], tv.cl_dpar[2], i2, w2);
        rc_cloudy_axis(log10tem, tv.cl_par[3], tv.cl_dim[3], tv.cl_dpar[3], i3, w3);
      } else {
        rc_cloudy_axis(log_e_frac, tv.cl_par[2], tv.cl_dim[2], tv.cl_dpar[2], i2, w2);
        if (use_cache) {
          i3 = cache->i3_z;
          w3 = cache->w3_z;
        } else {
          rc_cloudy_axis_bisect(p.zr, tv.cl_par[3], tv.cl_dim[3], i3, w3);
        }
        rc_cloudy_axis(log10tem, tv.cl_par[4], tv.cl_dim[4], tv.cl_dpar[4], i4, w4);
      }
    }
  }

  const Real log_cool =
      rc_cloudy_eval_nd(tv, tv.cl_cooling, i0, i1, i2, i3, i4, w0, w1, w2, w3, w4);
  Real edot_met = -rc_pow10(log_cool);
  if (p.iClHeat == 1 && tv.cl_heating != nullptr) {
    const Real log_heat =
        rc_cloudy_eval_nd(tv, tv.cl_heating, i0, i1, i2, i3, i4, w0, w1, w2, w3, w4);
    edot_met += rc_pow10(log_heat);
  }
  if (p.icmbTfloor == 1 && (log10tem - log10_tCMB) < Real(2.0)) {
    int ci0 = i0, ci1 = i1, ci2 = i2, ci3 = i3, ci4 = i4;
    Real cw0 = w0, cw1 = w1, cw2 = w2, cw3 = w3, cw4 = w4;
    if (use_cache) {
      if (!cache->has_cmb) {
        const int t_ax = (rank <= 5) ? (rank - 1) : 4;
        rc_cloudy_axis(log10_tCMB, tv.cl_par[t_ax], tv.cl_dim[t_ax], tv.cl_dpar[t_ax],
                       cache->ci_cmb, cache->cw_cmb);
        cache->has_cmb = true;
      }
      if (rank == 1) {
        ci0 = cache->ci_cmb;
        cw0 = cache->cw_cmb;
      } else if (rank == 2) {
        ci1 = cache->ci_cmb;
        cw1 = cache->cw_cmb;
      } else if (rank == 3) {
        ci2 = cache->ci_cmb;
        cw2 = cache->cw_cmb;
      } else if (rank == 4) {
        ci3 = cache->ci_cmb;
        cw3 = cache->cw_cmb;
      } else {
        ci4 = cache->ci_cmb;
        cw4 = cache->cw_cmb;
      }
    } else if (rank == 1) {
      rc_cloudy_axis(log10_tCMB, tv.cl_par[0], tv.cl_dim[0], tv.cl_dpar[0], ci0, cw0);
    } else if (rank == 2) {
      rc_cloudy_axis(log10_tCMB, tv.cl_par[1], tv.cl_dim[1], tv.cl_dpar[1], ci1, cw1);
    } else if (rank == 3) {
      rc_cloudy_axis(log10_tCMB, tv.cl_par[2], tv.cl_dim[2], tv.cl_dpar[2], ci2, cw2);
    } else if (rank == 4) {
      rc_cloudy_axis(log10_tCMB, tv.cl_par[3], tv.cl_dim[3], tv.cl_dpar[3], ci3, cw3);
    } else {
      rc_cloudy_axis(log10_tCMB, tv.cl_par[4], tv.cl_dim[4], tv.cl_dpar[4], ci4, cw4);
    }
    const Real log_cool_cmb =
        rc_cloudy_eval_nd(tv, tv.cl_cooling, ci0, ci1, ci2, ci3, ci4, cw0, cw1, cw2, cw3, cw4);
    edot_met += rc_pow10(log_cool_cmb);
  }
  if (rank > 3) {
    edot_met *= cl_e_frac;
  }
  return edot_met * rhoH * d;
}

#if defined(__GNUC__) || defined(__clang__)
#define ENZO_RC_ALWAYS_INLINE __attribute__((always_inline)) inline
#else
#define ENZO_RC_ALWAYS_INLINE inline
#endif

/* Exponential depletion average (1 - exp(-x))/x for HeI/HeII photoheating decoupling. */
inline double rc_rt_depletion_avg(double x) noexcept {
  if (x <= 1.0e-5) {
    return 1.0 - 0.5 * x;
  }
  if (x > 50.0) {
    return 1.0 / x;
  }
  return (1.0 - enzo::exp(-x)) / x;
}

struct RTPhotoHeatSplit {
  Real photogamma_hi;
  double edot_he;
};

/* Split Moray RT PhotoGamma into HI photoheating (scaled by evolving HI(t)) and
   HeI/HeII photoheating (constant volumetric heating rate weighted by exponential
   depletion over dt) so HI recombination after hydro/AMR floors cannot amplify
   HeI/HeII heating by HI(t)/HI_0. Also zero stale PhotoGamma during the non-RT
   MultiSpeciesHandler step of a coupled RT solve. */
inline RTPhotoHeatSplit rc_split_rt_photoheating(const RateCoolParams &p, Real photogamma_v,
                                                 Real hi_0, Real kphHI_v, Real hei_0, Real kphHeI_v,
                                                 Real heii_0, Real kphHeII_v) noexcept {
  RTPhotoHeatSplit out{Real(0.0), 0.0};
  if (p.iradtrans != 1 || !(photogamma_v > Real(0.0))) {
    return out;
  }
  if (p.iradcoupled == 1 && p.iradstep == 0) {
    return out;
  }
  const double g_val = static_cast<double>(photogamma_v);
  if (p.irt_honly == 0 && p.ispecies >= 1) {
    const double hi = (hi_0 > Real(0.0)) ? static_cast<double>(hi_0) : 0.0;
    const double k_hi = (kphHI_v > Real(0.0)) ? static_cast<double>(kphHI_v) : 0.0;
    const double hei = (hei_0 > Real(0.0)) ? static_cast<double>(hei_0) : 0.0;
    const double k_hei = (kphHeI_v > Real(0.0)) ? static_cast<double>(kphHeI_v) : 0.0;
    const double heii = (heii_0 > Real(0.0)) ? static_cast<double>(heii_0) : 0.0;
    const double k_heii = (kphHeII_v > Real(0.0)) ? static_cast<double>(kphHeII_v) : 0.0;
    const double r_hi = hi * k_hi;
    const double r_hei = 0.25 * hei * k_hei;
    const double r_heii = 0.25 * heii * k_heii;
    const double r_he = r_hei + r_heii;
    const double r_tot = r_hi + r_he;
    if (r_he > 0.0 && r_tot > 0.0) {
      const double f_hi = r_hi / r_tot;
      const double f_he = r_he / r_tot;
      const double dt_d = static_cast<double>(p.dt);
      const double w_he = (r_hei * rc_rt_depletion_avg(k_hei * dt_d) +
                           r_heii * rc_rt_depletion_avg(k_heii * dt_d)) /
                          r_he;
      const double edot_he = f_he * w_he * g_val * static_cast<double>(p.rtunits) * hi;
      out.photogamma_hi = static_cast<Real>(f_hi * g_val);
      out.edot_he = (edot_he > 0.0 && std::isfinite(edot_he)) ? edot_he : 0.0;
      return out;
    }
  }
  out.photogamma_hi = photogamma_v;
  return out;
}

/* Cold noinline helpers for ultra-dense CIE cooling (nH > 1e10) and 3-body H2 equilibrium
   limiter (nH > 1e8, edot > 0) so their pow/exp/double locals never inflate GPU registers. */
[[gnu::noinline]] inline double rc_cie_cool_edot(const RateCoolTableView &tv,
                                                 const RateCoolParams &p, Real d, Real H2I, int idx,
                                                 Real tdef, double edot) noexcept {
  const double cieco = static_cast<double>(rc_interp1d(tv.cieco, idx, tdef));
  Real tau1 = enzo::pow((d / Real(2.0e16)) * p.dom, Real(2.8));
  tau1 = enzo::max(tau1, Real(1.0e-5));
  Real ciefudge = enzo::min((Real(1.0) - enzo::exp(-tau1)) / tau1, Real(1.0));
  Real tau2 = enzo::pow((d / Real(2.0e18)) * p.dom, Real(8.0));
  tau2 = enzo::max(tau2, Real(1.0e-5));
  ciefudge *= enzo::min((Real(1.0) - enzo::exp(-tau2)) / tau2, Real(1.0));
  return static_cast<double>(ciefudge) *
         (edot - static_cast<double>(H2I) * static_cast<double>(d) * cieco);
}

[[gnu::noinline]] inline Real rc_three_body_eq_dt(const RateCoolTableView &tv,
                                                  const RateCoolParams &p, Real d, Real tgas,
                                                  Real p2d, Real k13, Real k22, int r_idx,
                                                  Real r_t1, Real r_t2, double edot,
                                                  Real dtit) noexcept {
  const double log_tgas =
      static_cast<double>(enzo::min(enzo::max(enzo::log(tgas), p.logtem0), p.logtem9));
  const double eqt2 =
      enzo::min(log_tgas + 0.1 * static_cast<double>(p.dlogtem), static_cast<double>(r_t2));
  const double eqt1 =
      enzo::max(log_tgas - 0.1 * static_cast<double>(p.dlogtem), static_cast<double>(r_t1));
  if (eqt2 > eqt1) {
    const double eqtdef2 = (eqt2 - static_cast<double>(r_t1)) / static_cast<double>(r_t2 - r_t1);
    const double eqk222 = static_cast<double>(tv.k22[r_idx]) +
                          static_cast<double>(tv.k22[r_idx + 1] - tv.k22[r_idx]) * eqtdef2;
    const double eqk132 = static_cast<double>(tv.k13[r_idx]) +
                          static_cast<double>(tv.k13[r_idx + 1] - tv.k13[r_idx]) * eqtdef2;
    const double heq2 = (-1.0 / (4.0 * eqk222)) *
                        (eqk132 - enzo::sqrt(8.0 * eqk132 * eqk222 * static_cast<double>(p.fh) *
                                                 static_cast<double>(d) +
                                             eqk132 * eqk132));
    const double eqtdef1 = (eqt1 - static_cast<double>(r_t1)) / static_cast<double>(r_t2 - r_t1);
    const double eqk221 = static_cast<double>(tv.k22[r_idx]) +
                          static_cast<double>(tv.k22[r_idx + 1] - tv.k22[r_idx]) * eqtdef1;
    const double eqk131 = static_cast<double>(tv.k13[r_idx]) +
                          static_cast<double>(tv.k13[r_idx + 1] - tv.k13[r_idx]) * eqtdef1;
    const double heq1 = (-1.0 / (4.0 * eqk221)) *
                        (eqk131 - enzo::sqrt(8.0 * eqk131 * eqk221 * static_cast<double>(p.fh) *
                                                 static_cast<double>(d) +
                                             eqk131 * eqk131));
    const double dheq = (enzo::abs(heq2 - heq1) / (enzo::exp(eqt2) - enzo::exp(eqt1))) *
                        (static_cast<double>(tgas) / static_cast<double>(p2d)) * edot;
    if (dheq > static_cast<double>(Real(0.0))) {
      const double heq = (-1.0 / (4.0 * static_cast<double>(k22))) *
                         (static_cast<double>(k13) -
                          enzo::sqrt(8.0 * static_cast<double>(k13) * static_cast<double>(k22) *
                                         static_cast<double>(p.fh) * static_cast<double>(d) +
                                     static_cast<double>(k13) * static_cast<double>(k13)));
      dtit = enzo::min(dtit, static_cast<Real>(0.1 * heq / dheq));
    }
  }
  return dtit;
}

/* Single-cell multi-species cooling evaluation matching cool1d_multi.F */
template <bool kSpec9Cloudy4D = false>
ENZO_RC_ALWAYS_INLINE CoolStepOut rc_eval_cool_multi_cell(
    const RateCoolTableView &tv, const RateCoolParams &p, Real d, Real e, Real ge, Real ke_spec,
    Real de, Real HI, Real HII, Real HeI, Real HeII, Real HeIII, Real HM, Real H2I, Real H2II,
    Real HDI, Real metal, Real photogamma_val, double edot_rt_he_val, Real tgasold_in, int iter,
    CloudyCellCache *cloudy_cache = nullptr) noexcept {
  CoolStepOut out{};
  if (!(d > Real(0.0))) {
    out.edot = 0.0;
    out.p2d = Real(0.0);
    out.tgas = p.temstart;
    return out;
  }
  Real p2d = p.tiny_val;
  if constexpr (kSpec9Cloudy4D) {
    p2d = (p.gamma - Real(1.0)) * d * ge;
  } else {
    if (p.imethod == static_cast<int>(Zeus_Hydro)) {
      p2d = (p.gamma - Real(1.0)) * d * e;
    } else if (p.idual == 1) {
      p2d = (p.gamma - Real(1.0)) * d * ge;
    } else {
      p2d = enzo::max((p.gamma - Real(1.0)) * d * (e - ke_spec), p.tiny_val);
    }
  }

  Real n_tot = Real(0.25) * (HeI + HeII + HeIII) + HI + HII + de;
  Real rhoH = HI + HII;
  if constexpr (kSpec9Cloudy4D) {
    n_tot += HM + Real(0.5) * (H2I + H2II);
    rhoH += H2I + H2II;
  } else if (p.ispecies > 1) {
    n_tot += HM + Real(0.5) * (H2I + H2II);
    rhoH += H2I + H2II;
  }
  Real metallicity = Real(0.0);
  if constexpr (kSpec9Cloudy4D) {
    n_tot += metal / Real(16.0);
    metallicity = (cloudy_cache != nullptr) ? cloudy_cache->metallicity : (metal / d / p.z_solar);
  } else if (p.imetal == 1) {
    n_tot += metal / Real(16.0);
    metallicity = (cloudy_cache != nullptr) ? cloudy_cache->metallicity : (metal / d / p.z_solar);
  }
  Real tgas = (n_tot > Real(0.0)) ? enzo::max(p2d * p.utem / n_tot, p.temstart) : p.temstart;
  const Real nh = rhoH * p.dom;

  if (kSpec9Cloudy4D || p.ispecies > 1) {
    const Real nH2 = Real(0.5) * (H2I + H2II);
    const Real nother = Real(0.25) * (HeI + HeII + HeIII) + HI + HII + de;
    const Real gamma2 = enzo::eos::compute_h2_gamma_eff(tgas, nother, nH2, p.gamma);
    const Real gm1 = p.gamma - Real(1.0);
    if (enzo::abs(gm1) > Real(10.0) * enzo::real_epsilon) {
      tgas = tgas * (gamma2 - Real(1.0)) / gm1;
    }
  }

  const Real tgasold = (iter == 1) ? tgas : tgasold_in;
  const LogTempBin bin = rc_log_temp_bin(Real(0.5) * (tgas + tgasold), p.logtem0, p.logtem9,
                                         p.dlogtem, p.nratec, true);
  const Real logtem = bin.logtem;
  const int idx = bin.idx;
  const Real t1 = bin.t1;
  const Real t2 = bin.t2;
  const Real tdef = bin.tdef;

  /* 6-species cooling (double accumulation matching cool1d_multi.F real*8 edot;
     stream each table lookup directly into edot to minimize live 64-bit registers). */
  const double d_de = static_cast<double>(de);
  const double d_HI = static_cast<double>(HI);
  const double d_HII = static_cast<double>(HII);
  const double d_HeI = static_cast<double>(HeI);
  const double d_HeII = static_cast<double>(HeII);
  const double d_HeIII = static_cast<double>(HeIII);
  const double d_dom = static_cast<double>(p.dom);
  const double d_dom_inv = static_cast<double>(p.dom_inv);

  double edot = -static_cast<double>(rc_interp1d(tv.ceHI, idx, tdef)) * d_HI * d_de;
  edot -=
      static_cast<double>(rc_interp1d(tv.ceHeI, idx, tdef)) * d_HeII * d_de * d_de * d_dom * 0.25;
  edot -= static_cast<double>(rc_interp1d(tv.ceHeII, idx, tdef)) * d_HeII * d_de * 0.25;
  edot -= static_cast<double>(rc_interp1d(tv.ciHI, idx, tdef)) * d_HI * d_de;
  edot -= static_cast<double>(rc_interp1d(tv.ciHeI, idx, tdef)) * d_HeI * d_de * 0.25;
  edot -= static_cast<double>(rc_interp1d(tv.ciHeII, idx, tdef)) * d_HeII * d_de * 0.25;
  edot -=
      static_cast<double>(rc_interp1d(tv.ciHeIS, idx, tdef)) * d_HeII * d_de * d_de * d_dom * 0.25;
  edot -= static_cast<double>(rc_interp1d(tv.reHII, idx, tdef)) * d_HII * d_de;
  edot -= static_cast<double>(rc_interp1d(tv.reHeII1, idx, tdef)) * d_HeII * d_de * 0.25;
  edot -= static_cast<double>(rc_interp1d(tv.reHeII2, idx, tdef)) * d_HeII * d_de * 0.25;
  edot -= static_cast<double>(rc_interp1d(tv.reHeIII, idx, tdef)) * d_HeIII * d_de * 0.25;
  edot -= static_cast<double>(p.comp1) * static_cast<double>(tgas - p.comp2) * d_de * d_dom_inv;
  edot -=
      static_cast<double>(p.comp_xray) * static_cast<double>(tgas - p.temp_xray) * d_de * d_dom_inv;
  edot -= static_cast<double>(rc_interp1d(tv.brem, idx, tdef)) * (d_HII + 0.25 * d_HeII + d_HeIII) *
          d_de;
  edot +=
      static_cast<double>(p.igammah) * static_cast<double>(p.gammah) * (d_HI + d_HII) * d_dom_inv;

  /* H2 cooling (Glover & Abel 2008) + CIE */
  if (kSpec9Cloudy4D || p.ispecies > 1) {
    const Real gaHI = rc_interp1d(tv.gaHI, idx, tdef);
    const Real gaH2 = rc_interp1d(tv.gaH2, idx, tdef);
    const Real gaHe = rc_interp1d(tv.gaHe, idx, tdef);
    const Real gaHp = rc_interp1d(tv.gaHp, idx, tdef);
    const Real gael = rc_interp1d(tv.gael, idx, tdef);
    const Real gphdl = rc_interp1d(tv.gphdl, idx, tdef);
    Real fudge = Real(1.0);
    if (p.ih2optical == 1) {
      const Real h2_opt_arg = Real(0.76) * d * p.dom / Real(8.0e9);
      if (h2_opt_arg > Real(1.0)) {
        fudge = enzo::pow(h2_opt_arg, Real(-0.45));
      }
    }
    const Real galdl =
        enzo::max(gaHI * HI + gaH2 * H2I + gaHe * HeI + gaHp * HII + gael * de, p.tiny_val);
    const Real gphdl1 = gphdl / p.dom;
    edot -= static_cast<double>(p.ih2co) * static_cast<double>(fudge) * static_cast<double>(H2I) *
            static_cast<double>(gphdl) / (1.0 + static_cast<double>(gphdl1 / galdl)) /
            (2.0 * d_dom);

    if (p.iciecool == 1 && d * p.dom > Real(1.0e10)) {
      edot = rc_cie_cool_edot(tv, p, d, H2I, idx, tdef, edot);
    }
  }

  /* HD cooling (12-species) */
  if constexpr (!kSpec9Cloudy4D) {
    if (p.ispecies > 2) {
      Real hdlte = p.tiny_val;
      Real hdlow = p.tiny_val;
      if (tgas > p.comp2) {
        hdlte = rc_interp1d(tv.hdlte, idx, tdef);
        hdlow = rc_interp1d(tv.hdlow, idx, tdef);
      }
      const Real hdlte1 = hdlte / enzo::max(HI * p.dom, p.tiny_val);
      const Real hdlow1 = enzo::max(hdlow, p.tiny_val);
      edot -= static_cast<double>(HDI) *
              static_cast<double>(hdlte / (Real(1.0) + hdlte1 / hdlow1)) / (3.0 * d_dom);
    }
  }

  /* Gas-to-grain heat transfer & dust temperature */
  Real tdust = Real(0.0);
  if constexpr (!kSpec9Cloudy4D) {
    if (p.idust > 0 && tv.gasgr != nullptr) {
      const Real gasgr = rc_interp1d(tv.gasgr, idx, tdef);
      const Real gasgr_tdust = gasgr * p.gasgr_tdust_fac;
      tdust = rc_calc_tdust(tgas, nh, gasgr_tdust, p.comp2, p.tiny_val);
      edot -= static_cast<double>(gasgr) * static_cast<double>(tgas - tdust) *
              static_cast<double>(metallicity) * static_cast<double>(rhoH) *
              static_cast<double>(rhoH);
    }
  }

  /* External UV photoionization heating */
  if (p.ipiht != 0) {
    if constexpr (kSpec9Cloudy4D) {
      edot += (static_cast<double>(p.piHI) * d_HI *
                   static_cast<double>(enzo::exp(-p.avgsighp * HI * p.dom)) +
               static_cast<double>(p.piHeI) * d_HeI * 0.25 *
                   static_cast<double>(enzo::exp(-p.avgsighep * Real(0.25) * HeI * p.dom)) +
               static_cast<double>(p.piHeII) * d_HeII * 0.25 *
                   static_cast<double>(enzo::exp(-p.avgsighe2p * Real(0.25) * HeII * p.dom))) *
              d_dom_inv;
      edot += static_cast<double>(photogamma_val) * static_cast<double>(p.rtunits) * d_HI +
              edot_rt_he_val;
    } else {
      if (p.iradshield == 0) {
        if (p.iradtype == 8) {
          const Real hi_tot = HI + HII;
          const Real x =
              (hi_tot > Real(0.0)) ? enzo::max(HII / hi_tot, Real(1.0e-4)) : Real(1.0e-4);
          const Real factor =
              Real(0.9971) *
              (Real(1.0) - enzo::pow(Real(1.0) - enzo::pow(x, Real(0.2663)), Real(1.3163)));
          edot +=
              static_cast<double>(factor) *
              (static_cast<double>(p.piHI) * d_HI + static_cast<double>(p.piHeI) * d_HeI * 0.25 +
               static_cast<double>(p.piHeII) * d_HeII * 0.25) *
              d_dom_inv;
        } else {
          edot +=
              (static_cast<double>(p.piHI) * d_HI + static_cast<double>(p.piHeI) * d_HeI * 0.25 +
               static_cast<double>(p.piHeII) * d_HeII * 0.25) *
              d_dom_inv;
        }
      } else {
        edot += (static_cast<double>(p.piHI) * d_HI *
                     static_cast<double>(enzo::exp(-p.avgsighp * HI * p.dom)) +
                 static_cast<double>(p.piHeI) * d_HeI * 0.25 *
                     static_cast<double>(enzo::exp(-p.avgsighep * Real(0.25) * HeI * p.dom)) +
                 static_cast<double>(p.piHeII) * d_HeII * 0.25 *
                     static_cast<double>(enzo::exp(-p.avgsighe2p * Real(0.25) * HeII * p.dom))) *
                d_dom_inv;
      }
      if (p.iradtrans == 1) {
        edot += static_cast<double>(photogamma_val) * static_cast<double>(p.rtunits) * d_HI +
                edot_rt_he_val;
      }
    }
  }

  /* Metal cooling: JHW 2D table (imcool == 1) or Cloudy N-D table (imcool == 3) */
  if constexpr (kSpec9Cloudy4D) {
    edot += static_cast<double>(
        (cloudy_cache != nullptr && cloudy_cache->valid)
            ? rc_cloudy_edot_4d(tv, p, d, de, rhoH, logtem, *cloudy_cache)
            : rc_cloudy_edot(tv, p, d, de, rhoH, metallicity, logtem, cloudy_cache));
  } else if (p.imcool == 1 && tv.metals != nullptr) {
    const Real xe = de / d;
    Real log_xe = enzo::max(enzo::min(enzo::log(xe), p.logxe1), p.logxe0);
    if (logtem < Real(9.7859)) {
      const Real xe_max = enzo::max(Real(5.0) * (logtem - Real(9.7859)), Real(-9.21));
      log_xe = enzo::min(log_xe, xe_max);
    }
    int xe_idx = static_cast<int>((log_xe - p.logxe0) / p.dlogxea);
    if (xe_idx < 0) {
      xe_idx = 0;
    }
    if (xe_idx > p.n_xe - 2) {
      xe_idx = p.n_xe - 2;
    }
    const Real xe1 = p.logxe0 + static_cast<Real>(xe_idx) * p.dlogxea;
    const Real dlogT = tdef;
    const Real dlogxe = (log_xe - xe1) / p.dlogxea;
    const std::size_t nr = static_cast<std::size_t>(p.nratec);
    const std::size_t c0 = static_cast<std::size_t>(xe_idx) * nr;
    const std::size_t c1 = static_cast<std::size_t>(xe_idx + 1) * nr;
    const Real m_val = tv.metals[c0 + idx] * (Real(1.0) - dlogxe) * (Real(1.0) - dlogT) +
                       tv.metals[c0 + idx + 1] * (Real(1.0) - dlogxe) * dlogT +
                       tv.metals[c1 + idx] * dlogxe * (Real(1.0) - dlogT) +
                       tv.metals[c1 + idx + 1] * dlogxe * dlogT;
    const Real m_cmb =
        tv.metals[c0 + p.tcmb_idx] * (Real(1.0) - dlogxe) * (Real(1.0) - p.dlogTcmb) +
        tv.metals[c0 + p.tcmb_idx + 1] * (Real(1.0) - dlogxe) * p.dlogTcmb +
        tv.metals[c1 + p.tcmb_idx] * dlogxe * (Real(1.0) - p.dlogTcmb) +
        tv.metals[c1 + p.tcmb_idx + 1] * dlogxe * p.dlogTcmb;
    const Real xi = enzo::min(Real(3.0), metal / (d * p.z_solar));
    edot -= static_cast<double>(m_val - m_cmb) * static_cast<double>(d) * static_cast<double>(d) *
            static_cast<double>(xi / Real(0.1));
  } else if (p.imcool == 3 && tv.cl_cooling != nullptr && tv.cl_rank >= 1) {
    edot +=
        static_cast<double>(rc_cloudy_edot(tv, p, d, de, rhoH, metallicity, logtem, cloudy_cache));
  }

  out.edot = edot;
  out.p2d = p2d;
  out.tgas = tgas;
  out.tdust = tdust;
  out.metallicity = metallicity;
  out.rhoH = rhoH;
  out.logtem = logtem;
  out.t1 = t1;
  out.t2 = t2;
  out.tdef = tdef;
  out.idx = idx;
  return out;
}

inline Real rc_fetch_proper_d(const Real *d_arr, const RateCoolParams &p, int x, int y,
                              int z) noexcept {
  const std::size_t c = (static_cast<std::size_t>(z) * static_cast<std::size_t>(p.dims[1]) +
                         static_cast<std::size_t>(y)) *
                            static_cast<std::size_t>(p.dims[0]) +
                        static_cast<std::size_t>(x);
  return d_arr[c] * p.inv_a3;
}

[[gnu::noinline]] inline Real rc_sobolev_divrho(const Real *d_arr, const RateCoolParams &p, int ix,
                                                int iy, int iz, Real d_center) noexcept {
  const int nx = p.dims[0];
  const int ny = p.dims[1];
  const int nz = p.dims[2];
  Real divrho = p.tiny_val;
  if (ix + 1 < nx) {
    const Real dr = rc_fetch_proper_d(d_arr, p, ix + 1, iy, iz) - d_center;
    if (dr < Real(0.0))
      divrho += dr;
  }
  if (ix - 1 >= 0) {
    const Real dr = rc_fetch_proper_d(d_arr, p, ix - 1, iy, iz) - d_center;
    if (dr < Real(0.0))
      divrho += dr;
  }
  if (iy + 1 < ny) {
    const Real dr = rc_fetch_proper_d(d_arr, p, ix, iy + 1, iz) - d_center;
    if (dr < Real(0.0))
      divrho += dr;
  }
  if (iy - 1 >= 0) {
    const Real dr = rc_fetch_proper_d(d_arr, p, ix, iy - 1, iz) - d_center;
    if (dr < Real(0.0))
      divrho += dr;
  }
  if (iz + 1 < nz) {
    const Real dr = rc_fetch_proper_d(d_arr, p, ix, iy, iz + 1) - d_center;
    if (dr < Real(0.0))
      divrho += dr;
  }
  if (iz - 1 >= 0) {
    const Real dr = rc_fetch_proper_d(d_arr, p, ix, iy, iz - 1) - d_center;
    if (dr < Real(0.0))
      divrho += dr;
  }
  return divrho;
}

/* Advance a single cell's coupled rate+cool subcycle in-place from [iter_start, iter_end].
   Returns true iff the cell converged within the iteration budget. */
template <bool kSpec9Cloudy4D = false>
ENZO_RC_ALWAYS_INLINE bool rc_advance_rate_cool_cell(
    const RateCoolTableView &tv, const RateCoolParams &p, StiffCellWorkItem &st, Real ke_spec,
    Real kphHI_v, Real kphHeI_v, Real kphHeII_v, Real kdissH2I_v, Real photogamma_v,
    double edot_rt_he_v, Real divrho_sobolev, int iter_start, int iter_end) noexcept {
  if (!(p.dt > Real(0.0))) {
    return true;
  }
  bool converged = false;
  CloudyCellCache cloudy_cache{};
  rc_init_cloudy_cell_cache(tv, p, st.d, st.metal, cloudy_cache);

  for (int iter = iter_start; iter <= iter_end; ++iter) {
    st.iter = iter;
    const CoolStepOut cs = rc_eval_cool_multi_cell<kSpec9Cloudy4D>(
        tv, p, st.d, st.e, st.ge, ke_spec, st.de, st.HI, st.HII, st.HeI, st.HeII, st.HeIII, st.HM,
        st.H2I, st.H2II, st.HDI, st.metal, photogamma_v, edot_rt_he_v, st.tgasold, iter,
        &cloudy_cache);
    const bool same_t = (iter == 1) || (cs.tgas == st.tgasold);
    st.tgasold = cs.tgas;

    /* lookup_cool_rates1d (at tgas, NOT 0.5*(tgas+tgasold)) */
    const LogTempBin r_bin =
        same_t ? LogTempBin{cs.logtem, cs.t1, cs.t2, cs.tdef, cs.idx}
               : rc_log_temp_bin(cs.tgas, p.logtem0, p.logtem9, p.dlogtem, p.nratec, true);
    const int r_idx = r_bin.idx;
    const Real r_t1 = r_bin.t1;
    const Real r_t2 = r_bin.t2;
    const Real r_tdef = r_bin.tdef;

    if constexpr (kSpec9Cloudy4D) {
      /* Low-register streaming path for 9-species + 4D Cloudy + Moray RT:
         compute expensive transcendental rates (k13, k31s) first with zero rate tables
         live, then stream L1-cached 1D rate lookups on demand to cut register pressure
         and increase GPU SM occupancy. */
      auto lk = [&](const Real *tab) noexcept -> Real { return rc_interp1d(tab, r_idx, r_tdef); };

      Real k13 = p.tiny_val;
      if (cs.tgas >= Real(500.0) && cs.tgas < Real(1.0e6)) {
        const Real nh_loc = enzo::min(st.HI * p.dom, Real(1.0e9));
        const std::size_t nr = static_cast<std::size_t>(p.nratec);
        const Real d1 = lk(tv.k13dd + 0 * nr);
        const Real d2 = lk(tv.k13dd + 1 * nr);
        const Real d3 = lk(tv.k13dd + 2 * nr);
        const Real d4 = lk(tv.k13dd + 3 * nr);
        const Real d5 = lk(tv.k13dd + 4 * nr);
        const Real d6 = lk(tv.k13dd + 5 * nr);
        const Real d7 = lk(tv.k13dd + 6 * nr);
        const Real lg = d1 - d2 / (Real(1.0) + enzo::pow(nh_loc / d5, d7)) + d3 -
                        d4 / (Real(1.0) + enzo::pow(nh_loc / d6, d7));
        k13 = enzo::max(rc_pow10(lg), p.tiny_val);
      }

      Real k31s = p.k31 + kdissH2I_v;
      {
        const Real l_sob =
            enzo::min(p.dx_cgs * st.d / (Real(2.0) * enzo::abs(divrho_sobolev)), p.xbase1);
        const Real N_H2 = p.dom * st.H2I * l_sob;
        const Real x_sh = Real(2.0e-15) * N_H2;
        const Real b_dop = Real(1.0e-5) * enzo::sqrt(Real(kboltz / mh) * cs.tgas);
        const Real sq1x = enzo::sqrt(Real(1.0) + x_sh);
        const Real f_sh = Real(0.965) / enzo::pow(Real(1.0) + x_sh / b_dop, Real(1.1)) +
                          Real(0.035) * enzo::exp(-Real(8.5e-4) * sq1x) / sq1x;
        k31s *= f_sh;
      }

      const Real k1 = lk(tv.k1);
      const Real k2 = lk(tv.k2);
      const Real k22 = lk(tv.k22);
      const Real k24s = p.k24;
      const Real k25s = p.k25;
      const Real k26s = p.k26;

      /* rate_timestep: dedot, HIdot, Omukai H2 formation heating */
      double edot = cs.edot;
      Real HIdot = -k1 * st.de * st.HI - lk(tv.k7) * st.de * st.HI - lk(tv.k8) * st.HM * st.HI -
                   lk(tv.k9) * st.HII * st.HI - Real(0.5) * lk(tv.k10) * st.H2II * st.HI -
                   Real(2.0) * k22 * st.HI * st.HI * st.HI + k2 * st.HII * st.de +
                   k13 * st.HI * st.H2I + Real(0.5) * lk(tv.k11) * st.HII * st.H2I +
                   lk(tv.k12) * st.de * st.H2I + lk(tv.k14) * st.HM * st.de +
                   lk(tv.k15) * st.HM * st.HI + Real(2.0) * lk(tv.k16) * st.HM * st.HII +
                   lk(tv.k18) * st.H2II * st.de + Real(0.5) * lk(tv.k19) * st.H2II * st.HM -
                   k24s * st.HI + k31s * st.H2I - kphHI_v * st.HI;

      Real dedot =
          k1 * st.HI * st.de + Real(0.25) * lk(tv.k3) * st.HeI * st.de +
          Real(0.25) * lk(tv.k5) * st.HeII * st.de + lk(tv.k8) * st.HM * st.HI +
          lk(tv.k15) * st.HM * st.HI + lk(tv.k17) * st.HM * st.HII + lk(tv.k14) * st.HM * st.de -
          k2 * st.HII * st.de - Real(0.25) * lk(tv.k4) * st.HeII * st.de -
          Real(0.25) * lk(tv.k6) * st.HeIII * st.de - lk(tv.k7) * st.HI * st.de -
          Real(0.5) * lk(tv.k18) * st.H2II * st.de +
          (k24s * st.HI + Real(0.25) * k25s * st.HeII + Real(0.25) * k26s * st.HeI) +
          kphHI_v * st.HI + Real(0.25) * kphHeI_v * st.HeI + Real(0.25) * kphHeII_v * st.HeII;

      double H2delta = static_cast<double>(st.HI) *
                       (4.48 * static_cast<double>(k22) * static_cast<double>(st.HI) *
                            static_cast<double>(st.HI) -
                        4.48 * static_cast<double>(k13) * static_cast<double>(st.H2I) * 0.5);
      if (H2delta > 0.0) {
        const double h2heatfac =
            1.0 /
            (1.0 + static_cast<double>(lk(tv.ncrn)) /
                       (static_cast<double>(p.dom) *
                        (static_cast<double>(st.HI) * static_cast<double>(lk(tv.ncrd1)) +
                         static_cast<double>(st.H2I) * 0.5 * static_cast<double>(lk(tv.ncrd2)))));
        H2delta *= h2heatfac;
      }
      edot += static_cast<double>(p.chunit) * H2delta;

      /* Subcycle timestep limiter */
      if (enzo::abs(dedot) < p.tiny_val) {
        dedot = enzo::min(p.tiny_val, st.de);
      }
      if (enzo::abs(HIdot) < p.tiny_val) {
        HIdot = enzo::min(p.tiny_val, st.HI);
      }
      if (enzo::min(enzo::abs(k1 * st.de * st.HI), enzo::abs(k2 * st.HII * st.de)) /
              enzo::max(enzo::abs(dedot), enzo::abs(HIdot)) >
          Real(1.0e6)) {
        dedot = p.tiny_val;
        HIdot = p.tiny_val;
      }
      if (iter > 50) {
        dedot = enzo::min(enzo::abs(dedot), enzo::abs(st.dedot_prev));
        HIdot = enzo::min(enzo::abs(HIdot), enzo::abs(st.HIdot_prev));
      }

      const Real olddtit = st.dtit;
      Real dtit = enzo::min(
          enzo::min(enzo::abs(Real(0.1) * st.de / dedot), enzo::abs(Real(0.1) * st.HI / HIdot)),
          enzo::min(p.dt - st.ttot, Real(0.5) * p.dt));

      if (st.d * p.dom > Real(1.0e8) && edot > 0.0 && kphHI_v < Real(0.0)) {
        dtit = rc_three_body_eq_dt(tv, p, st.d, cs.tgas, cs.p2d, k13, k22, r_idx, r_t1, r_t2, edot,
                                   dtit);
      }
      if (iter > 10) {
        dtit = enzo::min(olddtit * Real(1.5), dtit);
      }

      const Real energy = enzo::max(cs.p2d / (p.gamma - Real(1.0)), p.tiny_val);
      if (cs.tgas <= Real(1.01) * p.temstart && edot < 0.0) {
        edot = static_cast<double>(p.tiny_val);
      }
      if (enzo::abs(edot) < static_cast<double>(p.tiny_val)) {
        edot = static_cast<double>(p.tiny_val);
      }
      const Real dt_cool = static_cast<Real>(enzo::abs(0.1 * static_cast<double>(energy) / edot));
      dtit = enzo::min(dt_cool, enzo::min(p.dt - st.ttot, dtit));
      st.dtit = dtit;

      /* Update total and gas energy */
      const Real de_step =
          static_cast<Real>(edot / static_cast<double>(st.d) * static_cast<double>(dtit));
      st.e += de_step;
      st.ge += de_step;

      /* Helium */
      const Real k3 = lk(tv.k3);
      const Real k4 = lk(tv.k4);
      const Real k5 = lk(tv.k5);
      const Real k6 = lk(tv.k6);
      const Real sc_hei = k4 * st.HeII * st.de;
      const Real ac_hei = k3 * st.de + k26s + kphHeI_v;
      const Real HeIp = (sc_hei * dtit + st.HeI) / (Real(1.0) + ac_hei * dtit);

      const Real sc_heii =
          k3 * HeIp * st.de + k6 * st.HeIII * st.de + k26s * HeIp + kphHeI_v * HeIp;
      const Real ac_heii = k4 * st.de + k5 * st.de + k25s + kphHeII_v;
      const Real HeIIp = (sc_heii * dtit + st.HeII) / (Real(1.0) + ac_heii * dtit);

      const Real sc_heiii = k5 * HeIIp * st.de + k25s * HeIIp + kphHeII_v * HeIIp;
      const Real ac_heiii = k6 * st.de;
      const Real HeIIIp = (sc_heiii * dtit + st.HeIII) / (Real(1.0) + ac_heiii * dtit);

      /* Hydrogen & H2 */
      const Real sc_hi = k2 * st.HII * st.de + k13 * st.HI * st.H2I +
                         Real(0.5) * lk(tv.k11) * st.HII * st.H2I + lk(tv.k12) * st.de * st.H2I +
                         lk(tv.k14) * st.HM * st.de + lk(tv.k15) * st.HM * st.HI +
                         Real(2.0) * lk(tv.k16) * st.HM * st.HII + lk(tv.k18) * st.H2II * st.de +
                         Real(0.5) * lk(tv.k19) * st.H2II * st.HM + k31s * st.H2I;
      const Real ac_hi = k1 * st.de + lk(tv.k7) * st.de + lk(tv.k8) * st.HM + lk(tv.k9) * st.HII +
                         Real(0.5) * lk(tv.k10) * st.H2II + Real(2.0) * k22 * st.HI * st.HI + k24s +
                         kphHI_v;
      const Real HIp = (sc_hi * dtit + st.HI) / (Real(1.0) + ac_hi * dtit);

      const Real sc_hii = k1 * st.HI * st.de + Real(0.5) * lk(tv.k10) * st.H2II * st.HI +
                          k24s * st.HI + kphHI_v * st.HI;
      const Real ac_hii = k2 * st.de + lk(tv.k9) * st.HI + Real(0.5) * lk(tv.k11) * st.H2I +
                          lk(tv.k16) * st.HM + lk(tv.k17) * st.HM;
      const Real HIIp = (sc_hii * dtit + st.HII) / (Real(1.0) + ac_hii * dtit);

      const Real sc_e = lk(tv.k8) * st.HM * st.HI + lk(tv.k15) * st.HM * st.HI +
                        lk(tv.k17) * st.HM * st.HII + k24s * HIp + Real(0.25) * k25s * HeIIp +
                        Real(0.25) * k26s * HeIp + kphHI_v * HIp + Real(0.25) * kphHeI_v * HeIp +
                        Real(0.25) * kphHeII_v * HeIIp;
      const Real ac_e =
          -(k1 * st.HI - k2 * st.HII + Real(0.25) * k3 * st.HeI - Real(0.25) * k6 * st.HeIII +
            Real(0.25) * k5 * st.HeII - Real(0.25) * k4 * st.HeII + lk(tv.k14) * st.HM -
            lk(tv.k7) * st.HI - Real(0.5) * lk(tv.k18) * st.H2II);
      const Real dep = (sc_e * dtit + st.de) / (Real(1.0) + ac_e * dtit);

      const Real sc_h2 =
          Real(2.0) * (lk(tv.k8) * st.HM * st.HI + Real(0.5) * lk(tv.k10) * st.H2II * st.HI +
                       Real(0.5) * lk(tv.k19) * st.H2II * st.HM + k22 * st.HI * st.HI * st.HI);
      const Real ac_h2 = k13 * st.HI + lk(tv.k11) * st.HII + lk(tv.k12) * st.de + p.k29 + k31s;
      const Real H2Ip = (sc_h2 * dtit + st.H2I) / (Real(1.0) + ac_h2 * dtit);

      const Real HMp =
          (lk(tv.k7) * HIp * dep) / ((lk(tv.k8) + lk(tv.k15)) * HIp +
                                     (lk(tv.k16) + lk(tv.k17)) * HIIp + lk(tv.k14) * dep + p.k27);

      const Real H2IIp = Real(2.0) *
                         (lk(tv.k9) * HIp * HIIp + Real(0.5) * lk(tv.k11) * H2Ip * HIIp +
                          lk(tv.k17) * HMp * HIIp + p.k29 * H2Ip) /
                         (lk(tv.k10) * HIp + lk(tv.k18) * dep + lk(tv.k19) * HMp + (p.k28 + p.k30));

      const Real inv_dtit = Real(1.0) / enzo::max(dtit, p.tiny_val);
      st.HIdot_prev = enzo::abs(st.HI - HIp) * inv_dtit;
      st.HI = enzo::max(HIp, p.tiny_val);
      st.HII = enzo::max(HIIp, p.tiny_val);
      st.HeI = enzo::max(HeIp, p.tiny_val);
      st.HeII = enzo::max(HeIIp, p.tiny_val);
      st.HeIII = enzo::max(HeIIIp, Real(1.0e-5) * p.tiny_val);

      const Real de_old = st.de;
      st.de = st.HII + Real(0.25) * st.HeII + Real(0.5) * st.HeIII - st.HM + Real(0.5) * st.H2II;
      st.dedot_prev = enzo::abs(st.de - de_old) * inv_dtit;

      st.HM = enzo::max(HMp, p.tiny_val);
      st.H2I = enzo::max(H2Ip, p.tiny_val);
      st.H2II = enzo::max(H2IIp, p.tiny_val);

      st.ttot = enzo::min(st.ttot + dtit, p.dt);
      if (enzo::abs(p.dt - st.ttot) <= Real(0.001) * p.dt) {
        converged = true;
        break;
      }
      continue;
    }

    const Real k1 = rc_interp1d(tv.k1, r_idx, r_tdef);
    const Real k2 = rc_interp1d(tv.k2, r_idx, r_tdef);
    const Real k3 = rc_interp1d(tv.k3, r_idx, r_tdef);
    const Real k4 = rc_interp1d(tv.k4, r_idx, r_tdef);
    const Real k5 = rc_interp1d(tv.k5, r_idx, r_tdef);
    const Real k6 = rc_interp1d(tv.k6, r_idx, r_tdef);

    Real k7 = Real(0.0), k8 = Real(0.0), k9 = Real(0.0), k10 = Real(0.0), k11 = Real(0.0),
         k12 = Real(0.0), k13 = Real(0.0), k14 = Real(0.0), k15 = Real(0.0), k16 = Real(0.0),
         k17 = Real(0.0), k18 = Real(0.0), k19 = Real(0.0), k22 = Real(0.0);
    Real ncrn = Real(0.0), ncrd1 = Real(0.0), ncrd2 = Real(0.0);
    if (kSpec9Cloudy4D || p.ispecies > 1) {
      k7 = rc_interp1d(tv.k7, r_idx, r_tdef);
      k8 = rc_interp1d(tv.k8, r_idx, r_tdef);
      k9 = rc_interp1d(tv.k9, r_idx, r_tdef);
      k10 = rc_interp1d(tv.k10, r_idx, r_tdef);
      k11 = rc_interp1d(tv.k11, r_idx, r_tdef);
      k12 = rc_interp1d(tv.k12, r_idx, r_tdef);
      k13 = rc_interp1d(tv.k13, r_idx, r_tdef);
      k14 = rc_interp1d(tv.k14, r_idx, r_tdef);
      k15 = rc_interp1d(tv.k15, r_idx, r_tdef);
      k16 = rc_interp1d(tv.k16, r_idx, r_tdef);
      k17 = rc_interp1d(tv.k17, r_idx, r_tdef);
      k18 = rc_interp1d(tv.k18, r_idx, r_tdef);
      k19 = rc_interp1d(tv.k19, r_idx, r_tdef);
      k22 = rc_interp1d(tv.k22, r_idx, r_tdef);
      ncrn = rc_interp1d(tv.ncrn, r_idx, r_tdef);
      ncrd1 = rc_interp1d(tv.ncrd1, r_idx, r_tdef);
      ncrd2 = rc_interp1d(tv.ncrd2, r_idx, r_tdef);
      if (kSpec9Cloudy4D || p.ithreebody == 0) {
        const Real nh_loc = enzo::min(st.HI * p.dom, Real(1.0e9));
        k13 = p.tiny_val;
        if (cs.tgas >= Real(500.0) && cs.tgas < Real(1.0e6)) {
          const std::size_t nr = static_cast<std::size_t>(p.nratec);
          const Real d1 = rc_interp1d(tv.k13dd + 0 * nr, r_idx, r_tdef);
          const Real d2 = rc_interp1d(tv.k13dd + 1 * nr, r_idx, r_tdef);
          const Real d3 = rc_interp1d(tv.k13dd + 2 * nr, r_idx, r_tdef);
          const Real d4 = rc_interp1d(tv.k13dd + 3 * nr, r_idx, r_tdef);
          const Real d5 = rc_interp1d(tv.k13dd + 4 * nr, r_idx, r_tdef);
          const Real d6 = rc_interp1d(tv.k13dd + 5 * nr, r_idx, r_tdef);
          const Real d7 = rc_interp1d(tv.k13dd + 6 * nr, r_idx, r_tdef);
          const Real lg = d1 - d2 / (Real(1.0) + enzo::pow(nh_loc / d5, d7)) + d3 -
                          d4 / (Real(1.0) + enzo::pow(nh_loc / d6, d7));
          k13 = enzo::max(rc_pow10(lg), p.tiny_val);
        }
      }
    }

    Real k50 = Real(0.0), k51 = Real(0.0), k52 = Real(0.0), k53 = Real(0.0), k54 = Real(0.0),
         k55 = Real(0.0), k56 = Real(0.0);
    if constexpr (!kSpec9Cloudy4D) {
      if (p.ispecies > 2) {
        k50 = rc_interp1d(tv.k50, r_idx, r_tdef);
        k51 = rc_interp1d(tv.k51, r_idx, r_tdef);
        k52 = rc_interp1d(tv.k52, r_idx, r_tdef);
        k53 = rc_interp1d(tv.k53, r_idx, r_tdef);
        k54 = rc_interp1d(tv.k54, r_idx, r_tdef);
        k55 = rc_interp1d(tv.k55, r_idx, r_tdef);
        k56 = rc_interp1d(tv.k56, r_idx, r_tdef);
      }
    }

    Real h2dust_v = Real(0.0);
    if constexpr (!kSpec9Cloudy4D) {
      if (p.idust > 0 && tv.h2dust != nullptr) {
        if (cs.tdust > p.dtemend) {
          h2dust_v = p.tiny_val;
        } else {
          const LogTempBin d_bin =
              rc_log_temp_bin(cs.tdust, p.d_logtem0, p.d_logtem9, p.d_dlogtem, p.ndratec, false);
          const std::size_t nr = static_cast<std::size_t>(p.nratec);
          const Real di1 =
              rc_interp1d(tv.h2dust + static_cast<std::size_t>(d_bin.idx) * nr, r_idx, r_tdef);
          const Real di2 =
              rc_interp1d(tv.h2dust + static_cast<std::size_t>(d_bin.idx + 1) * nr, r_idx, r_tdef);
          h2dust_v = (di1 + (di2 - di1) * d_bin.tdef) * cs.metallicity;
        }
      }
    }

    Real k24s = p.k24;
    Real k25s = p.k25;
    Real k26s = p.k26;
    if constexpr (!kSpec9Cloudy4D) {
      if (p.iradshield == 1) {
        k24s *= enzo::exp(-st.HI * p.avgsighp * p.dom);
        k25s *= enzo::exp(-st.HeII * p.avgsighe2p * p.dom);
        k26s *= enzo::exp(-st.HeI * p.avgsighep * p.dom);
      }
      if (p.iradtype == 8) {
        const Real x = enzo::max(st.HII / (st.HI + st.HII), Real(1.0e-4));
        const Real f1 =
            Real(0.3908) * enzo::pow(Real(1.0) - enzo::pow(x, Real(0.4092)), Real(1.7592));
        k24s += f1 * (p.piHI + Real(0.08) * p.piHeI) * p.k24_sec_fac;
        const Real f2 =
            Real(0.0554) * enzo::pow(Real(1.0) - enzo::pow(x, Real(0.4614)), Real(1.666));
        k26s += f2 * (p.piHI / Real(0.08) + p.piHeI) * p.k26_sec_fac;
      }
    }

    Real k31s = Real(0.0);
    if constexpr (kSpec9Cloudy4D) {
      k31s = p.k31 + kdissH2I_v;
      const Real l_sob =
          enzo::min(p.dx_cgs * st.d / (Real(2.0) * enzo::abs(divrho_sobolev)), p.xbase1);
      const Real N_H2 = p.dom * st.H2I * l_sob;
      const Real x_sh = Real(2.0e-15) * N_H2;
      const Real b_dop = Real(1.0e-5) * enzo::sqrt(Real(kboltz / mh) * cs.tgas);
      const Real sq1x = enzo::sqrt(Real(1.0) + x_sh);
      const Real f_sh = Real(0.965) / enzo::pow(Real(1.0) + x_sh / b_dop, Real(1.1)) +
                        Real(0.035) * enzo::exp(-Real(8.5e-4) * sq1x) / sq1x;
      k31s *= f_sh;
    } else if (p.ispecies > 1) {
      k31s = (p.iradtrans == 0) ? p.k31 : (p.k31 + kdissH2I_v);
      if (p.iradshield == 2 || p.iradshield == 3) {
        const Real l_sob =
            enzo::min(p.dx_cgs * st.d / (Real(2.0) * enzo::abs(divrho_sobolev)), p.xbase1);
        const Real N_H2 = p.dom * st.H2I * l_sob;
        const Real x_sh = Real(2.0e-15) * N_H2;
        const Real b_dop = Real(1.0e-5) * enzo::sqrt(Real(kboltz / mh) * cs.tgas);
        Real alpha = Real(1.1);
        if (p.iradshield == 3) {
          const Real lt = enzo::log10(cs.tgas);
          const Real a1 = Real(0.8711) * lt - Real(1.928);
          const Real a2 = -Real(0.9639) * lt + Real(3.892);
          alpha = a1 * enzo::exp(-Real(0.2856) * enzo::log10(st.d * p.dom / Real(1.22))) + a2;
        }
        const Real sq1x = enzo::sqrt(Real(1.0) + x_sh);
        const Real f_sh = Real(0.965) / enzo::pow(Real(1.0) + x_sh / b_dop, alpha) +
                          Real(0.035) * enzo::exp(-Real(8.5e-4) * sq1x) / sq1x;
        k31s *= f_sh;
      }
    }

    /* rate_timestep: dedot, HIdot, Omukai H2 formation heating */
    double edot = cs.edot;
    Real dedot = Real(0.0);
    Real HIdot = Real(0.0);
    if (!kSpec9Cloudy4D && p.ispecies == 1) {
      dedot = k1 * st.HI * st.de + Real(0.25) * k3 * st.HeI * st.de +
              Real(0.25) * k5 * st.HeII * st.de - k2 * st.HII * st.de -
              Real(0.25) * k4 * st.HeII * st.de - Real(0.25) * k6 * st.HeIII * st.de +
              (k24s * st.HI + Real(0.25) * k25s * st.HeII + Real(0.25) * k26s * st.HeI);
      HIdot = -k1 * st.HI * st.de + k2 * st.HII * st.de - k24s * st.HI;
    } else {
      HIdot = -k1 * st.de * st.HI - k7 * st.de * st.HI - k8 * st.HM * st.HI - k9 * st.HII * st.HI -
              Real(0.5) * k10 * st.H2II * st.HI - Real(2.0) * k22 * st.HI * st.HI * st.HI +
              k2 * st.HII * st.de + k13 * st.HI * st.H2I + Real(0.5) * k11 * st.HII * st.H2I +
              k12 * st.de * st.H2I + k14 * st.HM * st.de + k15 * st.HM * st.HI +
              Real(2.0) * k16 * st.HM * st.HII + k18 * st.H2II * st.de +
              Real(0.5) * k19 * st.H2II * st.HM - k24s * st.HI + k31s * st.H2I;
      if constexpr (!kSpec9Cloudy4D) {
        if (p.idust > 0) {
          HIdot -= Real(2.0) * h2dust_v * cs.rhoH;
        }
      }
      dedot = k1 * st.HI * st.de + Real(0.25) * k3 * st.HeI * st.de +
              Real(0.25) * k5 * st.HeII * st.de + k8 * st.HM * st.HI + k15 * st.HM * st.HI +
              k17 * st.HM * st.HII + k14 * st.HM * st.de - k2 * st.HII * st.de -
              Real(0.25) * k4 * st.HeII * st.de - Real(0.25) * k6 * st.HeIII * st.de -
              k7 * st.HI * st.de - Real(0.5) * k18 * st.H2II * st.de +
              (k24s * st.HI + Real(0.25) * k25s * st.HeII + Real(0.25) * k26s * st.HeI);

      const double h2heatfac =
          1.0 / (1.0 + static_cast<double>(ncrn) /
                           (static_cast<double>(p.dom) *
                            (static_cast<double>(st.HI) * static_cast<double>(ncrd1) +
                             static_cast<double>(st.H2I) * 0.5 * static_cast<double>(ncrd2))));
      double H2delta = static_cast<double>(st.HI) *
                       (4.48 * static_cast<double>(k22) * static_cast<double>(st.HI) *
                            static_cast<double>(st.HI) -
                        4.48 * static_cast<double>(k13) * static_cast<double>(st.H2I) * 0.5);
      if (H2delta > 0.0) {
        H2delta *= h2heatfac;
      }
      if constexpr (!kSpec9Cloudy4D) {
        if (p.idust > 0) {
          H2delta += static_cast<double>(h2dust_v) * static_cast<double>(st.HI) *
                     static_cast<double>(cs.rhoH) * (0.2 + 4.2 * h2heatfac);
        }
      }
      edot += static_cast<double>(p.chunit) * H2delta;
    }

    if (kSpec9Cloudy4D || p.iradtrans == 1) {
      HIdot -= kphHI_v * st.HI;
      dedot += kphHI_v * st.HI;
      if (kSpec9Cloudy4D || p.irt_honly == 0) {
        dedot += Real(0.25) * kphHeI_v * st.HeI + Real(0.25) * kphHeII_v * st.HeII;
      }
    }

    /* Subcycle timestep limiter */
    if (enzo::abs(dedot) < p.tiny_val) {
      dedot = enzo::min(p.tiny_val, st.de);
    }
    if (enzo::abs(HIdot) < p.tiny_val) {
      HIdot = enzo::min(p.tiny_val, st.HI);
    }
    if (enzo::min(enzo::abs(k1 * st.de * st.HI), enzo::abs(k2 * st.HII * st.de)) /
            enzo::max(enzo::abs(dedot), enzo::abs(HIdot)) >
        Real(1.0e6)) {
      dedot = p.tiny_val;
      HIdot = p.tiny_val;
    }
    if (iter > 50) {
      dedot = enzo::min(enzo::abs(dedot), enzo::abs(st.dedot_prev));
      HIdot = enzo::min(enzo::abs(HIdot), enzo::abs(st.HIdot_prev));
    }

    const Real olddtit = st.dtit;
    Real dtit = enzo::min(
        enzo::min(enzo::abs(Real(0.1) * st.de / dedot), enzo::abs(Real(0.1) * st.HI / HIdot)),
        enzo::min(p.dt - st.ttot, Real(0.5) * p.dt));

    /* 3-body H2 equilibrium limiter (solve_rate_cool.F90 lines 555-596) */
    if (st.d * p.dom > Real(1.0e8) && edot > 0.0 && (kSpec9Cloudy4D || p.ispecies > 1) &&
        ((!kSpec9Cloudy4D && p.iradtrans == 0) ||
         ((kSpec9Cloudy4D || p.iradtrans == 1) && kphHI_v < Real(0.0)))) {
      dtit = rc_three_body_eq_dt(tv, p, st.d, cs.tgas, cs.p2d, k13, k22, r_idx, r_t1, r_t2, edot,
                                 dtit);
    }
    if (iter > 10) {
      dtit = enzo::min(olddtit * Real(1.5), dtit);
    }

    const Real energy = enzo::max(cs.p2d / (p.gamma - Real(1.0)), p.tiny_val);
    if (cs.tgas <= Real(1.01) * p.temstart && edot < 0.0) {
      edot = static_cast<double>(p.tiny_val);
    }
    if (enzo::abs(edot) < static_cast<double>(p.tiny_val)) {
      edot = static_cast<double>(p.tiny_val);
    }
    const Real dt_cool = static_cast<Real>(enzo::abs(0.1 * static_cast<double>(energy) / edot));
    dtit = enzo::min(dt_cool, enzo::min(p.dt - st.ttot, dtit));
    st.dtit = dtit;

    /* Update total and gas energy */
    const Real de_step =
        static_cast<Real>(edot / static_cast<double>(st.d) * static_cast<double>(dtit));
    st.e += de_step;
    if (kSpec9Cloudy4D || p.idual == 1) {
      st.ge += de_step;
    }

    /* step_rate: linearly implicit Gauss-Seidel BDF sweep */
    Real HIp = st.HI, HIIp = st.HII, dep = st.de;
    if constexpr (!kSpec9Cloudy4D) {
      if (p.ispecies == 1) {
        Real sc_hi = k2 * st.HII * st.de;
        Real ac_hi = k1 * st.de + k24s + ((p.iradtrans == 1) ? kphHI_v : Real(0.0));
        HIp = (sc_hi * dtit + st.HI) / (Real(1.0) + ac_hi * dtit);

        Real sc_hii =
            k1 * HIp * st.de + k24s * HIp + ((p.iradtrans == 1) ? (kphHI_v * HIp) : Real(0.0));
        Real ac_hii = k2 * st.de;
        HIIp = (sc_hii * dtit + st.HII) / (Real(1.0) + ac_hii * dtit);

        Real sc_e = k24s * st.HI + Real(0.25) * k25s * st.HeII + Real(0.25) * k26s * st.HeI;
        if (p.iradtrans == 1) {
          sc_e += kphHI_v * st.HI;
          if (p.irt_honly == 0) {
            sc_e += Real(0.25) * kphHeI_v * st.HeI + Real(0.25) * kphHeII_v * st.HeII;
          }
        }
        const Real ac_e =
            -(k1 * st.HI - k2 * st.HII + Real(0.25) * k3 * st.HeI - Real(0.25) * k6 * st.HeIII +
              Real(0.25) * k5 * st.HeII - Real(0.25) * k4 * st.HeII);
        dep = (sc_e * dtit + st.de) / (Real(1.0) + ac_e * dtit);
      }
    }

    /* Helium */
    const Real sc_hei = k4 * st.HeII * st.de;
    const Real ac_hei =
        k3 * st.de + k26s +
        ((kSpec9Cloudy4D || (p.iradtrans == 1 && p.irt_honly == 0)) ? kphHeI_v : Real(0.0));
    const Real HeIp = (sc_hei * dtit + st.HeI) / (Real(1.0) + ac_hei * dtit);

    const Real sc_heii =
        k3 * HeIp * st.de + k6 * st.HeIII * st.de + k26s * HeIp +
        ((kSpec9Cloudy4D || (p.iradtrans == 1 && p.irt_honly == 0)) ? (kphHeI_v * HeIp)
                                                                    : Real(0.0));
    const Real ac_heii =
        k4 * st.de + k5 * st.de + k25s +
        ((kSpec9Cloudy4D || (p.iradtrans == 1 && p.irt_honly == 0)) ? kphHeII_v : Real(0.0));
    const Real HeIIp = (sc_heii * dtit + st.HeII) / (Real(1.0) + ac_heii * dtit);

    const Real sc_heiii =
        k5 * HeIIp * st.de + k25s * HeIIp +
        ((kSpec9Cloudy4D || (p.iradtrans == 1 && p.irt_honly == 0)) ? (kphHeII_v * HeIIp)
                                                                    : Real(0.0));
    const Real ac_heiii = k6 * st.de;
    const Real HeIIIp = (sc_heiii * dtit + st.HeIII) / (Real(1.0) + ac_heiii * dtit);

    Real HMp = st.HM, H2Ip = st.H2I, H2IIp = st.H2II;
    if (kSpec9Cloudy4D || p.ispecies > 1) {
      const Real sc_hi = k2 * st.HII * st.de + k13 * st.HI * st.H2I +
                         Real(0.5) * k11 * st.HII * st.H2I + k12 * st.de * st.H2I +
                         k14 * st.HM * st.de + k15 * st.HM * st.HI +
                         Real(2.0) * k16 * st.HM * st.HII + k18 * st.H2II * st.de +
                         Real(0.5) * k19 * st.H2II * st.HM + k31s * st.H2I;
      Real ac_hi = k1 * st.de + k7 * st.de + k8 * st.HM + k9 * st.HII + Real(0.5) * k10 * st.H2II +
                   Real(2.0) * k22 * st.HI * st.HI + k24s +
                   ((kSpec9Cloudy4D || p.iradtrans == 1) ? kphHI_v : Real(0.0));
      if constexpr (!kSpec9Cloudy4D) {
        if (p.idust > 0) {
          ac_hi += Real(2.0) * h2dust_v * cs.rhoH;
        }
      }
      HIp = (sc_hi * dtit + st.HI) / (Real(1.0) + ac_hi * dtit);

      const Real sc_hii = k1 * st.HI * st.de + Real(0.5) * k10 * st.H2II * st.HI + k24s * st.HI +
                          ((kSpec9Cloudy4D || p.iradtrans == 1) ? (kphHI_v * st.HI) : Real(0.0));
      const Real ac_hii =
          k2 * st.de + k9 * st.HI + Real(0.5) * k11 * st.H2I + k16 * st.HM + k17 * st.HM;
      HIIp = (sc_hii * dtit + st.HII) / (Real(1.0) + ac_hii * dtit);

      Real sc_e = k8 * st.HM * st.HI + k15 * st.HM * st.HI + k17 * st.HM * st.HII + k24s * HIp +
                  Real(0.25) * k25s * HeIIp + Real(0.25) * k26s * HeIp;
      if (kSpec9Cloudy4D || p.iradtrans == 1) {
        sc_e += kphHI_v * HIp;
        if (kSpec9Cloudy4D || p.irt_honly == 0) {
          sc_e += Real(0.25) * kphHeI_v * HeIp + Real(0.25) * kphHeII_v * HeIIp;
        }
      }
      const Real ac_e =
          -(k1 * st.HI - k2 * st.HII + Real(0.25) * k3 * st.HeI - Real(0.25) * k6 * st.HeIII +
            Real(0.25) * k5 * st.HeII - Real(0.25) * k4 * st.HeII + k14 * st.HM - k7 * st.HI -
            Real(0.5) * k18 * st.H2II);
      dep = (sc_e * dtit + st.de) / (Real(1.0) + ac_e * dtit);

      Real sc_h2 = Real(2.0) * (k8 * st.HM * st.HI + Real(0.5) * k10 * st.H2II * st.HI +
                                Real(0.5) * k19 * st.H2II * st.HM + k22 * st.HI * st.HI * st.HI);
      if constexpr (!kSpec9Cloudy4D) {
        if (p.idust > 0) {
          sc_h2 += Real(2.0) * h2dust_v * st.HI * cs.rhoH;
        }
      }
      const Real ac_h2 = k13 * st.HI + k11 * st.HII + k12 * st.de + p.k29 + k31s;
      H2Ip = (sc_h2 * dtit + st.H2I) / (Real(1.0) + ac_h2 * dtit);

      HMp = (k7 * HIp * dep) / ((k8 + k15) * HIp + (k16 + k17) * HIIp + k14 * dep + p.k27);

      H2IIp = Real(2.0) *
              (k9 * HIp * HIIp + Real(0.5) * k11 * H2Ip * HIIp + k17 * HMp * HIIp + p.k29 * H2Ip) /
              (k10 * HIp + k18 * dep + k19 * HMp + (p.k28 + p.k30));
    }

    Real DIp = st.DI, DIIp = st.DII, HDIp = st.HDI;
    if constexpr (!kSpec9Cloudy4D) {
      if (p.ispecies > 2) {
        const Real sc_di = k2 * st.DII * st.de + k51 * st.DII * st.HI +
                           (Real(2.0) / Real(3.0)) * k55 * st.HDI * st.HI;
        const Real ac_di = k1 * st.de + k50 * st.HII + Real(0.5) * k54 * st.H2I + k56 * st.HM +
                           k24s + ((p.iradtrans == 1) ? kphHI_v : Real(0.0));
        DIp = (sc_di * dtit + st.DI) / (Real(1.0) + ac_di * dtit);

        const Real sc_dii = k1 * st.DI * st.de + k50 * st.HII * st.DI +
                            (Real(2.0) / Real(3.0)) * k53 * st.HII * st.HDI + k24s * st.DI +
                            ((p.iradtrans == 1) ? (kphHI_v * st.DI) : Real(0.0));
        const Real ac_dii = k2 * st.de + k51 * st.HI + Real(0.5) * k52 * st.H2I;
        DIIp = (sc_dii * dtit + st.DII) / (Real(1.0) + ac_dii * dtit);

        const Real sc_hdi = Real(3.0) * (Real(0.25) * k52 * st.DII * st.H2I +
                                         Real(0.25) * k54 * st.DI * st.H2I + k56 * st.DI * st.HM);
        const Real ac_hdi = k53 * st.HII + k55 * st.HI;
        HDIp = (sc_hdi * dtit + st.HDI) / (Real(1.0) + ac_hdi * dtit);
      }
    }

    const Real inv_dtit = Real(1.0) / enzo::max(dtit, p.tiny_val);
    st.HIdot_prev = enzo::abs(st.HI - HIp) * inv_dtit;
    st.HI = enzo::max(HIp, p.tiny_val);
    st.HII = enzo::max(HIIp, p.tiny_val);
    st.HeI = enzo::max(HeIp, p.tiny_val);
    st.HeII = enzo::max(HeIIp, p.tiny_val);
    st.HeIII = enzo::max(HeIIIp, Real(1.0e-5) * p.tiny_val);

    const Real de_old = st.de;
    st.de = st.HII + Real(0.25) * st.HeII + Real(0.5) * st.HeIII;
    if (kSpec9Cloudy4D || p.ispecies > 1) {
      st.de = st.de - st.HM + Real(0.5) * st.H2II;
    }
    st.dedot_prev = enzo::abs(st.de - de_old) * inv_dtit;

    if (kSpec9Cloudy4D || p.ispecies > 1) {
      st.HM = enzo::max(HMp, p.tiny_val);
      st.H2I = enzo::max(H2Ip, p.tiny_val);
      st.H2II = enzo::max(H2IIp, p.tiny_val);
    }
    if constexpr (!kSpec9Cloudy4D) {
      if (p.ispecies > 2) {
        st.DI = enzo::max(DIp, p.tiny_val);
        st.DII = enzo::max(DIIp, p.tiny_val);
        st.HDI = enzo::max(HDIp, p.tiny_val);
      }
    }

    st.ttot = enzo::min(st.ttot + dtit, p.dt);
    if (enzo::abs(p.dt - st.ttot) <= Real(0.001) * p.dt) {
      converged = true;
      break;
    }
  }

  return converged;
}

/* Finalize make_consistent in-place (matches rate_cool_routines.F:1223) */
inline void rc_make_consistent(const RateCoolParams &p, StiffCellWorkItem &st) noexcept {
  const Real metalfree = (p.imetal == 1) ? (st.d - st.metal) : st.d;
  st.HI = enzo::abs(st.HI);
  st.HII = enzo::abs(st.HII);
  st.HeI = enzo::abs(st.HeI);
  st.HeII = enzo::abs(st.HeII);
  st.HeIII = enzo::abs(st.HeIII);
  Real totalH = st.HI + st.HII;
  const Real totalHe = st.HeI + st.HeII + st.HeIII;
  if (p.ispecies > 1) {
    st.HM = enzo::abs(st.HM);
    st.H2II = enzo::abs(st.H2II);
    st.H2I = enzo::abs(st.H2I);
    totalH += st.HM + st.H2I + st.H2II;
  }
  const Real correctH = p.fh * metalfree / totalH;
  st.HI *= correctH;
  st.HII *= correctH;
  const Real correctHe = (Real(1.0) - p.fh) * metalfree / totalHe;
  st.HeI *= correctHe;
  st.HeII *= correctHe;
  st.HeIII *= correctHe;
  if (p.ispecies > 1) {
    st.HM *= correctH;
    st.H2II *= correctH;
    st.H2I *= correctH;
  }
  if (p.ispecies > 2) {
    st.DI = enzo::abs(st.DI);
    st.DII = enzo::abs(st.DII);
    st.HDI = enzo::abs(st.HDI);
    const Real totalD = st.DI + st.DII + (Real(2.0) / Real(3.0)) * st.HDI;
    const Real correctD = p.fh * p.dtoh * metalfree / totalD;
    st.DI *= correctD;
    st.DII *= correctD;
    st.HDI *= correctD;
  }
  st.de = st.HII + Real(0.25) * st.HeII + Real(0.5) * st.HeIII;
  if (p.ispecies > 1) {
    st.de = st.de - st.HM + Real(0.5) * st.H2II;
  }
}

/* Rate-only consistency in-place (matches solve_rate.F:904-974) */
inline void rc_make_consistent_rate(const RateCoolParams &p, StiffCellWorkItem &st) noexcept {
  st.HI = enzo::abs(st.HI);
  st.HII = enzo::abs(st.HII);
  st.HeI = enzo::abs(st.HeI);
  st.HeII = enzo::abs(st.HeII);
  st.HeIII = enzo::abs(st.HeIII);
  Real totalH = st.HI + st.HII;
  const Real totalHe = st.HeI + st.HeII + st.HeIII;
  if (p.ispecies > 1) {
    st.HM = enzo::abs(st.HM);
    st.H2II = enzo::abs(st.H2II);
    st.H2I = enzo::abs(st.H2I);
    totalH += st.HM + st.H2I + st.H2II;
  }
  const Real mf = totalH + totalHe;
  const Real correctH = p.fh * mf / totalH;
  st.HI *= correctH;
  st.HII *= correctH;
  const Real correctHe = (Real(1.0) - p.fh) * mf / totalHe;
  st.HeI *= correctHe;
  st.HeII *= correctHe;
  st.HeIII *= correctHe;
  if (p.ispecies > 1) {
    st.HM *= correctH;
    st.H2II *= correctH;
    st.H2I *= correctH;
  }
  if (p.ispecies > 2) {
    st.DI = enzo::abs(st.DI);
    st.DII = enzo::abs(st.DII);
    st.HDI = enzo::abs(st.HDI);
    const Real totalD = st.DI + st.DII + (Real(2.0) / Real(3.0)) * st.HDI;
    const Real mf_d = totalH + totalHe + totalD;
    const Real correctD = p.fh * p.dtoh * mf_d / totalD;
    st.DI *= correctD;
    st.DII *= correctD;
    st.HDI *= correctD;
  }
  st.de = st.HII + Real(0.25) * st.HeII + Real(0.5) * st.HeIII;
  if (p.ispecies > 1) {
    st.de = st.de - st.HM + Real(0.5) * st.H2II;
  }
}

/* Single-cell multi_cool advance in-place (fixed species, subcycled energy) */
ENZO_RC_ALWAYS_INLINE bool rc_advance_multi_cool_cell(const RateCoolTableView &tv,
                                                      const RateCoolParams &p,
                                                      StiffCellWorkItem &st, Real ke_spec,
                                                      Real photogamma_v, int iter_start,
                                                      int iter_end) noexcept {
  if (!(p.dt > Real(0.0))) {
    return true;
  }
  bool converged = false;
  const Real dt2 = Real(0.5) * p.dt;
  for (int iter = iter_start; iter <= iter_end; ++iter) {
    st.iter = iter;
    const CoolStepOut cs = rc_eval_cool_multi_cell(
        tv, p, st.d, st.e, st.ge, ke_spec, st.de, st.HI, st.HII, st.HeI, st.HeII, st.HeIII, st.HM,
        st.H2I, st.H2II, st.HDI, st.metal, photogamma_v, 0.0, st.tgasold, iter);
    st.tgasold = cs.tgas;

    double edot = cs.edot;
    if (cs.tgas <= p.temstart && edot < 0.0) {
      edot = static_cast<double>(p.tiny_val) * 1.0e-3;
    }
    if (enzo::abs(edot) < static_cast<double>(p.tiny_val)) {
      edot = static_cast<double>(p.tiny_val);
    }
    const Real energy = enzo::max(cs.p2d / (p.gamma - Real(1.0)), p.tiny_val);
    const Real dtit =
        enzo::min(static_cast<Real>(enzo::abs(0.1 * static_cast<double>(energy) / edot)),
                  enzo::min(p.dt - st.ttot, dt2));
    if (p.dt - st.ttot <= p.tolerance * p.dt) {
      converged = true;
      break;
    }
    const Real de_step =
        static_cast<Real>(edot / static_cast<double>(st.d) * static_cast<double>(dtit));
    st.e += de_step;
    if (p.idual == 1) {
      st.ge += de_step;
    }
    st.ttot += dtit;
    if (p.dt - st.ttot <= p.tolerance * p.dt) {
      converged = true;
      break;
    }
  }
  return converged;
}

/* Single-cell equilibrium cooling advance in-place (solve_cool.F: cool_method = 1 or 3 Koyama) */
inline bool rc_advance_solve_cool_cell(const RateCoolTableView &tv, const RateCoolParams &p,
                                       StiffCellWorkItem &st, Real ke_spec, int iter_start,
                                       int iter_end) noexcept {
  if (!(p.dt > Real(0.0))) {
    return true;
  }
  bool converged = false;
  const Real dt2 = Real(0.5) * p.dt;
  for (int iter = iter_start; iter <= iter_end; ++iter) {
    st.iter = iter;
    Real p2d = p.tiny_val;
    if (p.imethod == static_cast<int>(Zeus_Hydro)) {
      p2d = (p.gamma - Real(1.0)) * st.d * st.e;
    } else if (p.idual == 1) {
      p2d = (p.gamma - Real(1.0)) * st.d * st.ge;
    } else {
      p2d = enzo::max((p.gamma - Real(1.0)) * st.d * (st.e - ke_spec), p.tiny_val);
    }
    const Real tgas = (p.cool_method == 3) ? enzo::max(p2d * p.utem / st.d, p.temstart)
                                           : enzo::max(p2d * p.utem * p.mu / st.d, p.temstart);
    const Real tgasold = (iter == 1) ? tgas : st.tgasold;
    st.tgasold = tgas;

    Real edot = Real(0.0);
    if (p.cool_method == 1) {
      const Real cool_v = interp_log_temp_rate(tv.eq_cool, Real(0.5) * (tgas + tgasold), p.logtem0,
                                               p.logtem9, p.dlogtem, p.nratec);
      edot = -cool_v * (Real(0.4) * (p.fh + Real(1.0)) * st.d) +
             static_cast<Real>(p.igammah) * p.gammah * p.dom_inv;
    } else if (p.cool_method == 3) {
      const Real thalf = Real(0.5) * (tgas + tgasold);
      if (thalf > p.temstart) {
        const double h_val = 2.0e-26;
        const double th = static_cast<double>(thalf);
        const double lam = -(1.0e7 * enzo::exp(-1.184e5 / (th + 1000.0)) +
                             14.0e-3 * enzo::sqrt(th) * enzo::exp(-92.0 / th)) *
                           h_val;
        edot =
            static_cast<Real>((static_cast<double>(st.d) * static_cast<double>(p.koyama_fac) * lam +
                               h_val / static_cast<double>(mh)) *
                              static_cast<double>(p.koyama_scale));
      }
    }

    if (tgas <= p.temstart && edot < Real(0.0)) {
      edot = p.tiny_val;
    }
    if (enzo::abs(edot) < p.tiny_val) {
      edot = p.tiny_val;
    }
    const Real energy = enzo::max(p2d / st.d / (p.gamma - Real(1.0)), p.tiny_val);
    const Real dtit =
        enzo::min(enzo::abs(Real(0.1) * energy / edot), enzo::min(p.dt - st.ttot, dt2));
    st.e += edot * dtit;
    if (p.idual == 1) {
      st.ge += edot * dtit;
    }
    st.ttot += dtit;
    if (enzo::abs(p.dt - st.ttot) <= p.tolerance * p.dt) {
      converged = true;
      break;
    }
  }
  return converged;
}

/* Single-cell rate-only BDF advance in-place at fixed temperature (solve_rate.F) */
ENZO_RC_ALWAYS_INLINE bool rc_advance_solve_rate_cell(const RateCoolTableView &tv,
                                                      const RateCoolParams &p,
                                                      StiffCellWorkItem &st, Real tgas_fixed,
                                                      Real kphHI_v, Real kphHeI_v, Real kphHeII_v,
                                                      Real kdissH2I_v, int iter_start,
                                                      int iter_end) noexcept {
  if (!(p.dt > Real(0.0))) {
    return true;
  }
  bool converged = false;

  const LogTempBin r_bin =
      rc_log_temp_bin(tgas_fixed, p.logtem0, p.logtem9, p.dlogtem, p.nratec, false);
  const int r_idx = r_bin.idx;
  const Real r_tdef = r_bin.tdef;

  const Real k1 = rc_interp1d(tv.k1, r_idx, r_tdef);
  const Real k2 = rc_interp1d(tv.k2, r_idx, r_tdef);
  const Real k3 = rc_interp1d(tv.k3, r_idx, r_tdef);
  const Real k4 = rc_interp1d(tv.k4, r_idx, r_tdef);
  const Real k5 = rc_interp1d(tv.k5, r_idx, r_tdef);
  const Real k6 = rc_interp1d(tv.k6, r_idx, r_tdef);

  Real k7 = Real(0.0), k8 = Real(0.0), k9 = Real(0.0), k10 = Real(0.0), k11 = Real(0.0),
       k12 = Real(0.0), k13 = Real(0.0), k14 = Real(0.0), k15 = Real(0.0), k16 = Real(0.0),
       k17 = Real(0.0), k18 = Real(0.0), k19 = Real(0.0), k22 = Real(0.0);
  Real k13d1 = Real(0.0), k13d2 = Real(0.0), k13d3 = Real(0.0), k13d4 = Real(0.0),
       k13d5 = Real(1.0), k13d6 = Real(1.0), k13d7 = Real(1.0);
  if (p.ispecies > 1) {
    k7 = rc_interp1d(tv.k7, r_idx, r_tdef);
    k8 = rc_interp1d(tv.k8, r_idx, r_tdef);
    k9 = rc_interp1d(tv.k9, r_idx, r_tdef);
    k10 = rc_interp1d(tv.k10, r_idx, r_tdef);
    k11 = rc_interp1d(tv.k11, r_idx, r_tdef);
    k12 = rc_interp1d(tv.k12, r_idx, r_tdef);
    k13 = rc_interp1d(tv.k13, r_idx, r_tdef);
    k14 = rc_interp1d(tv.k14, r_idx, r_tdef);
    k15 = rc_interp1d(tv.k15, r_idx, r_tdef);
    k16 = rc_interp1d(tv.k16, r_idx, r_tdef);
    k17 = rc_interp1d(tv.k17, r_idx, r_tdef);
    k18 = rc_interp1d(tv.k18, r_idx, r_tdef);
    k19 = rc_interp1d(tv.k19, r_idx, r_tdef);
    k22 = rc_interp1d(tv.k22, r_idx, r_tdef);
    if (tv.k13dd != nullptr) {
      const int nr = p.nratec;
      k13d1 = rc_interp1d(tv.k13dd + 0 * nr, r_idx, r_tdef);
      k13d2 = rc_interp1d(tv.k13dd + 1 * nr, r_idx, r_tdef);
      k13d3 = rc_interp1d(tv.k13dd + 2 * nr, r_idx, r_tdef);
      k13d4 = rc_interp1d(tv.k13dd + 3 * nr, r_idx, r_tdef);
      k13d5 = rc_interp1d(tv.k13dd + 4 * nr, r_idx, r_tdef);
      k13d6 = rc_interp1d(tv.k13dd + 5 * nr, r_idx, r_tdef);
      k13d7 = rc_interp1d(tv.k13dd + 6 * nr, r_idx, r_tdef);
    }
  }
  Real k50 = Real(0.0), k51 = Real(0.0), k52 = Real(0.0), k53 = Real(0.0), k54 = Real(0.0),
       k55 = Real(0.0), k56 = Real(0.0);
  if (p.ispecies > 2) {
    k50 = rc_interp1d(tv.k50, r_idx, r_tdef);
    k51 = rc_interp1d(tv.k51, r_idx, r_tdef);
    k52 = rc_interp1d(tv.k52, r_idx, r_tdef);
    k53 = rc_interp1d(tv.k53, r_idx, r_tdef);
    k54 = rc_interp1d(tv.k54, r_idx, r_tdef);
    k55 = rc_interp1d(tv.k55, r_idx, r_tdef);
    k56 = rc_interp1d(tv.k56, r_idx, r_tdef);
  }

  Real k24s = p.k24;
  Real k25s = p.k25;
  Real k26s = p.k26;
  if (p.iradshield == 1) {
    k24s *= enzo::exp(-st.HI * p.avgsighp);
    k25s *= enzo::exp(-st.HeII * p.avgsighe2p);
    k26s *= enzo::exp(-st.HeI * p.avgsighep);
  }
  if (p.iradtype == 8) {
    const Real x = enzo::max(st.HII / (st.HI + st.HII), Real(1.0e-4));
    const Real f1 = Real(0.3908) * enzo::pow(Real(1.0) - enzo::pow(x, Real(0.4092)), Real(1.7592));
    k24s += f1 * (p.piHI + Real(0.08) * p.piHeI) * p.k24_sec_fac;
    const Real f2 = Real(0.0554) * enzo::pow(Real(1.0) - enzo::pow(x, Real(0.4614)), Real(1.666));
    k26s += f2 * (p.piHI / Real(0.08) + p.piHeI) * p.k26_sec_fac;
  }
  const Real k31s = (p.iradtrans == 1) ? (p.k31 + kdissH2I_v) : p.k31;

  for (int iter = iter_start; iter <= iter_end; ++iter) {
    st.iter = iter;
    /* solve_rate.F unconditionally enables USE_DENSITY_DEPENDENT_H2_DISSOCIATION_RATE */
    if (p.ispecies > 1 && tv.k13dd != nullptr) {
      const Real nh_loc = enzo::min(st.HI * p.dom, Real(1.0e9));
      k13 = p.tiny_val;
      if (tgas_fixed >= Real(500.0) && tgas_fixed < Real(1.0e6)) {
        const Real lg = k13d1 - k13d2 / (Real(1.0) + enzo::pow(nh_loc / k13d5, k13d7)) + k13d3 -
                        k13d4 / (Real(1.0) + enzo::pow(nh_loc / k13d6, k13d7));
        k13 = enzo::max(rc_pow10(lg), p.tiny_val);
      }
    }
    Real dedot = Real(0.0);
    Real HIdot = Real(0.0);
    if (p.ispecies == 1) {
      dedot = k1 * st.HI * st.de + Real(0.25) * k3 * st.HeI * st.de +
              Real(0.25) * k5 * st.HeII * st.de - k2 * st.HII * st.de -
              Real(0.25) * k4 * st.HeII * st.de - Real(0.25) * k6 * st.HeIII * st.de +
              (k24s * st.HI + Real(0.25) * k25s * st.HeII + Real(0.25) * k26s * st.HeI);
      HIdot = -k1 * st.HI * st.de + k2 * st.HII * st.de - k24s * st.HI;
    } else {
      HIdot = -k1 * st.de * st.HI - k7 * st.de * st.HI - k8 * st.HM * st.HI - k9 * st.HII * st.HI -
              Real(0.5) * k10 * st.H2II * st.HI - Real(2.0) * k22 * st.HI * st.HI * st.HI +
              k2 * st.HII * st.de + k13 * st.HI * st.H2I + Real(0.5) * k11 * st.HII * st.H2I +
              k12 * st.de * st.H2I + k14 * st.HM * st.de + k15 * st.HM * st.HI +
              Real(2.0) * k16 * st.HM * st.HII + k18 * st.H2II * st.de +
              Real(0.5) * k19 * st.H2II * st.HM - k24s * st.HI;
      dedot = k1 * st.HI * st.de + Real(0.25) * k3 * st.HeI * st.de +
              Real(0.25) * k5 * st.HeII * st.de + k8 * st.HM * st.HI + k15 * st.HM * st.HI +
              k17 * st.HM * st.HII + k14 * st.HM * st.de - k2 * st.HII * st.de -
              Real(0.25) * k4 * st.HeII * st.de - Real(0.25) * k6 * st.HeIII * st.de -
              k7 * st.HI * st.de - Real(0.5) * k18 * st.H2II * st.de +
              (k24s * st.HI + Real(0.25) * k25s * st.HeII + Real(0.25) * k26s * st.HeI);
    }
    if (p.iradtrans == 1) {
      HIdot -= kphHI_v * st.HI;
      dedot += kphHI_v * st.HI;
      if (p.irt_honly == 0) {
        dedot += Real(0.25) * kphHeI_v * st.HeI + Real(0.25) * kphHeII_v * st.HeII;
      }
    }

    if (enzo::abs(dedot) < p.tiny_val)
      dedot = p.tiny_val;
    if (enzo::abs(HIdot) < p.tiny_val)
      HIdot = p.tiny_val;
    if (enzo::min(enzo::abs(k1 * st.de * st.HI), enzo::abs(k2 * st.HII * st.de)) /
            enzo::max(enzo::abs(dedot), enzo::abs(HIdot)) >
        Real(1.0e6)) {
      dedot = p.tiny_val;
      HIdot = p.tiny_val;
    }
    const Real dtit = enzo::min(
        enzo::min(enzo::abs(Real(0.1) * st.de / dedot), enzo::abs(Real(0.1) * st.HI / HIdot)),
        enzo::min(p.dt - st.ttot, Real(0.5) * p.dt));
    st.dtit = dtit;

    Real HIp = st.HI, HIIp = st.HII, dep = st.de;
    if (p.ispecies == 1) {
      const Real sc_hi = k2 * st.HII * st.de;
      const Real ac_hi = k1 * st.de + k24s + ((p.iradtrans == 1) ? kphHI_v : Real(0.0));
      HIp = (sc_hi * dtit + st.HI) / (Real(1.0) + ac_hi * dtit);
      const Real sc_hii =
          k1 * HIp * st.de + k24s * HIp + ((p.iradtrans == 1) ? (kphHI_v * HIp) : Real(0.0));
      HIIp = (sc_hii * dtit + st.HII) / (Real(1.0) + k2 * st.de * dtit);
      Real sc_e = k24s * st.HI + Real(0.25) * k25s * st.HeII + Real(0.25) * k26s * st.HeI;
      if (p.iradtrans == 1) {
        sc_e += kphHI_v * st.HI;
        if (p.irt_honly == 0) {
          sc_e += Real(0.25) * kphHeI_v * st.HeI + Real(0.25) * kphHeII_v * st.HeII;
        }
      }
      const Real ac_e =
          -(k1 * st.HI - k2 * st.HII + Real(0.25) * k3 * st.HeI - Real(0.25) * k6 * st.HeIII +
            Real(0.25) * k5 * st.HeII - Real(0.25) * k4 * st.HeII);
      dep = (sc_e * dtit + st.de) / (Real(1.0) + ac_e * dtit);
    }

    const Real HeIp =
        (k4 * st.HeII * st.de * dtit + st.HeI) /
        (Real(1.0) +
         (k3 * st.de + k26s + ((p.iradtrans == 1 && p.irt_honly == 0) ? kphHeI_v : Real(0.0))) *
             dtit);
    const Real HeIIp =
        ((k3 * HeIp * st.de + k6 * st.HeIII * st.de + k26s * HeIp +
          ((p.iradtrans == 1 && p.irt_honly == 0) ? (kphHeI_v * HeIp) : Real(0.0))) *
             dtit +
         st.HeII) /
        (Real(1.0) + (k4 * st.de + k5 * st.de + k25s +
                      ((p.iradtrans == 1 && p.irt_honly == 0) ? kphHeII_v : Real(0.0))) *
                         dtit);
    const Real HeIIIp =
        ((k5 * HeIIp * st.de + k25s * HeIIp +
          ((p.iradtrans == 1 && p.irt_honly == 0) ? (kphHeII_v * HeIIp) : Real(0.0))) *
             dtit +
         st.HeIII) /
        (Real(1.0) + k6 * st.de * dtit);

    Real HMp = st.HM, H2Ip = st.H2I, H2IIp = st.H2II;
    if (p.ispecies > 1) {
      const Real sc_hi = k2 * st.HII * st.de + k13 * st.HI * st.H2I +
                         Real(0.5) * k11 * st.HII * st.H2I + k12 * st.de * st.H2I +
                         k14 * st.HM * st.de + k15 * st.HM * st.HI +
                         Real(2.0) * k16 * st.HM * st.HII + k18 * st.H2II * st.de +
                         Real(0.5) * k19 * st.H2II * st.HM + k31s * st.H2I;
      const Real ac_hi = k1 * st.de + k7 * st.de + k8 * st.HM + k9 * st.HII +
                         Real(0.5) * k10 * st.H2II + Real(2.0) * k22 * st.HI * st.HI + k24s +
                         ((p.iradtrans == 1) ? kphHI_v : Real(0.0));
      HIp = (sc_hi * dtit + st.HI) / (Real(1.0) + ac_hi * dtit);
      const Real sc_hii = k1 * st.HI * st.de + Real(0.5) * k10 * st.H2II * st.HI + k24s * st.HI +
                          ((p.iradtrans == 1) ? (kphHI_v * st.HI) : Real(0.0));
      const Real ac_hii =
          k2 * st.de + k9 * st.HI + Real(0.5) * k11 * st.H2I + k16 * st.HM + k17 * st.HM;
      HIIp = (sc_hii * dtit + st.HII) / (Real(1.0) + ac_hii * dtit);
      Real sc_e = k8 * st.HM * st.HI + k15 * st.HM * st.HI + k17 * st.HM * st.HII + k24s * HIp +
                  Real(0.25) * k25s * HeIIp + Real(0.25) * k26s * HeIp;
      if (p.iradtrans == 1) {
        sc_e += kphHI_v * HIp;
        if (p.irt_honly == 0) {
          sc_e += Real(0.25) * kphHeI_v * HeIp + Real(0.25) * kphHeII_v * HeIIp;
        }
      }
      const Real ac_e =
          -(k1 * st.HI - k2 * st.HII + Real(0.25) * k3 * st.HeI - Real(0.25) * k6 * st.HeIII +
            Real(0.25) * k5 * st.HeII - Real(0.25) * k4 * st.HeII + k14 * st.HM - k7 * st.HI -
            Real(0.5) * k18 * st.H2II);
      dep = (sc_e * dtit + st.de) / (Real(1.0) + ac_e * dtit);
      const Real sc_h2 =
          Real(2.0) * (k8 * st.HM * st.HI + Real(0.5) * k10 * st.H2II * st.HI +
                       Real(0.5) * k19 * st.H2II * st.HM + k22 * st.HI * st.HI * st.HI);
      const Real ac_h2 = k13 * st.HI + k11 * st.HII + k12 * st.de + p.k29 + k31s;
      H2Ip = (sc_h2 * dtit + st.H2I) / (Real(1.0) + ac_h2 * dtit);
      HMp = (k7 * HIp * dep) / ((k8 + k15) * HIp + (k16 + k17) * HIIp + k14 * dep + p.k27);
      H2IIp = Real(2.0) *
              (k9 * HIp * HIIp + Real(0.5) * k11 * H2Ip * HIIp + k17 * HMp * HIIp + p.k29 * H2Ip) /
              (k10 * HIp + k18 * dep + k19 * HMp + (p.k28 + p.k30));
    }

    Real DIp = st.DI, DIIp = st.DII, HDIp = st.HDI;
    if (p.ispecies > 2) {
      const Real sc_di = k2 * st.DII * st.de + k51 * st.DII * st.HI +
                         (Real(2.0) / Real(3.0)) * k55 * st.HDI * st.HI;
      const Real ac_di = k1 * st.de + k50 * st.HII + Real(0.5) * k54 * st.H2I + k56 * st.HM + k24s +
                         ((p.iradtrans == 1) ? kphHI_v : Real(0.0));
      DIp = (sc_di * dtit + st.DI) / (Real(1.0) + ac_di * dtit);
      const Real sc_dii = k1 * st.DI * st.de + k50 * st.HII * st.DI +
                          (Real(2.0) / Real(3.0)) * k53 * st.HII * st.HDI + k24s * st.DI +
                          ((p.iradtrans == 1) ? (kphHI_v * st.DI) : Real(0.0));
      const Real ac_dii = k2 * st.de + k51 * st.HI + Real(0.5) * k52 * st.H2I;
      DIIp = (sc_dii * dtit + st.DII) / (Real(1.0) + ac_dii * dtit);
      const Real sc_hdi = Real(3.0) * (Real(0.25) * k52 * st.DII * st.H2I +
                                       Real(0.25) * k54 * st.DI * st.H2I + k56 * st.DI * st.HM);
      const Real ac_hdi = k53 * st.HII + k55 * st.HI;
      HDIp = (sc_hdi * dtit + st.HDI) / (Real(1.0) + ac_hdi * dtit);
    }

    st.HI = HIp;
    st.HII = HIIp;
    st.HeI = HeIp;
    st.HeII = HeIIp;
    st.HeIII = enzo::max(HeIIIp, Real(1.0e-25));
    st.de = st.HII + Real(0.25) * st.HeII + Real(0.5) * st.HeIII;
    if (p.ispecies > 1) {
      st.de = st.de - st.HM + Real(0.5) * st.H2II;
    }
    if (p.ispecies > 1) {
      st.HM = HMp;
      st.H2I = H2Ip;
      st.H2II = H2IIp;
    }
    if (p.ispecies > 2) {
      st.DI = DIp;
      st.DII = DIIp;
      st.HDI = HDIp;
    }

    st.ttot = enzo::min(st.ttot + dtit, p.dt);
    if (p.dt - st.ttot <= p.tolerance * p.dt) {
      converged = true;
      break;
    }
  }

  return converged;
}

#if defined(__NVPTX__)
ENZO_RC_ALWAYS_INLINE std::uint32_t rc_nvptx_activemask() noexcept {
  std::uint32_t mask = 0u;
  asm volatile("activemask.b32 %0;" : "=r"(mask));
  return mask;
}
#endif

// SIMT warp-max ODE substep accumulator (RT-7):
// In Regime 1 (tiled active cells), reduces the active-warp maximum ODE substep count per grid `li`
// safely across both full 32-lane warps and partial / tile-straddling warps (SM >= 7.0 ITS safe).
inline void rc_accumulate_tile_warp_max_iters(std::uint32_t *d_warp_substeps, std::int32_t li,
                                              std::uint32_t lane_iters) noexcept {
  if (d_warp_substeps == nullptr) {
    return;
  }
#if defined(__NVPTX__)
  const std::uint32_t active = rc_nvptx_activemask();
  if (active == 0u) {
    return;
  }
  const std::int32_t my_lane = __nvvm_read_ptx_sreg_laneid();
  if (active == 0xFFFFFFFFu) {
    std::int32_t vmax = static_cast<std::int32_t>(lane_iters);
    std::int32_t li_min = li;
    std::int32_t li_max = li;
    for (int offset = 16; offset >= 1; offset >>= 1) {
      const std::int32_t ov = __nvvm_shfl_sync_bfly_i32(0xFFFFFFFFu, vmax, offset, 31);
      const std::int32_t omin = __nvvm_shfl_sync_bfly_i32(0xFFFFFFFFu, li_min, offset, 31);
      const std::int32_t omax = __nvvm_shfl_sync_bfly_i32(0xFFFFFFFFu, li_max, offset, 31);
      if (ov > vmax) {
        vmax = ov;
      }
      if (omin < li_min) {
        li_min = omin;
      }
      if (omax > li_max) {
        li_max = omax;
      }
    }
    if (li_min == li_max) {
      if (my_lane == 0 && vmax > 0 && li >= 0) {
        const std::uint32_t umax = static_cast<std::uint32_t>(vmax);
#ifdef _OPENMP
#pragma omp atomic update
#endif
        d_warp_substeps[li] += umax;
      }
      return;
    }
  }
  // Partial warp or tile-straddling warp: lowest active lane scans active lanes via shfl.sync.idx.
  const std::int32_t leader = __builtin_ctz(active);
  const std::int32_t v_self = static_cast<std::int32_t>(lane_iters);
  std::uint32_t rem = active;
  std::int32_t cur_li = -1;
  std::int32_t cur_max = 0;
  while (rem != 0u) {
    const std::int32_t src = __builtin_ctz(rem);
    rem &= (rem - 1u);
    const std::int32_t s_li = __nvvm_shfl_sync_idx_i32(active, li, src, 31);
    const std::int32_t s_v = __nvvm_shfl_sync_idx_i32(active, v_self, src, 31);
    if (my_lane == leader && s_li >= 0 && s_v > 0) {
      if (s_li == cur_li) {
        if (s_v > cur_max) {
          cur_max = s_v;
        }
      } else {
        if (cur_li >= 0 && cur_max > 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
          d_warp_substeps[cur_li] += static_cast<std::uint32_t>(cur_max);
        }
        cur_li = s_li;
        cur_max = s_v;
      }
    }
  }
  if (my_lane == leader && cur_li >= 0 && cur_max > 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
    d_warp_substeps[cur_li] += static_cast<std::uint32_t>(cur_max);
  }
#else
  if (lane_iters > 0u && li >= 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
    d_warp_substeps[li] += lane_iters;
  }
#endif
}

// In Regime 2 (compacted stiff cells across mixed `li`), attributes the active warp's stalled
// extra ODE substeps `max_{lane} extra_iters` to the lane achieving that max (breaking ties by
// lowest lane ID) via 1 atomic add per warp, safely handling partial warps on SM >= 7.0.
inline void rc_accumulate_stiff_warp_max_iters(std::uint32_t *d_warp_substeps, std::int32_t li,
                                               std::uint32_t extra_iters) noexcept {
  if (d_warp_substeps == nullptr) {
    return;
  }
#if defined(__NVPTX__)
  const std::uint32_t active = rc_nvptx_activemask();
  if (active == 0u) {
    return;
  }
  const std::int32_t my_lane = __nvvm_read_ptx_sreg_laneid();
  std::int32_t vmax = static_cast<std::int32_t>(extra_iters);
  std::int32_t best_lane = my_lane;
  if (active == 0xFFFFFFFFu) {
    for (int offset = 16; offset >= 1; offset >>= 1) {
      const std::int32_t other_v = __nvvm_shfl_sync_bfly_i32(0xFFFFFFFFu, vmax, offset, 31);
      const std::int32_t other_l = __nvvm_shfl_sync_bfly_i32(0xFFFFFFFFu, best_lane, offset, 31);
      if (other_v > vmax || (other_v == vmax && other_l < best_lane)) {
        vmax = other_v;
        best_lane = other_l;
      }
    }
    if (vmax > 0 && my_lane == best_lane && li >= 0) {
      const std::uint32_t umax = static_cast<std::uint32_t>(vmax);
#ifdef _OPENMP
#pragma omp atomic update
#endif
      d_warp_substeps[li] += umax;
    }
    return;
  }
  const std::int32_t leader = __builtin_ctz(active);
  std::uint32_t rem = active;
  std::int32_t win_v = 0;
  std::int32_t win_li = -1;
  while (rem != 0u) {
    const std::int32_t src = __builtin_ctz(rem);
    rem &= (rem - 1u);
    const std::int32_t s_li = __nvvm_shfl_sync_idx_i32(active, li, src, 31);
    const std::int32_t s_v = __nvvm_shfl_sync_idx_i32(active, vmax, src, 31);
    if (my_lane == leader && s_v > win_v && s_li >= 0) {
      win_v = s_v;
      win_li = s_li;
    }
  }
  if (my_lane == leader && win_v > 0 && win_li >= 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
    d_warp_substeps[win_li] += static_cast<std::uint32_t>(win_v);
  }
#else
  if (extra_iters > 0u && li >= 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
    d_warp_substeps[li] += extra_iters;
  }
#endif
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::cooling

#endif  // ENZO_RATE_COOL_KERNELS_H_
