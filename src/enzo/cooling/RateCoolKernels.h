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

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cmath>
#include <cstddef>
#include <cstdint>
#endif

#include "EnzoDeviceIntrinsics.h"
#include "EnzoEOS.h"
#include "EnzoPhysConstants.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"
#include "cooling/RateCoolTypes.h"
#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include "macros_and_parameters.h"
#include "phys_constants.h"
#include "typedefs.h"
#endif

namespace enzo::cooling {

#if defined(__GNUC__) || defined(__clang__)
#define ENZO_RC_ALWAYS_INLINE ENZO_HD __attribute__((always_inline)) inline
#else
#define ENZO_RC_ALWAYS_INLINE ENZO_HD inline
#endif

#if defined(__clang__)
#define ENZO_RC_NOESCAPE __attribute__((noescape))
#else
#define ENZO_RC_NOESCAPE
#endif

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
  /* Strang-midpoint dust cross-section [cm^-1] and D/G persisted across GPU Regimes 1 & 2 */
  Real dust_nd_sigma_d = Real(0.0);
  Real dust_d_to_g = Real(0.0);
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

ENZO_HD inline Real rc_fast_ln(Real x) noexcept {
  if constexpr (sizeof(Real) == 4) {
    return static_cast<Real>(enzo::device::fast_ln_f32(static_cast<float>(x)));
  }
  return enzo::log(x);
}

ENZO_HD inline Real rc_fast_exp(Real x) noexcept {
  if constexpr (sizeof(Real) == 4) {
    return static_cast<Real>(enzo::device::fast_exp_f32(static_cast<float>(x)));
  }
  return enzo::exp(x);
}

template <typename TabT>
ENZO_HD inline Real rc_interp1d(const TabT *tab, int idx, Real tdef) noexcept {
  return static_cast<Real>(tab[idx] + static_cast<TabT>(tdef) * (tab[idx + 1] - tab[idx]));
}

struct LogTempBin {
  Real logtem;
  Real t1;
  Real t2;
  Real tdef;
  int idx;
};

/* Map temperature [K] onto the clamped natural-log rate table interval [logtem0, logtem9].
   Returns bin index in [0, nbins - 2], bin edges t1/t2, and fractional offset tdef; when
   exact_span is true, tdef divides by (t2 - t1) to match cool1d_multi.F rounding. */
ENZO_HD inline LogTempBin rc_log_temp_bin(Real temp, Real logtem0, Real logtem9, Real dlogtem,
                                          int nbins, bool exact_span = false) noexcept {
  const Real logtem = enzo::min(enzo::max(rc_fast_ln(temp), logtem0), logtem9);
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
ENZO_HD inline Real interp_log_temp_rate(const TabT *tab, Real temp, Real logtem0, Real logtem9,
                                         Real dlogtem, int nbins) noexcept {
  const LogTempBin bin = rc_log_temp_bin(temp, logtem0, logtem9, dlogtem, nbins, false);
  return rc_interp1d(tab, bin.idx, bin.tdef);
}

/* Piecewise dust grain Planck opacity kappa_gr [cm^2 g^-1] as a function of grain
   temperature td [K]: quadratic below 200 K, flat plateau up to sublimation t_subl
   (1500 K), and (td / 1500)^(-12) sublimation cutoff floored at tiny_v above t_subl. */
ENZO_HD inline double rc_kappa_gr(double td, double t_subl, double tiny_v) noexcept {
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

/* Solve radiative/collisional grain energy balance for equilibrium dust temperature tdust [K].
   Inputs: gas temperature tgas_r [K], proper hydrogen number density nh_r [cm^-3], scaled
   gas-grain transfer coefficient gasgr_tdust_r [erg s^-1 g^-1 K^-1 cm^3], radiation floor
   trad_r [K], and tiny_r floor. Returns trad_r when trad_r >= tgas_r.
   Equation: 4*sigma_sb*kappa_gr(Td)*(Trad^4 - Td^4) + gasgr*nH*(Tgas - Td) = 0 (FP64).
   ENZO_NOINLINE isolates FP64 Newton/bisection locals from caller GPU registers (maxLOCAL).
   Steps:
     Step 1: Up to 50 finite-difference Newton iterations when Tgas <= t_subl (1500 K).
     Step 2: Up to 30 bisection steps on [trad, tgas] if Newton fails or Tgas > t_subl. */
ENZO_NOINLINE ENZO_HD inline Real rc_calc_tdust(Real tgas_r, Real nh_r, Real gasgr_tdust_r,
                                                Real trad_r, Real tiny_r) noexcept {
  const double radf = 4.0 * enzo::phys::sigma_sb;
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

  /* Step 1: Newton-Raphson with adaptive relative step pert; abort if step drops below trad. */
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

  /* Step 2: Guaranteed-bracket bisection fallback; clamp first midpoint to t_subl plateau. */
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

/* Pure-value Cloudy axis bin & interpolation weight (zero pointer/reference escapes on GPU). */
struct CloudyAxisPair {
  int idx = 0;
  Real w = Real(0.0);
};

/* Pure-value scalar Cloudy coordinates up to rank 5 so NVPTX SROA keeps every axis in registers
   without local arrays or OpenMP OMP112 thread data globalization. */
struct CloudyCoords {
  int i0 = 0;
  int i1 = 0;
  int i2 = 0;
  int i3 = 0;
  int i4 = 0;
  Real w0 = Real(0.0);
  Real w1 = Real(0.0);
  Real w2 = Real(0.0);
  Real w3 = Real(0.0);
  Real w4 = Real(0.0);

  template <int kAx>
  ENZO_RC_ALWAYS_INLINE int get_i() const noexcept {
    if constexpr (kAx == 0) {
      return i0;
    } else if constexpr (kAx == 1) {
      return i1;
    } else if constexpr (kAx == 2) {
      return i2;
    } else if constexpr (kAx == 3) {
      return i3;
    } else {
      return i4;
    }
  }

  template <int kAx>
  ENZO_RC_ALWAYS_INLINE Real get_w() const noexcept {
    if constexpr (kAx == 0) {
      return w0;
    } else if constexpr (kAx == 1) {
      return w1;
    } else if constexpr (kAx == 2) {
      return w2;
    } else if constexpr (kAx == 3) {
      return w3;
    } else {
      return w4;
    }
  }
};

/* Scalar pure-value helper for a single uniform Cloudy table axis (zero local arrays/refs). */
ENZO_RC_ALWAYS_INLINE CloudyAxisPair rc_cloudy_axis(Real val, const Real *par, int dim,
                                                    Real dpar) noexcept {
  if (dim < 2) {
    return CloudyAxisPair{0, Real(0.0)};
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
  return CloudyAxisPair{ii, (clamped - par[ii]) / (par[ii + 1] - par[ii])};
}

/* Pure-value bisection helper for non-uniform Cloudy axis 4 (redshift) matching cool1d_cloudy.F */
ENZO_RC_ALWAYS_INLINE CloudyAxisPair rc_cloudy_axis_bisect(Real val, const Real *par,
                                                           int dim) noexcept {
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
  return CloudyAxisPair{ii, (val - par[ii]) / (par[ii + 1] - par[ii])};
}

ENZO_HD inline Real rc_pow10(Real x) noexcept {
  if constexpr (sizeof(Real) == 4) {
    return static_cast<Real>(enzo::device::fast_pow10_f32(static_cast<float>(x)));
  }
  constexpr Real kLn10 = static_cast<Real>(2.30258509299404568402);
  return enzo::exp(x * kLn10);
}

ENZO_HD inline Real rc_log10(Real x) noexcept {
  if constexpr (sizeof(Real) == 4) {
    return static_cast<Real>(enzo::device::fast_log10_f32(static_cast<float>(x)));
  }
  constexpr Real kInvLn10 = static_cast<Real>(0.43429448190325182765);
  return enzo::log(x) * kInvLn10;
}

ENZO_HD inline Real rc_lerp(Real a, Real b, Real w) noexcept {
  return a + w * (b - a);
}

/* Recursive compile-time-ranked 1D..5D multilinear Cloudy evaluator (C-order flat index).
   Passes pure-value CloudyCoords so NVPTX avoids OMP112 array globalization. Short-circuits
   exact clamped boundary weights (0.0 or 1.0) using only 2 recursive calls per axis (preventing
   4^(kRank-1) exponential template expansion while preserving exact loads and bitwise results). */
template <int kRank, int kAxis = 0>
ENZO_RC_ALWAYS_INLINE Real rc_cloudy_eval_axis(const RateCoolTableView &tv, const Real *data,
                                               std::size_t offset, CloudyCoords cc) noexcept {
  static_assert(kRank >= 1 && kRank <= 5, "Cloudy table rank must be in [1, 5]");
  if constexpr (kAxis == kRank - 1) {
    return rc_lerp(data[offset], data[offset + 1], cc.get_w<kAxis>());
  } else {
    const Real wk = cc.get_w<kAxis>();
    Real v0 = Real(0.0);
    if (wk != Real(1.0)) {
      v0 = rc_cloudy_eval_axis<kRank, kAxis + 1>(tv, data, offset, cc);
      if (wk == Real(0.0)) {
        return v0;
      }
    }
    std::size_t stride = 1;
    for (int d = kAxis + 1; d < kRank; ++d) {
      stride *= static_cast<std::size_t>(tv.cl_dim[d]);
    }
    const Real v1 = rc_cloudy_eval_axis<kRank, kAxis + 1>(tv, data, offset + stride, cc);
    if (wk == Real(1.0)) {
      return v1;
    }
    return rc_lerp(v0, v1, wk);
  }
}

/* Flatten C-order multi-dimensional Cloudy corner index cc.i0..i{kRank-1} against tv.cl_dim
   and dispatch recursive compile-time-ranked multilinear interpolation over data by value. */
template <int kRank>
ENZO_RC_ALWAYS_INLINE Real rc_cloudy_eval_ranked(const RateCoolTableView &tv, const Real *data,
                                                 CloudyCoords cc) noexcept {
  static_assert(kRank >= 1 && kRank <= 5, "Cloudy table rank must be in [1, 5]");
  std::size_t base = static_cast<std::size_t>(cc.i0);
  if constexpr (kRank >= 2) {
    base = base * static_cast<std::size_t>(tv.cl_dim[1]) + static_cast<std::size_t>(cc.i1);
  }
  if constexpr (kRank >= 3) {
    base = base * static_cast<std::size_t>(tv.cl_dim[2]) + static_cast<std::size_t>(cc.i2);
  }
  if constexpr (kRank >= 4) {
    base = base * static_cast<std::size_t>(tv.cl_dim[3]) + static_cast<std::size_t>(cc.i3);
  }
  if constexpr (kRank >= 5) {
    base = base * static_cast<std::size_t>(tv.cl_dim[4]) + static_cast<std::size_t>(cc.i4);
  }
  return rc_cloudy_eval_axis<kRank, 0>(tv, data, base, cc);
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
  int last_cmb_i0 = -1;
  int last_cmb_i2 = -1;
  Real last_cmb_w0 = Real(-1.0);
  Real last_cmb_w2 = Real(-1.0);
  Real last_cmb_val = Real(0.0);
  bool has_cmb = false;
  bool valid = false;
};

struct CloudyGridCache {
  Real log10_tCMB = Real(0.0);
  Real z_min_lin = Real(0.0);
  int i3_z = 0;
  Real w3_z = Real(0.0);
  int ci_cmb = 0;
  Real cw_cmb = Real(0.0);
  bool valid = false;
};

/* Precompute grid-constant Cloudy table quantities (T_CMB bin, min metallicity threshold,
   and redshift bisection bin) ONCE per grid instead of per cell. */
ENZO_HD inline CloudyGridCache rc_init_cloudy_grid_cache(const RateCoolTableView &tv,
                                                         const RateCoolParams &p) noexcept {
  CloudyGridCache gc{};
  if (p.imcool != 3 || tv.cl_cooling == nullptr || tv.cl_rank < 1) {
    return gc;
  }
  const int rank = tv.cl_rank;
  gc.log10_tCMB = rc_log10(enzo::max(p.comp2, p.tiny_val));
  const int t_ax = rank - 1;
  const CloudyAxisPair cmb_ax =
      rc_cloudy_axis(gc.log10_tCMB, tv.cl_par[t_ax], tv.cl_dim[t_ax], tv.cl_dpar[t_ax]);
  gc.ci_cmb = cmb_ax.idx;
  gc.cw_cmb = cmb_ax.w;
  if (rank > 2 && tv.cl_dim[1] >= 2) {
    gc.z_min_lin = rc_pow10(tv.cl_par[1][0]);
  }
  if (rank >= 5) {
    const CloudyAxisPair z_ax = rc_cloudy_axis_bisect(p.zr, tv.cl_par[3], tv.cl_dim[3]);
    gc.i3_z = z_ax.idx;
    gc.w3_z = z_ax.w;
  }
  gc.valid = true;
  return gc;
}

/* Populate per-cell Cloudy axis cache c before subcycling at fixed density d and metal
   density metal (same proper-scaled code units). Reuses grid-constant T_CMB/redshift bins
   and skips log10(Z) on primordial cells clamped at the lowest metallicity table slice. */
ENZO_RC_ALWAYS_INLINE void rc_init_cloudy_cell_cache(
    const RateCoolTableView &tv, const RateCoolParams &p, Real d, Real metal,
    CloudyCellCache &ENZO_RC_NOESCAPE c,
    const CloudyGridCache *ENZO_RC_NOESCAPE gc = nullptr) noexcept {
  c.metallicity = (p.imetal == 1) ? (metal / d / p.z_solar) : Real(0.0);
  if (p.imcool != 3 || tv.cl_cooling == nullptr || tv.cl_rank < 1) {
    c.valid = false;
    return;
  }
  const int rank = tv.cl_rank;
  c.met_safe = enzo::max(c.metallicity, p.tiny_val);
  /* Reuse precomputed grid-constant CMB/redshift bins when a valid CloudyGridCache is available. */
  if (gc != nullptr && gc->valid) {
    c.log10_tCMB = gc->log10_tCMB;
    c.ci_cmb = gc->ci_cmb;
    c.cw_cmb = gc->cw_cmb;
    c.has_cmb = true;
    if (rank > 2) {
      if (gc->z_min_lin > Real(0.0) && c.met_safe <= gc->z_min_lin) {
        c.i1_Z = 0;
        c.w1_Z = Real(0.0);
      } else {
        const Real log_Z = rc_log10(c.met_safe);
        const CloudyAxisPair z_met =
            rc_cloudy_axis(log_Z, tv.cl_par[1], tv.cl_dim[1], tv.cl_dpar[1]);
        c.i1_Z = z_met.idx;
        c.w1_Z = z_met.w;
      }
    }
    if (rank >= 5) {
      c.i3_z = gc->i3_z;
      c.w3_z = gc->w3_z;
    }
  } else {
    /* Fallback path: evaluate CMB, metallicity, and redshift table axes directly per cell. */
    c.log10_tCMB = rc_log10(enzo::max(p.comp2, p.tiny_val));
    if (rank > 2) {
      const Real log_Z = rc_log10(c.met_safe);
      const CloudyAxisPair z_met = rc_cloudy_axis(log_Z, tv.cl_par[1], tv.cl_dim[1], tv.cl_dpar[1]);
      c.i1_Z = z_met.idx;
      c.w1_Z = z_met.w;
    }
    if (rank >= 5) {
      const CloudyAxisPair z_ax = rc_cloudy_axis_bisect(p.zr, tv.cl_par[3], tv.cl_dim[3]);
      c.i3_z = z_ax.idx;
      c.w3_z = z_ax.w;
    }
    c.has_cmb = false;
  }
  c.last_rhoH = Real(-1.0);
  c.valid = true;
}

/* Unified compile-time-ranked 1D..5D Cloudy cooling/heating evaluator.
   Reuses cached density, metallicity, redshift, and CMB-temperature axis lookups
   when CloudyCellCache is valid. Uses pure-value CloudyCoords (no local arrays or
   pointer/reference escapes) so NVPTX avoids OMP112 thread data globalization. */
template <int kRank>
ENZO_RC_ALWAYS_INLINE Real rc_cloudy_edot_ranked(const RateCoolTableView &tv,
                                                 const RateCoolParams &p, Real d, Real de,
                                                 Real rhoH, Real metallicity, Real logtem,
                                                 CloudyCellCache *ENZO_RC_NOESCAPE cache) noexcept {
  static_assert(kRank >= 1 && kRank <= 5, "Cloudy table rank must be in [1, 5]");
  constexpr Real kInvLn10 = static_cast<Real>(0.43429448190325182765);
  const bool use_cache = (cache != nullptr && cache->valid);
  const Real log10tem = logtem * kInvLn10;
  const Real log10_tCMB = use_cache ? cache->log10_tCMB : rc_log10(enzo::max(p.comp2, p.tiny_val));
  const Real met_safe = use_cache ? cache->met_safe : enzo::max(metallicity, p.tiny_val);

  Real log_e_frac = Real(0.0);
  Real cl_e_frac = Real(1.0);
  if constexpr (kRank > 3) {
    const Real fh_c = rhoH / d;
    const Real e_frac = enzo::max(Real(2.0) * de / (d * (Real(1.0) + fh_c)), p.tiny_val);
    log_e_frac = enzo::min(rc_log10(e_frac), Real(0.0));
    cl_e_frac =
        e_frac * (Real(1.0) + (Real(2.0) * p.clEleFra * met_safe * fh_c) / (Real(1.0) + fh_c));
  }

  /* Cacheable axes: temperature is evaluated every call; nH depends only on rhoH * dom. */
  CloudyCoords cc{};
  constexpr int kTempAx = kRank - 1;
  const CloudyAxisPair t_pair =
      rc_cloudy_axis(log10tem, tv.cl_par[kTempAx], tv.cl_dim[kTempAx], tv.cl_dpar[kTempAx]);
  if constexpr (kTempAx == 0) {
    cc.i0 = t_pair.idx;
    cc.w0 = t_pair.w;
  } else if constexpr (kTempAx == 1) {
    cc.i1 = t_pair.idx;
    cc.w1 = t_pair.w;
  } else if constexpr (kTempAx == 2) {
    cc.i2 = t_pair.idx;
    cc.w2 = t_pair.w;
  } else if constexpr (kTempAx == 3) {
    cc.i3 = t_pair.idx;
    cc.w3 = t_pair.w;
  } else {
    cc.i4 = t_pair.idx;
    cc.w4 = t_pair.w;
  }

  /* Populate hydrogen-density (axis 0) and metallicity (axis 1) bins, reusing cached axes. */
  if constexpr (kRank >= 2) {
    if (use_cache && rhoH == cache->last_rhoH) {
      cc.i0 = cache->i0_nh;
      cc.w0 = cache->w0_nh;
    } else {
      const Real log_n_h = rc_log10(enzo::max(rhoH * p.dom, p.tiny_val));
      const CloudyAxisPair nh_pair =
          rc_cloudy_axis(log_n_h, tv.cl_par[0], tv.cl_dim[0], tv.cl_dpar[0]);
      cc.i0 = nh_pair.idx;
      cc.w0 = nh_pair.w;
      if (use_cache) {
        cache->last_rhoH = rhoH;
        cache->i0_nh = cc.i0;
        cache->w0_nh = cc.w0;
      }
    }
  }
  if constexpr (kRank >= 3) {
    if (use_cache) {
      cc.i1 = cache->i1_Z;
      cc.w1 = cache->w1_Z;
    } else {
      const Real log_Z = rc_log10(met_safe);
      const CloudyAxisPair z_pair =
          rc_cloudy_axis(log_Z, tv.cl_par[1], tv.cl_dim[1], tv.cl_dpar[1]);
      cc.i1 = z_pair.idx;
      cc.w1 = z_pair.w;
    }
  }
  /* Rank 4+ adds electron fraction log10(e_frac) and rank 5 adds redshift z via bisection. */
  if constexpr (kRank >= 4) {
    const CloudyAxisPair e_pair =
        rc_cloudy_axis(log_e_frac, tv.cl_par[2], tv.cl_dim[2], tv.cl_dpar[2]);
    cc.i2 = e_pair.idx;
    cc.w2 = e_pair.w;
  }
  if constexpr (kRank >= 5) {
    if (use_cache) {
      cc.i3 = cache->i3_z;
      cc.w3 = cache->w3_z;
    } else {
      const CloudyAxisPair zr_pair = rc_cloudy_axis_bisect(p.zr, tv.cl_par[3], tv.cl_dim[3]);
      cc.i3 = zr_pair.idx;
      cc.w3 = zr_pair.w;
    }
  }

  /* Net Cloudy rate = heating - cooling; add CMB floor cooling when T < 100 * T_CMB.
     Rank 4+ rescales by cl_e_frac; return volumetric rate multiplied by rhoH * d. */
  Real edot_met = -rc_pow10(rc_cloudy_eval_ranked<kRank>(tv, tv.cl_cooling, cc));
  if (p.iClHeat == 1 && tv.cl_heating != nullptr) {
    edot_met += rc_pow10(rc_cloudy_eval_ranked<kRank>(tv, tv.cl_heating, cc));
  }
  if (p.icmbTfloor == 1 && (log10tem - log10_tCMB) < Real(2.0)) {
    CloudyAxisPair cmb_pair{};
    bool hit_cmb_cache = false;
    /* Check per-cell CMB floor cache (4D fast hit skips redundant 16-corner trilinear lookup). */
    if (use_cache) {
      if (!cache->has_cmb) {
        cmb_pair =
            rc_cloudy_axis(log10_tCMB, tv.cl_par[kTempAx], tv.cl_dim[kTempAx], tv.cl_dpar[kTempAx]);
        cache->ci_cmb = cmb_pair.idx;
        cache->cw_cmb = cmb_pair.w;
        cache->has_cmb = true;
      } else {
        cmb_pair = CloudyAxisPair{cache->ci_cmb, cache->cw_cmb};
      }
      if constexpr (kRank == 4) {
        if (cache->last_cmb_i0 == cc.i0 && cache->last_cmb_i2 == cc.i2 &&
            cache->last_cmb_w0 == cc.w0 && cache->last_cmb_w2 == cc.w2) {
          edot_met += cache->last_cmb_val;
          hit_cmb_cache = true;
        }
      }
    } else {
      cmb_pair =
          rc_cloudy_axis(log10_tCMB, tv.cl_par[kTempAx], tv.cl_dim[kTempAx], tv.cl_dpar[kTempAx]);
    }
    /* Substitute the compile-time temperature axis with T_CMB and evaluate CMB floor cooling. */
    if (!hit_cmb_cache) {
      if constexpr (kTempAx == 0) {
        cc.i0 = cmb_pair.idx;
        cc.w0 = cmb_pair.w;
      } else if constexpr (kTempAx == 1) {
        cc.i1 = cmb_pair.idx;
        cc.w1 = cmb_pair.w;
      } else if constexpr (kTempAx == 2) {
        cc.i2 = cmb_pair.idx;
        cc.w2 = cmb_pair.w;
      } else if constexpr (kTempAx == 3) {
        cc.i3 = cmb_pair.idx;
        cc.w3 = cmb_pair.w;
      } else {
        cc.i4 = cmb_pair.idx;
        cc.w4 = cmb_pair.w;
      }
      const Real cmb_v = rc_pow10(rc_cloudy_eval_ranked<kRank>(tv, tv.cl_cooling, cc));
      if constexpr (kRank == 4) {
        if (use_cache) {
          cache->last_cmb_i0 = cc.i0;
          cache->last_cmb_i2 = cc.i2;
          cache->last_cmb_w0 = cc.w0;
          cache->last_cmb_w2 = cc.w2;
          cache->last_cmb_val = cmb_v;
        }
      }
      edot_met += cmb_v;
    }
  }
  if constexpr (kRank > 3) {
    edot_met *= cl_e_frac;
  }
  return edot_met * rhoH * d;
}

/* Runtime-rank dispatcher to rc_cloudy_edot_ranked<1..5> for the general (non-specialized)
   cooling path. ENZO_NOINLINE keeps the 5-way switch out of caller GPU register frames. */
ENZO_NOINLINE ENZO_HD inline Real rc_cloudy_edot(
    const RateCoolTableView &tv, const RateCoolParams &p, Real d, Real de, Real rhoH,
    Real metallicity, Real logtem, CloudyCellCache *ENZO_RC_NOESCAPE cache = nullptr) noexcept {
  switch (tv.cl_rank) {
    case 1:
      return rc_cloudy_edot_ranked<1>(tv, p, d, de, rhoH, metallicity, logtem, cache);
    case 2:
      return rc_cloudy_edot_ranked<2>(tv, p, d, de, rhoH, metallicity, logtem, cache);
    case 3:
      return rc_cloudy_edot_ranked<3>(tv, p, d, de, rhoH, metallicity, logtem, cache);
    case 4:
      return rc_cloudy_edot_ranked<4>(tv, p, d, de, rhoH, metallicity, logtem, cache);
    default:
      return rc_cloudy_edot_ranked<5>(tv, p, d, de, rhoH, metallicity, logtem, cache);
  }
}

/* Inline Newton-Raphson FP64 reciprocal/division/sqrt routed through EnzoDeviceIntrinsics.h
   (eliminates libdevice ABI stack frames on CUDA while preserving full 53-bit IEEE double
   accuracy). */
ENZO_RC_ALWAYS_INLINE double rc_rcp_f64(double a) noexcept {
  return enzo::device::fast_rcp_f64(a);
}

ENZO_RC_ALWAYS_INLINE double rc_div_f64(double num, double den) noexcept {
  return enzo::device::fast_div_f64(num, den);
}

ENZO_RC_ALWAYS_INLINE double rc_sqrt_f64(double x) noexcept {
  return enzo::device::fast_sqrt_f64(x);
}

/* Device-specialized FP64 division helpers: preserve exact IEEE division order on host CPU
   (matching enzo4 bitwise answer tests such as OneZoneFreefallTest) while using inline NR
   reciprocal multiplies on CUDA (`__CUDA_ARCH__`) to eliminate libdevice call frames. */
ENZO_RC_ALWAYS_INLINE double rc_div_fast_f64(double num, double den) noexcept {
#if defined(__CUDACC__) && defined(__CUDA_ARCH__)
  return num * rc_rcp_f64(den);
#else
  return num / den;
#endif
}

ENZO_RC_ALWAYS_INLINE double rc_div2_f64(double num, double d1, double d2) noexcept {
#if defined(__CUDACC__) && defined(__CUDA_ARCH__)
  return num * rc_rcp_f64(d1 * d2);
#else
  return num / d1 / d2;
#endif
}

ENZO_RC_ALWAYS_INLINE double rc_neg_quarter_rcp_f64(double a) noexcept {
#if defined(__CUDACC__) && defined(__CUDA_ARCH__)
  return -0.25 * rc_rcp_f64(a);
#else
  return -1.0 / (4.0 * a);
#endif
}

ENZO_RC_ALWAYS_INLINE void rc_div_pair_f64(double n1, double n2, double den, double &q1,
                                           double &q2) noexcept {
#if defined(__CUDACC__) && defined(__CUDA_ARCH__)
  const double inv = rc_rcp_f64(den);
  q1 = n1 * inv;
  q2 = n2 * inv;
#else
  q1 = n1 / den;
  q2 = n2 / den;
#endif
}

/* Exponential depletion average (1 - exp(-x))/x for HeI/HeII photoheating decoupling. */
ENZO_HD inline double rc_rt_depletion_avg(double x) noexcept {
  if (x <= 1.0e-5) {
    return 1.0 - 0.5 * x;
  }
  if (x > 50.0) {
    return rc_rcp_f64(x);
  }
  return rc_div_fast_f64(1.0 - enzo::exp(-x), x);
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
ENZO_HD inline RTPhotoHeatSplit rc_split_rt_photoheating(const RateCoolParams &p, Real photogamma_v,
                                                         Real hi_0, Real kphHI_v, Real hei_0,
                                                         Real kphHeI_v, Real heii_0,
                                                         Real kphHeII_v) noexcept {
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
    /* Weight HeI/HeII ionization rates by 0.25 (He mass) and average depletion over p.dt. */
    const double r_hi = hi * k_hi;
    const double r_hei = 0.25 * hei * k_hei;
    const double r_heii = 0.25 * heii * k_heii;
    const double r_he = r_hei + r_heii;
    const double r_tot = r_hi + r_he;
    if (r_he > 0.0 && r_tot > 0.0) {
      double f_hi = 0.0;
      double f_he = 0.0;
      rc_div_pair_f64(r_hi, r_he, r_tot, f_hi, f_he);
      const double dt_d = static_cast<double>(p.dt);
      const double w_he = rc_div_fast_f64(
          r_hei * rc_rt_depletion_avg(k_hei * dt_d) + r_heii * rc_rt_depletion_avg(k_heii * dt_d),
          r_he);
      const double edot_he = f_he * w_he * g_val * static_cast<double>(p.rtunits) * hi;
      out.photogamma_hi = static_cast<Real>(f_hi * g_val);
      out.edot_he = (edot_he > 0.0 && enzo::is_finite_bits(edot_he)) ? edot_he : 0.0;
      return out;
    }
  }
  out.photogamma_hi = photogamma_v;
  return out;
}

/* Cold noinline helpers for ultra-dense CIE cooling (nH > 1e10) and 3-body H2 equilibrium
   limiter (nH > 1e8, edot > 0) so their pow/exp/double locals never inflate GPU registers. */
ENZO_RC_ALWAYS_INLINE double rc_cie_cool_edot(const RateCoolTableView &tv, const RateCoolParams &p,
                                              Real d, Real H2I, int idx, Real tdef,
                                              double edot) noexcept {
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

/* Compute the 3-body H2 equilibrium timestep limit for dense heating cells (nH > 1e8 cm^-3,
   edot > 0) matching solve_rate_cool.F90. Evaluates analytic equilibrium H abundance
   heq(T) = (-k13 + sqrt(8*k13*k22*fh*d + k13^2)) / (4*k22) at log(T) +/- 0.1*dlogtem to
   estimate |dheq/dt| and caps dtit at 0.1 * heq / |dheq/dt|.
   ENZO_NOINLINE isolates FP64 sqrt/exp locals from the GPU fast-path register budget. */
ENZO_RC_ALWAYS_INLINE Real rc_three_body_eq_dt(const RateCoolTableView &tv, const RateCoolParams &p,
                                               Real d, Real tgas, Real p2d, Real k13, Real k22,
                                               int r_idx, Real r_t1, Real r_t2, double edot,
                                               Real dtit) noexcept {
  const double log_tgas =
      static_cast<double>(enzo::min(enzo::max(enzo::log(tgas), p.logtem0), p.logtem9));
  const double eqt2 =
      enzo::min(log_tgas + 0.1 * static_cast<double>(p.dlogtem), static_cast<double>(r_t2));
  const double eqt1 =
      enzo::max(log_tgas - 0.1 * static_cast<double>(p.dlogtem), static_cast<double>(r_t1));
  if (eqt2 > eqt1) {
    double eqtdef2 = 0.0;
    double eqtdef1 = 0.0;
    rc_div_pair_f64(eqt2 - static_cast<double>(r_t1), eqt1 - static_cast<double>(r_t1),
                    static_cast<double>(r_t2 - r_t1), eqtdef2, eqtdef1);
    const double eqk222 = static_cast<double>(tv.k22[r_idx]) +
                          static_cast<double>(tv.k22[r_idx + 1] - tv.k22[r_idx]) * eqtdef2;
    const double eqk132 = static_cast<double>(tv.k13[r_idx]) +
                          static_cast<double>(tv.k13[r_idx + 1] - tv.k13[r_idx]) * eqtdef2;
    const double heq2 = rc_neg_quarter_rcp_f64(eqk222) *
                        (eqk132 - rc_sqrt_f64(8.0 * eqk132 * eqk222 * static_cast<double>(p.fh) *
                                                  static_cast<double>(d) +
                                              eqk132 * eqk132));
    const double eqk221 = static_cast<double>(tv.k22[r_idx]) +
                          static_cast<double>(tv.k22[r_idx + 1] - tv.k22[r_idx]) * eqtdef1;
    const double eqk131 = static_cast<double>(tv.k13[r_idx]) +
                          static_cast<double>(tv.k13[r_idx + 1] - tv.k13[r_idx]) * eqtdef1;
    const double heq1 = rc_neg_quarter_rcp_f64(eqk221) *
                        (eqk131 - rc_sqrt_f64(8.0 * eqk131 * eqk221 * static_cast<double>(p.fh) *
                                                  static_cast<double>(d) +
                                              eqk131 * eqk131));
    /* Finite-difference |dheq/dT| * dT/dt from cooling rate edot and pressure p2d. */
    const double dheq = rc_div_f64(enzo::abs(heq2 - heq1), enzo::exp(eqt2) - enzo::exp(eqt1)) *
                        rc_div_f64(static_cast<double>(tgas), static_cast<double>(p2d)) * edot;
    if (dheq > static_cast<double>(Real(0.0))) {
      const double heq = rc_neg_quarter_rcp_f64(static_cast<double>(k22)) *
                         (static_cast<double>(k13) -
                          rc_sqrt_f64(8.0 * static_cast<double>(k13) * static_cast<double>(k22) *
                                          static_cast<double>(p.fh) * static_cast<double>(d) +
                                      static_cast<double>(k13) * static_cast<double>(k13)));
      dtit = enzo::min(dtit, static_cast<Real>(rc_div_f64(0.1 * heq, dheq)));
    }
  }
  return dtit;
}

/* Shared gas pressure evaluation matching cool1d_multi.F / Grid_ComputeTemperatureField.C. */
ENZO_HD inline Real rc_compute_gas_pressure(const RateCoolParams &p, Real d, Real e, Real ge,
                                            Real ke_spec) noexcept {
  if (p.imethod == enzo::eos::kHydroMethodZeus) {
    return (p.gamma - Real(1.0)) * d * e;
  }
  if (p.idual == 1) {
    return (p.gamma - Real(1.0)) * d * ge;
  }
  return enzo::max((p.gamma - Real(1.0)) * d * (e - ke_spec), p.tiny_val);
}

/* Single-cell multi-species cooling evaluation matching cool1d_multi.F.
   kSpecCloudyRank == 0 runs the general solver; 3, 4, or 5 specializes the
   9-species + dual-energy + Cloudy (3D/4D/5D) + Sobolev hot path with zero
   rank-dispatch overhead and minimal register pressure. */
template <int kSpecCloudyRank = 0>
ENZO_RC_ALWAYS_INLINE CoolStepOut rc_eval_cool_multi_cell(
    const RateCoolTableView &tv, const RateCoolParams &p, Real d, Real e, Real ge, Real ke_spec,
    Real de, Real HI, Real HII, Real HeI, Real HeII, Real HeIII, Real HM, Real H2I, Real H2II,
    Real HDI, Real metal, Real photogamma_val, double edot_rt_he_val, Real tgasold_in, int iter,
    CloudyCellCache *ENZO_RC_NOESCAPE cloudy_cache = nullptr, Real dust_nd_sigma_d = Real(0.0),
    Real dust_d_to_g = Real(0.0), Real dust_g0_cell = Real(0.0)) noexcept {
  static_assert(kSpecCloudyRank == 0 || (kSpecCloudyRank >= 3 && kSpecCloudyRank <= 5),
                "kSpecCloudyRank must be 0 (general) or 3, 4, 5");
  constexpr bool kCloudy9Species = (kSpecCloudyRank != 0);
  CoolStepOut out{};
  if (!(d > Real(0.0))) {
    out.edot = 0.0;
    out.p2d = Real(0.0);
    out.tgas = p.temstart;
    return out;
  }
  const Real p2d = kCloudy9Species ? ((p.gamma - Real(1.0)) * d * ge)
                                   : rc_compute_gas_pressure(p, d, e, ge, ke_spec);

  // Accumulate total number density n_tot (for ideal-gas T) and total hydrogen density rhoH.
  const Real metal_cool =
      (!kCloudy9Species && p.dust_params.enabled != 0 && p.dust_params.couple_depletion != 0)
          ? enzo::max(Real(0.0), metal - d * dust_d_to_g)
          : metal;
  Real n_tot = Real(0.25) * (HeI + HeII + HeIII) + HI + HII + de;
  Real rhoH = HI + HII;
  if (kCloudy9Species || p.ispecies > 1) {
    n_tot += HM + Real(0.5) * (H2I + H2II);
    rhoH += H2I + H2II;
  }
  Real metallicity = Real(0.0);
  if (kCloudy9Species || p.imetal == 1) {
    n_tot += metal_cool / Real(16.0);
    metallicity =
        (cloudy_cache != nullptr) ? cloudy_cache->metallicity : (metal_cool / d / p.z_solar);
  }
  Real tgas = (n_tot > Real(0.0)) ? enzo::max(p2d * p.utem / n_tot, p.temstart) : p.temstart;
  const Real nh = rhoH * p.dom;

  // Adjust T for H2 internal degrees of freedom (gamma_eff) and map midpoint T to rate bin.
  if (kCloudy9Species || p.ispecies > 1) {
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

  double edot = 0.0;
  Real gaHI = Real(0.0), gaH2 = Real(0.0), gaHe = Real(0.0), gaHp = Real(0.0);
  Real gael = Real(0.0), gphdl = Real(0.0);
  // Fast path (host-only): interpolate contiguous 18-entry AoS cooling row in one linear scan.
  // Excluded on GPU device codegen so NVPTX/AMDGPU/SPIR-V kernels never allocate .local arrays.
#if !defined(__NVPTX__) && !defined(__AMDGCN__) && !defined(__SPIR__) && !defined(__SPIRV__)
  if (kCloudy9Species && tv.packed_cool_9sp != nullptr && idx + 1 < tv.packed_nratec) {
    const Real *r0 = tv.packed_cool_9sp +
                     static_cast<std::size_t>(idx) * static_cast<std::size_t>(kPackedCool9SpStride);
    const Real *r1 = r0 + kPackedCool9SpStride;
    alignas(64) Real cr[kPackedCool9SpStride];
    for (int m = 0; m < kPackedCool9SpStride; ++m) {
      cr[m] = r0[m] + tdef * (r1[m] - r0[m]);
    }
    edot = -static_cast<double>(cr[0]) * d_HI * d_de;
    edot -= static_cast<double>(cr[1]) * d_HeII * d_de * d_de * d_dom * 0.25;
    edot -= static_cast<double>(cr[2]) * d_HeII * d_de * 0.25;
    edot -= static_cast<double>(cr[3]) * d_HI * d_de;
    edot -= static_cast<double>(cr[4]) * d_HeI * d_de * 0.25;
    edot -= static_cast<double>(cr[5]) * d_HeII * d_de * 0.25;
    edot -= static_cast<double>(cr[6]) * d_HeII * d_de * d_de * d_dom * 0.25;
    edot -= static_cast<double>(cr[7]) * d_HII * d_de;
    edot -= static_cast<double>(cr[8]) * d_HeII * d_de * 0.25;
    edot -= static_cast<double>(cr[9]) * d_HeII * d_de * 0.25;
    edot -= static_cast<double>(cr[10]) * d_HeIII * d_de * 0.25;
    edot -= static_cast<double>(p.comp1) * static_cast<double>(tgas - p.comp2) * d_de * d_dom_inv;
    edot -= static_cast<double>(p.comp_xray) * static_cast<double>(tgas - p.temp_xray) * d_de *
            d_dom_inv;
    edot -= static_cast<double>(cr[11]) * (d_HII + 0.25 * d_HeII + d_HeIII) * d_de;
    edot +=
        static_cast<double>(p.igammah) * static_cast<double>(p.gammah) * (d_HI + d_HII) * d_dom_inv;
    gaHI = cr[12];
    gaH2 = cr[13];
    gaHe = cr[14];
    gaHp = cr[15];
    gael = cr[16];
    gphdl = cr[17];
  } else
#endif
  {
    // General fallback: stream individual CoolData/RateData 1D tables directly into edot.
    edot = -static_cast<double>(rc_interp1d(tv.ceHI, idx, tdef)) * d_HI * d_de;
    edot -=
        static_cast<double>(rc_interp1d(tv.ceHeI, idx, tdef)) * d_HeII * d_de * d_de * d_dom * 0.25;
    edot -= static_cast<double>(rc_interp1d(tv.ceHeII, idx, tdef)) * d_HeII * d_de * 0.25;
    edot -= static_cast<double>(rc_interp1d(tv.ciHI, idx, tdef)) * d_HI * d_de;
    edot -= static_cast<double>(rc_interp1d(tv.ciHeI, idx, tdef)) * d_HeI * d_de * 0.25;
    edot -= static_cast<double>(rc_interp1d(tv.ciHeII, idx, tdef)) * d_HeII * d_de * 0.25;
    edot -= static_cast<double>(rc_interp1d(tv.ciHeIS, idx, tdef)) * d_HeII * d_de * d_de * d_dom *
            0.25;
    edot -= static_cast<double>(rc_interp1d(tv.reHII, idx, tdef)) * d_HII * d_de;
    edot -= static_cast<double>(rc_interp1d(tv.reHeII1, idx, tdef)) * d_HeII * d_de * 0.25;
    edot -= static_cast<double>(rc_interp1d(tv.reHeII2, idx, tdef)) * d_HeII * d_de * 0.25;
    edot -= static_cast<double>(rc_interp1d(tv.reHeIII, idx, tdef)) * d_HeIII * d_de * 0.25;
    edot -= static_cast<double>(p.comp1) * static_cast<double>(tgas - p.comp2) * d_de * d_dom_inv;
    edot -= static_cast<double>(p.comp_xray) * static_cast<double>(tgas - p.temp_xray) * d_de *
            d_dom_inv;
    edot -= static_cast<double>(rc_interp1d(tv.brem, idx, tdef)) *
            (d_HII + 0.25 * d_HeII + d_HeIII) * d_de;
    edot +=
        static_cast<double>(p.igammah) * static_cast<double>(p.gammah) * (d_HI + d_HII) * d_dom_inv;
    if (kCloudy9Species || p.ispecies > 1) {
      gaHI = rc_interp1d(tv.gaHI, idx, tdef);
      gaH2 = rc_interp1d(tv.gaH2, idx, tdef);
      gaHe = rc_interp1d(tv.gaHe, idx, tdef);
      gaHp = rc_interp1d(tv.gaHp, idx, tdef);
      gael = rc_interp1d(tv.gael, idx, tdef);
      gphdl = rc_interp1d(tv.gphdl, idx, tdef);
    }
  }

  /* H2 cooling (Glover & Abel 2008) + CIE */
  if (kCloudy9Species || p.ispecies > 1) {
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
    edot -= rc_div2_f64(static_cast<double>(p.ih2co) * static_cast<double>(fudge) *
                            static_cast<double>(H2I) * static_cast<double>(gphdl),
                        1.0 + static_cast<double>(gphdl1 / galdl), 2.0 * d_dom);

    if (p.iciecool == 1 && d * p.dom > Real(1.0e10)) {
      edot = rc_cie_cool_edot(tv, p, d, H2I, idx, tdef, edot);
    }
  }

  /* HD cooling (12-species) */
  if constexpr (!kCloudy9Species) {
    if (p.ispecies > 2) {
      Real hdlte = p.tiny_val;
      Real hdlow = p.tiny_val;
      if (tgas > p.comp2) {
        hdlte = rc_interp1d(tv.hdlte, idx, tdef);
        hdlow = rc_interp1d(tv.hdlow, idx, tdef);
      }
      const Real hdlte1 = hdlte / enzo::max(HI * p.dom, p.tiny_val);
      const Real hdlow1 = enzo::max(hdlow, p.tiny_val);
      edot -= rc_div_fast_f64(
          static_cast<double>(HDI) * static_cast<double>(hdlte / (Real(1.0) + hdlte1 / hdlow1)),
          3.0 * d_dom);
    }
  }

  /* Gas-to-grain heat transfer & dust temperature */
  Real tdust = Real(0.0);
  if constexpr (!kCloudy9Species) {
    if (p.idust > 0 && tv.gasgr != nullptr) {
      const Real gasgr = rc_interp1d(tv.gasgr, idx, tdef);
      const Real gasgr_tdust = gasgr * p.gasgr_tdust_fac;
      tdust = rc_calc_tdust(tgas, nh, gasgr_tdust, p.comp2, p.tiny_val);
      const Real dust_scale = (p.dust_params.enabled != 0)
                                  ? (dust_d_to_g / static_cast<Real>(6.165950018614822e-3))
                                  : metallicity;
      edot -= static_cast<double>(gasgr) * static_cast<double>(tgas - tdust) *
              static_cast<double>(dust_scale) * static_cast<double>(rhoH) *
              static_cast<double>(rhoH);
    }
    if (p.dust_params.enabled != 0 && p.dust_params.couple_pe_heat != 0 &&
        dust_nd_sigma_d > Real(0.0) && dust_g0_cell > Real(0.0) &&
        (!(p.fuv_temp_cutoff > Real(0.0)) || tgas < p.fuv_temp_cutoff)) {
      const Real ne_cgs = de * p.dom;
      const Real q_pe_cgs =
          enzo::dust::DustPhotoelectricHeatingCgs(tgas, nh, ne_cgs, dust_nd_sigma_d, dust_g0_cell);
      edot += static_cast<double>(q_pe_cgs) * p.inv_pe_conv_a3;
    }
  }

  /* External UV photoionization heating */
  if (p.ipiht != 0) {
    if constexpr (kCloudy9Species) {
      double uv_heat = 0.0;
      if (p.piHI != Real(0.0)) {
        const Real att =
            (p.avgsighp != Real(0.0)) ? enzo::exp(-p.avgsighp * HI * p.dom) : Real(1.0);
        uv_heat += static_cast<double>(p.piHI) * d_HI * static_cast<double>(att);
      }
      if (p.piHeI != Real(0.0)) {
        const Real att = (p.avgsighep != Real(0.0))
                             ? enzo::exp(-p.avgsighep * Real(0.25) * HeI * p.dom)
                             : Real(1.0);
        uv_heat += static_cast<double>(p.piHeI) * d_HeI * 0.25 * static_cast<double>(att);
      }
      if (p.piHeII != Real(0.0)) {
        const Real att = (p.avgsighe2p != Real(0.0))
                             ? enzo::exp(-p.avgsighe2p * Real(0.25) * HeII * p.dom)
                             : Real(1.0);
        uv_heat += static_cast<double>(p.piHeII) * d_HeII * 0.25 * static_cast<double>(att);
      }
      edot += uv_heat * d_dom_inv;
      if (p.iradtrans == 1) {
        edot += static_cast<double>(photogamma_val) * static_cast<double>(p.rtunits) * d_HI;
      }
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
        // Apply self-shielding attenuation exp(-sigma * n_species * dx) to UV background heating.
        edot += (static_cast<double>(p.piHI) * d_HI *
                     static_cast<double>(enzo::exp(-p.avgsighp * HI * p.dom)) +
                 static_cast<double>(p.piHeI) * d_HeI * 0.25 *
                     static_cast<double>(enzo::exp(-p.avgsighep * Real(0.25) * HeI * p.dom)) +
                 static_cast<double>(p.piHeII) * d_HeII * 0.25 *
                     static_cast<double>(enzo::exp(-p.avgsighe2p * Real(0.25) * HeII * p.dom))) *
                d_dom_inv;
      }
      if (p.iradtrans == 1) {
        edot += static_cast<double>(photogamma_val) * static_cast<double>(p.rtunits) * d_HI;
      }
    }
  }
  edot += edot_rt_he_val;

  /* Metal cooling: JHW 2D table (imcool == 1) or Cloudy N-D table (imcool == 3) */
  if constexpr (kCloudy9Species) {
    edot += static_cast<double>(rc_cloudy_edot_ranked<kSpecCloudyRank>(
        tv, p, d, de, rhoH, metallicity, logtem, cloudy_cache));
  } else if (p.imcool == 1 && tv.metals != nullptr) {
    const Real xe = enzo::max(de / d, p.tiny_val);
    Real log_xe = enzo::max(enzo::min(rc_fast_ln(xe), p.logxe1), p.logxe0);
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
    // Bilinearly interpolate JHW 2D metal cooling at T and T_CMB (row stride = nratec).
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
    const Real xi = enzo::min(Real(3.0), metal_cool / (d * p.z_solar));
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

/* Read raw comoving code density at (x, y, z) from flat 3D slab d_arr and divide by a^3
   (p.inv_a3) to match the proper-scaled cell density st.d used inside cooling kernels. */
ENZO_HD inline Real rc_fetch_proper_d(const Real *d_arr, const RateCoolParams &p, int x, int y,
                                      int z) noexcept {
  const std::size_t c = (static_cast<std::size_t>(z) * static_cast<std::size_t>(p.dims[1]) +
                         static_cast<std::size_t>(y)) *
                            static_cast<std::size_t>(p.dims[0]) +
                        static_cast<std::size_t>(x);
  return d_arr[c] * p.inv_a3;
}

/* Sum strictly negative proper-scaled density differences across the 6 axis-aligned
   face neighbors of (ix, iy, iz) within p.dims, initialized to p.tiny_val. Approximates
   the contracting density gradient used for the local Sobolev H2 shielding length;
   ENZO_NOINLINE keeps the 6 neighbor fetches out of the hot-path register footprint. */
ENZO_RC_ALWAYS_INLINE Real rc_sobolev_divrho(const Real *d_arr, const RateCoolParams &p, int ix,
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
  /* Accumulate y- and z-axis contracting neighbor differences (clamped at zero). */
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

/* Single-source helpers shared by both rate+cool and rate-only solvers. */
ENZO_HD inline Real rc_eval_k13dd_value(Real d1, Real d2, Real d3, Real d4, Real d5, Real d6,
                                        Real d7, Real tgas, Real hi_density, Real dom,
                                        Real tiny_val) noexcept {
  if (!(tgas >= Real(500.0) && tgas < Real(1.0e6))) {
    return tiny_val;
  }
  const Real nh_loc = enzo::min(hi_density * dom, Real(1.0e9));
  const Real p1 = (nh_loc > Real(0.0) && d5 > Real(0.0)) ? rc_fast_exp(d7 * rc_fast_ln(nh_loc / d5))
                                                         : enzo::pow(nh_loc / d5, d7);
  const Real p2 = (nh_loc > Real(0.0) && d6 > Real(0.0)) ? rc_fast_exp(d7 * rc_fast_ln(nh_loc / d6))
                                                         : enzo::pow(nh_loc / d6, d7);
  const Real lg = d1 - d2 / (Real(1.0) + p1) + d3 - d4 / (Real(1.0) + p2);
  return enzo::max(rc_pow10(lg), tiny_val);
}

/* Interpolate the 7 column-major coefficients of the density-dependent H2 collisional
   dissociation table tv.k13dd at (r_idx, r_tdef) and evaluate the rate for tgas [K] in
   [500, 1e6) K; returns p.tiny_val outside that temperature window. */
ENZO_HD inline Real rc_eval_k13dd(const RateCoolTableView &tv, const RateCoolParams &p, int r_idx,
                                  Real r_tdef, Real tgas, Real hi_density) noexcept {
  if (!(tgas >= Real(500.0) && tgas < Real(1.0e6))) {
    return p.tiny_val;
  }
  const std::size_t nr = static_cast<std::size_t>(p.nratec);
  return rc_eval_k13dd_value(
      rc_interp1d(tv.k13dd + 0 * nr, r_idx, r_tdef), rc_interp1d(tv.k13dd + 1 * nr, r_idx, r_tdef),
      rc_interp1d(tv.k13dd + 2 * nr, r_idx, r_tdef), rc_interp1d(tv.k13dd + 3 * nr, r_idx, r_tdef),
      rc_interp1d(tv.k13dd + 4 * nr, r_idx, r_tdef), rc_interp1d(tv.k13dd + 5 * nr, r_idx, r_tdef),
      rc_interp1d(tv.k13dd + 6 * nr, r_idx, r_tdef), tgas, hi_density, p.dom, p.tiny_val);
}

/* Compute the Sobolev-length H2 photodissociation self-shielding factor f_sh in (0, 1].
   Uses proper Sobolev length l_sob = min(dx_proper_cgs * d / (2 * |divrho_sobolev|),
   box_proper_cgs) [cm] and true H2 number density n_H2 = 0.5 * dom * H2I [cm^-3]
   (since H2I in code units stores rho_H2 / m_H = 2 * n_H2) to form column density
   N_H2 [cm^-2] and thermal Doppler parameter b_dop [km s^-1].
   iradshield == 2 uses fixed alpha = 1.1; iradshield == 3 fits alpha(nH, Tgas [K]). */
ENZO_HD inline Real rc_eval_sobolev_h2_shielding(Real dx_proper_cgs, Real d, Real H2I,
                                                 Real divrho_sobolev, Real box_proper_cgs, Real dom,
                                                 Real tgas, int iradshield) noexcept {
  const Real l_sob =
      enzo::min(dx_proper_cgs * d / (Real(2.0) * enzo::abs(divrho_sobolev)), box_proper_cgs);
  const Real N_H2 = Real(0.5) * dom * H2I * l_sob;
  const Real x_sh = Real(2.0e-15) * N_H2;
  const Real b_dop = Real(1.0e-5) * enzo::sqrt(Real(enzo::phys::kboltz / enzo::phys::mh) * tgas);
  Real alpha = Real(1.1);
  if (iradshield == 3) {
    const Real lt = enzo::log10(tgas);
    const Real a1 = Real(0.8711) * lt - Real(1.928);
    const Real a2 = -Real(0.9639) * lt + Real(3.892);
    alpha = a1 * enzo::exp(-Real(0.2856) * enzo::log10(d * dom / Real(1.22))) + a2;
  }
  const Real sq1x = enzo::sqrt(Real(1.0) + x_sh);
  return Real(0.965) * enzo::exp(-alpha * enzo::log(Real(1.0) + x_sh / b_dop)) +
         Real(0.035) * enzo::exp(-Real(8.5e-4) * sq1x) / sq1x;
}

/* Net H2 formation heating minus collisional dissociation cooling (4.48 eV per H2 in code
   density^2 / time units; caller multiplies by p.chunit to obtain edot). Applies the
   critical-density factor h2heatfac using ncrn, ncrd1, ncrd2, and dom to positive 3-body
   heating. When include_dust is true, adds grain-surface H2 formation heating via
   h2dust_v * HI * rhoH * (0.2 + 4.2 * h2heatfac). */
ENZO_HD inline double rc_eval_omukai_h2_delta(Real HI, Real H2I, Real k22, Real k13, Real dom,
                                              Real ncrn, Real ncrd1, Real ncrd2, Real h2dust_v,
                                              Real rhoH, bool include_dust) noexcept {
  double H2delta =
      static_cast<double>(HI) *
      (4.48 * static_cast<double>(k22) * static_cast<double>(HI) * static_cast<double>(HI) -
       4.48 * static_cast<double>(k13) * static_cast<double>(H2I) * 0.5);
  if (H2delta > 0.0 || include_dust) {
    const double h2heatfac = rc_rcp_f64(
        1.0 + rc_div_f64(static_cast<double>(ncrn),
                         static_cast<double>(dom) *
                             (static_cast<double>(HI) * static_cast<double>(ncrd1) +
                              static_cast<double>(H2I) * 0.5 * static_cast<double>(ncrd2))));
    if (H2delta > 0.0) {
      H2delta *= h2heatfac;
    }
    if (include_dust) {
      H2delta += static_cast<double>(h2dust_v) * static_cast<double>(HI) *
                 static_cast<double>(rhoH) * (0.2 + 4.2 * h2heatfac);
    }
  }
  return H2delta;
}

/* Bundled UV photoionization (k24s..k26s) and H2 photodissociation (k31s) rates. */
struct PhotoRateEval {
  Real k24s = Real(0.0);
  Real k25s = Real(0.0);
  Real k26s = Real(0.0);
  Real k31s = Real(0.0);
};

/* Evaluate UV photoionization rates (k24s..k26s) with optional self-shielding and X-ray
   secondary ionization, plus optional Sobolev-shielded H2 photodissociation rate (k31s).
   Shared by BDF (solve_rate_cool / solve_rate) and Rosenbrock-23 solvers. */
template <bool kCloudy9Species = false>
ENZO_RC_ALWAYS_INLINE PhotoRateEval rc_eval_photo_rates(
    const RateCoolParams &p, Real d, Real HI, Real HII, Real HeI, Real HeII, Real H2I, Real tgas,
    Real k31_base, Real divrho_sobolev, bool shield_scale_by_dom, bool apply_sobolev) noexcept {
  PhotoRateEval pr{};
  pr.k24s = p.k24;
  pr.k25s = p.k25;
  pr.k26s = p.k26;
  if constexpr (!kCloudy9Species) {
    if (p.iradshield == 1) {
      const Real scale = shield_scale_by_dom ? p.dom : Real(1.0);
      const Real hi_pos = enzo::max(HI, Real(0.0));
      const Real heii_pos = enzo::max(HeII, Real(0.0));
      const Real hei_pos = enzo::max(HeI, Real(0.0));
      pr.k24s *= enzo::exp(-hi_pos * p.avgsighp * scale);
      pr.k25s *= enzo::exp(-heii_pos * p.avgsighe2p * scale);
      pr.k26s *= enzo::exp(-hei_pos * p.avgsighep * scale);
    }
    if (p.iradtype == 8) {
      const Real hi_tot = HI + HII;
      const Real x = (hi_tot > Real(0.0)) ? enzo::max(HII / hi_tot, Real(1.0e-4)) : Real(1.0e-4);
      const Real f1 =
          Real(0.3908) * enzo::pow(Real(1.0) - enzo::pow(x, Real(0.4092)), Real(1.7592));
      pr.k24s += f1 * (p.piHI + Real(0.08) * p.piHeI) * p.k24_sec_fac;
      const Real f2 = Real(0.0554) * enzo::pow(Real(1.0) - enzo::pow(x, Real(0.4614)), Real(1.666));
      pr.k26s += f2 * (p.piHI / Real(0.08) + p.piHeI) * p.k26_sec_fac;
    }
  }
  pr.k31s = k31_base;
  if (apply_sobolev && pr.k31s > Real(0.0) &&
      (kCloudy9Species || p.iradshield == 2 || p.iradshield == 3)) {
    const Real h2_pos = enzo::max(H2I, p.tiny_val);
    pr.k31s *=
        rc_eval_sobolev_h2_shielding(p.dx_proper_cgs, d, h2_pos, divrho_sobolev, p.box_proper_cgs,
                                     p.dom, tgas, kCloudy9Species ? 2 : p.iradshield);
  }
  return pr;
}

/* Bilinearly interpolate 2D dust-catalyzed H2 formation table tv.h2dust(tgas, tdust) scaled
   by gas metallicity, returning tiny_val above dust sublimation temperature p.dtemend. */
ENZO_RC_ALWAYS_INLINE Real rc_eval_h2dust_rate(const RateCoolTableView &tv, const RateCoolParams &p,
                                               Real tdust, Real metallicity, int r_idx,
                                               Real r_tdef) noexcept {
  if (p.idust <= 0 || tv.h2dust == nullptr) {
    return Real(0.0);
  }
  if (tdust > p.dtemend) {
    return p.tiny_val;
  }
  const LogTempBin d_bin =
      rc_log_temp_bin(tdust, p.d_logtem0, p.d_logtem9, p.d_dlogtem, p.ndratec, false);
  const std::size_t nr = static_cast<std::size_t>(p.nratec);
  const Real di1 = rc_interp1d(tv.h2dust + static_cast<std::size_t>(d_bin.idx) * nr, r_idx, r_tdef);
  const Real di2 =
      rc_interp1d(tv.h2dust + static_cast<std::size_t>(d_bin.idx + 1) * nr, r_idx, r_tdef);
  return (di1 + (di2 - di1) * d_bin.tdef) * metallicity;
}

/* Rate-table accessors: streaming reads L1-cached tables on demand (slashes GPU
   register pressure for specialized 9-species Cloudy 3D/4D/5D paths), while
   cached reads hold pre-interpolated scalars in registers for general/rate-only paths. */
struct RateStream9Species {
  const RateCoolTableView &tv;
  int r_idx;
  Real r_tdef;
  Real k1_v, k2_v, k22_v, k13_v;

  ENZO_RC_ALWAYS_INLINE Real k1() const noexcept { return k1_v; }
  ENZO_RC_ALWAYS_INLINE Real k2() const noexcept { return k2_v; }
  ENZO_RC_ALWAYS_INLINE Real k3() const noexcept { return rc_interp1d(tv.k3, r_idx, r_tdef); }
  ENZO_RC_ALWAYS_INLINE Real k4() const noexcept { return rc_interp1d(tv.k4, r_idx, r_tdef); }
  ENZO_RC_ALWAYS_INLINE Real k5() const noexcept { return rc_interp1d(tv.k5, r_idx, r_tdef); }
  ENZO_RC_ALWAYS_INLINE Real k6() const noexcept { return rc_interp1d(tv.k6, r_idx, r_tdef); }
  ENZO_RC_ALWAYS_INLINE Real k7() const noexcept { return rc_interp1d(tv.k7, r_idx, r_tdef); }
  ENZO_RC_ALWAYS_INLINE Real k8() const noexcept { return rc_interp1d(tv.k8, r_idx, r_tdef); }
  ENZO_RC_ALWAYS_INLINE Real k9() const noexcept { return rc_interp1d(tv.k9, r_idx, r_tdef); }
  ENZO_RC_ALWAYS_INLINE Real k10() const noexcept { return rc_interp1d(tv.k10, r_idx, r_tdef); }
  ENZO_RC_ALWAYS_INLINE Real k11() const noexcept { return rc_interp1d(tv.k11, r_idx, r_tdef); }
  ENZO_RC_ALWAYS_INLINE Real k12() const noexcept { return rc_interp1d(tv.k12, r_idx, r_tdef); }
  ENZO_RC_ALWAYS_INLINE Real k13() const noexcept { return k13_v; }
  ENZO_RC_ALWAYS_INLINE Real k14() const noexcept { return rc_interp1d(tv.k14, r_idx, r_tdef); }
  ENZO_RC_ALWAYS_INLINE Real k15() const noexcept { return rc_interp1d(tv.k15, r_idx, r_tdef); }
  ENZO_RC_ALWAYS_INLINE Real k16() const noexcept { return rc_interp1d(tv.k16, r_idx, r_tdef); }
  ENZO_RC_ALWAYS_INLINE Real k17() const noexcept { return rc_interp1d(tv.k17, r_idx, r_tdef); }
  ENZO_RC_ALWAYS_INLINE Real k18() const noexcept { return rc_interp1d(tv.k18, r_idx, r_tdef); }
  ENZO_RC_ALWAYS_INLINE Real k19() const noexcept { return rc_interp1d(tv.k19, r_idx, r_tdef); }
  ENZO_RC_ALWAYS_INLINE Real k22() const noexcept { return k22_v; }
};

struct RateCached9Species {
  Real k1_v = 0, k2_v = 0, k3_v = 0, k4_v = 0, k5_v = 0, k6_v = 0;
  Real k7_v = 0, k8_v = 0, k9_v = 0, k10_v = 0, k11_v = 0, k12_v = 0, k13_v = 0, k14_v = 0,
       k15_v = 0, k16_v = 0, k17_v = 0, k18_v = 0, k19_v = 0, k22_v = 0;

  ENZO_RC_ALWAYS_INLINE Real k1() const noexcept { return k1_v; }
  ENZO_RC_ALWAYS_INLINE Real k2() const noexcept { return k2_v; }
  ENZO_RC_ALWAYS_INLINE Real k3() const noexcept { return k3_v; }
  ENZO_RC_ALWAYS_INLINE Real k4() const noexcept { return k4_v; }
  ENZO_RC_ALWAYS_INLINE Real k5() const noexcept { return k5_v; }
  ENZO_RC_ALWAYS_INLINE Real k6() const noexcept { return k6_v; }
  ENZO_RC_ALWAYS_INLINE Real k7() const noexcept { return k7_v; }
  ENZO_RC_ALWAYS_INLINE Real k8() const noexcept { return k8_v; }
  ENZO_RC_ALWAYS_INLINE Real k9() const noexcept { return k9_v; }
  ENZO_RC_ALWAYS_INLINE Real k10() const noexcept { return k10_v; }
  ENZO_RC_ALWAYS_INLINE Real k11() const noexcept { return k11_v; }
  ENZO_RC_ALWAYS_INLINE Real k12() const noexcept { return k12_v; }
  ENZO_RC_ALWAYS_INLINE Real k13() const noexcept { return k13_v; }
  ENZO_RC_ALWAYS_INLINE Real k14() const noexcept { return k14_v; }
  ENZO_RC_ALWAYS_INLINE Real k15() const noexcept { return k15_v; }
  ENZO_RC_ALWAYS_INLINE Real k16() const noexcept { return k16_v; }
  ENZO_RC_ALWAYS_INLINE Real k17() const noexcept { return k17_v; }
  ENZO_RC_ALWAYS_INLINE Real k18() const noexcept { return k18_v; }
  ENZO_RC_ALWAYS_INLINE Real k19() const noexcept { return k19_v; }
  ENZO_RC_ALWAYS_INLINE Real k22() const noexcept { return k22_v; }
};

/* Compute instantaneous HI and electron number-density-scaled derivatives (HIdot, dedot)
   for the 9-species primordial network using templated rate accessor r (streaming on GPU
   or cached scalars). Includes photoionization rates k24s/k25s/k26s and adds H2
   photodissociation k31s * H2I to HIdot only when include_k31_hidot is true (rate+cool
   includes it, rate-only solve_rate.F omits it). */
template <typename RateAcc>
ENZO_RC_ALWAYS_INLINE void rc_eval_9sp_derivs(const RateAcc &r, const StiffCellWorkItem &st,
                                              Real k24s, Real k25s, Real k26s, Real k31s,
                                              bool include_k31_hidot, Real &HIdot,
                                              Real &dedot) noexcept {
  HIdot = -r.k1() * st.de * st.HI - r.k7() * st.de * st.HI - r.k8() * st.HM * st.HI -
          r.k9() * st.HII * st.HI - Real(0.5) * r.k10() * st.H2II * st.HI -
          Real(2.0) * r.k22() * st.HI * st.HI * st.HI + r.k2() * st.HII * st.de +
          r.k13() * st.HI * st.H2I + Real(0.5) * r.k11() * st.HII * st.H2I +
          r.k12() * st.de * st.H2I + r.k14() * st.HM * st.de + r.k15() * st.HM * st.HI +
          Real(2.0) * r.k16() * st.HM * st.HII + r.k18() * st.H2II * st.de +
          Real(0.5) * r.k19() * st.H2II * st.HM - k24s * st.HI +
          (include_k31_hidot ? (k31s * st.H2I) : Real(0.0));
  dedot = r.k1() * st.HI * st.de + Real(0.25) * r.k3() * st.HeI * st.de +
          Real(0.25) * r.k5() * st.HeII * st.de + r.k8() * st.HM * st.HI + r.k15() * st.HM * st.HI +
          r.k17() * st.HM * st.HII + r.k14() * st.HM * st.de - r.k2() * st.HII * st.de -
          Real(0.25) * r.k4() * st.HeII * st.de - Real(0.25) * r.k6() * st.HeIII * st.de -
          r.k7() * st.HI * st.de - Real(0.5) * r.k18() * st.H2II * st.de +
          (k24s * st.HI + Real(0.25) * k25s * st.HeII + Real(0.25) * k26s * st.HeI);
}

/* Linearly implicit Gauss-Seidel BDF sweep over HeI -> HeII -> HeIII over substep dtit
   (code time). Feeds updated HeIp into HeIIp and HeIIp into HeIIIp with photoionization
   rates k25s/k26s and Moray RT rates rt_kphHeI/rt_kphHeII (0.0 when RT is off). */
template <typename RateAcc>
ENZO_RC_ALWAYS_INLINE void rc_step_he_bdf(const RateAcc &r, const StiffCellWorkItem &st, Real dtit,
                                          Real k25s, Real k26s, Real rt_kphHeI, Real rt_kphHeII,
                                          Real &HeIp, Real &HeIIp, Real &HeIIIp) noexcept {
  const Real sc_hei = r.k4() * st.HeII * st.de;
  const Real ac_hei = r.k3() * st.de + k26s + rt_kphHeI;
  HeIp = (sc_hei * dtit + st.HeI) / (Real(1.0) + ac_hei * dtit);

  const Real sc_heii =
      r.k3() * HeIp * st.de + r.k6() * st.HeIII * st.de + k26s * HeIp + rt_kphHeI * HeIp;
  const Real ac_heii = r.k4() * st.de + r.k5() * st.de + k25s + rt_kphHeII;
  HeIIp = (sc_heii * dtit + st.HeII) / (Real(1.0) + ac_heii * dtit);

  const Real sc_heiii = r.k5() * HeIIp * st.de + k25s * HeIIp + rt_kphHeII * HeIIp;
  HeIIIp = (sc_heiii * dtit + st.HeIII) / (Real(1.0) + r.k6() * st.de * dtit);
}

/* Linearly implicit Gauss-Seidel BDF sweep for the 9-species H/He/e-/H2/H-/H2+ network
   over substep dtit (code time), using pre-updated HeIp/HeIIp/HeIIIp from rc_step_he_bdf.
   Advances HI, HII, de, and H2I implicitly (sc / (1 + ac * dtit)), then computes
   quasi-steady-state equilibrium abundances for HM and H2II from the updated species.
   h2dust_hi_term is 2 * h2dust * rhoH when grain catalysis is active (0 otherwise). */
template <typename RateAcc>
ENZO_RC_ALWAYS_INLINE void rc_step_9sp_bdf(const RateAcc &r, const RateCoolParams &p,
                                           const StiffCellWorkItem &st, Real dtit, Real k24s,
                                           Real k25s, Real k26s, Real k31s, Real rt_kphHI,
                                           Real rt_kphHeI, Real rt_kphHeII, Real h2dust_hi_term,
                                           Real HeIp, Real HeIIp, Real HeIIIp, Real &HIp,
                                           Real &HIIp, Real &dep, Real &H2Ip, Real &HMp,
                                           Real &H2IIp) noexcept {
  /* Update H2I first so stiff H2 dissociation (k13*HI + k11*HII + k12*de + k31s)
     feeds the post-step implicit H2Ip into HI instead of explicit st.H2I, preventing
     spurious H-mass creation when ac_h2 * dtit >> 1. */
  const Real sc_h2 =
      Real(2.0) * (r.k8() * st.HM * st.HI + Real(0.5) * r.k10() * st.H2II * st.HI +
                   Real(0.5) * r.k19() * st.H2II * st.HM + r.k22() * st.HI * st.HI * st.HI) +
      h2dust_hi_term * st.HI;
  const Real ac_h2 = r.k13() * st.HI + r.k11() * st.HII + r.k12() * st.de + p.k29 + k31s;
  H2Ip = (sc_h2 * dtit + st.H2I) / (Real(1.0) + ac_h2 * dtit);

  const Real sc_hi = r.k2() * st.HII * st.de + r.k13() * st.HI * H2Ip +
                     Real(0.5) * r.k11() * st.HII * H2Ip + r.k12() * st.de * H2Ip +
                     r.k14() * st.HM * st.de + r.k15() * st.HM * st.HI +
                     Real(2.0) * r.k16() * st.HM * st.HII + r.k18() * st.H2II * st.de +
                     Real(0.5) * r.k19() * st.H2II * st.HM + k31s * H2Ip;
  const Real ac_hi = r.k1() * st.de + r.k7() * st.de + r.k8() * st.HM + r.k9() * st.HII +
                     Real(0.5) * r.k10() * st.H2II + Real(2.0) * r.k22() * st.HI * st.HI + k24s +
                     rt_kphHI + h2dust_hi_term;
  HIp = (sc_hi * dtit + st.HI) / (Real(1.0) + ac_hi * dtit);

  const Real sc_hii =
      r.k1() * HIp * st.de + Real(0.5) * r.k10() * st.H2II * HIp + k24s * HIp + rt_kphHI * HIp;
  const Real ac_hii = r.k2() * st.de + r.k9() * HIp + Real(0.5) * r.k11() * H2Ip + r.k16() * st.HM +
                      r.k17() * st.HM;
  HIIp = (sc_hii * dtit + st.HII) / (Real(1.0) + ac_hii * dtit);

  /* Electron implicit step uses updated HIp/HeIp/HeIIp in source. */
  const Real sc_e = r.k8() * st.HM * st.HI + r.k15() * st.HM * st.HI + r.k17() * st.HM * st.HII +
                    k24s * HIp + Real(0.25) * k25s * HeIIp + Real(0.25) * k26s * HeIp +
                    rt_kphHI * HIp + Real(0.25) * rt_kphHeI * HeIp +
                    Real(0.25) * rt_kphHeII * HeIIp;
  const Real ac_e = -(r.k1() * st.HI - r.k2() * st.HII + Real(0.25) * r.k3() * st.HeI -
                      Real(0.25) * r.k6() * st.HeIII + Real(0.25) * r.k5() * st.HeII -
                      Real(0.25) * r.k4() * st.HeII + r.k14() * st.HM - r.k7() * st.HI -
                      Real(0.5) * r.k18() * st.H2II);
  dep = (sc_e * dtit + st.de) / (Real(1.0) + ac_e * dtit);

  /* HM and H2II are short-lived intermediates updated in algebraic steady state. */
  HMp = (r.k7() * HIp * dep) /
        ((r.k8() + r.k15()) * HIp + (r.k16() + r.k17()) * HIIp + r.k14() * dep + p.k27);

  H2IIp = Real(2.0) *
          (r.k9() * HIp * HIIp + Real(0.5) * r.k11() * H2Ip * HIIp + r.k17() * HMp * HIIp +
           p.k29 * H2Ip) /
          (r.k10() * HIp + r.k18() * dep + r.k19() * HMp + (p.k28 + p.k30));
}

/* Advance a single cell's coupled rate+cool subcycle in-place from [iter_start, iter_end].
   Returns true iff the cell converged within the iteration budget. */
template <int kSpecCloudyRank = 0>
ENZO_RC_ALWAYS_INLINE bool rc_advance_rate_cool_cell(
    const RateCoolTableView &tv, const RateCoolParams &p, StiffCellWorkItem &st, Real ke_spec,
    Real kphHI_v, Real kphHeI_v, Real kphHeII_v, Real kdissH2I_v, Real photogamma_v,
    double edot_rt_he_v, Real divrho_sobolev, int iter_start, int iter_end,
    const CloudyGridCache *gc = nullptr, Real dust_g0_cell = Real(0.0)) noexcept {
  static_assert(kSpecCloudyRank == 0 || (kSpecCloudyRank >= 3 && kSpecCloudyRank <= 5),
                "kSpecCloudyRank must be 0 (general) or 3, 4, 5");
  constexpr bool kCloudy9Species = (kSpecCloudyRank != 0);
  if (!(p.dt > Real(0.0))) {
    return true;
  }
  bool converged = false;
  CloudyCellCache cloudy_cache{};
  const Real metal_cool_cell =
      (!kCloudy9Species && p.dust_params.enabled != 0 && p.dust_params.couple_depletion != 0)
          ? enzo::max(Real(0.0), st.metal - st.d * st.dust_d_to_g)
          : st.metal;
  rc_init_cloudy_cell_cache(tv, p, st.d, metal_cool_cell, cloudy_cache, gc);
  const Real k31_base = (kCloudy9Species || p.ispecies > 1)
                            ? ((p.iradtrans == 0) ? p.k31 : (p.k31 + kdissH2I_v))
                            : Real(0.0);

  for (int iter = iter_start; iter <= iter_end; ++iter) {
    st.iter = iter;
    const CoolStepOut cs = rc_eval_cool_multi_cell<kSpecCloudyRank>(
        tv, p, st.d, st.e, st.ge, ke_spec, st.de, st.HI, st.HII, st.HeI, st.HeII, st.HeIII, st.HM,
        st.H2I, st.H2II, st.HDI, st.metal, photogamma_v, edot_rt_he_v, st.tgasold, iter,
        &cloudy_cache, st.dust_nd_sigma_d, st.dust_d_to_g, dust_g0_cell);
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

    // Evaluate UV photoionization rates (k24..k26) with optional self-shielding and X-ray
    // secondary ionizations, plus Sobolev-shielded H2 photodissociation rate k31s.
    const PhotoRateEval pr =
        rc_eval_photo_rates<kCloudy9Species>(p, st.d, st.HI, st.HII, st.HeI, st.HeII, st.H2I,
                                             cs.tgas, k31_base, divrho_sobolev, true, true);
    const Real k24s = pr.k24s;
    const Real k25s = pr.k25s;
    const Real k26s = pr.k26s;
    const Real k31s = pr.k31s;

    const Real rt_kphHI = (kCloudy9Species || p.iradtrans == 1) ? kphHI_v : Real(0.0);
    const Real rt_kphHeI =
        (kCloudy9Species || (p.iradtrans == 1 && p.irt_honly == 0)) ? kphHeI_v : Real(0.0);
    const Real rt_kphHeII =
        (kCloudy9Species || (p.iradtrans == 1 && p.irt_honly == 0)) ? kphHeII_v : Real(0.0);

    // Evaluate 6/9-species dHI/dt, d(de)/dt, and Omukai H2 formation heating for subcycle dt.
    auto run_step = [&](const auto &rates, Real k50, Real k51, Real k52, Real k53, Real k54,
                        Real k55, Real k56, Real ncrn, Real ncrd1, Real ncrd2, Real h2dust_v)
#if defined(__clang__)
                        __attribute__((always_inline))
#endif
                        noexcept
#if defined(__GNUC__) && !defined(__clang__)
        __attribute__((always_inline))
#endif
    -> bool {
      double edot = cs.edot;
      Real dedot = Real(0.0);
      Real HIdot = Real(0.0);
      if constexpr (!kCloudy9Species) {
        if (p.ispecies == 1) {
          dedot = rates.k1() * st.HI * st.de + Real(0.25) * rates.k3() * st.HeI * st.de +
                  Real(0.25) * rates.k5() * st.HeII * st.de - rates.k2() * st.HII * st.de -
                  Real(0.25) * rates.k4() * st.HeII * st.de -
                  Real(0.25) * rates.k6() * st.HeIII * st.de +
                  (k24s * st.HI + Real(0.25) * k25s * st.HeII + Real(0.25) * k26s * st.HeI);
          HIdot = -rates.k1() * st.HI * st.de + rates.k2() * st.HII * st.de - k24s * st.HI;
        }
      }
      if (kCloudy9Species || p.ispecies > 1) {
        rc_eval_9sp_derivs(rates, st, k24s, k25s, k26s, k31s, true, HIdot, dedot);
        const bool live_dust_h2 = !kCloudy9Species && (p.dust_params.enabled != 0) &&
                                  (p.dust_params.couple_h2 != 0) &&
                                  (st.dust_nd_sigma_d > Real(0.0));
        const bool include_dust = !kCloudy9Species && (p.idust > 0) && !live_dust_h2;
        if (live_dust_h2) {
          const Real r_h2_per_hi =
              enzo::dust::DustH2FormationRateCgs(cs.tgas, Real(1.0), st.dust_nd_sigma_d);
          const Real live_hi_rate = Real(2.0) * r_h2_per_hi * p.time_units_s;
          HIdot -= live_hi_rate * st.HI;
          const double h2heatfac =
              1.0 / (1.0 + static_cast<double>(ncrn) /
                               (static_cast<double>(p.dom) *
                                (static_cast<double>(st.HI) * static_cast<double>(ncrd1) +
                                 static_cast<double>(st.H2I) * 0.5 * static_cast<double>(ncrd2))));
          const double r_h2_cgs = static_cast<double>(r_h2_per_hi) * static_cast<double>(st.HI) *
                                  static_cast<double>(p.dom);
          edot += r_h2_cgs * (0.2 + 4.2 * h2heatfac) * enzo::phys::erg_eV * p.inv_pe_conv_a3;
        } else if (include_dust) {
          HIdot -= Real(2.0) * h2dust_v * cs.rhoH;
        }
        edot += static_cast<double>(p.chunit) *
                rc_eval_omukai_h2_delta(st.HI, st.H2I, rates.k22(), rates.k13(), p.dom, ncrn, ncrd1,
                                        ncrd2, h2dust_v, cs.rhoH, include_dust);
      }
      HIdot -= rt_kphHI * st.HI;
      dedot +=
          rt_kphHI * st.HI + Real(0.25) * rt_kphHeI * st.HeI + Real(0.25) * rt_kphHeII * st.HeII;

      /* Subcycle timestep limiter */
      if (enzo::abs(dedot) < p.tiny_val) {
        dedot = enzo::min(p.tiny_val, st.de);
      }
      if (enzo::abs(HIdot) < p.tiny_val) {
        HIdot = enzo::min(p.tiny_val, st.HI);
      }
      if (enzo::min(enzo::abs(rates.k1() * st.de * st.HI), enzo::abs(rates.k2() * st.HII * st.de)) /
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

      /* Implicit-aware H2 subcycle limiter (9/12-species): bounds the BDF step
         |Delta H2| = |S - A*H2| * dt / (1 + A*dt) <= eps * max(H2, 1e-6 * rhoH).
         When H2 is already within eps of instantaneous equilibrium S/A (including
         stiff 3-body, high-T collisional, or strong LW dissociation equilibrium),
         the denominator is <= 0 and no extra subcycles are forced. Using
         max(st.HM, HM_eq) avoids burning 0.5*dt on iter=1 when HM starts floored. */
      Real h2_ac_save = Real(0.0);
      if (p.ih2limiter != 0 && (kCloudy9Species || p.ispecies > 1) && iter <= 50) {
        const bool live_dust_h2 = !kCloudy9Species && (p.dust_params.enabled != 0) &&
                                  (p.dust_params.couple_h2 != 0) &&
                                  (st.dust_nd_sigma_d > Real(0.0));
        const bool include_dust = !kCloudy9Species && (p.idust > 0) && !live_dust_h2;
        const Real h2_dust_term_lim =
            live_dust_h2
                ? (Real(2.0) *
                   enzo::dust::DustH2FormationRateCgs(cs.tgas, Real(1.0), st.dust_nd_sigma_d) *
                   p.time_units_s)
                : (include_dust ? (Real(2.0) * h2dust_v * cs.rhoH) : Real(0.0));
        const Real hm_denom = (rates.k8() + rates.k15()) * st.HI +
                              (rates.k16() + rates.k17()) * st.HII + rates.k14() * st.de + p.k27;
        const Real hm_eff = (hm_denom > p.tiny_val)
                                ? enzo::max(st.HM, (rates.k7() * st.HI * st.de) / hm_denom)
                                : st.HM;
        const Real h2_sc =
            Real(2.0) *
                (rates.k8() * hm_eff * st.HI + Real(0.5) * rates.k10() * st.H2II * st.HI +
                 Real(0.5) * rates.k19() * st.H2II * hm_eff + rates.k22() * st.HI * st.HI * st.HI) +
            h2_dust_term_lim * st.HI;
        const Real h2_ac =
            rates.k13() * st.HI + rates.k11() * st.HII + rates.k12() * st.de + p.k29 + k31s;
        h2_ac_save = h2_ac;
        const Real h2_dot_abs = enzo::abs(h2_sc - h2_ac * st.H2I);
        const Real h2_eps_eff = Real(0.1) * enzo::max(st.H2I, Real(1.0e-6) * cs.rhoH);
        const Real h2_denom = h2_dot_abs - h2_ac * h2_eps_eff;
        if (h2_denom > p.tiny_val) {
          dtit = enzo::min(dtit, h2_eps_eff / h2_denom);
        }
      }

      /* 3-body H2 equilibrium limiter (solve_rate_cool.F90 lines 555-596) */
      if (st.d * p.dom > Real(1.0e8) && edot > 0.0 && (kCloudy9Species || p.ispecies > 1) &&
          (p.iradtrans == 0 || kphHI_v < Real(0.0))) {
        dtit = rc_three_body_eq_dt(tv, p, st.d, cs.tgas, cs.p2d, rates.k13(), rates.k22(), r_idx,
                                   r_t1, r_t2, edot, dtit);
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
      const Real dt_cool =
          static_cast<Real>(enzo::abs(rc_div_f64(0.1 * static_cast<double>(energy), edot)));
      dtit = enzo::min(dt_cool, enzo::min(p.dt - st.ttot, dtit));
      /* Collisional-dissociation equilibrium cooling limiter: when cooling through
         the steep k13(T) knee (|d ln k13 / d ln T| ~ 8-12 at 4000-8000 K), a 10%
         temperature step shifts H2_eq(T) by >2x. Bound |Delta H2_eq / H2_eq| <= 10%
         so operator-split cooling + H2 growth is independent of AMR level dt. */
      if (p.ih2limiter != 0 && (kCloudy9Species || p.ispecies > 1) && edot < 0.0 &&
          h2_ac_save > p.tiny_val && iter <= 50) {
        const Real k13_lo = tv.k13[r_idx];
        const Real k13_hi = tv.k13[r_idx + 1];
        const Real k13_mid = Real(0.5) * (k13_lo + k13_hi);
        if (k13_mid > p.tiny_val) {
          const Real s13 = enzo::abs(k13_hi - k13_lo) / (k13_mid * p.dlogtem);
          const Real w13 = (rates.k13() * st.HI) / h2_ac_save;
          const Real sens = w13 * s13;
          if (sens > Real(1.0)) {
            dtit = enzo::min(dtit, (Real(1.0) / sens) * dt_cool);
          }
        }
      }
      st.dtit = dtit;

      /* Update total and gas energy */
      const Real de_step = static_cast<Real>(rc_div_f64(edot, static_cast<double>(st.d)) *
                                             static_cast<double>(dtit));
      st.e += de_step;
      if (kCloudy9Species || p.idual == 1) {
        st.ge += de_step;
      }

      /* step_rate: linearly implicit Gauss-Seidel BDF sweep */
      Real HIp = st.HI, HIIp = st.HII, dep = st.de;
      if constexpr (!kCloudy9Species) {
        if (p.ispecies == 1) {
          const Real sc_hi = rates.k2() * st.HII * st.de;
          const Real ac_hi = rates.k1() * st.de + k24s + rt_kphHI;
          HIp = (sc_hi * dtit + st.HI) / (Real(1.0) + ac_hi * dtit);

          const Real sc_hii = rates.k1() * HIp * st.de + k24s * HIp + rt_kphHI * HIp;
          HIIp = (sc_hii * dtit + st.HII) / (Real(1.0) + rates.k2() * st.de * dtit);

          const Real sc_e = k24s * st.HI + Real(0.25) * k25s * st.HeII +
                            Real(0.25) * k26s * st.HeI + rt_kphHI * st.HI +
                            Real(0.25) * rt_kphHeI * st.HeI + Real(0.25) * rt_kphHeII * st.HeII;
          const Real ac_e =
              -(rates.k1() * st.HI - rates.k2() * st.HII + Real(0.25) * rates.k3() * st.HeI -
                Real(0.25) * rates.k6() * st.HeIII + Real(0.25) * rates.k5() * st.HeII -
                Real(0.25) * rates.k4() * st.HeII);
          dep = (sc_e * dtit + st.de) / (Real(1.0) + ac_e * dtit);
        }
      }

      Real HeIp = st.HeI, HeIIp = st.HeII, HeIIIp = st.HeIII;
      rc_step_he_bdf(rates, st, dtit, k25s, k26s, rt_kphHeI, rt_kphHeII, HeIp, HeIIp, HeIIIp);

      Real HMp = st.HM, H2Ip = st.H2I, H2IIp = st.H2II;
      if (kCloudy9Species || p.ispecies > 1) {
        const bool live_dust_h2 = !kCloudy9Species && (p.dust_params.enabled != 0) &&
                                  (p.dust_params.couple_h2 != 0) &&
                                  (st.dust_nd_sigma_d > Real(0.0));
        const Real h2dust_hi_term =
            live_dust_h2
                ? (Real(2.0) *
                   enzo::dust::DustH2FormationRateCgs(cs.tgas, Real(1.0), st.dust_nd_sigma_d) *
                   p.time_units_s)
                : ((!kCloudy9Species && p.idust > 0) ? (Real(2.0) * h2dust_v * cs.rhoH)
                                                     : Real(0.0));
        rc_step_9sp_bdf(rates, p, st, dtit, k24s, k25s, k26s, k31s, rt_kphHI, rt_kphHeI, rt_kphHeII,
                        h2dust_hi_term, HeIp, HeIIp, HeIIIp, HIp, HIIp, dep, H2Ip, HMp, H2IIp);
      }

      // Advance 12-species deuterium network (DI, DII, HDI) via linearly implicit BDF sweep.
      Real DIp = st.DI, DIIp = st.DII, HDIp = st.HDI;
      if constexpr (!kCloudy9Species) {
        if (p.ispecies > 2) {
          const Real sc_di = rates.k2() * st.DII * st.de + k51 * st.DII * st.HI +
                             (Real(2.0) / Real(3.0)) * k55 * st.HDI * st.HI;
          const Real ac_di = rates.k1() * st.de + k50 * st.HII + Real(0.5) * k54 * st.H2I +
                             k56 * st.HM + k24s + rt_kphHI;
          DIp = (sc_di * dtit + st.DI) / (Real(1.0) + ac_di * dtit);

          const Real sc_dii = rates.k1() * st.DI * st.de + k50 * st.HII * st.DI +
                              (Real(2.0) / Real(3.0)) * k53 * st.HII * st.HDI + k24s * st.DI +
                              rt_kphHI * st.DI;
          const Real ac_dii = rates.k2() * st.de + k51 * st.HI + Real(0.5) * k52 * st.H2I;
          DIIp = (sc_dii * dtit + st.DII) / (Real(1.0) + ac_dii * dtit);

          const Real sc_hdi = Real(3.0) * (Real(0.25) * k52 * st.DII * st.H2I +
                                           Real(0.25) * k54 * st.DI * st.H2I + k56 * st.DI * st.HM);
          const Real ac_hdi = k53 * st.HII + k55 * st.HI;
          HDIp = (sc_hdi * dtit + st.HDI) / (Real(1.0) + ac_hdi * dtit);
        }
      }

      // Floor updated species, enforce charge neutrality on de, and track dHI/dt, d(de)/dt.
      const Real inv_dtit = Real(1.0) / enzo::max(dtit, p.tiny_val);
      st.HIdot_prev = enzo::abs(st.HI - HIp) * inv_dtit;
      st.HI = enzo::max(HIp, p.tiny_val);
      st.HII = enzo::max(HIIp, p.tiny_val);
      st.HeI = enzo::max(HeIp, p.tiny_val);
      st.HeII = enzo::max(HeIIp, p.tiny_val);
      st.HeIII = enzo::max(HeIIIp, Real(1.0e-5) * p.tiny_val);

      const Real de_old = st.de;
      if (kCloudy9Species || p.ispecies > 1) {
        st.HM = enzo::max(HMp, p.tiny_val);
        st.H2I = enzo::max(H2Ip, p.tiny_val);
        st.H2II = enzo::max(H2IIp, p.tiny_val);
      }
      if constexpr (!kCloudy9Species) {
        if (p.ispecies > 2) {
          st.DI = enzo::max(DIp, p.tiny_val);
          st.DII = enzo::max(DIIp, p.tiny_val);
          st.HDI = enzo::max(HDIp, p.tiny_val);
        }
      }

      /* Drift-guarded element-mass conservation: over thousands of stiff subcycles,
         Gauss-Seidel lag can accumulate non-zero H/He drift that corrupts photoheating
         (proportional to HI) and mean molecular weight. Renormalize only when drift > 1%. */
      const Real metalfree_sub = (p.imetal == 1) ? (st.d - st.metal) : st.d;
      if (metalfree_sub > p.tiny_val) {
        Real totalH_sub = st.HI + st.HII;
        if (kCloudy9Species || p.ispecies > 1) {
          totalH_sub += st.HM + st.H2I + st.H2II;
        }
        const Real targetH_sub = p.fh * metalfree_sub;
        if (targetH_sub > p.tiny_val && totalH_sub > p.tiny_val &&
            (totalH_sub > Real(1.01) * targetH_sub || totalH_sub < Real(0.99) * targetH_sub)) {
          const Real cH = targetH_sub / totalH_sub;
          st.HI *= cH;
          st.HII *= cH;
          if (kCloudy9Species || p.ispecies > 1) {
            st.HM *= cH;
            st.H2I *= cH;
            st.H2II *= cH;
          }
        }
        const Real totalHe_sub = st.HeI + st.HeII + st.HeIII;
        const Real targetHe_sub = (Real(1.0) - p.fh) * metalfree_sub;
        if (targetHe_sub > p.tiny_val && totalHe_sub > p.tiny_val &&
            (totalHe_sub > Real(1.01) * targetHe_sub || totalHe_sub < Real(0.99) * targetHe_sub)) {
          const Real cHe = targetHe_sub / totalHe_sub;
          st.HeI *= cHe;
          st.HeII *= cHe;
          st.HeIII *= cHe;
        }
      }

      st.de = st.HII + Real(0.25) * st.HeII + Real(0.5) * st.HeIII;
      if (kCloudy9Species || p.ispecies > 1) {
        st.de = st.de - st.HM + Real(0.5) * st.H2II;
      }
      st.dedot_prev = enzo::abs(st.de - de_old) * inv_dtit;

      st.ttot = enzo::min(st.ttot + dtit, p.dt);
      return (enzo::abs(p.dt - st.ttot) <= Real(0.001) * p.dt);
    };

    if constexpr (kCloudy9Species) {
#if !defined(__NVPTX__) && !defined(__AMDGCN__) && !defined(__SPIR__) && !defined(__SPIRV__)
      if (tv.packed_chem_9sp != nullptr && r_idx + 1 < tv.packed_nratec) {
        // Host packed AoS fast path: interpolate all 29 chem + k13dd rates once from
        // two contiguous 128-byte rows instead of ~50 scattered scalar table lookups.
        const Real *c0 = tv.packed_chem_9sp + static_cast<std::size_t>(r_idx) *
                                                  static_cast<std::size_t>(kPackedChem9SpStride);
        const Real *c1 = c0 + kPackedChem9SpStride;
        alignas(64) Real cr[kPackedChem9SpStride];
        for (int m = 0; m < 29; ++m) {
          cr[m] = c0[m] + r_tdef * (c1[m] - c0[m]);
        }
        RateCached9Species rates{};
        rates.k1_v = cr[0];
        rates.k2_v = cr[1];
        rates.k3_v = cr[2];
        rates.k4_v = cr[3];
        rates.k5_v = cr[4];
        rates.k6_v = cr[5];
        rates.k7_v = cr[6];
        rates.k8_v = cr[7];
        rates.k9_v = cr[8];
        rates.k10_v = cr[9];
        rates.k11_v = cr[10];
        rates.k12_v = cr[11];
        rates.k14_v = cr[12];
        rates.k15_v = cr[13];
        rates.k16_v = cr[14];
        rates.k17_v = cr[15];
        rates.k18_v = cr[16];
        rates.k19_v = cr[17];
        rates.k22_v = cr[18];
        rates.k13_v = rc_eval_k13dd_value(cr[22], cr[23], cr[24], cr[25], cr[26], cr[27], cr[28],
                                          cs.tgas, st.HI, p.dom, p.tiny_val);
        if (run_step(rates, Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0),
                     Real(0.0), cr[19], cr[20], cr[21], Real(0.0))) {
          converged = true;
          break;
        }
      } else
#endif
      {
        /* Streaming accessor for specialized 9-species + Cloudy (3D/4D/5D) path on device:
           evaluate transcendental k13 first, then stream L1-cached rate tables on demand. */
        const Real k13 = rc_eval_k13dd(tv, p, r_idx, r_tdef, cs.tgas, st.HI);
        const RateStream9Species rates{tv,
                                       r_idx,
                                       r_tdef,
                                       rc_interp1d(tv.k1, r_idx, r_tdef),
                                       rc_interp1d(tv.k2, r_idx, r_tdef),
                                       rc_interp1d(tv.k22, r_idx, r_tdef),
                                       k13};
        if (run_step(rates, Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0),
                     Real(0.0), rc_interp1d(tv.ncrn, r_idx, r_tdef),
                     rc_interp1d(tv.ncrd1, r_idx, r_tdef), rc_interp1d(tv.ncrd2, r_idx, r_tdef),
                     Real(0.0))) {
          converged = true;
          break;
        }
      }
    } else {
      // General path: cache 6/9/12-species interpolated reaction rates and optional H2 dust rate.
      RateCached9Species rates{};
      rates.k1_v = rc_interp1d(tv.k1, r_idx, r_tdef);
      rates.k2_v = rc_interp1d(tv.k2, r_idx, r_tdef);
      rates.k3_v = rc_interp1d(tv.k3, r_idx, r_tdef);
      rates.k4_v = rc_interp1d(tv.k4, r_idx, r_tdef);
      rates.k5_v = rc_interp1d(tv.k5, r_idx, r_tdef);
      rates.k6_v = rc_interp1d(tv.k6, r_idx, r_tdef);
      Real ncrn = Real(0.0), ncrd1 = Real(0.0), ncrd2 = Real(0.0);
      if (p.ispecies > 1) {
        rates.k7_v = rc_interp1d(tv.k7, r_idx, r_tdef);
        rates.k8_v = rc_interp1d(tv.k8, r_idx, r_tdef);
        rates.k9_v = rc_interp1d(tv.k9, r_idx, r_tdef);
        rates.k10_v = rc_interp1d(tv.k10, r_idx, r_tdef);
        rates.k11_v = rc_interp1d(tv.k11, r_idx, r_tdef);
        rates.k12_v = rc_interp1d(tv.k12, r_idx, r_tdef);
        rates.k13_v = rc_interp1d(tv.k13, r_idx, r_tdef);
        rates.k14_v = rc_interp1d(tv.k14, r_idx, r_tdef);
        rates.k15_v = rc_interp1d(tv.k15, r_idx, r_tdef);
        rates.k16_v = rc_interp1d(tv.k16, r_idx, r_tdef);
        rates.k17_v = rc_interp1d(tv.k17, r_idx, r_tdef);
        rates.k18_v = rc_interp1d(tv.k18, r_idx, r_tdef);
        rates.k19_v = rc_interp1d(tv.k19, r_idx, r_tdef);
        rates.k22_v = rc_interp1d(tv.k22, r_idx, r_tdef);
        ncrn = rc_interp1d(tv.ncrn, r_idx, r_tdef);
        ncrd1 = rc_interp1d(tv.ncrd1, r_idx, r_tdef);
        ncrd2 = rc_interp1d(tv.ncrd2, r_idx, r_tdef);
        if (p.ithreebody == 0) {
          rates.k13_v = rc_eval_k13dd(tv, p, r_idx, r_tdef, cs.tgas, st.HI);
        }
      }
      // Interpolate 12-species deuterium reaction rates (k50..k56) and 2D dust H2 formation rate.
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
      const bool live_dust_h2_skip = (p.dust_params.enabled != 0) &&
                                     (p.dust_params.couple_h2 != 0) &&
                                     (st.dust_nd_sigma_d > Real(0.0));
      const Real h2dust_v =
          live_dust_h2_skip ? Real(0.0)
                            : rc_eval_h2dust_rate(tv, p, cs.tdust, cs.metallicity, r_idx, r_tdef);
      if (run_step(rates, k50, k51, k52, k53, k54, k55, k56, ncrn, ncrd1, ncrd2, h2dust_v)) {
        converged = true;
        break;
      }
    }
  }

  return converged;
}

/* Finalize make_consistent in-place (matches rate_cool_routines.F:1223) */
ENZO_RC_ALWAYS_INLINE void rc_make_consistent(const RateCoolParams &p,
                                              StiffCellWorkItem &st) noexcept {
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
  /* Enforce D/H ratio (D is 2/3 of HDI mass) and recompute charge-neutral electron de. */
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
ENZO_HD inline void rc_make_consistent_rate(const RateCoolParams &p,
                                            StiffCellWorkItem &st) noexcept {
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
  /* Normalize D species to fh * dtoh * (H + He + D) and rebuild charge-neutral electron de. */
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
                                                      Real photogamma_v, double edot_ext_v,
                                                      int iter_start, int iter_end) noexcept {
  if (!(p.dt > Real(0.0))) {
    return true;
  }
  bool converged = false;
  const Real dt2 = Real(0.5) * p.dt;
  for (int iter = iter_start; iter <= iter_end; ++iter) {
    st.iter = iter;
    const CoolStepOut cs = rc_eval_cool_multi_cell(
        tv, p, st.d, st.e, st.ge, ke_spec, st.de, st.HI, st.HII, st.HeI, st.HeII, st.HeIII, st.HM,
        st.H2I, st.H2II, st.HDI, st.metal, photogamma_v, edot_ext_v, st.tgasold, iter);
    st.tgasold = cs.tgas;

    double edot = cs.edot;
    if (cs.tgas <= p.temstart && edot < 0.0) {
      edot = static_cast<double>(p.tiny_val) * 1.0e-3;
    }
    if (enzo::abs(edot) < static_cast<double>(p.tiny_val)) {
      edot = static_cast<double>(p.tiny_val);
    }
    /* Cap substep at 10% thermal energy change and 0.5*p.dt; species stay fixed. */
    const Real energy = enzo::max(cs.p2d / (p.gamma - Real(1.0)), p.tiny_val);
    const Real dtit =
        enzo::min(static_cast<Real>(enzo::abs(rc_div_f64(0.1 * static_cast<double>(energy), edot))),
                  enzo::min(p.dt - st.ttot, dt2));
    if (p.dt - st.ttot <= p.tolerance * p.dt) {
      converged = true;
      break;
    }
    const Real de_step =
        static_cast<Real>(rc_div_f64(edot, static_cast<double>(st.d)) * static_cast<double>(dtit));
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
ENZO_HD inline bool rc_advance_solve_cool_cell(const RateCoolTableView &tv, const RateCoolParams &p,
                                               StiffCellWorkItem &st, Real ke_spec, Real edot_pe_v,
                                               int iter_start, int iter_end) noexcept {
  if (!(p.dt > Real(0.0))) {
    return true;
  }
  bool converged = false;
  const Real dt2 = Real(0.5) * p.dt;
  for (int iter = iter_start; iter <= iter_end; ++iter) {
    st.iter = iter;
    Real p2d = p.tiny_val;
    if (p.imethod == enzo::eos::kHydroMethodZeus) {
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

    /* Method 1: tabulated equilibrium cooling; method 3: Koyama analytic heating/cooling. */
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
                               h_val / enzo::phys::mh) *
                              static_cast<double>(p.koyama_scale));
      }
    }
    if (edot_pe_v > Real(0.0) && st.d > Real(0.0)) {
      edot += edot_pe_v / st.d;
    }

    /* Floor edot at temstart, cap substep at 10% of thermal energy change, update e/ge. */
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

/* Advance a single cell's rate-only primordial chemistry network at fixed temperature
   tgas_fixed [K] matching solve_rate.F. Passes StiffCellWorkItem by value/ref with no heap
   allocation so the same kernel runs on host CPU threads and GPU SIMT lanes.
   Governing ODEs: dn_i/dt = S_i - L_i * n_i integrated via linearly implicit Gauss-Seidel
   backward Euler (BDF): n_i^(n+1) = (S_i * dtit + n_i^n) / (1 + L_i * dtit), conserving
   charge neutrality on de after each substep.
   Steps:
     Step 1: Interpolate 6/9/12-species and 7-coefficient k13dd tables at tgas_fixed.
     Step 2: Apply UV self-shielding and X-ray secondary ionization rates (k24s..k26s).
     Step 3: Compute species derivatives and 10% fractional substep limit on de and HI.
     Step 4: Execute Gauss-Seidel BDF sweep for H/He/H2/de and deuterium species (DI/DII/HDI). */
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

  RateCached9Species rates{};
  rates.k1_v = rc_interp1d(tv.k1, r_idx, r_tdef);
  rates.k2_v = rc_interp1d(tv.k2, r_idx, r_tdef);
  rates.k3_v = rc_interp1d(tv.k3, r_idx, r_tdef);
  rates.k4_v = rc_interp1d(tv.k4, r_idx, r_tdef);
  rates.k5_v = rc_interp1d(tv.k5, r_idx, r_tdef);
  rates.k6_v = rc_interp1d(tv.k6, r_idx, r_tdef);

  /* Step 1: Pre-interpolate 9/12-species and 7-coeff k13dd tables at fixed temperature. */
  Real k13d1 = Real(0.0), k13d2 = Real(0.0), k13d3 = Real(0.0), k13d4 = Real(0.0),
       k13d5 = Real(1.0), k13d6 = Real(1.0), k13d7 = Real(1.0);
  if (p.ispecies > 1) {
    rates.k7_v = rc_interp1d(tv.k7, r_idx, r_tdef);
    rates.k8_v = rc_interp1d(tv.k8, r_idx, r_tdef);
    rates.k9_v = rc_interp1d(tv.k9, r_idx, r_tdef);
    rates.k10_v = rc_interp1d(tv.k10, r_idx, r_tdef);
    rates.k11_v = rc_interp1d(tv.k11, r_idx, r_tdef);
    rates.k12_v = rc_interp1d(tv.k12, r_idx, r_tdef);
    rates.k13_v = rc_interp1d(tv.k13, r_idx, r_tdef);
    rates.k14_v = rc_interp1d(tv.k14, r_idx, r_tdef);
    rates.k15_v = rc_interp1d(tv.k15, r_idx, r_tdef);
    rates.k16_v = rc_interp1d(tv.k16, r_idx, r_tdef);
    rates.k17_v = rc_interp1d(tv.k17, r_idx, r_tdef);
    rates.k18_v = rc_interp1d(tv.k18, r_idx, r_tdef);
    rates.k19_v = rc_interp1d(tv.k19, r_idx, r_tdef);
    rates.k22_v = rc_interp1d(tv.k22, r_idx, r_tdef);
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
  /* Cache 12-species deuterium reaction rates (k50..k56) at the same fixed temperature. */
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

  /* Step 2: Attenuate UV photo-rates by local shielding and add secondary ionization. */
  const Real k31_base = (p.iradtrans == 1) ? (p.k31 + kdissH2I_v) : p.k31;
  const PhotoRateEval pr =
      rc_eval_photo_rates<false>(p, st.d, st.HI, st.HII, st.HeI, st.HeII, st.H2I, tgas_fixed,
                                 k31_base, p.tiny_val, false, false);
  const Real k24s = pr.k24s;
  const Real k25s = pr.k25s;
  const Real k26s = pr.k26s;
  const Real k31s = pr.k31s;
  const Real rt_kphHI = (p.iradtrans == 1) ? kphHI_v : Real(0.0);
  const Real rt_kphHeI = (p.iradtrans == 1 && p.irt_honly == 0) ? kphHeI_v : Real(0.0);
  const Real rt_kphHeII = (p.iradtrans == 1 && p.irt_honly == 0) ? kphHeII_v : Real(0.0);

  for (int iter = iter_start; iter <= iter_end; ++iter) {
    st.iter = iter;
    /* solve_rate.F unconditionally enables USE_DENSITY_DEPENDENT_H2_DISSOCIATION_RATE */
    if (p.ispecies > 1 && tv.k13dd != nullptr) {
      rates.k13_v = rc_eval_k13dd_value(k13d1, k13d2, k13d3, k13d4, k13d5, k13d6, k13d7, tgas_fixed,
                                        st.HI, p.dom, p.tiny_val);
    }
    Real dedot = Real(0.0);
    Real HIdot = Real(0.0);
    if (p.ispecies == 1) {
      dedot = rates.k1_v * st.HI * st.de + Real(0.25) * rates.k3_v * st.HeI * st.de +
              Real(0.25) * rates.k5_v * st.HeII * st.de - rates.k2_v * st.HII * st.de -
              Real(0.25) * rates.k4_v * st.HeII * st.de -
              Real(0.25) * rates.k6_v * st.HeIII * st.de +
              (k24s * st.HI + Real(0.25) * k25s * st.HeII + Real(0.25) * k26s * st.HeI);
      HIdot = -rates.k1_v * st.HI * st.de + rates.k2_v * st.HII * st.de - k24s * st.HI;
    } else {
      rc_eval_9sp_derivs(rates, st, k24s, k25s, k26s, k31s, false, HIdot, dedot);
    }
    HIdot -= rt_kphHI * st.HI;
    dedot += rt_kphHI * st.HI + Real(0.25) * rt_kphHeI * st.HeI + Real(0.25) * rt_kphHeII * st.HeII;

    /* Step 3: Limit substep to 10% change in de/HI; ignore stiff k1/k2 cancellation. */
    if (enzo::abs(dedot) < p.tiny_val) {
      dedot = p.tiny_val;
    }
    if (enzo::abs(HIdot) < p.tiny_val) {
      HIdot = p.tiny_val;
    }
    if (enzo::min(enzo::abs(rates.k1_v * st.de * st.HI), enzo::abs(rates.k2_v * st.HII * st.de)) /
            enzo::max(enzo::abs(dedot), enzo::abs(HIdot)) >
        Real(1.0e6)) {
      dedot = p.tiny_val;
      HIdot = p.tiny_val;
    }
    const Real dtit = enzo::min(
        enzo::min(enzo::abs(Real(0.1) * st.de / dedot), enzo::abs(Real(0.1) * st.HI / HIdot)),
        enzo::min(p.dt - st.ttot, Real(0.5) * p.dt));
    st.dtit = dtit;

    /* Step 4: Linearly implicit Gauss-Seidel BDF sweep for 6/9/12-species at fixed T. */
    Real HIp = st.HI, HIIp = st.HII, dep = st.de;
    if (p.ispecies == 1) {
      const Real sc_hi = rates.k2_v * st.HII * st.de;
      const Real ac_hi = rates.k1_v * st.de + k24s + rt_kphHI;
      HIp = (sc_hi * dtit + st.HI) / (Real(1.0) + ac_hi * dtit);
      const Real sc_hii = rates.k1_v * HIp * st.de + k24s * HIp + rt_kphHI * HIp;
      HIIp = (sc_hii * dtit + st.HII) / (Real(1.0) + rates.k2_v * st.de * dtit);
      const Real sc_e = k24s * st.HI + Real(0.25) * k25s * st.HeII + Real(0.25) * k26s * st.HeI +
                        rt_kphHI * st.HI + Real(0.25) * rt_kphHeI * st.HeI +
                        Real(0.25) * rt_kphHeII * st.HeII;
      const Real ac_e = -(rates.k1_v * st.HI - rates.k2_v * st.HII +
                          Real(0.25) * rates.k3_v * st.HeI - Real(0.25) * rates.k6_v * st.HeIII +
                          Real(0.25) * rates.k5_v * st.HeII - Real(0.25) * rates.k4_v * st.HeII);
      dep = (sc_e * dtit + st.de) / (Real(1.0) + ac_e * dtit);
    }

    Real HeIp = st.HeI, HeIIp = st.HeII, HeIIIp = st.HeIII;
    rc_step_he_bdf(rates, st, dtit, k25s, k26s, rt_kphHeI, rt_kphHeII, HeIp, HeIIp, HeIIIp);

    Real HMp = st.HM, H2Ip = st.H2I, H2IIp = st.H2II;
    if (p.ispecies > 1) {
      rc_step_9sp_bdf(rates, p, st, dtit, k24s, k25s, k26s, k31s, rt_kphHI, rt_kphHeI, rt_kphHeII,
                      Real(0.0), HeIp, HeIIp, HeIIIp, HIp, HIIp, dep, H2Ip, HMp, H2IIp);
    }

    /* Linearly implicit BDF step for deuterium trio (DI, DII, HDI) using lagged H/H2/HM. */
    Real DIp = st.DI, DIIp = st.DII, HDIp = st.HDI;
    if (p.ispecies > 2) {
      const Real sc_di = rates.k2_v * st.DII * st.de + k51 * st.DII * st.HI +
                         (Real(2.0) / Real(3.0)) * k55 * st.HDI * st.HI;
      const Real ac_di = rates.k1_v * st.de + k50 * st.HII + Real(0.5) * k54 * st.H2I +
                         k56 * st.HM + k24s + rt_kphHI;
      DIp = (sc_di * dtit + st.DI) / (Real(1.0) + ac_di * dtit);
      const Real sc_dii = rates.k1_v * st.DI * st.de + k50 * st.HII * st.DI +
                          (Real(2.0) / Real(3.0)) * k53 * st.HII * st.HDI + k24s * st.DI +
                          rt_kphHI * st.DI;
      const Real ac_dii = rates.k2_v * st.de + k51 * st.HI + Real(0.5) * k52 * st.H2I;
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
    st.HeIII = enzo::max(HeIIIp, Real(1.0e-25)); /* matches solve_rate.F:808 */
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
    st.de = st.HII + Real(0.25) * st.HeII + Real(0.5) * st.HeIII;
    if (p.ispecies > 1) {
      st.de = st.de - st.HM + Real(0.5) * st.H2II;
    }

    st.ttot = enzo::min(st.ttot + dtit, p.dt);
    if (p.dt - st.ttot <= p.tolerance * p.dt) {
      converged = true;
      break;
    }
  }

  return converged;
}

// SIMT warp-max ODE substep accumulators: delegate to shared device primitives.
ENZO_HD inline void rc_accumulate_tile_warp_max_iters(std::uint32_t *d_warp_substeps,
                                                      std::int32_t li,
                                                      std::uint32_t lane_iters) noexcept {
  enzo::device::warp_accumulate_segmented_max_u32(d_warp_substeps, li, lane_iters);
}

ENZO_HD inline void rc_accumulate_stiff_warp_max_iters(std::uint32_t *d_warp_substeps,
                                                       std::int32_t li,
                                                       std::uint32_t extra_iters) noexcept {
  enzo::device::warp_accumulate_argmax_u32(d_warp_substeps, li, extra_iters);
}

// Batched stiff-cell work item pairing batch index with saved cell state.
struct StiffBatchWorkItem {
  std::int32_t item_idx;
  StiffCellWorkItem st;
};

ENZO_HD inline Real rc_load_field(const Real *bslab, std::size_t fstride, int fidx,
                                  std::size_t cell) noexcept {
  return (fidx >= 0) ? bslab[static_cast<std::size_t>(fidx) * fstride + cell] : Real(0.0);
}

ENZO_HD inline Real rc_compute_ke_spec(const Real *bslab, std::size_t fstride,
                                       const RateCoolFieldIdx &fidx, int rank,
                                       std::size_t cell) noexcept {
  const Real vx = rc_load_field(bslab, fstride, fidx.vel1, cell);
  Real v2 = vx * vx;
  if (rank > 1 && fidx.vel2 >= 0) {
    const Real vy = rc_load_field(bslab, fstride, fidx.vel2, cell);
    v2 += vy * vy;
  }
  if (rank > 2 && fidx.vel3 >= 0) {
    const Real vz = rc_load_field(bslab, fstride, fidx.vel3, cell);
    v2 += vz * vz;
  }
  return Real(0.5) * v2;
}

ENZO_HD inline Real rc_compute_mag_spec(const Real *bslab, std::size_t fstride,
                                        const RateCoolFieldIdx &fidx, int use_mhd, Real d_raw,
                                        std::size_t cell) noexcept {
  if (use_mhd == 0 || fidx.b1 < 0 || fidx.b2 < 0 || fidx.b3 < 0 || !(d_raw > Real(0.0))) {
    return Real(0.0);
  }
  const Real bx = bslab[static_cast<std::size_t>(fidx.b1) * fstride + cell];
  const Real by = bslab[static_cast<std::size_t>(fidx.b2) * fstride + cell];
  const Real bz = bslab[static_cast<std::size_t>(fidx.b3) * fstride + cell];
  return Real(0.5) * (bx * bx + by * by + bz * bz) / d_raw;
}

ENZO_HD inline void rc_load_cell_state(const Real *bslab, std::size_t fstride,
                                       const RateCoolFieldIdx &fidx, const RateCoolParams &p,
                                       std::size_t cell, int ix, int iy, int iz, bool apply_ceiling,
                                       StiffCellWorkItem &st) noexcept {
  st = StiffCellWorkItem{};
  st.cell = cell;
  st.ix = ix;
  st.iy = iy;
  st.iz = iz;
  const Real d_raw = bslab[static_cast<std::size_t>(fidx.dens) * fstride + cell];
  st.d = d_raw * p.inv_a3;
  const Real mag_e = rc_compute_mag_spec(bslab, fstride, fidx, p.use_mhd, d_raw, cell);
  st.e = (fidx.te >= 0) ? (bslab[static_cast<std::size_t>(fidx.te) * fstride + cell] - mag_e)
                        : Real(0.0);
  st.ge = (p.idual == 1 && fidx.ge >= 0) ? bslab[static_cast<std::size_t>(fidx.ge) * fstride + cell]
                                         : Real(0.0);
  if (p.imetal == 1) {
    Real m_raw = Real(0.0);
    if (fidx.metal >= 0) {
      m_raw += bslab[static_cast<std::size_t>(fidx.metal) * fstride + cell];
    }
    if (fidx.sn_colour >= 0) {
      m_raw += bslab[static_cast<std::size_t>(fidx.sn_colour) * fstride + cell];
    }
    st.metal = m_raw * p.inv_a3;
    if (apply_ceiling) {
      st.metal = enzo::min(enzo::max(st.metal, p.tiny_val), Real(0.9) * st.d);
    }
  }
  if (p.ispecies >= 1) {
    st.de = rc_load_field(bslab, fstride, fidx.de, cell) * p.inv_a3;
    st.HI = rc_load_field(bslab, fstride, fidx.hi, cell) * p.inv_a3;
    st.HII = rc_load_field(bslab, fstride, fidx.hii, cell) * p.inv_a3;
    st.HeI = rc_load_field(bslab, fstride, fidx.hei, cell) * p.inv_a3;
    st.HeII = rc_load_field(bslab, fstride, fidx.heii, cell) * p.inv_a3;
    st.HeIII = rc_load_field(bslab, fstride, fidx.heiii, cell) * p.inv_a3;
    if (apply_ceiling) {
      st.de = enzo::max(st.de, p.tiny_val);
      st.HI = enzo::max(st.HI, p.tiny_val);
      st.HII = enzo::max(st.HII, p.tiny_val);
      st.HeI = enzo::max(st.HeI, p.tiny_val);
      st.HeII = enzo::max(st.HeII, p.tiny_val);
      st.HeIII = enzo::max(st.HeIII, Real(1.0e-5) * p.tiny_val);
    }
  }
  if (p.ispecies > 1) {
    st.HM = rc_load_field(bslab, fstride, fidx.hm, cell) * p.inv_a3;
    st.H2I = rc_load_field(bslab, fstride, fidx.h2i, cell) * p.inv_a3;
    st.H2II = rc_load_field(bslab, fstride, fidx.h2ii, cell) * p.inv_a3;
    if (apply_ceiling) {
      st.HM = enzo::max(st.HM, p.tiny_val);
      st.H2I = enzo::max(st.H2I, p.tiny_val);
      st.H2II = enzo::max(st.H2II, p.tiny_val);
    }
  }
  if (p.ispecies > 2) {
    st.DI = rc_load_field(bslab, fstride, fidx.di, cell) * p.inv_a3;
    st.DII = rc_load_field(bslab, fstride, fidx.dii, cell) * p.inv_a3;
    st.HDI = rc_load_field(bslab, fstride, fidx.hdi, cell) * p.inv_a3;
    if (apply_ceiling) {
      st.DI = enzo::max(st.DI, p.tiny_val);
      st.DII = enzo::max(st.DII, p.tiny_val);
      st.HDI = enzo::max(st.HDI, p.tiny_val);
    }
  }
}

ENZO_HD inline void rc_store_species_fields(Real *bslab, std::size_t fstride,
                                            const RateCoolFieldIdx &fidx, const RateCoolParams &p,
                                            const StiffCellWorkItem &st,
                                            bool scale_by_a3) noexcept {
  const std::size_t cell = st.cell;
  const Real s = scale_by_a3 ? p.a3 : Real(1.0);
  bslab[static_cast<std::size_t>(fidx.de) * fstride + cell] = scale_by_a3 ? (st.de * s) : st.de;
  bslab[static_cast<std::size_t>(fidx.hi) * fstride + cell] = scale_by_a3 ? (st.HI * s) : st.HI;
  bslab[static_cast<std::size_t>(fidx.hii) * fstride + cell] = scale_by_a3 ? (st.HII * s) : st.HII;
  bslab[static_cast<std::size_t>(fidx.hei) * fstride + cell] = scale_by_a3 ? (st.HeI * s) : st.HeI;
  bslab[static_cast<std::size_t>(fidx.heii) * fstride + cell] =
      scale_by_a3 ? (st.HeII * s) : st.HeII;
  bslab[static_cast<std::size_t>(fidx.heiii) * fstride + cell] =
      scale_by_a3 ? (st.HeIII * s) : st.HeIII;
  if (p.ispecies > 1) {
    bslab[static_cast<std::size_t>(fidx.hm) * fstride + cell] = scale_by_a3 ? (st.HM * s) : st.HM;
    bslab[static_cast<std::size_t>(fidx.h2i) * fstride + cell] =
        scale_by_a3 ? (st.H2I * s) : st.H2I;
    bslab[static_cast<std::size_t>(fidx.h2ii) * fstride + cell] =
        scale_by_a3 ? (st.H2II * s) : st.H2II;
  }
  if (p.ispecies > 2) {
    bslab[static_cast<std::size_t>(fidx.di) * fstride + cell] = scale_by_a3 ? (st.DI * s) : st.DI;
    bslab[static_cast<std::size_t>(fidx.dii) * fstride + cell] =
        scale_by_a3 ? (st.DII * s) : st.DII;
    bslab[static_cast<std::size_t>(fidx.hdi) * fstride + cell] =
        scale_by_a3 ? (st.HDI * s) : st.HDI;
  }
}

ENZO_HD inline void rc_store_energy_only(Real *bslab, std::size_t fstride,
                                         const RateCoolFieldIdx &fidx, const RateCoolParams &p,
                                         const StiffCellWorkItem &st) noexcept {
  const std::size_t cell = st.cell;
  const Real d_raw = bslab[static_cast<std::size_t>(fidx.dens) * fstride + cell];
  const Real mag_e = rc_compute_mag_spec(bslab, fstride, fidx, p.use_mhd, d_raw, cell);
  if (p.use_mhd != 0 && p.idual == 1) {
    const Real ke_spec = rc_compute_ke_spec(bslab, fstride, fidx, p.rank, cell);
    bslab[static_cast<std::size_t>(fidx.te) * fstride + cell] = st.ge + ke_spec + mag_e;
  } else {
    bslab[static_cast<std::size_t>(fidx.te) * fstride + cell] = st.e + mag_e;
  }
  if (p.idual == 1 && fidx.ge >= 0) {
    bslab[static_cast<std::size_t>(fidx.ge) * fstride + cell] = st.ge;
  }
}

ENZO_HD inline void rc_store_rate_cool_state(Real *bslab, std::size_t fstride,
                                             const RateCoolFieldIdx &fidx, const RateCoolParams &p,
                                             const StiffCellWorkItem &st) noexcept {
  rc_store_energy_only(bslab, fstride, fidx, p, st);
  rc_store_species_fields(bslab, fstride, fidx, p, st, true);
}

ENZO_HD inline void rc_store_species_only(Real *bslab, std::size_t fstride,
                                          const RateCoolFieldIdx &fidx, const RateCoolParams &p,
                                          const StiffCellWorkItem &st) noexcept {
  rc_store_species_fields(bslab, fstride, fidx, p, st, false);
}

ENZO_HD inline std::size_t rc_active_dims(const RateCoolParams &p, int &ax, int &ay,
                                          int &az) noexcept {
  ax = p.end[0] - p.start[0] + 1;
  ay = p.end[1] - p.start[1] + 1;
  az = p.end[2] - p.start[2] + 1;
  if (ax <= 0 || ay <= 0 || az <= 0) {
    return 0;
  }
  return static_cast<std::size_t>(ax) * static_cast<std::size_t>(ay) * static_cast<std::size_t>(az);
}

ENZO_HD inline std::size_t rc_active_cell_coords(std::size_t aidx, const RateCoolParams &p, int ax,
                                                 int ay, int &ix, int &iy, int &iz) noexcept {
  if (aidx <= 0xFFFFFFFFu) {
    const std::uint32_t u = static_cast<std::uint32_t>(aidx);
    const std::uint32_t uax = static_cast<std::uint32_t>(ax);
    const std::uint32_t uay = static_cast<std::uint32_t>(ay);
    const std::uint32_t rem_y = u / uax;
    ix = p.start[0] + static_cast<int>(u - rem_y * uax);
    const std::uint32_t uiz = rem_y / uay;
    iy = p.start[1] + static_cast<int>(rem_y - uiz * uay);
    iz = p.start[2] + static_cast<int>(uiz);
  } else {
    const std::size_t uax = static_cast<std::size_t>(ax);
    const std::size_t uay = static_cast<std::size_t>(ay);
    const std::size_t rem_y = aidx / uax;
    ix = p.start[0] + static_cast<int>(aidx - rem_y * uax);
    const std::size_t uiz = rem_y / uay;
    iy = p.start[1] + static_cast<int>(rem_y - uiz * uay);
    iz = p.start[2] + static_cast<int>(uiz);
  }
  return (static_cast<std::size_t>(iz) * static_cast<std::size_t>(p.dims[1]) +
          static_cast<std::size_t>(iy)) *
             static_cast<std::size_t>(p.dims[0]) +
         static_cast<std::size_t>(ix);
}

struct RcCellRTInput {
  Real kphHI = Real(0.0);
  Real kphHeI = Real(0.0);
  Real kphHeII = Real(0.0);
  Real kdissH2I = Real(0.0);
  Real photogamma_hi = Real(0.0);
  double edot_he = 0.0;
  bool skip = false;
};

ENZO_HD inline double rc_load_pe_edot(const Real *bslab, std::size_t fstride,
                                      const RateCoolFieldIdx &fidx, const RateCoolParams &p,
                                      std::size_t cell) noexcept {
  if (fidx.pe_heating < 0 || (p.dust_params.enabled != 0 && p.dust_params.couple_pe_heat != 0)) {
    return 0.0;
  }
  const Real pe_raw = rc_load_field(bslab, fstride, fidx.pe_heating, cell);
  return (pe_raw > Real(0.0)) ? (static_cast<double>(pe_raw) * static_cast<double>(p.inv_a3)) : 0.0;
}

// Evaluates cell gas temperature [K] and proper H nucleon density n_H [cm^-3] matching
// rc_eval_cool_multi_cell conventions (including H2 gamma_eff and depleted metal mu).
ENZO_HD inline void rc_compute_cell_temp_nh(const RateCoolParams &p, const StiffCellWorkItem &st,
                                            Real ke_spec, Real dust_d_to_g, Real &tgas_out,
                                            Real &nh_out) noexcept {
  if (!(st.d > Real(0.0))) {
    tgas_out = p.temstart;
    nh_out = Real(0.0);
    return;
  }
  const Real p2d = rc_compute_gas_pressure(p, st.d, st.e, st.ge, ke_spec);
  const Real metal_cool = (p.dust_params.enabled != 0 && p.dust_params.couple_depletion != 0)
                              ? enzo::max(Real(0.0), st.metal - st.d * dust_d_to_g)
                              : st.metal;
  Real n_tot = Real(0.25) * (st.HeI + st.HeII + st.HeIII) + st.HI + st.HII + st.de;
  Real rhoH = st.HI + st.HII;
  if (p.ispecies > 1) {
    n_tot += st.HM + Real(0.5) * (st.H2I + st.H2II);
    rhoH += st.H2I + st.H2II;
  }
  if (p.imetal == 1) {
    n_tot += metal_cool / Real(16.0);
  }
  Real tgas = (n_tot > Real(0.0)) ? enzo::max(p2d * p.utem / n_tot, p.temstart) : p.temstart;
  if (p.ispecies > 1) {
    const Real nH2 = Real(0.5) * (st.H2I + st.H2II);
    const Real nother = Real(0.25) * (st.HeI + st.HeII + st.HeIII) + st.HI + st.HII + st.de;
    const Real gamma2 = enzo::eos::compute_h2_gamma_eff(tgas, nother, nH2, p.gamma);
    const Real gm1 = p.gamma - Real(1.0);
    if (enzo::abs(gm1) > Real(10.0) * enzo::real_epsilon) {
      tgas = tgas * (gamma2 - Real(1.0)) / gm1;
    }
  }
  tgas_out = tgas;
  nh_out = rhoH * p.dom;
}

// Evaluates the local Habing FUV intensity G0 [1.6e-3 erg cm^-2 s^-1] for cell from bslab.
// Converts code FUVRate via FP64 fuv_flux_to_g0 and applies optically thin proper-cell dust
// attenuation exp(-Q_abs,FUV * (n_d*sigma_d) * dx_proper_cgs) when dust_ot_fuv_shield != 0;
// falls back to p.dust_g0_bg when FUVRate is absent. Device/host callable; pure read.
ENZO_HD inline Real rc_compute_dust_g0_cell(const Real *bslab, std::size_t fstride,
                                            const RateCoolFieldIdx &fidx, const RateCoolParams &p,
                                            std::size_t cell, Real dust_nd_sigma_d) noexcept {
  if (fidx.fuv_rate >= 0) {
    Real g0 =
        static_cast<Real>(static_cast<double>(enzo::max(
                              Real(0.0), rc_load_field(bslab, fstride, fidx.fuv_rate, cell))) *
                          p.fuv_flux_to_g0);
    if (p.dust_ot_fuv_shield != 0 && dust_nd_sigma_d > Real(0.0) && p.dx_proper_cgs > Real(0.0)) {
      g0 *= enzo::dust::SafeExpDust(-static_cast<Real>(enzo::dust::kQAbsFUV) * dust_nd_sigma_d *
                                    p.dx_proper_cgs);
    }
    return g0;
  }
  return p.dust_g0_bg;
}

// Evaluates live dust cross-section per volume out_nd_sigma_d [cm^-1] and total dust-to-gas mass
// ratio out_d_to_g from the 6 coupled dust fields in bslab (stride fstride) at cell without
// advancing dust kinetics. Outputs zero when CoupledDust is disabled or any dust field is absent.
// Device/host callable; pure read.
ENZO_HD inline void rc_eval_dust_diagnostics_cell(const Real *bslab, std::size_t fstride,
                                                  const RateCoolFieldIdx &fidx,
                                                  const RateCoolParams &p, std::size_t cell,
                                                  Real &out_nd_sigma_d, Real &out_d_to_g) noexcept {
  out_nd_sigma_d = Real(0.0);
  out_d_to_g = Real(0.0);
  if (p.dust_params.enabled == 0 || fidx.dust_c_s < 0 || fidx.dust_c_l < 0 ||
      fidx.dust_mgsil_s < 0 || fidx.dust_mgsil_l < 0 || fidx.dust_fesil_s < 0 ||
      fidx.dust_fesil_l < 0) {
    return;
  }
  const Real d_raw = rc_load_field(bslab, fstride, fidx.dens, cell);
  if (!(d_raw > Real(0.0))) {
    return;
  }
  const Real d_c_s = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_c_s, cell));
  const Real d_c_l = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_c_l, cell));
  const Real d_mg_s = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_mgsil_s, cell));
  const Real d_mg_l = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_mgsil_l, cell));
  const Real d_fe_s = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_fesil_s, cell));
  const Real d_fe_l = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_fesil_l, cell));
  Real m_raw = Real(0.0);
  if (fidx.metal >= 0) {
    m_raw += rc_load_field(bslab, fstride, fidx.metal, cell);
  }
  if (fidx.sn_colour >= 0) {
    m_raw += rc_load_field(bslab, fstride, fidx.sn_colour, cell);
  }
  const Real z_tot = enzo::max(Real(0.0), m_raw) / d_raw;
  const enzo::dust::DustDiagnostics diag = enzo::dust::ComputeDustDiagnostics(
      d_c_s, d_c_l, d_mg_s, d_mg_l, d_fe_s, d_fe_l, z_tot, d_raw, p.dens_units_cgs, p.dust_derived);
  out_nd_sigma_d = diag.n_d_sigma_d;
  out_d_to_g = diag.d_to_g;
}

// Advances the 6 coupled dust species and gas-phase C/O/Mg/(Si)/Fe densities in bslab (stride
// fstride) at st.cell over half-step dt_half_phys [s] via enzo::dust::StepCell, then returns
// post-step out_nd_sigma_d [cm^-1] and out_d_to_g. Uses implicit-Si budget from Metallicity +
// SNColour minus tracked gas metals and dust when Si_Density is absent. Device/host callable;
// mutates dust and element slots in-place at st.cell only.
ENZO_HD inline void rc_step_coupled_dust_cell(Real *bslab, std::size_t fstride,
                                              const RateCoolFieldIdx &fidx, const RateCoolParams &p,
                                              const StiffCellWorkItem &st, Real ke_spec,
                                              Real dt_half_phys, Real &out_nd_sigma_d,
                                              Real &out_d_to_g) noexcept {
  out_nd_sigma_d = Real(0.0);
  out_d_to_g = Real(0.0);
  if (p.dust_params.enabled == 0 || fidx.dust_c_s < 0 || fidx.dust_c_l < 0 ||
      fidx.dust_mgsil_s < 0 || fidx.dust_mgsil_l < 0 || fidx.dust_fesil_s < 0 ||
      fidx.dust_fesil_l < 0) {
    return;
  }
  const std::size_t cell = st.cell;
  const Real d_raw = rc_load_field(bslab, fstride, fidx.dens, cell);
  if (!(d_raw > Real(0.0))) {
    return;
  }
  Real d_c_s = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_c_s, cell));
  Real d_c_l = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_c_l, cell));
  Real d_mg_s = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_mgsil_s, cell));
  Real d_mg_l = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_mgsil_l, cell));
  Real d_fe_s = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_fesil_s, cell));
  Real d_fe_l = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_fesil_l, cell));

  Real m_raw = Real(0.0);
  if (fidx.metal >= 0) {
    m_raw += rc_load_field(bslab, fstride, fidx.metal, cell);
  }
  if (fidx.sn_colour >= 0) {
    m_raw += rc_load_field(bslab, fstride, fidx.sn_colour, cell);
  }
  const Real d_tot_pre = d_c_s + d_c_l + d_mg_s + d_mg_l + d_fe_s + d_fe_l;
  const Real pre_d_to_g = d_tot_pre / d_raw;

  if (dt_half_phys > Real(0.0) && fidx.elem_c >= 0 && fidx.elem_o >= 0 && fidx.elem_mg >= 0 &&
      fidx.elem_fe >= 0) {
    Real tgas = p.temstart;
    Real nh = Real(0.0);
    rc_compute_cell_temp_nh(p, st, ke_spec, pre_d_to_g, tgas, nh);

    Real rho_c = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.elem_c, cell));
    Real rho_o = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.elem_o, cell));
    Real rho_mg = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.elem_mg, cell));
    Real rho_fe = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.elem_fe, cell));
    const bool explicit_si = (fidx.elem_si >= 0);
    Real rho_si = explicit_si
                      ? enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.elem_si, cell))
                      : Real(0.0);
    Real rho_si_implicit = Real(0.0);
    if (!explicit_si) {
      Real sum_gas = rho_c + rho_o + rho_mg + rho_fe;
      for (int em = 0; em < fidx.extra_metal_count; ++em) {
        sum_gas +=
            enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.extra_metal_idx[em], cell));
      }
      rho_si_implicit = enzo::max(Real(0.0), m_raw - sum_gas - d_tot_pre);
    }

    enzo::dust::StepCell(d_raw, nh, tgas, dt_half_phys, p.dust_params, p.dust_derived, d_c_s, d_c_l,
                         d_mg_s, d_mg_l, d_fe_s, d_fe_l, rho_c, rho_o, rho_mg, rho_si, rho_fe,
                         explicit_si, rho_si_implicit);

    bslab[static_cast<std::size_t>(fidx.dust_c_s) * fstride + cell] = d_c_s;
    bslab[static_cast<std::size_t>(fidx.dust_c_l) * fstride + cell] = d_c_l;
    bslab[static_cast<std::size_t>(fidx.dust_mgsil_s) * fstride + cell] = d_mg_s;
    bslab[static_cast<std::size_t>(fidx.dust_mgsil_l) * fstride + cell] = d_mg_l;
    bslab[static_cast<std::size_t>(fidx.dust_fesil_s) * fstride + cell] = d_fe_s;
    bslab[static_cast<std::size_t>(fidx.dust_fesil_l) * fstride + cell] = d_fe_l;
    bslab[static_cast<std::size_t>(fidx.elem_c) * fstride + cell] = rho_c;
    bslab[static_cast<std::size_t>(fidx.elem_o) * fstride + cell] = rho_o;
    bslab[static_cast<std::size_t>(fidx.elem_mg) * fstride + cell] = rho_mg;
    bslab[static_cast<std::size_t>(fidx.elem_fe) * fstride + cell] = rho_fe;
    if (explicit_si) {
      bslab[static_cast<std::size_t>(fidx.elem_si) * fstride + cell] = rho_si;
    }
  }

  const Real z_tot = enzo::max(Real(0.0), m_raw) / d_raw;
  const enzo::dust::DustDiagnostics diag = enzo::dust::ComputeDustDiagnostics(
      d_c_s, d_c_l, d_mg_s, d_mg_l, d_fe_s, d_fe_l, z_tot, d_raw, p.dens_units_cgs, p.dust_derived);
  out_nd_sigma_d = diag.n_d_sigma_d;
  out_d_to_g = diag.d_to_g;
}

ENZO_HD inline RcCellRTInput rc_load_rt_rates(const Real *bslab, std::size_t fstride,
                                              const RateCoolFieldIdx &fidx, const RateCoolParams &p,
                                              std::size_t cell, bool with_heating) noexcept {
  RcCellRTInput rt{};
  if (p.iradtrans != 1) {
    if (p.ispecies > 1 && fidx.kdissH2I >= 0) {
      rt.kdissH2I = rc_load_field(bslab, fstride, fidx.kdissH2I, cell);
    }
    if (with_heating) {
      rt.edot_he = rc_load_pe_edot(bslab, fstride, fidx, p, cell);
    }
    return rt;
  }
  rt.kphHI = (fidx.kphHI >= 0) ? rc_load_field(bslab, fstride, fidx.kphHI, cell) : Real(0.0);
  if (with_heating && p.iradcoupled == 1) {
    if ((p.iradstep == 1 && !(rt.kphHI > Real(0.0))) ||
        (p.iradstep == 0 && (rt.kphHI > Real(0.0)))) {
      rt.skip = true;
      return rt;
    }
  }
  if (p.irt_honly == 0) {
    rt.kphHeI = (fidx.kphHeI >= 0) ? rc_load_field(bslab, fstride, fidx.kphHeI, cell) : Real(0.0);
    rt.kphHeII =
        (fidx.kphHeII >= 0) ? rc_load_field(bslab, fstride, fidx.kphHeII, cell) : Real(0.0);
  }
  if (p.ispecies > 1 && fidx.kdissH2I >= 0) {
    rt.kdissH2I = rc_load_field(bslab, fstride, fidx.kdissH2I, cell);
  }
  if (with_heating) {
    if (p.ipiht != 0) {
      const Real photogamma_raw =
          (fidx.photogamma >= 0) ? rc_load_field(bslab, fstride, fidx.photogamma, cell) : Real(0.0);
      const Real hi_0 =
          (p.ispecies >= 1) ? (rc_load_field(bslab, fstride, fidx.hi, cell) * p.inv_a3) : Real(0.0);
      const Real hei_0 = (p.irt_honly == 0 && p.ispecies >= 1)
                             ? (rc_load_field(bslab, fstride, fidx.hei, cell) * p.inv_a3)
                             : Real(0.0);
      const Real heii_0 = (p.irt_honly == 0 && p.ispecies >= 1)
                              ? (rc_load_field(bslab, fstride, fidx.heii, cell) * p.inv_a3)
                              : Real(0.0);
      const RTPhotoHeatSplit split = rc_split_rt_photoheating(p, photogamma_raw, hi_0, rt.kphHI,
                                                              hei_0, rt.kphHeI, heii_0, rt.kphHeII);
      rt.photogamma_hi = split.photogamma_hi;
      rt.edot_he = split.edot_he;
    }
    rt.edot_he += rc_load_pe_edot(bslab, fstride, fidx, p, cell);
  }
  return rt;
}

ENZO_HD inline void rc_finalize_solve_rate_cell(Real *bslab, std::size_t fstride,
                                                const RateCoolFieldIdx &fidx,
                                                const RateCoolParams &p,
                                                StiffCellWorkItem &st) noexcept {
  st.de *= p.a3;
  st.HI *= p.a3;
  st.HII *= p.a3;
  st.HeI *= p.a3;
  st.HeII *= p.a3;
  st.HeIII *= p.a3;
  if (p.ispecies > 1) {
    st.HM *= p.a3;
    st.H2I *= p.a3;
    st.H2II *= p.a3;
  }
  if (p.ispecies > 2) {
    st.DI *= p.a3;
    st.DII *= p.a3;
    st.HDI *= p.a3;
  }
  rc_make_consistent_rate(p, st);
  rc_store_species_only(bslab, fstride, fidx, p, st);
}

template <int kSpecCloudyRank = 0>
#if defined(ENZO_OMP_OFFLOAD) || defined(__CUDACC__) || defined(__HIP__) || \
    defined(__OPENCL_VERSION__) || defined(__OPENCL_CPP_VERSION__)
ENZO_RC_ALWAYS_INLINE
#else
ENZO_NOINLINE
#endif
    bool rc_run_rate_cool_cell(const RateCoolTableView &tv, const RateCoolParams &p,
                               const RateCoolFieldIdx &fidx, Real *bslab, std::size_t fstride,
                               StiffCellWorkItem &st, bool load_initial, int iter_start,
                               int iter_end, const CloudyGridCache *gc = nullptr,
                               bool store_on_fail = true) noexcept {
  static_assert(kSpecCloudyRank == 0 || (kSpecCloudyRank >= 3 && kSpecCloudyRank <= 5),
                "kSpecCloudyRank must be 0 (general) or 3, 4, 5");
  constexpr bool kCloudy9Species = (kSpecCloudyRank != 0);
  const RcCellRTInput rt = rc_load_rt_rates(bslab, fstride, fidx, p, st.cell, true);
  if (rt.skip) {
    return true;
  }
  if (load_initial) {
    rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, true, st);
  }
  const Real ke_spec =
      kCloudy9Species ? Real(0.0) : rc_compute_ke_spec(bslab, fstride, fidx, p.rank, st.cell);
  if constexpr (!kCloudy9Species) {
    if (p.dust_params.enabled != 0 && load_initial) {
      rc_step_coupled_dust_cell(bslab, fstride, fidx, p, st, ke_spec,
                                Real(0.5) * p.dt * p.time_units_s, st.dust_nd_sigma_d,
                                st.dust_d_to_g);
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
  const bool conv = rc_advance_rate_cool_cell<kSpecCloudyRank>(
      tv, p, st, ke_spec, rt.kphHI, rt.kphHeI, rt.kphHeII, rt.kdissH2I, rt.photogamma_hi,
      rt.edot_he, divrho, iter_start, iter_end, gc, dust_g0_cell);
  if (conv || (store_on_fail && iter_end >= kMaxSubcycleIters)) {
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
  }
  return conv;
}

// Compact stiff cells after 4 subcycles in batched two-regime cooling so 31 converged warp
// lanes never stall waiting on 1 moderately stiff cell; unconverged cells resume bit-identically
// in compacted Regime 2.
inline constexpr int kBatchFastMaxIters = 4;

// Single-source Regime 1 cell-work wrapper shared between OpenMP offload batching
// (`RateCoolDeviceTables.C`) and offline GPU graph blobs (`EnzoGraphKernels_Cool_Impl.h`).
template <int kSpecCloudyRank>
ENZO_RC_ALWAYS_INLINE void rc_exec_r1_cell_item(
    const RateCoolTableView *d_tv, const RateCoolBatchItem *d_items, const CloudyGridCache *d_gc,
    bool gc_uniform, std::int32_t li, std::int32_t aidx_i32, StiffBatchWorkItem *d_queue,
    std::int32_t *d_stiff_cnt, std::uint32_t *d_wsub = nullptr) noexcept {
  const RateCoolBatchItem &it = d_items[li];
  const RateCoolParams &dp = it.params;
  const CloudyGridCache *gc_ptr = (d_gc != nullptr) ? (gc_uniform ? &d_gc[0] : &d_gc[li]) : nullptr;
  int ax = 0, ay = 0, az = 0;
  const std::size_t n_act = rc_active_dims(dp, ax, ay, az);
  std::uint32_t lane_iters = 0u;
  if (aidx_i32 >= 0 && static_cast<std::size_t>(aidx_i32) < n_act) {
    StiffCellWorkItem st{};
    st.cell =
        rc_active_cell_coords(static_cast<std::size_t>(aidx_i32), dp, ax, ay, st.ix, st.iy, st.iz);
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

// Single-source Regime 2 compacted stiff-cell work wrapper shared between OpenMP offload
// batching (`RateCoolDeviceTables.C`) and offline GPU graph blobs (`EnzoGraphKernels_Cool_Impl.h`).
template <int kSpecCloudyRank>
ENZO_RC_ALWAYS_INLINE void rc_exec_r2_stiff_cell_item(const RateCoolTableView *d_tv,
                                                      const RateCoolBatchItem *d_items,
                                                      const CloudyGridCache *d_gc, bool gc_uniform,
                                                      StiffBatchWorkItem *d_queue,
                                                      std::uint32_t *d_wsub, std::int32_t sidx,
                                                      std::int32_t n_stiff) noexcept {
  std::int32_t li = -1;
  std::uint32_t extra_iters = 0u;
  if (sidx < n_stiff) {
    li = d_queue[sidx].item_idx;
    const RateCoolBatchItem &it = d_items[li];
    const CloudyGridCache *gc_ptr =
        (d_gc != nullptr) ? (gc_uniform ? &d_gc[0] : &d_gc[li]) : nullptr;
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

ENZO_END_DECLARE_TARGET

}  // namespace enzo::cooling

#endif  // ENZO_RATE_COOL_KERNELS_H_
