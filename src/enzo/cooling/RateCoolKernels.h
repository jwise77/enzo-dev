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

#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"
#include "macros_and_parameters.h"
#include "phys_constants.h"
#include "typedefs.h"

namespace enzo::cooling {

ENZO_BEGIN_DECLARE_TARGET
constexpr Eint kFastMaxIters = 16;
constexpr Eint kMaxSubcycleIters = 10000;
ENZO_END_DECLARE_TARGET

struct RateCoolTableView {
  /* 6-species rates (nratec) */
  const Real *k1 = nullptr;
  const Real *k2 = nullptr;
  const Real *k3 = nullptr;
  const Real *k4 = nullptr;
  const Real *k5 = nullptr;
  const Real *k6 = nullptr;
  /* 9-species rates (nratec) */
  const Real *k7 = nullptr;
  const Real *k8 = nullptr;
  const Real *k9 = nullptr;
  const Real *k10 = nullptr;
  const Real *k11 = nullptr;
  const Real *k12 = nullptr;
  const Real *k13 = nullptr;
  const Real *k14 = nullptr;
  const Real *k15 = nullptr;
  const Real *k16 = nullptr;
  const Real *k17 = nullptr;
  const Real *k18 = nullptr;
  const Real *k19 = nullptr;
  const Real *k22 = nullptr;
  const Real *k13dd = nullptr; /* (nratec, 7) column-major */
  const Real *ncrn = nullptr;
  const Real *ncrd1 = nullptr;
  const Real *ncrd2 = nullptr;
  /* 12-species rates (nratec) */
  const Real *k50 = nullptr;
  const Real *k51 = nullptr;
  const Real *k52 = nullptr;
  const Real *k53 = nullptr;
  const Real *k54 = nullptr;
  const Real *k55 = nullptr;
  const Real *k56 = nullptr;
  /* H2 on dust (nratec, ndratec) column-major */
  const Real *h2dust = nullptr;
  /* 6-species cooling tables (nratec) */
  const Real *ceHI = nullptr;
  const Real *ceHeI = nullptr;
  const Real *ceHeII = nullptr;
  const Real *ciHI = nullptr;
  const Real *ciHeI = nullptr;
  const Real *ciHeIS = nullptr;
  const Real *ciHeII = nullptr;
  const Real *reHII = nullptr;
  const Real *reHeII1 = nullptr;
  const Real *reHeII2 = nullptr;
  const Real *reHeIII = nullptr;
  const Real *brem = nullptr;
  /* H2 / CIE / HD / Dust cooling tables (nratec) */
  const Real *gaHI = nullptr;
  const Real *gaH2 = nullptr;
  const Real *gaHe = nullptr;
  const Real *gaHp = nullptr;
  const Real *gael = nullptr;
  const Real *gphdl = nullptr;
  const Real *cieco = nullptr;
  const Real *hdlte = nullptr;
  const Real *hdlow = nullptr;
  const Real *gasgr = nullptr;
  /* Equilibrium cooling table (nratec) */
  const Real *eq_cool = nullptr;
  /* JHW 2D metal cooling table (nratec, n_xe) column-major */
  const Real *metals = nullptr;
  /* Cloudy N-D tables */
  const Real *cl_par[5] = {nullptr, nullptr, nullptr, nullptr, nullptr};
  const Real *cl_cooling = nullptr;
  const Real *cl_heating = nullptr;
  Eint cl_dim[5] = {1, 1, 1, 1, 1};
  Real cl_dpar[5] = {Real(1.0), Real(1.0), Real(1.0), Real(1.0), Real(1.0)};
  Eint cl_rank = 0;
  Eint cl_data_size = 0;
};

struct RateCoolFieldIdx {
  Eint dens = -1;
  Eint te = -1;
  Eint ge = -1;
  Eint vel1 = -1;
  Eint vel2 = -1;
  Eint vel3 = -1;
  Eint b1 = -1;
  Eint b2 = -1;
  Eint b3 = -1;
  Eint de = -1;
  Eint hi = -1;
  Eint hii = -1;
  Eint hei = -1;
  Eint heii = -1;
  Eint heiii = -1;
  Eint hm = -1;
  Eint h2i = -1;
  Eint h2ii = -1;
  Eint di = -1;
  Eint dii = -1;
  Eint hdi = -1;
  Eint metal = -1;
  Eint sn_colour = -1;
  Eint kphHI = -1;
  Eint kphHeI = -1;
  Eint kphHeII = -1;
  Eint kdissH2I = -1;
  Eint photogamma = -1;
};

struct RateCoolParams {
  /* Grid geometry */
  Eint dims[3] = {1, 1, 1};
  Eint start[3] = {0, 0, 0};
  Eint end[3] = {0, 0, 0};
  Eint rank = 3;

  /* Solver mode flags */
  Eint ispecies = 0;
  Eint imetal = 0;
  Eint imcool = 0;
  Eint idust = 0;
  Eint idual = 0;
  Eint imethod = 0;
  Eint use_mhd = 0;
  Eint ih2co = 1;
  Eint ipiht = 1;
  Eint igammah = 0;
  Eint iradtype = 0;
  Eint iradshield = 0;
  Eint iradtrans = 0;
  Eint iradcoupled = 0;
  Eint iradstep = 0;
  Eint irt_honly = 0;
  Eint ih2optical = 1;
  Eint iciecool = 0;
  Eint ithreebody = 0;
  Eint icmbTfloor = 0;
  Eint iClHeat = 0;
  Eint cool_method = 1;
  Eint nratec = 0;
  Eint ndratec = 0;
  Eint n_xe = 0;

  /* Precomputed host double-precision unit conversions (prevents FP32 underflow) */
  Real dt = Real(0.0);
  Real gamma = Real(5.0 / 3.0);
  Real fh = Real(0.76);
  Real dtoh = Real(2.0e-5);
  Real z_solar = Real(0.02041);
  Real utem = Real(1.0);
  Real mu = Real(0.6);
  Real temstart = Real(1.0);
  Real temend = Real(1.0e8);
  Real dtemstart = Real(1.0);
  Real dtemend = Real(1.5e3);
  Real logtem0 = Real(0.0);
  Real logtem9 = Real(18.42068);
  Real dlogtem = Real(0.03);
  Real d_logtem0 = Real(0.0);
  Real d_logtem9 = Real(7.31322);
  Real d_dlogtem = Real(0.03);
  Real logxe0 = Real(-13.8155);
  Real logxe1 = Real(0.0);
  Real dlogxea = Real(0.1);
  Real logtcmb = Real(1.0);
  Eint tcmb_idx = 0;
  Real dlogTcmb = Real(0.0);
  Real aye = Real(1.0);
  Real inv_a3 = Real(1.0);
  Real a3 = Real(1.0);
  Real zr = Real(0.0);
  Real dom = Real(1.0);
  Real dom_inv = Real(1.0);
  Real coolunit = Real(1.0);
  Real chunit = Real(0.0);
  Real rtunits = Real(0.0);
  Real comp1 = Real(1.0e-35);
  Real comp2 = Real(2.73);
  Real gasgr_tdust_fac = Real(0.0);
  Real dx_cgs = Real(1.0);
  Real xbase1 = Real(1.0);
  Real k24_sec_fac = Real(0.0);
  Real k26_sec_fac = Real(0.0);
  Real koyama_fac = Real(0.0);
  Real koyama_scale = Real(0.0);
  Real clEleFra = Real(0.0);
  Real tiny_val = Real(1.0e-20);
  Real tolerance = (sizeof(Real) == 4) ? Real(1.0e-5) : Real(1.0e-10);

  /* Dynamic radiation/UV scalars */
  Real k24 = Real(0.0);
  Real k25 = Real(0.0);
  Real k26 = Real(0.0);
  Real k27 = Real(0.0);
  Real k28 = Real(0.0);
  Real k29 = Real(0.0);
  Real k30 = Real(0.0);
  Real k31 = Real(0.0);
  Real piHI = Real(0.0);
  Real piHeI = Real(0.0);
  Real piHeII = Real(0.0);
  Real gammah = Real(0.0);
  Real comp_xray = Real(0.0);
  Real temp_xray = Real(0.0);
  Real avgsighp = Real(0.0);
  Real avgsighep = Real(0.0);
  Real avgsighe2p = Real(0.0);
};

/* Compact per-cell state persisted between Regime 1 and Regime 2 on GPU for stiff cells. */
struct StiffCellWorkItem {
  std::size_t cell = 0;
  Eint ix = 0;
  Eint iy = 0;
  Eint iz = 0;
  Eint iter = 0;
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
  Eint idx;
};

ENZO_BEGIN_DECLARE_TARGET

inline Real rc_interp1d(const Real *tab, Eint idx, Real tdef) noexcept {
  return tab[idx] + tdef * (tab[idx + 1] - tab[idx]);
}

struct LogTempBin {
  Real logtem;
  Real t1;
  Real t2;
  Real tdef;
  Eint idx;
};

inline LogTempBin rc_log_temp_bin(Real temp, Real logtem0, Real logtem9, Real dlogtem, Eint nbins,
                                  bool exact_span = false) noexcept {
  const Real logtem = enzo::min(enzo::max(enzo::log(temp), logtem0), logtem9);
  Eint idx = static_cast<Eint>((logtem - logtem0) / dlogtem);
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

inline Real interp_log_temp_rate(const Real *tab, Real temp, Real logtem0, Real logtem9,
                                 Real dlogtem, Eint nbins,
                                 bool one_based_fortran_idx = false) noexcept {
  if (one_based_fortran_idx) {
    const Real logtem = enzo::min(enzo::max(enzo::log(temp), logtem0), logtem9);
    const Eint raw_t = static_cast<Eint>((logtem - logtem0) / dlogtem) + 1;
    const Eint tidx = enzo::min(nbins - 1, enzo::max(Eint(1), raw_t));
    const Real t1 = logtem0 + static_cast<Real>(tidx - 1) * dlogtem;
    const Real t2 = logtem0 + static_cast<Real>(tidx) * dlogtem;
    return tab[tidx] + (logtem - t1) * (tab[tidx + 1] - tab[tidx]) / (t2 - t1);
  }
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

inline Real rc_calc_tdust(Real tgas_r, Real nh_r, Real gasgr_tdust_r, Real trad_r,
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
    for (Eint it = 0; it < 50; ++it) {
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
    for (Eint it = 0; it < 30; ++it) {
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
inline void rc_cloudy_axis(Real val, const Real *par, Eint dim, Real dpar, Eint &idx_out,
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
  Eint ii = static_cast<Eint>((clamped - lo) / dpar);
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
inline void rc_cloudy_axis_bisect(Real val, const Real *par, Eint dim, Eint &idx_out,
                                  Real &w_out) noexcept {
  Eint ii = 0;
  if (val <= par[0]) {
    ii = 0;
  } else if (val >= par[dim - 2]) {
    ii = dim - 2;
  } else {
    Eint lo = 0;
    Eint hi = dim - 1;
    while ((hi - lo) > 1) {
      const Eint mid = (lo + hi) / 2;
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

/* Unified 1D..5D multilinear Cloudy table interpolator (C-order flat index, register-only) */
inline Real rc_cloudy_interp_nd(const RateCoolTableView &tv, const Real *data, Real x0, Real x1,
                                Real x2, Real x3, Real x4) noexcept {
  const Eint rank = tv.cl_rank;
  Eint i0 = 0, i1 = 0, i2 = 0, i3 = 0, i4 = 0;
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

  const Eint ncorners = 1 << rank;
  Real val = Real(0.0);
  for (Eint mask = 0; mask < ncorners; ++mask) {
    std::size_t flat = 0;
    Real wt = Real(1.0);
    if (rank >= 1) {
      const Eint b0 = mask & 1;
      flat = static_cast<std::size_t>(i0 + b0);
      wt *= (b0 != 0) ? w0 : (Real(1.0) - w0);
    }
    if (rank >= 2) {
      const Eint b1 = (mask >> 1) & 1;
      flat = flat * static_cast<std::size_t>(tv.cl_dim[1]) + static_cast<std::size_t>(i1 + b1);
      wt *= (b1 != 0) ? w1 : (Real(1.0) - w1);
    }
    if (rank >= 3) {
      const Eint b2 = (mask >> 2) & 1;
      flat = flat * static_cast<std::size_t>(tv.cl_dim[2]) + static_cast<std::size_t>(i2 + b2);
      wt *= (b2 != 0) ? w2 : (Real(1.0) - w2);
    }
    if (rank >= 4) {
      const Eint b3 = (mask >> 3) & 1;
      flat = flat * static_cast<std::size_t>(tv.cl_dim[3]) + static_cast<std::size_t>(i3 + b3);
      wt *= (b3 != 0) ? w3 : (Real(1.0) - w3);
    }
    if (rank >= 5) {
      const Eint b4 = (mask >> 4) & 1;
      flat = flat * static_cast<std::size_t>(tv.cl_dim[4]) + static_cast<std::size_t>(i4 + b4);
      wt *= (b4 != 0) ? w4 : (Real(1.0) - w4);
    }
    val += wt * data[flat];
  }
  return val;
}

inline Real rc_cloudy_edot(const RateCoolTableView &tv, const RateCoolParams &p, Real d, Real de,
                           Real rhoH, Real metallicity, Real logtem) noexcept {
  const Real inv_log10 = Real(1.0) / enzo::log(Real(10.0));
  const Real log10tem = logtem * inv_log10;
  const Real log10_tCMB = enzo::log10(enzo::max(p.comp2, p.tiny_val));
  const Real fh_c = rhoH / d;
  const Real log_n_h =
      (tv.cl_rank > 1) ? enzo::log10(enzo::max(rhoH * p.dom, p.tiny_val)) : Real(0.0);
  const Real met_safe = enzo::max(metallicity, p.tiny_val);
  const Real log_Z = (tv.cl_rank > 2) ? enzo::log10(met_safe) : Real(0.0);
  Real log_e_frac = Real(0.0);
  Real cl_e_frac = Real(1.0);
  if (tv.cl_rank > 3) {
    const Real e_frac = enzo::max(Real(2.0) * de / (d * (Real(1.0) + fh_c)), p.tiny_val);
    log_e_frac = enzo::min(enzo::log10(e_frac), Real(0.0));
    cl_e_frac =
        e_frac * (Real(1.0) + (Real(2.0) * p.clEleFra * met_safe * fh_c) / (Real(1.0) + fh_c));
  }

  Real x0 = Real(0.0), x1 = Real(0.0), x2 = Real(0.0), x3 = Real(0.0), x4 = Real(0.0);
  Real xc0 = Real(0.0), xc1 = Real(0.0), xc2 = Real(0.0), xc3 = Real(0.0), xc4 = Real(0.0);
  if (tv.cl_rank == 1) {
    x0 = log10tem;
    xc0 = log10_tCMB;
  } else if (tv.cl_rank == 2) {
    x0 = log_n_h;
    x1 = log10tem;
    xc0 = log_n_h;
    xc1 = log10_tCMB;
  } else if (tv.cl_rank == 3) {
    x0 = log_n_h;
    x1 = log_Z;
    x2 = log10tem;
    xc0 = log_n_h;
    xc1 = log_Z;
    xc2 = log10_tCMB;
  } else if (tv.cl_rank == 4) {
    x0 = log_n_h;
    x1 = log_Z;
    x2 = log_e_frac;
    x3 = log10tem;
    xc0 = log_n_h;
    xc1 = log_Z;
    xc2 = log_e_frac;
    xc3 = log10_tCMB;
  } else {
    x0 = log_n_h;
    x1 = log_Z;
    x2 = log_e_frac;
    x3 = p.zr;
    x4 = log10tem;
    xc0 = log_n_h;
    xc1 = log_Z;
    xc2 = log_e_frac;
    xc3 = p.zr;
    xc4 = log10_tCMB;
  }

  const Real log_cool = rc_cloudy_interp_nd(tv, tv.cl_cooling, x0, x1, x2, x3, x4);
  Real edot_met = -enzo::pow(Real(10.0), log_cool);
  if (p.icmbTfloor == 1 && (log10tem - log10_tCMB) < Real(2.0)) {
    const Real log_cool_cmb = rc_cloudy_interp_nd(tv, tv.cl_cooling, xc0, xc1, xc2, xc3, xc4);
    edot_met += enzo::pow(Real(10.0), log_cool_cmb);
  }
  if (p.iClHeat == 1 && tv.cl_heating != nullptr) {
    const Real log_heat = rc_cloudy_interp_nd(tv, tv.cl_heating, x0, x1, x2, x3, x4);
    edot_met += enzo::pow(Real(10.0), log_heat);
  }
  if (tv.cl_rank > 3) {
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

/* Single-cell multi-species cooling evaluation matching cool1d_multi.F */
ENZO_RC_ALWAYS_INLINE CoolStepOut rc_eval_cool_multi_cell(
    const RateCoolTableView &tv, const RateCoolParams &p, Real d, Real e, Real ge, Real ke_spec,
    Real de, Real HI, Real HII, Real HeI, Real HeII, Real HeIII, Real HM, Real H2I, Real H2II,
    Real HDI, Real metal, Real photogamma_val, double edot_rt_he_val, Real tgasold_in,
    Eint iter) noexcept {
  CoolStepOut out{};
  Real p2d = p.tiny_val;
  if (p.imethod == static_cast<Eint>(Zeus_Hydro)) {
    p2d = (p.gamma - Real(1.0)) * d * e;
  } else if (p.idual == 1) {
    p2d = (p.gamma - Real(1.0)) * d * ge;
  } else {
    p2d = enzo::max((p.gamma - Real(1.0)) * d * (e - ke_spec), p.tiny_val);
  }

  Real n_tot = Real(0.25) * (HeI + HeII + HeIII) + HI + HII + de;
  Real rhoH = HI + HII;
  if (p.ispecies > 1) {
    n_tot += HM + Real(0.5) * (H2I + H2II);
    rhoH += H2I + H2II;
  }
  Real metallicity = Real(0.0);
  if (p.imetal == 1) {
    n_tot += metal / Real(16.0);
    metallicity = metal / d / p.z_solar;
  }
  Real tgas = enzo::max(p2d * p.utem / n_tot, p.temstart);
  const Real nh = rhoH * p.dom;

  if (p.ispecies > 1) {
    const Real nH2 = Real(0.5) * (H2I + H2II);
    const Real nother = Real(0.25) * (HeI + HeII + HeIII) + HI + HII + de;
    Real gamma2 = Real(2.5);
    if (nH2 / nother > Real(1.0e-3)) {
      const Real x = Real(6100.0) / tgas;
      if (x <= Real(10.0)) {
        const Real ex = enzo::exp(x);
        const Real exm1 = ex - Real(1.0);
        gamma2 = Real(0.5) * (Real(5.0) + Real(2.0) * x * x * ex / (exm1 * exm1));
      }
    }
    gamma2 = Real(1.0) + (nH2 + nother) / (nH2 * gamma2 + nother / (p.gamma - Real(1.0)));
    tgas = tgas * (gamma2 - Real(1.0)) / (p.gamma - Real(1.0));
  }

  const Real tgasold = (iter == 1) ? tgas : tgasold_in;
  const LogTempBin bin = rc_log_temp_bin(Real(0.5) * (tgas + tgasold), p.logtem0, p.logtem9,
                                         p.dlogtem, p.nratec, true);
  const Real logtem = bin.logtem;
  const Eint idx = bin.idx;
  const Real t1 = bin.t1;
  const Real t2 = bin.t2;
  const Real tdef = bin.tdef;

  /* 6-species cooling (double accumulation matching cool1d_multi.F real*8 edot) */
  const double ceHI = static_cast<double>(rc_interp1d(tv.ceHI, idx, tdef));
  const double ceHeI = static_cast<double>(rc_interp1d(tv.ceHeI, idx, tdef));
  const double ceHeII = static_cast<double>(rc_interp1d(tv.ceHeII, idx, tdef));
  const double ciHI = static_cast<double>(rc_interp1d(tv.ciHI, idx, tdef));
  const double ciHeI = static_cast<double>(rc_interp1d(tv.ciHeI, idx, tdef));
  const double ciHeIS = static_cast<double>(rc_interp1d(tv.ciHeIS, idx, tdef));
  const double ciHeII = static_cast<double>(rc_interp1d(tv.ciHeII, idx, tdef));
  const double reHII = static_cast<double>(rc_interp1d(tv.reHII, idx, tdef));
  const double reHeII1 = static_cast<double>(rc_interp1d(tv.reHeII1, idx, tdef));
  const double reHeII2 = static_cast<double>(rc_interp1d(tv.reHeII2, idx, tdef));
  const double reHeIII = static_cast<double>(rc_interp1d(tv.reHeIII, idx, tdef));
  const double brem = static_cast<double>(rc_interp1d(tv.brem, idx, tdef));

  const double d_de = static_cast<double>(de);
  const double d_HI = static_cast<double>(HI);
  const double d_HII = static_cast<double>(HII);
  const double d_HeI = static_cast<double>(HeI);
  const double d_HeII = static_cast<double>(HeII);
  const double d_HeIII = static_cast<double>(HeIII);
  const double d_dom = static_cast<double>(p.dom);
  const double d_dom_inv = static_cast<double>(p.dom_inv);

  double edot =
      -ceHI * d_HI * d_de - ceHeI * d_HeII * d_de * d_de * d_dom * 0.25 -
      ceHeII * d_HeII * d_de * 0.25 - ciHI * d_HI * d_de - ciHeI * d_HeI * d_de * 0.25 -
      ciHeII * d_HeII * d_de * 0.25 - ciHeIS * d_HeII * d_de * d_de * d_dom * 0.25 -
      reHII * d_HII * d_de - reHeII1 * d_HeII * d_de * 0.25 - reHeII2 * d_HeII * d_de * 0.25 -
      reHeIII * d_HeIII * d_de * 0.25 -
      static_cast<double>(p.comp1) * static_cast<double>(tgas - p.comp2) * d_de * d_dom_inv -
      static_cast<double>(p.comp_xray) * static_cast<double>(tgas - p.temp_xray) * d_de *
          d_dom_inv -
      brem * (d_HII + 0.25 * d_HeII + d_HeIII) * d_de +
      static_cast<double>(p.igammah) * static_cast<double>(p.gammah) * (d_HI + d_HII) * d_dom_inv;

  /* H2 cooling (Glover & Abel 2008) + CIE */
  if (p.ispecies > 1) {
    const Real gaHI = rc_interp1d(tv.gaHI, idx, tdef);
    const Real gaH2 = rc_interp1d(tv.gaH2, idx, tdef);
    const Real gaHe = rc_interp1d(tv.gaHe, idx, tdef);
    const Real gaHp = rc_interp1d(tv.gaHp, idx, tdef);
    const Real gael = rc_interp1d(tv.gael, idx, tdef);
    const Real gphdl = rc_interp1d(tv.gphdl, idx, tdef);
    Real fudge = Real(1.0);
    if (p.ih2optical == 1) {
      fudge = enzo::min(enzo::pow(Real(0.76) * d * p.dom / Real(8.0e9), Real(-0.45)), Real(1.0));
    }
    const Real galdl = gaHI * HI + gaH2 * H2I + gaHe * HeI + gaHp * HII + gael * de;
    const Real gphdl1 = gphdl / p.dom;
    edot -= static_cast<double>(p.ih2co) * static_cast<double>(fudge) * static_cast<double>(H2I) *
            static_cast<double>(gphdl) / (1.0 + static_cast<double>(gphdl1 / galdl)) /
            (2.0 * d_dom);

    if (p.iciecool == 1 && d * p.dom > Real(1.0e10)) {
      const double cieco = static_cast<double>(rc_interp1d(tv.cieco, idx, tdef));
      Real tau1 = enzo::pow((d / Real(2.0e16)) * p.dom, Real(2.8));
      tau1 = enzo::max(tau1, Real(1.0e-5));
      Real ciefudge = enzo::min((Real(1.0) - enzo::exp(-tau1)) / tau1, Real(1.0));
      Real tau2 = enzo::pow((d / Real(2.0e18)) * p.dom, Real(8.0));
      tau2 = enzo::max(tau2, Real(1.0e-5));
      ciefudge *= enzo::min((Real(1.0) - enzo::exp(-tau2)) / tau2, Real(1.0));
      edot = static_cast<double>(ciefudge) *
             (edot - static_cast<double>(H2I) * static_cast<double>(d) * cieco);
    }
  }

  /* HD cooling (12-species) */
  if (p.ispecies > 2) {
    Real hdlte = p.tiny_val;
    Real hdlow = p.tiny_val;
    if (tgas > p.comp2) {
      hdlte = rc_interp1d(tv.hdlte, idx, tdef);
      hdlow = rc_interp1d(tv.hdlow, idx, tdef);
    }
    const Real hdlte1 = hdlte / (HI * p.dom);
    const Real hdlow1 = enzo::max(hdlow, p.tiny_val);
    edot -= static_cast<double>(HDI) * static_cast<double>(hdlte / (Real(1.0) + hdlte1 / hdlow1)) /
            (3.0 * d_dom);
  }

  /* Gas-to-grain heat transfer & dust temperature */
  Real tdust = Real(0.0);
  if (p.idust > 0 && tv.gasgr != nullptr) {
    const Real gasgr = rc_interp1d(tv.gasgr, idx, tdef);
    const Real gasgr_tdust = gasgr * p.gasgr_tdust_fac;
    tdust = rc_calc_tdust(tgas, nh, gasgr_tdust, p.comp2, p.tiny_val);
    edot -= static_cast<double>(gasgr) * static_cast<double>(tgas - tdust) *
            static_cast<double>(metallicity) * static_cast<double>(rhoH) *
            static_cast<double>(rhoH);
  }

  /* External UV photoionization heating */
  if (p.ipiht != 0) {
    if (p.iradshield == 0) {
      if (p.iradtype == 8) {
        const Real x = enzo::max(HII / (HI + HII), Real(1.0e-4));
        const Real factor =
            Real(0.9971) *
            (Real(1.0) - enzo::pow(Real(1.0) - enzo::pow(x, Real(0.2663)), Real(1.3163)));
        edot += static_cast<double>(factor) *
                (static_cast<double>(p.piHI) * d_HI + static_cast<double>(p.piHeI) * d_HeI * 0.25 +
                 static_cast<double>(p.piHeII) * d_HeII * 0.25) *
                d_dom_inv;
      } else {
        edot += (static_cast<double>(p.piHI) * d_HI + static_cast<double>(p.piHeI) * d_HeI * 0.25 +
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

  /* Metal cooling: JHW 2D table (imcool == 1) or Cloudy N-D table (imcool == 3) */
  if (p.imcool == 1 && tv.metals != nullptr) {
    const Real xe = de / d;
    Real log_xe = enzo::max(enzo::min(enzo::log(xe), p.logxe1), p.logxe0);
    if (logtem < Real(9.7859)) {
      const Real xe_max = enzo::max(Real(5.0) * (logtem - Real(9.7859)), Real(-9.21));
      log_xe = enzo::min(log_xe, xe_max);
    }
    Eint xe_idx = static_cast<Eint>((log_xe - p.logxe0) / p.dlogxea);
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
    edot += static_cast<double>(rc_cloudy_edot(tv, p, d, de, rhoH, metallicity, logtem));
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

inline Real rc_fetch_proper_d(const Real *d_arr, const RateCoolParams &p, Eint x, Eint y,
                              Eint z) noexcept {
  const std::size_t c = (static_cast<std::size_t>(z) * static_cast<std::size_t>(p.dims[1]) +
                         static_cast<std::size_t>(y)) *
                            static_cast<std::size_t>(p.dims[0]) +
                        static_cast<std::size_t>(x);
  return d_arr[c] * p.inv_a3;
}

inline Real rc_sobolev_divrho(const Real *d_arr, const RateCoolParams &p, Eint ix, Eint iy, Eint iz,
                              Real d_center) noexcept {
  const Eint nx = p.dims[0];
  const Eint ny = p.dims[1];
  const Eint nz = p.dims[2];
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
ENZO_RC_ALWAYS_INLINE bool rc_advance_rate_cool_cell(
    const RateCoolTableView &tv, const RateCoolParams &p, StiffCellWorkItem &st, Real ke_spec,
    Real kphHI_v, Real kphHeI_v, Real kphHeII_v, Real kdissH2I_v, Real photogamma_v,
    double edot_rt_he_v, Real divrho_sobolev, Eint iter_start, Eint iter_end) noexcept {
  if (!(p.dt > Real(0.0))) {
    return true;
  }
  bool converged = false;

  for (Eint iter = iter_start; iter <= iter_end; ++iter) {
    st.iter = iter;
    const CoolStepOut cs = rc_eval_cool_multi_cell(
        tv, p, st.d, st.e, st.ge, ke_spec, st.de, st.HI, st.HII, st.HeI, st.HeII, st.HeIII, st.HM,
        st.H2I, st.H2II, st.HDI, st.metal, photogamma_v, edot_rt_he_v, st.tgasold, iter);
    st.tgasold = cs.tgas;

    /* lookup_cool_rates1d (at tgas, NOT 0.5*(tgas+tgasold)) */
    const LogTempBin r_bin =
        rc_log_temp_bin(cs.tgas, p.logtem0, p.logtem9, p.dlogtem, p.nratec, true);
    const Eint r_idx = r_bin.idx;
    const Real r_t1 = r_bin.t1;
    const Real r_t2 = r_bin.t2;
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
    Real ncrn = Real(0.0), ncrd1 = Real(0.0), ncrd2 = Real(0.0);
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
      ncrn = rc_interp1d(tv.ncrn, r_idx, r_tdef);
      ncrd1 = rc_interp1d(tv.ncrd1, r_idx, r_tdef);
      ncrd2 = rc_interp1d(tv.ncrd2, r_idx, r_tdef);
      if (p.ithreebody == 0) {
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
          k13 = enzo::max(enzo::pow(Real(10.0), lg), p.tiny_val);
        }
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

    Real h2dust_v = Real(0.0);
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

    Real k24s = p.k24;
    Real k25s = p.k25;
    Real k26s = p.k26;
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
      const Real f2 = Real(0.0554) * enzo::pow(Real(1.0) - enzo::pow(x, Real(0.4614)), Real(1.666));
      k26s += f2 * (p.piHI / Real(0.08) + p.piHeI) * p.k26_sec_fac;
    }

    Real k31s = Real(0.0);
    if (p.ispecies > 1) {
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
              Real(0.5) * k19 * st.H2II * st.HM - k24s * st.HI + k31s * st.H2I;
      if (p.idust > 0) {
        HIdot -= Real(2.0) * h2dust_v * cs.rhoH;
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
      if (p.idust > 0) {
        H2delta += static_cast<double>(h2dust_v) * static_cast<double>(st.HI) *
                   static_cast<double>(cs.rhoH) * (0.2 + 4.2 * h2heatfac);
      }
      edot += static_cast<double>(p.chunit) * H2delta;
    }

    if (p.iradtrans == 1) {
      HIdot -= kphHI_v * st.HI;
      dedot += kphHI_v * st.HI;
      if (p.irt_honly == 0) {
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
    if (st.d * p.dom > Real(1.0e8) && edot > 0.0 && p.ispecies > 1 &&
        (p.iradtrans == 0 || (p.iradtrans == 1 && kphHI_v < Real(0.0)))) {
      const double log_tgas =
          static_cast<double>(enzo::min(enzo::max(enzo::log(cs.tgas), p.logtem0), p.logtem9));
      const double eqt2 =
          enzo::min(log_tgas + 0.1 * static_cast<double>(p.dlogtem), static_cast<double>(r_t2));
      const double eqt1 =
          enzo::max(log_tgas - 0.1 * static_cast<double>(p.dlogtem), static_cast<double>(r_t1));
      if (eqt2 > eqt1) {
        const double eqtdef2 =
            (eqt2 - static_cast<double>(r_t1)) / static_cast<double>(r_t2 - r_t1);
        const double eqk222 = static_cast<double>(tv.k22[r_idx]) +
                              static_cast<double>(tv.k22[r_idx + 1] - tv.k22[r_idx]) * eqtdef2;
        const double eqk132 = static_cast<double>(tv.k13[r_idx]) +
                              static_cast<double>(tv.k13[r_idx + 1] - tv.k13[r_idx]) * eqtdef2;
        const double heq2 = (-1.0 / (4.0 * eqk222)) *
                            (eqk132 - enzo::sqrt(8.0 * eqk132 * eqk222 * static_cast<double>(p.fh) *
                                                     static_cast<double>(st.d) +
                                                 eqk132 * eqk132));
        const double eqtdef1 =
            (eqt1 - static_cast<double>(r_t1)) / static_cast<double>(r_t2 - r_t1);
        const double eqk221 = static_cast<double>(tv.k22[r_idx]) +
                              static_cast<double>(tv.k22[r_idx + 1] - tv.k22[r_idx]) * eqtdef1;
        const double eqk131 = static_cast<double>(tv.k13[r_idx]) +
                              static_cast<double>(tv.k13[r_idx + 1] - tv.k13[r_idx]) * eqtdef1;
        const double heq1 = (-1.0 / (4.0 * eqk221)) *
                            (eqk131 - enzo::sqrt(8.0 * eqk131 * eqk221 * static_cast<double>(p.fh) *
                                                     static_cast<double>(st.d) +
                                                 eqk131 * eqk131));
        const double dheq = (enzo::abs(heq2 - heq1) / (enzo::exp(eqt2) - enzo::exp(eqt1))) *
                            (static_cast<double>(cs.tgas) / static_cast<double>(cs.p2d)) * edot;
        if (dheq > static_cast<double>(Real(0.0))) {
          const double heq = (-1.0 / (4.0 * static_cast<double>(k22))) *
                             (static_cast<double>(k13) -
                              enzo::sqrt(8.0 * static_cast<double>(k13) * static_cast<double>(k22) *
                                             static_cast<double>(p.fh) * static_cast<double>(st.d) +
                                         static_cast<double>(k13) * static_cast<double>(k13)));
          dtit = enzo::min(dtit, static_cast<Real>(0.1 * heq / dheq));
        }
      }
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
    if (p.idual == 1) {
      st.ge += de_step;
    }

    /* step_rate: linearly implicit Gauss-Seidel BDF sweep */
    Real HIp = st.HI, HIIp = st.HII, dep = st.de;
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

    /* Helium */
    const Real sc_hei = k4 * st.HeII * st.de;
    const Real ac_hei =
        k3 * st.de + k26s + ((p.iradtrans == 1 && p.irt_honly == 0) ? kphHeI_v : Real(0.0));
    const Real HeIp = (sc_hei * dtit + st.HeI) / (Real(1.0) + ac_hei * dtit);

    const Real sc_heii = k3 * HeIp * st.de + k6 * st.HeIII * st.de + k26s * HeIp +
                         ((p.iradtrans == 1 && p.irt_honly == 0) ? (kphHeI_v * HeIp) : Real(0.0));
    const Real ac_heii = k4 * st.de + k5 * st.de + k25s +
                         ((p.iradtrans == 1 && p.irt_honly == 0) ? kphHeII_v : Real(0.0));
    const Real HeIIp = (sc_heii * dtit + st.HeII) / (Real(1.0) + ac_heii * dtit);

    const Real sc_heiii =
        k5 * HeIIp * st.de + k25s * HeIIp +
        ((p.iradtrans == 1 && p.irt_honly == 0) ? (kphHeII_v * HeIIp) : Real(0.0));
    const Real ac_heiii = k6 * st.de;
    const Real HeIIIp = (sc_heiii * dtit + st.HeIII) / (Real(1.0) + ac_heiii * dtit);

    Real HMp = st.HM, H2Ip = st.H2I, H2IIp = st.H2II;
    if (p.ispecies > 1) {
      const Real sc_hi = k2 * st.HII * st.de + k13 * st.HI * st.H2I +
                         Real(0.5) * k11 * st.HII * st.H2I + k12 * st.de * st.H2I +
                         k14 * st.HM * st.de + k15 * st.HM * st.HI +
                         Real(2.0) * k16 * st.HM * st.HII + k18 * st.H2II * st.de +
                         Real(0.5) * k19 * st.H2II * st.HM + k31s * st.H2I;
      Real ac_hi = k1 * st.de + k7 * st.de + k8 * st.HM + k9 * st.HII + Real(0.5) * k10 * st.H2II +
                   Real(2.0) * k22 * st.HI * st.HI + k24s +
                   ((p.iradtrans == 1) ? kphHI_v : Real(0.0));
      if (p.idust > 0) {
        ac_hi += Real(2.0) * h2dust_v * cs.rhoH;
      }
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

      Real sc_h2 = Real(2.0) * (k8 * st.HM * st.HI + Real(0.5) * k10 * st.H2II * st.HI +
                                Real(0.5) * k19 * st.H2II * st.HM + k22 * st.HI * st.HI * st.HI);
      if (p.idust > 0) {
        sc_h2 += Real(2.0) * h2dust_v * st.HI * cs.rhoH;
      }
      const Real ac_h2 = k13 * st.HI + k11 * st.HII + k12 * st.de + p.k29 + p.k31 +
                         ((p.iradtrans == 1) ? Real(2.0) * kdissH2I_v : Real(0.0));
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

    const Real inv_dtit = Real(1.0) / enzo::max(dtit, p.tiny_val);
    st.HIdot_prev = enzo::abs(st.HI - HIp) * inv_dtit;
    st.HI = enzo::max(HIp, p.tiny_val);
    st.HII = enzo::max(HIIp, p.tiny_val);
    st.HeI = enzo::max(HeIp, p.tiny_val);
    st.HeII = enzo::max(HeIIp, p.tiny_val);
    st.HeIII = enzo::max(HeIIIp, Real(1.0e-5) * p.tiny_val);

    const Real de_old = st.de;
    st.de = st.HII + Real(0.25) * st.HeII + Real(0.5) * st.HeIII;
    if (p.ispecies > 1) {
      st.de = st.de - st.HM + Real(0.5) * st.H2II;
    }
    st.dedot_prev = enzo::abs(st.de - de_old) * inv_dtit;

    if (p.ispecies > 1) {
      st.HM = enzo::max(HMp, p.tiny_val);
      st.H2I = enzo::max(H2Ip, p.tiny_val);
      st.H2II = enzo::max(H2IIp, p.tiny_val);
    }
    if (p.ispecies > 2) {
      st.DI = enzo::max(DIp, p.tiny_val);
      st.DII = enzo::max(DIIp, p.tiny_val);
      st.HDI = enzo::max(HDIp, p.tiny_val);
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
                                                      Real photogamma_v, Eint iter_start,
                                                      Eint iter_end) noexcept {
  if (!(p.dt > Real(0.0))) {
    return true;
  }
  bool converged = false;
  const Real dt2 = Real(0.5) * p.dt;
  for (Eint iter = iter_start; iter <= iter_end; ++iter) {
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
                                       StiffCellWorkItem &st, Real ke_spec, Eint iter_start,
                                       Eint iter_end) noexcept {
  if (!(p.dt > Real(0.0))) {
    return true;
  }
  bool converged = false;
  const Real dt2 = Real(0.5) * p.dt;
  for (Eint iter = iter_start; iter <= iter_end; ++iter) {
    st.iter = iter;
    Real p2d = p.tiny_val;
    if (p.imethod == static_cast<Eint>(Zeus_Hydro)) {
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
                                                      Real kdissH2I_v, Eint iter_start,
                                                      Eint iter_end) noexcept {
  if (!(p.dt > Real(0.0))) {
    return true;
  }
  bool converged = false;

  const LogTempBin r_bin =
      rc_log_temp_bin(tgas_fixed, p.logtem0, p.logtem9, p.dlogtem, p.nratec, false);
  const Eint r_idx = r_bin.idx;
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
      const Eint nr = p.nratec;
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

  for (Eint iter = iter_start; iter <= iter_end; ++iter) {
    st.iter = iter;
    /* solve_rate.F unconditionally enables USE_DENSITY_DEPENDENT_H2_DISSOCIATION_RATE */
    if (p.ispecies > 1 && tv.k13dd != nullptr) {
      const Real nh_loc = enzo::min(st.HI * p.dom, Real(1.0e9));
      k13 = p.tiny_val;
      if (tgas_fixed >= Real(500.0) && tgas_fixed < Real(1.0e6)) {
        const Real lg = k13d1 - k13d2 / (Real(1.0) + enzo::pow(nh_loc / k13d5, k13d7)) + k13d3 -
                        k13d4 / (Real(1.0) + enzo::pow(nh_loc / k13d6, k13d7));
        k13 = enzo::max(enzo::pow(Real(10.0), lg), p.tiny_val);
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
      const Real ac_h2 = k13 * st.HI + k11 * st.HII + k12 * st.de + p.k29 + p.k31 +
                         ((p.iradtrans == 1) ? Real(2.0) * kdissH2I_v : Real(0.0));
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

ENZO_END_DECLARE_TARGET

/* Host-side API implemented in src/enzo/cooling/RateCoolDeviceTables.C */
bool ForceLegacyFortranCooling() noexcept;
void SetForceLegacyFortranCooling(bool force) noexcept;

void free_device_tables() noexcept;
std::uint64_t table_upload_count() noexcept;

RateCoolTableView get_table_view(bool for_device);

RateCoolParams build_rate_cool_params(const Eint dims[3], const Eint start[3], const Eint end[3],
                                      Eint rank, Real dt, Real dx_code, Real aye, Real a_units,
                                      Real dens_units, Real len_units, Real temp_units,
                                      Real time_units, Eint ispecies, Eint imetal, Eint imcool,
                                      Eint idust, Eint idual, Eint imethod, Eint use_mhd,
                                      Eint add_rt, Eint rt_coupled, Eint rt_step, Real hi_shield,
                                      Real hei_shield, Real heii_shield, Eint cool_method);

Eint run_solve_rate_cool(Real *bslab, std::size_t fstride, RateCoolFieldIdx fidx,
                         RateCoolParams params, bool on_device, Eint *stiff_count_out = nullptr);

struct RateCoolBatchItem {
  Real *bslab = nullptr;
  std::size_t fstride = 0;
  RateCoolFieldIdx fidx{};
  RateCoolParams params{};
};

Eint run_solve_rate_cool_batch(const RateCoolBatchItem *items, std::size_t n_items, bool on_device);
Eint run_multi_cool(Real *bslab, std::size_t fstride, RateCoolFieldIdx fidx, RateCoolParams params,
                    bool on_device, Eint *stiff_count_out = nullptr);
Eint run_solve_cool(Real *bslab, std::size_t fstride, RateCoolFieldIdx fidx, RateCoolParams params,
                    bool on_device, Eint *stiff_count_out = nullptr);
Eint run_solve_rate(Real *bslab, std::size_t fstride, const Real *tgas_field, RateCoolFieldIdx fidx,
                    RateCoolParams params, bool on_device, Eint *stiff_count_out = nullptr);
void run_compute_temperature_device(const Real *bslab, std::size_t fstride, Real *d_tgas,
                                    RateCoolFieldIdx fidx, RateCoolParams params);

}  // namespace enzo::cooling

#endif  // ENZO_RATE_COOL_KERNELS_H_
