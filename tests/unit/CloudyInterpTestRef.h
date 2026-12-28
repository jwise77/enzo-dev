/***********************************************************************
/
/  TEST-ONLY CLOUDY N-D INTERPOLATION REFERENCE ORACLE
/
/  PURPOSE:
/    Provides the uncached multilinear 1D..5D Cloudy table interpolators
/    (`rc_cloudy_interp_ranked` and `rc_cloudy_interp_nd`) and reference
/    Cloudy cooling/heating rate evaluator (`rc_cloudy_edot_ref_nd`) for
/    unit tests without keeping dead functions in production headers.
/
************************************************************************/

#ifndef ENZO_TESTS_UNIT_CLOUDY_INTERP_TEST_REF_H_
#define ENZO_TESTS_UNIT_CLOUDY_INTERP_TEST_REF_H_

#include "cooling/RateCoolKernels.h"

namespace enzo::cooling {

template <int kRank>
inline Real rc_cloudy_interp_ranked(const RateCoolTableView &tv, const Real *data,
                                    const Real (&xs)[5]) noexcept {
  CloudyCoords cc{};
  auto eval_axis = [&](int d) noexcept -> CloudyAxisPair {
    if constexpr (kRank >= 5) {
      if (d == 3) {
        return rc_cloudy_axis_bisect(xs[d], tv.cl_par[d], tv.cl_dim[d]);
      }
    }
    return rc_cloudy_axis(xs[d], tv.cl_par[d], tv.cl_dim[d], tv.cl_dpar[d]);
  };
  {
    const CloudyAxisPair p0 = eval_axis(0);
    cc.i0 = p0.idx;
    cc.w0 = p0.w;
  }
  if constexpr (kRank >= 2) {
    const CloudyAxisPair p1 = eval_axis(1);
    cc.i1 = p1.idx;
    cc.w1 = p1.w;
  }
  if constexpr (kRank >= 3) {
    const CloudyAxisPair p2 = eval_axis(2);
    cc.i2 = p2.idx;
    cc.w2 = p2.w;
  }
  if constexpr (kRank >= 4) {
    const CloudyAxisPair p3 = eval_axis(3);
    cc.i3 = p3.idx;
    cc.w3 = p3.w;
  }
  if constexpr (kRank >= 5) {
    const CloudyAxisPair p4 = eval_axis(4);
    cc.i4 = p4.idx;
    cc.w4 = p4.w;
  }
  return rc_cloudy_eval_ranked<kRank>(tv, data, cc);
}

inline Real rc_cloudy_interp_nd(const RateCoolTableView &tv, const Real *data, Real x0, Real x1,
                                Real x2, Real x3, Real x4) noexcept {
  const Real xs[5] = {x0, x1, x2, x3, x4};
  switch (tv.cl_rank) {
    case 1:
      return rc_cloudy_interp_ranked<1>(tv, data, xs);
    case 2:
      return rc_cloudy_interp_ranked<2>(tv, data, xs);
    case 3:
      return rc_cloudy_interp_ranked<3>(tv, data, xs);
    case 4:
      return rc_cloudy_interp_ranked<4>(tv, data, xs);
    default:
      return rc_cloudy_interp_ranked<5>(tv, data, xs);
  }
}

inline Real rc_cloudy_edot_ref_nd(const RateCoolTableView &tv, const RateCoolParams &p, Real d,
                                  Real de, Real rhoH, Real metallicity, Real logtem) noexcept {
  constexpr Real kInvLn10 = static_cast<Real>(0.43429448190325182765);
  const Real log10tem = logtem * kInvLn10;
  const Real log10_tCMB = rc_log10(enzo::max(p.comp2, p.tiny_val));
  const Real met_safe = enzo::max(metallicity, p.tiny_val);
  const Real log_n_h = rc_log10(enzo::max(rhoH * p.dom, p.tiny_val));
  const Real log_Z = rc_log10(met_safe);

  Real log_e_frac = Real(0.0);
  Real cl_e_frac = Real(1.0);
  if (tv.cl_rank > 3) {
    const Real fh_c = rhoH / d;
    const Real e_frac = enzo::max(Real(2.0) * de / (d * (Real(1.0) + fh_c)), p.tiny_val);
    log_e_frac = enzo::min(rc_log10(e_frac), Real(0.0));
    cl_e_frac =
        e_frac * (Real(1.0) + (Real(2.0) * p.clEleFra * met_safe * fh_c) / (Real(1.0) + fh_c));
  }

  auto build_coords = [&](Real temp_log10, Real(&xs)[5]) noexcept {
    xs[0] = Real(0.0);
    xs[1] = Real(0.0);
    xs[2] = Real(0.0);
    xs[3] = Real(0.0);
    xs[4] = Real(0.0);
    if (tv.cl_rank == 1) {
      xs[0] = temp_log10;
    } else if (tv.cl_rank == 2) {
      xs[0] = log_n_h;
      xs[1] = temp_log10;
    } else if (tv.cl_rank == 3) {
      xs[0] = log_n_h;
      xs[1] = log_Z;
      xs[2] = temp_log10;
    } else if (tv.cl_rank == 4) {
      xs[0] = log_n_h;
      xs[1] = log_Z;
      xs[2] = log_e_frac;
      xs[3] = temp_log10;
    } else {
      xs[0] = log_n_h;
      xs[1] = log_Z;
      xs[2] = log_e_frac;
      xs[3] = p.zr;
      xs[4] = temp_log10;
    }
  };

  Real xs[5]{};
  build_coords(log10tem, xs);
  Real edot_met =
      -rc_pow10(rc_cloudy_interp_nd(tv, tv.cl_cooling, xs[0], xs[1], xs[2], xs[3], xs[4]));
  if (p.iClHeat == 1 && tv.cl_heating != nullptr) {
    edot_met += rc_pow10(rc_cloudy_interp_nd(tv, tv.cl_heating, xs[0], xs[1], xs[2], xs[3], xs[4]));
  }
  if (p.icmbTfloor == 1 && (log10tem - log10_tCMB) < Real(2.0)) {
    Real xs_cmb[5]{};
    build_coords(log10_tCMB, xs_cmb);
    edot_met += rc_pow10(rc_cloudy_interp_nd(tv, tv.cl_cooling, xs_cmb[0], xs_cmb[1], xs_cmb[2],
                                             xs_cmb[3], xs_cmb[4]));
  }
  if (tv.cl_rank > 3) {
    edot_met *= cl_e_frac;
  }
  return edot_met * rhoH * d;
}

}  // namespace enzo::cooling

#endif  // ENZO_TESTS_UNIT_CLOUDY_INTERP_TEST_REF_H_
