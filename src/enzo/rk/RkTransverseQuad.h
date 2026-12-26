/***********************************************************************
/
/  4TH-ORDER TRANSVERSE FV QUADRATURE OPERATORS
/
/  PURPOSE:
/    Implements configurable face-state de-averaging and point-flux
/    re-averaging for true O(h^4) multidimensional finite-volume
/    accuracy, plus 4th-order centered velocity divergence for dual-energy
/    source terms.
/
/  REFERENCES:
/    Buchmuller & Helzel (2014), J. Sci. Comput. 61, 343
/    Felker & Stone (2018), JCP 375, 1365
/
************************************************************************/

#ifndef ENZO_RK_TRANSVERSE_QUAD_H_
#define ENZO_RK_TRANSVERSE_QUAD_H_

#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"

namespace enzo::rk::hp {

// OpenMP target region for 4th-order transverse FV quadrature operators (maxLOCAL = 0).
ENZO_BEGIN_DECLARE_TARGET

/* Computes the positivity limiter theta in [0, 1] such that
   val_c - (theta / 24) * lap >= floor_target (all inputs in code units).
   Register-only scalar helper safe on host CPU and OpenMP target GPU threads. */
template <typename T>
inline T transverse_positivity_theta(T val_c, T lap, T floor_target) noexcept {
  const T delta = T(1.0 / 24.0) * lap;
  const T candidate = val_c - delta;
  if (candidate >= floor_target || delta <= T(0.0)) {
    return T(1.0);
  }
  const T avail = val_c - floor_target;
  if (avail <= T(0.0)) {
    return T(0.0);
  }
  return enzo::min(T(1.0), enzo::max(T(0.0), avail / delta));
}

/* De-averages 1D face-averaged primitive state <W> to face-center point state W^pt
   using 2nd-order transverse Laplacians:
     W^pt = <W> - (theta / 24) * sum_perp (W_{+perp} - 2 W + W_{-perp})
   with local positivity clamping on density (idx 0) and pressure/eint (p_idx). */
template <typename T, int NMax>
inline void deaverage_face_state_transverse(int nc, int rank, const T w_c[NMax],
                                            const T w_t1m[NMax], const T w_t1p[NMax],
                                            const T w_t2m[NMax], const T w_t2p[NMax], T rho_floor,
                                            T p_floor, T w_pt[NMax], int p_idx = 1) noexcept {
  if (rank <= 1) {
    for (int f = 0; f < nc; ++f) {
      w_pt[f] = w_c[f];
    }
    return;
  }
  const T lap_rho = (w_t1p[0] - T(2.0) * w_c[0] + w_t1m[0]) +
                    ((rank > 2) ? (w_t2p[0] - T(2.0) * w_c[0] + w_t2m[0]) : T(0.0));
  const T rho_lim = enzo::max(rho_floor, T(0.1) * w_c[0]);
  T theta = transverse_positivity_theta(w_c[0], lap_rho, rho_lim);

  if (p_idx >= 0 && p_idx < nc) {
    const T lap_p = (w_t1p[p_idx] - T(2.0) * w_c[p_idx] + w_t1m[p_idx]) +
                    ((rank > 2) ? (w_t2p[p_idx] - T(2.0) * w_c[p_idx] + w_t2m[p_idx]) : T(0.0));
    const T p_lim = enzo::max(p_floor, T(0.1) * w_c[p_idx]);
    theta = enzo::min(theta, transverse_positivity_theta(w_c[p_idx], lap_p, p_lim));
  }

  const T coef = theta * T(1.0 / 24.0);
  for (int f = 0; f < nc; ++f) {
    const T lap = (w_t1p[f] - T(2.0) * w_c[f] + w_t1m[f]) +
                  ((rank > 2) ? (w_t2p[f] - T(2.0) * w_c[f] + w_t2m[f]) : T(0.0));
    w_pt[f] = w_c[f] - coef * lap;
  }
}

/* Re-averages pointwise Riemann flux F^pt to 4th-order face-averaged flux <F>:
     <F> = F^pt + (1 / 24) * sum_perp (F_{+perp} - 2 F^pt + F_{-perp}). */
template <typename T>
inline T reaverage_face_flux_scalar(int rank, T f_c, T f_t1m, T f_t1p, T f_t2m, T f_t2p) noexcept {
  if (rank <= 1) {
    return f_c;
  }
  const T lap =
      (f_t1p - T(2.0) * f_c + f_t1m) + ((rank > 2) ? (f_t2p - T(2.0) * f_c + f_t2m) : T(0.0));
  return f_c + T(1.0 / 24.0) * lap;
}

/* 4th-order centered derivative for dual-energy -P div(v) source term. */
template <typename T>
inline T deriv_4th_centered(T vm2, T vm1, T vp1, T vp2, T dx) noexcept {
  return (-vp2 + T(8.0) * vp1 - T(8.0) * vm1 + vm2) / (T(12.0) * dx);
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::rk::hp

#endif  // ENZO_RK_TRANSVERSE_QUAD_H_
