/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU TIME-WEIGHTED ADAPTIVE BORIS MHD LIMITER
/
/  PURPOSE:
/    Pure-POD, zero-global, zero-allocation target-offloadable kernels
/    implementing the cell-by-cell symmetric-hyperbolic adaptive Boris
/    correction of He (2026, arXiv:2612.00378):
/      - Eq. (17): Cancellation-free Boris fast characteristic roots
/      - Eq. (19): Fastest signal-speed magnitude S(mu_A, |u_n|, c_f)
/      - Eqs. (21, 22, 25): Cell-by-cell minimum inertia rho_A >= 0
/      - Shared signal-speed budget S_* = C * h / dt
/
/  REFERENCE:
/    Chong-Chong He (2026), "An adaptive Boris correction for
/    magnetohydrodynamics", arXiv:2612.00378.
/
************************************************************************/

#ifndef ENZO_RK_BORIS_H_
#define ENZO_RK_BORIS_H_

#include "EnzoTarget.h"
#include "EnzoTypes.h"

namespace enzo::rk::boris {

ENZO_BEGIN_DECLARE_TARGET

// Computes the floor dimensionless inertia factor mu_{A,floor} = 1 + B^2 / (rho * c_{B,0}^2)
// (He 2026, Eq. 21). Returns 1.0 when B^2 == 0 or inputs are non-positive.
inline Real mu_a_floor(Real rho, Real b2, Real c_boris_floor) noexcept {
  if (!(rho > Real(0.0)) || !(b2 > Real(0.0)) || !(c_boris_floor > Real(0.0))) {
    return Real(1.0);
  }
  return Real(1.0) + b2 / (rho * c_boris_floor * c_boris_floor);
}

// Evaluates the exact Boris fast characteristic roots (lam_m <= lam_p) of
// (mu_A * lambda - u_n) * (lambda - u_n) = c_f^2 (He 2026, Eqs. 16-17).
// Uses rationalized subtraction for the smaller-magnitude root to eliminate
// catastrophic cancellation at large mu_A and small c_f / |u_n|.
inline void fast_roots(Real mu_a, Real u_n, Real cf, Real &lam_m, Real &lam_p) noexcept {
  if (!(mu_a > Real(1.0))) {
    lam_m = u_n - cf;
    lam_p = u_n + cf;
    return;
  }
  const Real au = enzo::abs(u_n);
  const Real cf_pos = (cf > Real(0.0)) ? cf : Real(0.0);
  const Real diff = (mu_a - Real(1.0)) * au;
  const Real disc = enzo::sqrt(diff * diff + Real(4.0) * mu_a * cf_pos * cf_pos);
  const Real inv_2mu = Real(0.5) / mu_a;
  const Real l_big = ((Real(1.0) + mu_a) * au + disc) * inv_2mu;
  const Real denom = disc + diff;
  const Real l_small =
      (denom > Real(0.0)) ? ((au - (Real(2.0) * mu_a * cf_pos * cf_pos) / denom) / mu_a) : Real(0.0);
  if (u_n >= Real(0.0)) {
    lam_p = l_big;
    lam_m = l_small;
  } else {
    lam_p = -l_small;
    lam_m = -l_big;
  }
}

// Evaluates the fastest Boris signal-speed magnitude S(mu_A, |u_n|, c_f)
// (He 2026, Eq. 19). Recovers |u_n| + c_f identically when mu_A <= 1.
inline Real max_signal_speed(Real mu_a, Real abs_u, Real cf) noexcept {
  const Real au = (abs_u > Real(0.0)) ? abs_u : Real(0.0);
  const Real cf_pos = (cf > Real(0.0)) ? cf : Real(0.0);
  if (!(mu_a > Real(1.0))) {
    return au + cf_pos;
  }
  const Real diff = (mu_a - Real(1.0)) * au;
  const Real disc = enzo::sqrt(diff * diff + Real(4.0) * mu_a * cf_pos * cf_pos);
  return ((Real(1.0) + mu_a) * au + disc) / (Real(2.0) * mu_a);
}

// Evaluates the signal-speed budget S_* = cfl * h_phys / dt.
inline Real signal_speed_budget(Real cfl, Real h_phys, Real dt) noexcept {
  if (!(dt > Real(0.0)) || !(h_phys > Real(0.0)) || !(cfl > Real(0.0))) {
    return Real(0.0);
  }
  return cfl * h_phys / dt;
}

// Computes the cell-local minimum electromagnetic inertia rho_A >= 0 (He 2026,
// Eqs. 21, 22, 25). Returns 0 identically wherever w + c_f <= S_* (exact ideal
// MHD). Uses factored (mu_need - 1) = (w + c_f - S_*)*(c_f + S_* - w) /
// (S_* * (S_* - w)) to prevent cancellation near the ideal-MHD threshold.
inline Real compute_rho_a(Real rho, Real b2, Real w, Real cf, Real s_star,
                          Real c_boris_floor) noexcept {
  if (!(rho > Real(0.0)) || !(b2 > Real(0.0)) || !(c_boris_floor > Real(0.0)) ||
      !(s_star > Real(0.0))) {
    return Real(0.0);
  }
  const Real w_pos = (w > Real(0.0)) ? w : Real(0.0);
  const Real cf_pos = (cf > Real(0.0)) ? cf : Real(0.0);
  if (w_pos + cf_pos <= s_star) {
    return Real(0.0);
  }
  const Real rho_a_floor = b2 / (c_boris_floor * c_boris_floor);
  if (!(rho_a_floor > Real(0.0))) {
    return Real(0.0);
  }
  if (!(s_star > w_pos)) {
    return rho_a_floor;
  }
  const Real ds = s_star - w_pos;
  const Real mu_need_m1 = (w_pos + cf_pos - s_star) * (cf_pos + ds) / (s_star * ds);
  if (!(mu_need_m1 > Real(0.0))) {
    return Real(0.0);
  }
  const Real rho_a_need = mu_need_m1 * rho;
  return (rho_a_need < rho_a_floor) ? rho_a_need : rho_a_floor;
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::rk::boris

#endif  // ENZO_RK_BORIS_H_
