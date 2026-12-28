/***********************************************************************
/
/  HIGHER-ORDER FINITE-VOLUME RECONSTRUCTION & CHARACTERISTIC PROJECTION
/
/  PURPOSE:
/    Single-source CPU/GPU (OpenMP target, maxLOCAL = 0) variable-order
/    1D reconstruction kernels and register-free closed-form characteristic
/    projections for HD_RK and MHD_RK:
/      - 3rd-order WENO3-Z2 (Borges et al. 2008; Don & Borges 2013)
/      - 5th-order WENO5-Z (Borges et al. 2008, Eq. 42)
/      - 5th-order PPM5 (Mignone 2014, Eqs. 45-46, B.4) + CW84 flattening
/      - 5th-order MP5 (Suresh & Huynh 1997, Eqs. 2.1-2.30)
/      - Zhang & Shu (2010) positivity-preserving passive-scalar limiter
/      - Closed-form 5-wave hydro & 7+2-wave Dedner-MHD characteristic
/        projection on primitive differences (Stone et al. 2008 App. A;
/        Dedner et al. 2002)
/
/  REFERENCES:
/    Colella & Woodward (1984), JCP 54, 174
/    Jiang & Shu (1996), JCP 126, 202
/    Suresh & Huynh (1997), JCP 136, 83
/    Dedner et al. (2002), JCP 175, 645
/    Borges et al. (2008), JCP 227, 3191
/    Colella & Sekora (2008), JCP 227, 7069
/    Stone et al. (2008), ApJS 178, 137
/    Zhang & Shu (2010), JCP 229, 3091
/    Don & Borges (2013), JCP 250, 347
/    Mignone (2014), JCP 270, 784
/
************************************************************************/

#ifndef ENZO_RK_RECONSTRUCT_HP_H_
#define ENZO_RK_RECONSTRUCT_HP_H_

#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"
#include "HPRefinementParameters.h"
#include "typedefs.h"

namespace enzo::rk::hp {

ENZO_BEGIN_DECLARE_TARGET

/* ---------- 2nd-order PLM (Stone & Norman 1992 Van Leer / MC) ---------- */
template <typename T>
inline T plm_vanleer_slope(T dql, T dqr) noexcept {
  // Guard FP32 against trace-element product underflow (sqrt(FLT_MIN) ~ 1e-19); preserve the
  // FP64 product test (sqrt(DBL_MIN) ~ 1.5e-154) for bitwise parity with enzo4 answer tests.
  if constexpr (sizeof(T) <= 4) {
    if (!((dql > T(0.0) && dqr > T(0.0)) || (dql < T(0.0) && dqr < T(0.0)))) {
      return T(0.0);
    }
    return (T(2.0) * dql) * (dqr / (dql + dqr));
  } else {
    const T prod = dql * dqr;
    return (prod > T(0.0)) ? (T(2.0) * prod / (dql + dqr)) : T(0.0);
  }
}

/* Generalized Monotonized Central (MC) slope limiter (van Leer 1977; Colella 1985):
   division-free, SIMD-friendly, and honors Theta_Limiter (1.0 = minmod, 1.5 = default, 2.0 = MC). */
template <typename T>
inline T plm_slope_limited(T qm1, T q0, T qp1, T theta) noexcept {
  const T dql = q0 - qm1;
  const T dqr = qp1 - q0;
  if constexpr (sizeof(T) <= 4) {
    if (!((dql > T(0.0) && dqr > T(0.0)) || (dql < T(0.0) && dqr < T(0.0)))) {
      return T(0.0);
    }
  } else {
    if (!(dql * dqr > T(0.0))) {
      return T(0.0);
    }
  }
  const T abs_l = enzo::abs(dql);
  const T abs_r = enzo::abs(dqr);
  const T abs_c = T(0.5) * (abs_l + abs_r);
  const T mag = enzo::min(abs_c, theta * enzo::min(abs_l, abs_r));
  return (dql > T(0.0)) ? mag : -mag;
}

template <typename T>
inline void plm_cell(T qm1, T q0, T qp1, T theta, T &q_face_plus_left,
                     T &q_face_minus_right) noexcept {
  const T half_dq = T(0.5) * plm_slope_limited(qm1, q0, qp1, theta);
  q_face_plus_left = q0 + half_dq;
  q_face_minus_right = q0 - half_dq;
}

/* Primitive monotonicity guard after characteristic projection for PLM (Stone et al. 2008, Eq. 39).
   Bounds both q0 + half_dq and q0 - half_dq to [min(qm1, q0, qp1), max(qm1, q0, qp1)]. */
template <typename T>
inline T plm_enforce_prim_monotonicity(T qm1, T q0, T qp1, T half_dq) noexcept {
  const T q_max = enzo::max(q0, enzo::max(qm1, qp1));
  const T q_min = enzo::min(q0, enzo::min(qm1, qp1));
  const T max_half = enzo::min(q_max - q0, q0 - q_min);
  return enzo::max(-max_half, enzo::min(max_half, half_dq));
}

/* Primitive monotonicity guard after characteristic projection for PPM / PPM5 / WENO5
   (Stone et al. 2008 Sec. 4.2.3; Colella & Sekora 2008 smooth-extremum preservation). */
template <typename T>
inline void ppm_enforce_prim_monotonicity(T qm2, T qm1, T q0, T qp1, T qp2, T &q_plus,
                                          T &q_minus) noexcept {
  const T lo_r = enzo::min(q0, qp1);
  const T hi_r = enzo::max(q0, qp1);
  const T lo_l = enzo::min(qm1, q0);
  const T hi_l = enzo::max(qm1, q0);
  /* Fast path: interior monotone parabola already within neighbor bounds (95%+ of cells). */
  if (q_plus >= lo_r && q_plus <= hi_r && q_minus >= lo_l && q_minus <= hi_l &&
      (q_plus - q0) * (q0 - q_minus) > T(0.0)) {
    const T da = q_plus - q_minus;
    const T a6 = T(6.0) * (q0 - T(0.5) * (q_plus + q_minus));
    const T da2 = da * da;
    if (da * a6 > da2) {
      q_minus = T(3.0) * q0 - T(2.0) * q_plus;
    } else if (-da2 > da * a6) {
      q_plus = T(3.0) * q0 - T(2.0) * q_minus;
    }
    return;
  }
  // Colella & Sekora (2008) 5-point curvature check preserves genuine smooth extrema.
  const T d2_c = qm1 - T(2.0) * q0 + qp1;
  const T d2_l = qm2 - T(2.0) * qm1 + q0;
  const T d2_r = q0 - T(2.0) * qp1 + qp2;
  const T d2_p = T(6.0) * (q_minus - T(2.0) * q0 + q_plus);
  const T abs_l = enzo::abs(d2_l);
  const T abs_c = enzo::abs(d2_c);
  const T abs_r = enzo::abs(d2_r);
  const T d2_min = enzo::min(abs_c, enzo::min(abs_l, abs_r));
  const T d2_max = enzo::max(abs_c, enzo::max(abs_l, abs_r));
  const bool smooth_ext = (d2_c * d2_l > T(0.0)) && (d2_c * d2_r > T(0.0)) &&
                          (d2_max <= T(4.0) * d2_min) && (d2_c * d2_p > T(0.0)) &&
                          (enzo::abs(d2_p) <= T(1.25) * d2_max);
  if (smooth_ext) {
    const T s_min = enzo::min(enzo::min(qm2, qm1), enzo::min(q0, enzo::min(qp1, qp2)));
    if (!(s_min > T(0.0) && (q_plus <= T(0.5) * s_min || q_minus <= T(0.5) * s_min))) {
      return;
    }
  }
  // Outside smooth extrema (or near positivity loss), clamp faces and re-limit the parabola.
  q_plus = enzo::min(hi_r, enzo::max(lo_r, q_plus));
  q_minus = enzo::min(hi_l, enzo::max(lo_l, q_minus));
  if ((q_plus - q0) * (q0 - q_minus) <= T(0.0)) {
    q_plus = q0;
    q_minus = q0;
  } else {
    const T da = q_plus - q_minus;
    const T a6 = T(6.0) * (q0 - T(0.5) * (q_plus + q_minus));
    const T da2 = da * da;
    if (da * a6 > da2) {
      q_minus = T(3.0) * q0 - T(2.0) * q_plus;
    } else if (-da2 > da * a6) {
      q_plus = T(3.0) * q0 - T(2.0) * q_minus;
    }
  }
}

/* Gentle extremum-preserving primitive envelope guard after characteristic projection for
   WENO3 / WENO5: preserves full 3rd/5th-order accuracy on smooth waves and extrema while
   preventing high-Mach pre-shock spikes and negative states without parabolic distortion. */
template <typename T>
inline void weno_enforce_prim_bounds(T qm2, T qm1, T q0, T qp1, T qp2, T &q_plus,
                                     T &q_minus) noexcept {
  const T lo_r = enzo::min(q0, qp1);
  const T hi_r = enzo::max(q0, qp1);
  const T lo_l = enzo::min(qm1, q0);
  const T hi_l = enzo::max(qm1, q0);
  if (q_plus >= lo_r && q_plus <= hi_r && q_minus >= lo_l && q_minus <= hi_l) {
    return;
  }
  // Colella & Sekora (2008) 5-point curvature check preserves genuine smooth extrema.
  const T d2_c = qm1 - T(2.0) * q0 + qp1;
  const T d2_l = qm2 - T(2.0) * qm1 + q0;
  const T d2_r = q0 - T(2.0) * qp1 + qp2;
  const T d2_p = T(6.0) * (q_minus - T(2.0) * q0 + q_plus);
  const T abs_l = enzo::abs(d2_l);
  const T abs_c = enzo::abs(d2_c);
  const T abs_r = enzo::abs(d2_r);
  const T d2_min = enzo::min(abs_c, enzo::min(abs_l, abs_r));
  const T d2_max = enzo::max(abs_c, enzo::max(abs_l, abs_r));
  const bool smooth_ext = (d2_c * d2_l > T(0.0)) && (d2_c * d2_r > T(0.0)) &&
                          (d2_max <= T(4.0) * d2_min) && (d2_c * d2_p > T(0.0)) &&
                          (enzo::abs(d2_p) <= T(1.25) * d2_max);
  if (smooth_ext) {
    const T s_min = enzo::min(enzo::min(qm2, qm1), enzo::min(q0, enzo::min(qp1, qp2)));
    if (!(s_min > T(0.0) && (q_plus <= T(0.5) * s_min || q_minus <= T(0.5) * s_min))) {
      return;
    }
  }
  // Outside smooth extrema (or near positivity loss), clamp faces to neighbor bounds.
  q_plus = enzo::min(hi_r, enzo::max(lo_r, q_plus));
  q_minus = enzo::min(hi_l, enzo::max(lo_l, q_minus));
}

/* ---------- 3rd-order WENO3 (5-point WENO-Z smoothness indicator + 3-point fallback) ----------
   3-point overload: Yamaleev & Carpenter (2009) energy-stable weights for 3-cell stencils.
   5-point overload: uses 3rd-order linear candidate polynomials on {qm1,q0} and {q0,qp1}
   with 5-point curvature-aware smoothness indicators beta_k = d_k^2 + (1/3)*d2_k^2 and
   tau = (d2_r - d2_c)^2 + (d2_c - d2_l)^2 = O(h^6), achieving exact 3rd-order accuracy across
   all smooth extrema (including interface-aligned critical points) with zero scale hacks. */
template <typename T>
inline void weno3_cell(T qm1, T q0, T qp1, T &q_face_plus_left, T &q_face_minus_right) noexcept {
  const T d0 = q0 - qm1;
  const T d1 = qp1 - q0;
  const T beta0 = d0 * d0;
  const T beta1 = d1 * d1;
  const T tau3 = d1 - d0;
  const T tau2 = tau3 * tau3;
  const T q_scale = enzo::max(enzo::max(enzo::abs(qm1), enzo::abs(q0)), enzo::abs(qp1));
  constexpr T eps_floor = (sizeof(T) == 4) ? T(1.0e-18) : T(1.0e-40);
  constexpr T cap = (sizeof(T) == 4) ? T(1.0e12) : T(1.0e140);
  const T eps = enzo::max(eps_floor, T(1.0e-6) * q_scale * q_scale);
  const T w0 = enzo::min(tau2 / (beta0 + eps), cap);
  const T w1 = enzo::min(tau2 / (beta1 + eps), cap);

  constexpr T d_small = T(1.0 / 3.0);
  constexpr T d_large = T(2.0 / 3.0);

  /* Right face of cell i (i + 1/2, left state) */
  const T a0p = d_small * (T(1.0) + w0);
  const T a1p = d_large * (T(1.0) + w1);
  const T s0p = T(-0.5) * qm1 + T(1.5) * q0;
  const T s1p = T(0.5) * (q0 + qp1);
  q_face_plus_left = (a0p * s0p + a1p * s1p) / (a0p + a1p);

  /* Left face of cell i (i - 1/2, right state) */
  const T a0m = d_small * (T(1.0) + w1);
  const T a1m = d_large * (T(1.0) + w0);
  const T s0m = T(-0.5) * qp1 + T(1.5) * q0;
  const T s1m = T(0.5) * (q0 + qm1);
  q_face_minus_right = (a0m * s0m + a1m * s1m) / (a0m + a1m);
}

// 5-point WENO3-Z cell reconstruction in code units using curvature-aware smoothness indicators
// beta_k = d_k^2 + (1/12) d2_k^2 and O(h^6) tau. Outputs left state at i+1/2 (q_face_plus_left)
// and right state at i-1/2 (q_face_minus_right); register-only for CPU and OpenMP target GPU.
template <typename T>
inline void weno3_cell(T qm2, T qm1, T q0, T qp1, T qp2, T &q_face_plus_left,
                       T &q_face_minus_right) noexcept {
  const T d0 = q0 - qm1;
  const T d1 = qp1 - q0;
  const T d2_l = qm2 - T(2.0) * qm1 + q0;
  const T d2_c = qm1 - T(2.0) * q0 + qp1;
  const T d2_r = q0 - T(2.0) * qp1 + qp2;
  const T beta0 = d0 * d0 + T(1.0 / 12.0) * d2_l * d2_l;
  const T beta1 = d1 * d1 + T(1.0 / 12.0) * d2_r * d2_r;
  const T d3_l = d2_c - d2_l;
  const T d3_r = d2_r - d2_c;
  const T tau = d3_l * d3_l + d3_r * d3_r;
  constexpr T eps = (sizeof(T) == 4) ? T(1.0e-18) : T(1.0e-40);
  constexpr T cap = (sizeof(T) == 4) ? T(1.0e12) : T(1.0e140);
  const T w0 = enzo::min(tau / (beta0 + eps), cap);
  const T w1 = enzo::min(tau / (beta1 + eps), cap);

  constexpr T d_small = T(1.0 / 3.0);
  constexpr T d_large = T(2.0 / 3.0);

  /* Right face of cell i (i + 1/2, left state) */
  const T a0p = d_small * (T(1.0) + w0);
  const T a1p = d_large * (T(1.0) + w1);
  const T s0p = T(-0.5) * qm1 + T(1.5) * q0;
  const T s1p = T(0.5) * (q0 + qp1);
  q_face_plus_left = (a0p * s0p + a1p * s1p) / (a0p + a1p);

  /* Left face of cell i (i - 1/2, right state) */
  const T a0m = d_small * (T(1.0) + w1);
  const T a1m = d_large * (T(1.0) + w0);
  const T s0m = T(-0.5) * qp1 + T(1.5) * q0;
  const T s1m = T(0.5) * (q0 + qm1);
  q_face_minus_right = (a0m * s0m + a1m * s1m) / (a0m + a1m);
}

/* ---------- 5th-order WENO5-Z (Borges et al. 2008, Eqs. 9-11, 42) ---------- */
template <typename T>
inline void wenoz5_cell(T qm2, T qm1, T q0, T qp1, T qp2, T &q_face_plus_left,
                        T &q_face_minus_right) noexcept {
  constexpr T c1 = T(13.0 / 12.0);
  constexpr T c2 = T(0.25);

  const T d0a = qm2 - T(2.0) * qm1 + q0;
  const T d0b = qm2 - T(4.0) * qm1 + T(3.0) * q0;
  const T d1a = qm1 - T(2.0) * q0 + qp1;
  const T d1b = qm1 - qp1;
  const T d2a = q0 - T(2.0) * qp1 + qp2;
  const T d2b = T(3.0) * q0 - T(4.0) * qp1 + qp2;

  const T beta0 = c1 * d0a * d0a + c2 * d0b * d0b;
  const T beta1 = c1 * d1a * d1a + c2 * d1b * d1b;
  const T beta2 = c1 * d2a * d2a + c2 * d2b * d2b;

  /* Precision-aware floor and ratio cap (Borges et al. 2008 Eq. 25, q = 1). */
  constexpr T eps = (sizeof(T) == 4) ? T(1.0e-18) : T(1.0e-40);
  constexpr T cap = (sizeof(T) == 4) ? T(1.0e12) : T(1.0e140);
  const T tau5 = enzo::abs(beta0 - beta2);
  const T w0 = enzo::min(tau5 / (beta0 + eps), cap);
  const T w1 = enzo::min(tau5 / (beta1 + eps), cap);
  const T w2 = enzo::min(tau5 / (beta2 + eps), cap);

  const T a0p = T(0.1) * (T(1.0) + w0);
  const T a1 = T(0.6) * (T(1.0) + w1);
  const T a2p = T(0.3) * (T(1.0) + w2);
  const T p0p = T(2.0) * qm2 - T(7.0) * qm1 + T(11.0) * q0;
  const T p1p = -qm1 + T(5.0) * q0 + T(2.0) * qp1;
  const T p2p = T(2.0) * q0 + T(5.0) * qp1 - qp2;
  q_face_plus_left = (a0p * p0p + a1 * p1p + a2p * p2p) / (T(6.0) * (a0p + a1 + a2p));

  const T a0m = T(0.1) * (T(1.0) + w2);
  const T a2m = T(0.3) * (T(1.0) + w0);
  const T p0m = T(2.0) * qp2 - T(7.0) * qp1 + T(11.0) * q0;
  const T p1m = -qp1 + T(5.0) * q0 + T(2.0) * qm1;
  const T p2m = T(2.0) * q0 + T(5.0) * qm1 - qm2;
  q_face_minus_right = (a0m * p0m + a1 * p1m + a2m * p2m) / (T(6.0) * (a0m + a1 + a2m));
}

/* ---------- 5th-order PPM5 (Mignone 2014, Eqs. 45-46 & B.4) ---------- */
template <typename T>
inline T ppm5_edge(T qm2, T qm1, T q0, T qp1, T qp2) noexcept {
  return (T(2.0) * qm2 - T(13.0) * qm1 + T(47.0) * q0 + T(27.0) * qp1 - T(3.0) * qp2) *
         T(1.0 / 60.0);
}

/* Extremum-preserving parabolic limiter (Colella & Sekora 2008; Mignone 2014 Eq. 46). */
template <typename T>
inline void ppm5_limit_parabola(T qm2, T qm1, T q0, T qp1, T qp2, T &al, T &ar) noexcept {
  const T lo_l = enzo::min(qm1, q0);
  const T hi_l = enzo::max(qm1, q0);
  const T lo_r = enzo::min(q0, qp1);
  const T hi_r = enzo::max(q0, qp1);
  T dqp = ar - q0;
  T dqm = q0 - al;
  /* Fast path: strictly monotone parabola within neighbor bounds (90%+ of smooth cells). */
  if (al >= lo_l && al <= hi_l && ar >= lo_r && ar <= hi_r && dqp * dqm > T(0.0)) {
    const T adqp = enzo::abs(dqp);
    const T adqm = enzo::abs(dqm);
    if (adqp <= T(2.0) * adqm && adqm <= T(2.0) * adqp) {
      return;
    }
  }

  const T d2_c = qm1 - T(2.0) * q0 + qp1;
  const T d2_l = qm2 - T(2.0) * qm1 + q0;
  const T d2_r = q0 - T(2.0) * qp1 + qp2;
  const T abs_l = enzo::abs(d2_l);
  const T abs_c = enzo::abs(d2_c);
  const T abs_r = enzo::abs(d2_r);
  const T d2_min = enzo::min(abs_c, enzo::min(abs_l, abs_r));
  const T d2_max = enzo::max(abs_c, enzo::max(abs_l, abs_r));
  const bool smooth_ext =
      (d2_c * d2_l > T(0.0)) && (d2_c * d2_r > T(0.0)) && (d2_max <= T(4.0) * d2_min);

  /* Enforce face bounds [min(q0, q±1), max(q0, q±1)] outside smooth extrema. */
  if (!smooth_ext) {
    al = enzo::min(hi_l, enzo::max(lo_l, al));
    ar = enzo::min(hi_r, enzo::max(lo_r, ar));
    dqp = ar - q0;
    dqm = q0 - al;
  }

  const T d2_p = T(6.0) * (al - T(2.0) * q0 + ar);
  if (dqp * dqm <= T(0.0)) {
    /* Smooth extremum check using exact parabolic curvature q'' = 6*(al - 2*q0 + ar). */
    if (smooth_ext && d2_c * d2_p > T(0.0)) {
      const T lim = T(1.25) * d2_min;
      const T abs_p = enzo::abs(d2_p);
      if (abs_p > lim) {
        const T ratio = lim / abs_p;
        al = q0 + ratio * (al - q0);
        ar = q0 + ratio * (ar - q0);
      }
    } else {
      al = q0;
      ar = q0;
    }
    return;
  }
  if (smooth_ext && d2_c * d2_p > T(0.0) && enzo::abs(d2_p) <= T(1.25) * d2_max) {
    /* Preserve positivity on strictly positive stencils when smooth extremum dips below zero. */
    const T s_min = enzo::min(enzo::min(qm2, qm1), enzo::min(q0, enzo::min(qp1, qp2)));
    if (s_min > T(0.0) && (al <= T(0.0) || ar <= T(0.0))) {
      al = enzo::min(hi_l, enzo::max(lo_l, al));
      ar = enzo::min(hi_r, enzo::max(lo_r, ar));
    }
    /* Leave genuine smooth-curvature monotone parabolas unclipped to preserve 5th order. */
    return;
  }
  /* Standard CW84 parabolic overshoot clamping outside smooth-curvature regions. */
  al = enzo::min(hi_l, enzo::max(lo_l, al));
  ar = enzo::min(hi_r, enzo::max(lo_r, ar));
  dqp = ar - q0;
  dqm = q0 - al;
  if (dqp * dqm <= T(0.0)) {
    al = q0;
    ar = q0;
    return;
  }
  const T q6_diff = ar - al;
  const T rhs = T(3.0) * (q0 - T(0.5) * (al + ar));
  if (enzo::abs(dqp) >= T(2.0) * enzo::abs(dqm)) {
    ar = q0 + T(2.0) * dqm;
  } else if (enzo::abs(dqm) >= T(2.0) * enzo::abs(dqp)) {
    al = q0 - T(2.0) * dqp;
  } else if (q6_diff * rhs > q6_diff * q6_diff * T(0.5)) {
    al = T(3.0) * q0 - T(2.0) * ar;
  } else if (q6_diff * rhs < -q6_diff * q6_diff * T(0.5)) {
    ar = T(3.0) * q0 - T(2.0) * al;
  }
}

/* Colella & Woodward (1984) Appendix A directional flattening factor in [0, 1].
   Matches Colella & Woodward (1984) Eq. A.1 and Enzo PPM_DE calcdiss (signed dp1/dp2, min_p > 0).
   Returns flatten weight f in [0, 1] where 0 = no flattening, 1 = drop to piecewise constant. */
template <typename T>
inline T cw84_flattening_factor(T pm2, T pm1, T pp1, T pp2, T vm1, T vp1) noexcept {
  constexpr T omega1 = T(0.75);
  constexpr T omega2 = T(10.0);
  constexpr T eps_p = T(0.33);

  if (!(vp1 < vm1)) {
    return T(0.0);
  }
  const T dp1 = pp1 - pm1;
  const T p_min1 = enzo::min(pm1, pp1);
  if (!(enzo::abs(dp1) > eps_p * p_min1) || !(p_min1 > T(0.0))) {
    return T(0.0);
  }
  const T dp2 = pp2 - pm2;
  const T abs_dp2 = enzo::abs(dp2);
  const T p_min2 = enzo::min(pm2, pp2);
  constexpr T tiny_p = (sizeof(T) == 4) ? T(1.0e-20) : T(1.0e-30);
  T ratio = T(1.0);
  if (abs_dp2 > eps_p * p_min2 && abs_dp2 > tiny_p) {
    ratio = dp1 / dp2;
  }
  return enzo::min(T(1.0), enzo::max(T(0.0), omega2 * (ratio - omega1)));
}

/* Colella & Woodward (1984) Eqs. 1.14-1.17 uniform-grid contact steepening weight eta in [0, 1]
   for density only, using true pressure p (matches Enzo PPM_DE ppm_steepen_coeff). */
template <typename T>
inline T ppm_steepen_eta(T dm2, T dm1, T d0, T dp1, T dp2, T pm1, T pp1, T gamma) noexcept {
  constexpr T k0 = T(0.1);
  constexpr T eps_d = T(0.01);
  constexpr T eta1 = T(20.0);
  constexpr T eta2 = T(0.05);
  constexpr T tiny_v = (sizeof(T) == 4) ? T(1.0e-20) : T(1.0e-30);

  const T d2_m1 = d0 - T(2.0) * dm1 + dm2;
  const T d2_p1 = dp2 - T(2.0) * dp1 + d0;
  if (!(d2_m1 * d2_p1 < T(0.0))) {
    return T(0.0);
  }
  const T dd = dp1 - dm1;
  const T abs_dd = enzo::abs(dd);
  const T d_min = enzo::min(dm1, dp1);
  if (!(abs_dd > eps_d * enzo::min(enzo::abs(dp1), enzo::abs(dm1))) || !(d_min > tiny_v)) {
    return T(0.0);
  }
  const T p_min = enzo::min(pm1, pp1);
  if (!(p_min > tiny_v)) {
    return T(0.0);
  }
  if (!(k0 * gamma * abs_dd * p_min >= enzo::abs(pp1 - pm1) * d_min)) {
    return T(0.0);
  }
  const T eta0 = (d2_m1 - d2_p1) / (T(6.0) * dd);
  return enzo::max(T(0.0), enzo::min(eta1 * (eta0 - eta2), T(1.0)));
}

/* Colella & Woodward (1984) Eq. 1.14 density contact steepening blend. */
template <typename T>
inline void ppm_apply_contact_steepening(T qm2, T qm1, T q0, T qp1, T qp2, T steep_eta, T &q_plus,
                                         T &q_minus) noexcept {
  if (!(steep_eta > T(0.0))) {
    return;
  }
  const T dm1 = plm_vanleer_slope(qm1 - qm2, q0 - qm1);
  const T dp1 = plm_vanleer_slope(qp1 - q0, qp2 - qp1);
  const T al_st = qm1 + T(0.5) * dm1;
  const T ar_st = qp1 - T(0.5) * dp1;
  q_minus = (T(1.0) - steep_eta) * q_minus + steep_eta * al_st;
  q_plus = (T(1.0) - steep_eta) * q_plus + steep_eta * ar_st;
}

/* Fast-path extremum-preserving parabolic limiter for 4th-order PPM
   (Colella & Woodward 1984 Eq. 1.10; Colella & Sekora 2008).
   Skips 5-point curvature evaluation on smooth monotone interior cells where
   0.5 <= |ar - q0| / |q0 - al| <= 2.0 (which guarantees parabolic monotonicity). */
template <typename T>
inline void ppm_limit_parabola_fast(T qm2, T qm1, T q0, T qp1, T qp2, T &al, T &ar) noexcept {
  const T lo_l = enzo::min(qm1, q0);
  const T hi_l = enzo::max(qm1, q0);
  const T lo_r = enzo::min(q0, qp1);
  const T hi_r = enzo::max(q0, qp1);
  const T dqp = ar - q0;
  const T dqm = q0 - al;
  if (al >= lo_l && al <= hi_l && ar >= lo_r && ar <= hi_r && dqp * dqm > T(0.0)) {
    const T adqp = enzo::abs(dqp);
    const T adqm = enzo::abs(dqm);
    if (adqp <= T(2.0) * adqm && adqm <= T(2.0) * adqp) {
      return;
    }
    if (adqp > T(2.0) * adqm) {
      ar = q0 + T(2.0) * dqm;
    } else {
      al = q0 - T(2.0) * dqp;
    }
    return;
  }
  ppm5_limit_parabola(qm2, qm1, q0, qp1, qp2, al, ar);
}

/* 4th-order Colella & Woodward (1984) / Colella & Sekora (2008) symmetric PPM cell
   reconstruction on a 5-point stencil.
   Uses 4th-order face interpolation (7*(q_i+q_{i+1}) - (q_{i-1}+q_{i+2}))/12,
   optional CW84 contact steepening (density only, steep_eta > 0), extremum-preserving
   parabolic limiter (Colella & Sekora 2008), and CW84 shock flattening (flat_f). */
template <typename T>
inline void ppm_cell(T qm2, T qm1, T q0, T qp1, T qp2, T flat_f, T steep_eta, T &q_face_plus_left,
                     T &q_face_minus_right) noexcept {
  constexpr T c7_12 = T(7.0 / 12.0);
  constexpr T c1_12 = T(1.0 / 12.0);
  /* Mirror-symmetric 4th-order face values */
  T ar = c7_12 * (q0 + qp1) - c1_12 * (qm1 + qp2);
  T al = c7_12 * (q0 + qm1) - c1_12 * (qp1 + qm2);

  ppm_apply_contact_steepening(qm2, qm1, q0, qp1, qp2, steep_eta, ar, al);

  ppm_limit_parabola_fast(qm2, qm1, q0, qp1, qp2, al, ar);

  if (flat_f > T(0.0)) {
    al = flat_f * q0 + (T(1.0) - flat_f) * al;
    ar = flat_f * q0 + (T(1.0) - flat_f) * ar;
  }
  q_face_minus_right = al;
  q_face_plus_left = ar;
}

// 5th-order PPM5 reconstruction (Mignone 2014) in code units with extremum-preserving limiting
// and CW84 shock flattening weight flat_f in [0, 1]. Register-only on CPU/OpenMP target GPU.
template <typename T>
inline void ppm5_cell(T qm2, T qm1, T q0, T qp1, T qp2, T flat_f, T &q_face_plus_left,
                      T &q_face_minus_right) noexcept {
  T ar = ppm5_edge(qm2, qm1, q0, qp1, qp2);
  T al = ppm5_edge(qp2, qp1, q0, qm1, qm2);
  ppm5_limit_parabola(qm2, qm1, q0, qp1, qp2, al, ar);
  if (flat_f > T(0.0)) {
    al = flat_f * q0 + (T(1.0) - flat_f) * al;
    ar = flat_f * q0 + (T(1.0) - flat_f) * ar;
  }
  q_face_minus_right = al;
  q_face_plus_left = ar;
}

/* ---------- 5th-order MP5 (Suresh & Huynh 1997, JCP 136, 83, Eqs. 2.1-2.30) ---------- */
// Scale-free, multiplication-free two-argument minmod (immune to FP32 underflow/overflow).
template <typename T>
inline T mp5_minmod(T a, T b) noexcept {
  if (a > T(0) && b > T(0)) {
    return enzo::min(a, b);
  }
  if (a < T(0) && b < T(0)) {
    return enzo::max(a, b);
  }
  return T(0);
}

// Scale-free, multiplication-free four-argument minmod (immune to FP32 underflow/overflow).
template <typename T>
inline T mp5_minmod4(T a, T b, T c, T d) noexcept {
  if (a > T(0) && b > T(0) && c > T(0) && d > T(0)) {
    return enzo::min(enzo::min(a, b), enzo::min(c, d));
  }
  if (a < T(0) && b < T(0) && c < T(0) && d < T(0)) {
    return enzo::max(enzo::max(a, b), enzo::max(c, d));
  }
  return T(0);
}

// Scale-free, zero-division MP5 limiter (Suresh & Huynh 1997, Eqs. 2.12-2.30) for edge q_in
// at the right face (i+1/2^L) of stencil (qm2, qm1, q0, qp1, qp2). Pass reversed stencil for
// the left face (i-1/2^R). Uses exact <= 0 early exit (no epsilon bias across scales).
template <typename T>
inline T mp5_limit_edge(T q_in, T qm2, T qm1, T q0, T qp1, T qp2) noexcept {
  constexpr T alpha = T(4.0);
  const T q_mp = q0 + mp5_minmod(qp1 - q0, alpha * (q0 - qm1));
  const T dq_in = q_in - q0;
  const T dq_mp = q_in - q_mp;
  if ((dq_in >= T(0) && dq_mp <= T(0)) || (dq_in <= T(0) && dq_mp >= T(0))) {
    return q_in;
  }

  const T dm1 = qm2 - T(2) * qm1 + q0;
  const T d0 = qm1 - T(2) * q0 + qp1;
  const T dp1 = q0 - T(2) * qp1 + qp2;
  const T dm4_p = mp5_minmod4(T(4) * d0 - dp1, T(4) * dp1 - d0, d0, dp1);
  const T dm4_m = mp5_minmod4(T(4) * d0 - dm1, T(4) * dm1 - d0, d0, dm1);

  const T q_ul = q0 + alpha * (q0 - qm1);
  const T q_av = T(0.5) * (q0 + qp1);
  const T q_md = q_av - T(0.5) * dm4_p;
  const T q_lc = q0 + T(0.5) * (q0 - qm1) + T(4.0 / 3.0) * dm4_m;

  const T q_min =
      enzo::max(enzo::min(q0, enzo::min(qp1, q_md)), enzo::min(q0, enzo::min(q_ul, q_lc)));
  const T q_max =
      enzo::min(enzo::max(q0, enzo::max(qp1, q_md)), enzo::max(q0, enzo::max(q_ul, q_lc)));
  return enzo::max(q_min, enzo::min(q_max, q_in));
}

// 5th-order MP5-limited edge value at right face i+1/2^L from stencil (qm2, qm1, q0, qp1, qp2).
template <typename T>
inline T mp5_edge_limited(T qm2, T qm1, T q0, T qp1, T qp2) noexcept {
  const T q_or = ppm5_edge(qm2, qm1, q0, qp1, qp2);
  return mp5_limit_edge(q_or, qm2, qm1, q0, qp1, qp2);
}

// 5th-order MP5 cell reconstruction (Suresh & Huynh 1997) with CW84 flattening weight flat_f.
// Outputs q_face_plus_left = q_{i+1/2}^L and q_face_minus_right = q_{i-1/2}^R.
template <typename T>
inline void mp5_cell(T qm2, T qm1, T q0, T qp1, T qp2, T flat_f, T &q_face_plus_left,
                     T &q_face_minus_right) noexcept {
  T ql = mp5_edge_limited(qm2, qm1, q0, qp1, qp2);
  T qr = mp5_edge_limited(qp2, qp1, q0, qm1, qm2);
  if (flat_f > T(0)) {
    const T omf = T(1) - flat_f;
    ql = flat_f * q0 + omf * ql;
    qr = flat_f * q0 + omf * qr;
  }
  q_face_plus_left = ql;
  q_face_minus_right = qr;
}

// Primitive monotonicity-preserving guard after characteristic projection for MP5.
template <typename T>
inline void mp5_enforce_prim_bounds(T qm2, T qm1, T q0, T qp1, T qp2, T &qp_plus_left,
                                    T &qm_minus_right) noexcept {
  qp_plus_left = mp5_limit_edge(qp_plus_left, qm2, qm1, q0, qp1, qp2);
  qm_minus_right = mp5_limit_edge(qm_minus_right, qp2, qp1, q0, qm1, qm2);
}

// Single-source Zhang & Shu (2010, JCP 229, 3091) + MP5 curvature-aware passive-scalar limiter.
// Preserves exact 0.0 in unenriched vacuum, enforces non-negativity across 4-point Gauss-Lobatto
// quadrature points, and bounds face states by the 5-cell maximum q_hi5.
template <typename T>
inline void limit_passive_scalar_cell_zhang_shu(T qm2, T qm1, T q0, T qp1, T qp2, T &q_plus_left,
                                                T &q_minus_right) noexcept {
  if (!enzo::is_finite_bits(q0) || !(q0 > T(0))) {
    q_plus_left = T(0);
    q_minus_right = T(0);
    return;
  }
  if (!enzo::is_finite_bits(qm2) || !enzo::is_finite_bits(qm1) || !enzo::is_finite_bits(qp1) ||
      !enzo::is_finite_bits(qp2) || !enzo::is_finite_bits(q_plus_left) ||
      !enzo::is_finite_bits(q_minus_right)) {
    q_plus_left = q0;
    q_minus_right = q0;
    return;
  }
  q_plus_left = mp5_limit_edge(q_plus_left, qm2, qm1, q0, qp1, qp2);
  q_minus_right = mp5_limit_edge(q_minus_right, qp2, qp1, q0, qm1, qm2);
  const T q_hi5 =
      enzo::max(T(0), enzo::max(enzo::max(qm2, qm1), enzo::max(q0, enzo::max(qp1, qp2))));
  q_plus_left = enzo::min(q_plus_left, q_hi5);
  q_minus_right = enzo::min(q_minus_right, q_hi5);
  const T q_tilde = (T(6.0) * q0 - T(0.5) * (q_plus_left + q_minus_right)) * T(0.2);
  const T m_val = enzo::min(enzo::min(q_plus_left, q_minus_right), q_tilde);
  if (m_val < T(0)) {
    const T denom = q0 - m_val;
    const T theta = (denom > T(0)) ? enzo::min(T(1), q0 / denom) : T(0);
    q_plus_left = q0 + theta * (q_plus_left - q0);
    q_minus_right = q0 + theta * (q_minus_right - q0);
  }
  q_plus_left = enzo::max(T(0), q_plus_left);
  q_minus_right = enzo::max(T(0), q_minus_right);
}

/* ---------- Closed-Form 5-Wave Adiabatic Hydro Characteristic Projection ----------
   Stone et al. (2008), ApJS 178, 137, Appendix A Eqs. A10-A13.
   State ordering: [0]=rho, [1]=vn, [2]=vt1, [3]=vt2, [4]=P.
   Zero matrix storage — 8 scalar multiply-adds per state. */
template <typename T>
inline void hd_prim_to_char5(const T dW[5], T rho, T cs, T w[5]) noexcept {
  const T inv_cs2 = T(1.0) / (cs * cs);
  const T p_term = dW[4] * inv_cs2;
  const T v_term = dW[1] * rho / cs;
  w[0] = T(0.5) * (p_term - v_term); /* fast- */
  w[1] = dW[0] - p_term;             /* entropy */
  w[2] = dW[2];                      /* shear 1 */
  w[3] = dW[3];                      /* shear 2 */
  w[4] = T(0.5) * (p_term + v_term); /* fast+ */
}

// Inverse 5-wave adiabatic hydro projection (Stone et al. 2008 Eq. A13) mapping characteristic
// weights w[5] back to primitive deltas dW[5] = [rho, vn, vt1, vt2, P] in code units.
template <typename T>
inline void hd_char5_to_prim(const T w[5], T rho, T cs, T dW[5]) noexcept {
  const T cs2 = cs * cs;
  const T cs_over_rho = cs / rho;
  dW[0] = w[0] + w[1] + w[4];
  dW[1] = cs_over_rho * (w[4] - w[0]);
  dW[2] = w[2];
  dW[3] = w[3];
  dW[4] = cs2 * (w[0] + w[4]);
}

/* ---------- Closed-Form 7-Wave MHD Characteristic Projection ----------
   Stone et al. (2008), ApJS 178, 137, Appendix A Eqs. A14-A18 (primitive vars).
   State ordering: [0]=rho, [1]=vn, [2]=vt1, [3]=vt2, [4]=P, [5]=Bt1, [6]=Bt2.
   Includes exact B_perp = 0 and c_f = c_s degeneracy guards. */
template <typename T>
struct MhdEigen7 {
  T rho = T(1.0);
  T inv_rho = T(1.0);
  T sqrt_rho = T(1.0);
  T inv_sqrt_rho = T(1.0);
  T a = T(1.0);
  T a2 = T(1.0);
  T cf = T(1.0);
  T cs = T(1.0);
  T af = T(1.0);
  T as = T(0.0);
  T by_hat = T(1.0);
  T bz_hat = T(0.0);
  T sbx = T(1.0);
};

// Precomputes 7-wave adiabatic MHD speeds, renormalization weights (af, as), and transverse
// magnetic unit vectors from primitive state (rho, p, bx, by, bz) and gamma in code units.
// Guards B_perp -> 0 and cf = cs degeneracies; register-only for CPU and OpenMP target GPU.
template <typename T>
inline MhdEigen7<T> make_mhd_eigen7(T rho, T p, T bx, T by, T bz, T gamma) noexcept {
  MhdEigen7<T> e{};
  constexpr T tiny_v = (sizeof(T) == 4) ? T(1.0e-18) : T(1.0e-30);
  e.rho = enzo::max(rho, tiny_v);
  e.inv_rho = T(1.0) / e.rho;
  e.sqrt_rho = enzo::sqrt(e.rho);
  e.inv_sqrt_rho = T(1.0) / e.sqrt_rho;
  e.a2 = enzo::max(gamma * p * e.inv_rho, tiny_v);
  e.a = enzo::sqrt(e.a2);
  const T b2 = by * by + bz * bz;
  const T btx = bx * bx * e.inv_rho;
  const T btp = b2 * e.inv_rho;
  const T tot = e.a2 + btx + btp;
  const T disc = enzo::sqrt(enzo::max(tot * tot - T(4.0) * e.a2 * btx, T(0.0)));
  const T cf2 = T(0.5) * (tot + disc);
  const T cs2 = enzo::max(T(0.5) * (tot - disc), T(0.0));
  e.cf = enzo::sqrt(enzo::max(cf2, tiny_v));
  e.cs = enzo::sqrt(cs2);

  constexpr T deg_tol = (sizeof(T) == 4) ? T(1.0e-6) : T(1.0e-12);
  if (cf2 - cs2 <= deg_tol * cf2) {
    /* Isotropic / triple-umbilic degeneracy: cf = cs = a, B_perp ~ 0. */
    e.af = T(1.0);
    e.as = T(0.0);
  } else if (e.a2 >= cf2) {
    e.af = T(1.0);
    e.as = T(0.0);
  } else if (e.a2 <= cs2) {
    e.af = T(0.0);
    e.as = T(1.0);
  } else {
    const T inv_diff = T(1.0) / (cf2 - cs2);
    e.af = enzo::sqrt(enzo::max((e.a2 - cs2) * inv_diff, T(0.0)));
    e.as = enzo::sqrt(enzo::max((cf2 - e.a2) * inv_diff, T(0.0)));
  }

  const T b_perp = enzo::sqrt(b2);
  if (b_perp > tiny_v) {
    e.by_hat = by / b_perp;
    e.bz_hat = bz / b_perp;
  } else {
    e.by_hat = T(1.0);
    e.bz_hat = T(0.0);
  }
  e.sbx = (bx >= T(0.0)) ? T(1.0) : T(-1.0);
  return e;
}

// Projects 7 primitive deltas dW = [rho, vn, vt1, vt2, P, Bt1, Bt2] in code units onto MHD
// characteristic amplitudes w = [f-, A-, s-, S, s+, A+, f+] (Stone et al. 2008 Eqs. A14-A18).
// Uses precomputed MhdEigen7 e with zero matrix storage; CPU/OpenMP target GPU safe.
template <typename T>
inline void mhd_prim_to_char7(const T dW[7], const MhdEigen7<T> &e, T w[7]) noexcept {
  const T inv_2a2 = T(0.5) / e.a2;
  const T norm_v = e.rho * inv_2a2;
  const T b_dot_dv = e.by_hat * dW[2] + e.bz_hat * dW[3];
  const T b_dot_db = e.by_hat * dW[5] + e.bz_hat * dW[6];
  const T b_cross_dv = e.bz_hat * dW[2] - e.by_hat * dW[3];
  const T b_cross_db = e.bz_hat * dW[5] - e.by_hat * dW[6];

  const T f_p = inv_2a2 * e.af * dW[4] + inv_2a2 * e.as * e.a * e.sqrt_rho * b_dot_db;
  const T f_v = norm_v * (-e.af * e.cf * dW[1] + e.as * e.cs * e.sbx * b_dot_dv);
  const T s_p = inv_2a2 * e.as * dW[4] - inv_2a2 * e.af * e.a * e.sqrt_rho * b_dot_db;
  const T s_v = norm_v * (-e.as * e.cs * dW[1] - e.af * e.cf * e.sbx * b_dot_dv);

  /* 0: fast-, 1: alfven-, 2: slow-, 3: entropy, 4: slow+, 5: alfven+, 6: fast+ */
  w[0] = f_p + f_v;
  w[6] = f_p - f_v;
  w[2] = s_p + s_v;
  w[4] = s_p - s_v;
  w[3] = dW[0] - dW[4] / e.a2;
  w[1] = T(0.5) * (b_cross_dv + e.sbx * e.inv_sqrt_rho * b_cross_db);
  w[5] = T(0.5) * (b_cross_dv - e.sbx * e.inv_sqrt_rho * b_cross_db);
}

// Maps 7 MHD characteristic amplitudes w = [f-, A-, s-, S, s+, A+, f+] back to primitive deltas
// dW = [rho, vn, vt1, vt2, P, Bt1, Bt2] in code units via precomputed MhdEigen7 e.
// Register-only closed form safe on host CPU and OpenMP target GPU threads.
template <typename T>
inline void mhd_char7_to_prim(const T w[7], const MhdEigen7<T> &e, T dW[7]) noexcept {
  const T fp = w[0] + w[6];
  const T fm = w[6] - w[0];
  const T sp = w[2] + w[4];
  const T sm = w[4] - w[2];
  const T ap = w[1] + w[5];
  const T am = w[1] - w[5];

  const T v_par_b = e.inv_rho * (e.as * e.cs * e.sbx * (-fm) + e.af * e.cf * e.sbx * sm);
  const T b_par_b = e.inv_sqrt_rho * e.a * (e.as * fp - e.af * sp);

  dW[0] = w[3] + e.af * fp + e.as * sp;
  dW[1] = e.inv_rho * (e.af * e.cf * fm + e.as * e.cs * sm);
  dW[2] = e.by_hat * v_par_b + e.bz_hat * ap;
  dW[3] = e.bz_hat * v_par_b - e.by_hat * ap;
  dW[4] = e.a2 * (e.af * fp + e.as * sp);
  dW[5] = e.by_hat * b_par_b + e.bz_hat * (e.sbx * e.sqrt_rho * am);
  dW[6] = e.bz_hat * b_par_b - e.by_hat * (e.sbx * e.sqrt_rho * am);
}

/* Decoupled 2-wave Dedner GLM characteristic projection on (Bn, Phi). */
template <typename T>
inline void glm_prim_to_char2(T dBn, T dPhi, T c_h, T &wm, T &wp) noexcept {
  if (c_h > T(0.0)) {
    const T inv_ch = T(1.0) / c_h;
    wm = T(0.5) * (dBn + dPhi * inv_ch);
    wp = T(0.5) * (dBn - dPhi * inv_ch);
  } else {
    wm = dBn;
    wp = dPhi;
  }
}

// Inverse decoupled 2-wave Dedner GLM projection mapping (wm, wp) back to (dBn, dPhi) in code
// units using hyperbolic divergence-cleaning speed c_h (identity fallback when c_h <= 0).
template <typename T>
inline void glm_char2_to_prim(T wm, T wp, T c_h, T &dBn, T &dPhi) noexcept {
  if (c_h > T(0.0)) {
    dBn = wm + wp;
    dPhi = c_h * (wm - wp);
  } else {
    dBn = wm;
    dPhi = wp;
  }
}

/* Helper: reconstruct 1 scalar variable from 5-point stencil using selected recon enum. */
template <typename T>
inline void reconstruct_scalar_hp(int recon, T qm2, T qm1, T q0, T qp1, T qp2, T flat_f,
                                  T &q_plus_left, T &q_minus_right, T theta = T(1.5),
                                  T steep_eta = T(0.0)) noexcept {
  if (recon == PLM) {
    plm_cell(qm1, q0, qp1, theta, q_plus_left, q_minus_right);
  } else if (recon == PPM) {
    ppm_cell(qm2, qm1, q0, qp1, qp2, flat_f, steep_eta, q_plus_left, q_minus_right);
  } else if (recon == WENO3) {
    weno3_cell(qm2, qm1, q0, qp1, qp2, q_plus_left, q_minus_right);
    if (flat_f > T(0.0)) {
      q_plus_left = flat_f * q0 + (T(1.0) - flat_f) * q_plus_left;
      q_minus_right = flat_f * q0 + (T(1.0) - flat_f) * q_minus_right;
    }
  } else if (recon == WENO5) {
    wenoz5_cell(qm2, qm1, q0, qp1, qp2, q_plus_left, q_minus_right);
    if (flat_f > T(0.0)) {
      q_plus_left = flat_f * q0 + (T(1.0) - flat_f) * q_plus_left;
      q_minus_right = flat_f * q0 + (T(1.0) - flat_f) * q_minus_right;
    }
  } else if (recon == PPM5) {
    ppm5_cell(qm2, qm1, q0, qp1, qp2, flat_f, q_plus_left, q_minus_right);
  } else if (recon == MP5) {
    mp5_cell(qm2, qm1, q0, qp1, qp2, flat_f, q_plus_left, q_minus_right);
  } else {
    q_plus_left = q0;
    q_minus_right = q0;
  }
}

// Single-source cell-local shock trigger for demoting higher-order stencils (PPM, WENO3,
// WENO5, PPM5, MP5) to primitive PLM on shocked faces without extra memory loads.
// Evaluates max(lohner_indicator_5pt(rho), lohner_indicator_5pt(p), patch_shock_indicator(p, vn))
// and returns true on values > thresh or non-finite IEEE bit patterns (immune to target-fast).
template <typename T>
inline bool cell_shock_plm_triggered(T rm2, T rm1, T r0, T rp1, T rp2, T pm2, T pm1, T p0, T pp1,
                                     T pp2, T vm1, T vp1, T rho_floor, T p_floor,
                                     T thresh) noexcept {
  const T l_rho = enzo::hp::lohner_indicator_5pt(rm2, rm1, r0, rp1, rp2, rho_floor);
  const T l_p = enzo::hp::lohner_indicator_5pt(pm2, pm1, p0, pp1, pp2, p_floor);
  const T cw = enzo::hp::patch_shock_indicator(pm2, pm1, pp1, pp2, vm1, vp1);
  if (!enzo::is_finite_bits(l_rho) || !enzo::is_finite_bits(l_p) || !enzo::is_finite_bits(cw)) {
    return true;
  }
  return enzo::max(enzo::max(l_rho, l_p), cw) > thresh;
}

// Build 5-point hydrostatic pressure-perturbation stencil dp5_out[0..4] around center cell m = 2
// (Kappeli & Mishra 2016, A&A 587, A94) for uniform physical cell width h_phys = a * dx.
// Sets dp5_out[2] = 0 identically and outputs peq_plus_rface = p[2] + phi*0.5*rho[2]*g[2]*h_phys
// (right face of cell 2) and peq_minus_lface = p[2] - phi*0.5*rho[2]*g[2]*h_phys (left face).
// Applies a smooth C0 unresolved-scale-height positivity limiter phi in [0, 1] so strongly
// magnetized or radiatively cooled cells with dx >> H_P never extrapolate negative equilibrium
// pressures (preserving exact phi = 1 equilibrium whenever resolved).
template <typename T>
inline void build_hydrostatic_dp_stencil(const T rho5[5], const T p5[5], const T g5[5], T h_phys,
                                         T dp5_out[5], T &peq_plus_rface,
                                         T &peq_minus_lface) noexcept {
  const T half_h = T(0.5) * h_phys;
  const T peq2 = p5[2];
  const T d3 = half_h * (rho5[2] * g5[2] + rho5[3] * g5[3]);
  const T d4 = d3 + half_h * (rho5[3] * g5[3] + rho5[4] * g5[4]);
  const T d1 = -half_h * (rho5[1] * g5[1] + rho5[2] * g5[2]);
  const T d0 = d1 - half_h * (rho5[0] * g5[0] + rho5[1] * g5[1]);
  const T df = half_h * rho5[2] * g5[2];
  const T d_face = enzo::abs(df);
  const T min_d = enzo::min(T(0.0), enzo::min(enzo::min(d0, d1), enzo::min(d3, d4)));

  T phi = T(1.0);
  if (!(peq2 > T(0.0)) || !enzo::is_finite_bits(d0) || !enzo::is_finite_bits(d4) ||
      !enzo::is_finite_bits(d_face)) {
    phi = T(0.0);
  } else {
    const T r_face = d_face / (T(0.5) * peq2);
    const T r_sten = (-min_d) / (T(0.75) * peq2);
    const T r = enzo::max(r_face, r_sten);
    if (r >= T(2.0)) {
      phi = T(0.0);
    } else if (r > T(1.0)) {
      phi = T(2.0) - r;
    }
  }

  dp5_out[0] = p5[0] - (peq2 + phi * d0);
  dp5_out[1] = p5[1] - (peq2 + phi * d1);
  dp5_out[2] = T(0.0);
  dp5_out[3] = p5[3] - (peq2 + phi * d3);
  dp5_out[4] = p5[4] - (peq2 + phi * d4);
  peq_plus_rface = peq2 + phi * df;
  peq_minus_lface = peq2 - phi * df;
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::rk::hp

#endif  // ENZO_RK_RECONSTRUCT_HP_H_
