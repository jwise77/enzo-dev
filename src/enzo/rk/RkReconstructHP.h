/***********************************************************************
/
/  HIGHER-ORDER FINITE-VOLUME RECONSTRUCTION & CHARACTERISTIC PROJECTION
/
/  PURPOSE:
/    Single-source CPU/GPU (OpenMP target, maxLOCAL = 0) variable-order
/    1D reconstruction kernels and register-free closed-form characteristic
/    projections for HD_RK and MHD_RK:
/      - 3rd-order energy-stable WENO3 (Yamaleev & Carpenter 2009)
/      - 5th-order WENO5-Z (Borges et al. 2008, Eq. 42)
/      - 5th-order PPM5 (Mignone 2014, Eqs. 45-46, B.4) + CW84 flattening
/      - Closed-form 5-wave hydro & 7+2-wave Dedner-MHD characteristic
/        projection on primitive differences (Stone et al. 2008 App. A;
/        Dedner et al. 2002)
/
/  REFERENCES:
/    Colella & Woodward (1984), JCP 54, 174
/    Jiang & Shu (1996), JCP 126, 202
/    Dedner et al. (2002), JCP 175, 645
/    Borges et al. (2008), JCP 227, 3191
/    Colella & Sekora (2008), JCP 227, 7069
/    Stone et al. (2008), ApJS 178, 137
/    Yamaleev & Carpenter (2009), JCP 228, 4248
/    Mignone (2014), JCP 270, 784
/
************************************************************************/

#ifndef ENZO_RK_RECONSTRUCT_HP_H_
#define ENZO_RK_RECONSTRUCT_HP_H_

#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"
#include "typedefs.h"

namespace enzo::rk::hp {

ENZO_BEGIN_DECLARE_TARGET

/* ---------- 3rd-order energy-stable WENO3 (Yamaleev & Carpenter 2009) ---------- */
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

  /* Precision-aware floor and ratio cap to avoid FP32 underflow / overflow. */
  constexpr T eps = (sizeof(T) == 4) ? T(1.0e-18) : T(1.0e-40);
  constexpr T cap = (sizeof(T) == 4) ? T(1.0e6) : T(1.0e70);
  const T tau5 = enzo::abs(beta0 - beta2);
  const T bz0 = enzo::min(tau5 / (beta0 + eps), cap);
  const T bz1 = enzo::min(tau5 / (beta1 + eps), cap);
  const T bz2 = enzo::min(tau5 / (beta2 + eps), cap);
  const T w0 = bz0 * bz0;
  const T w1 = bz1 * bz1;
  const T w2 = bz2 * bz2;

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
  const T d2_c = qm1 - T(2.0) * q0 + qp1;
  const T d2_l = qm2 - T(2.0) * qm1 + q0;
  const T d2_r = q0 - T(2.0) * qp1 + qp2;
  const T abs_l = enzo::abs(d2_l);
  const T abs_c = enzo::abs(d2_c);
  const T abs_r = enzo::abs(d2_r);
  const T d2_min = enzo::min(abs_c, enzo::min(abs_l, abs_r));
  const T d2_max = enzo::max(abs_c, enzo::max(abs_l, abs_r));
  const bool smooth_ext =
      (d2_c * d2_l > T(0.0)) && (d2_c * d2_r > T(0.0)) && (d2_max <= T(8.0) * d2_min);

  /* Enforce face bounds [min(q0, q±1), max(q0, q±1)] outside smooth extrema. */
  if (!smooth_ext) {
    const T lo_l = enzo::min(qm1, q0);
    const T hi_l = enzo::max(qm1, q0);
    const T lo_r = enzo::min(q0, qp1);
    const T hi_r = enzo::max(q0, qp1);
    al = enzo::min(hi_l, enzo::max(lo_l, al));
    ar = enzo::min(hi_r, enzo::max(lo_r, ar));
  }

  T dqp = ar - q0;
  T dqm = q0 - al;
  if (dqp * dqm <= T(0.0)) {
    /* Smooth extremum check using exact parabolic curvature q'' = 6*(al - 2*q0 + ar). */
    const T d2_p = T(6.0) * (al - T(2.0) * q0 + ar);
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
  if (smooth_ext) {
    /* Preserve positivity on strictly positive stencils when smooth extremum dips below zero. */
    const T s_min = enzo::min(enzo::min(qm2, qm1), enzo::min(q0, enzo::min(qp1, qp2)));
    if (s_min > T(0.0) && (al <= T(0.0) || ar <= T(0.0))) {
      al = enzo::min(enzo::max(qm1, q0), enzo::max(enzo::min(qm1, q0), al));
      ar = enzo::min(enzo::max(q0, qp1), enzo::max(enzo::min(q0, qp1), ar));
    }
    /* Leave genuine smooth-curvature monotone parabolas unclipped to preserve 5th order. */
    return;
  }
  /* Standard CW84 parabolic overshoot clamping outside smooth extrema. */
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
   Returns flatten weight f in [0, 1] where 0 = no flattening, 1 = drop to piecewise constant. */
template <typename T>
inline T cw84_flattening_factor(T pm2, T pm1, T pp1, T pp2, T vm1, T vp1) noexcept {
  constexpr T omega1 = T(0.75);
  constexpr T omega2 = T(10.0);
  constexpr T eps_p = T(0.33);

  const T dp1 = pp1 - pm1;
  const T dp2 = pp2 - pm2;
  const T p_min = enzo::min(pm1, pp1);
  if (!(vp1 < vm1 && enzo::abs(dp1) > eps_p * p_min)) {
    return T(0.0);
  }
  constexpr T tiny_p = (sizeof(T) == 4) ? T(1.0e-20) : T(1.0e-30);
  const T ratio = enzo::abs(dp1) / enzo::max(enzo::abs(dp2), tiny_p);
  return enzo::min(T(1.0), enzo::max(T(0.0), omega2 * (ratio - omega1)));
}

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
                                  T &q_plus_left, T &q_minus_right) noexcept {
  if (recon == WENO3) {
    weno3_cell(qm1, q0, qp1, q_plus_left, q_minus_right);
  } else if (recon == WENO5) {
    wenoz5_cell(qm2, qm1, q0, qp1, qp2, q_plus_left, q_minus_right);
  } else if (recon == PPM5) {
    ppm5_cell(qm2, qm1, q0, qp1, qp2, flat_f, q_plus_left, q_minus_right);
  } else {
    q_plus_left = q0;
    q_minus_right = q0;
  }
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::rk::hp

#endif  // ENZO_RK_RECONSTRUCT_HP_H_
