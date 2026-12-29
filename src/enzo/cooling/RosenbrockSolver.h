/***********************************************************************
/
/  L-STABLE ROSENBROCK-23 (ROS2) STIFF CHEMISTRY & COOLING ODE SOLVER
/
/  PURPOSE:
/    Single-source CPU/GPU linearly-implicit L-stable Rosenbrock-23
/    (ROS2; Verwer et al. 1999) stiff ODE integrator for Enzo's 6-, 9-,
/    and 12-species primordial chemical networks (both coupled with
/    radiative heating/cooling and rate-only at fixed gas temperature).
/
/    Ported from Pasta's RosenbrockSolver architecture:
/      - Compile-time sized M x M matrices (M in {6,7,9,10,12,13}) with
/        inlined partial-pivoting LU decomposition (no heap allocations
/        and no Newton iterations).
/      - Internal state, mass-action fluxes, Jacobian, and LU linear
/        algebra run in double precision so stiff networks (cond(A) > 1e8,
/        such as dense 3-body H2 formation) remain well-conditioned even
/        in ENZO_PRECISION=32 (float) builds.
/      - Precision-aware finite-difference Jacobian evaluated against
/        Enzo's single-source RateCoolKernels rate/cooling evaluators at
/        instantaneous T(y).
/      - Stiffly filtered embedded error estimate with adaptive substep
/        control, thermal-collapse rejection, and elemental/charge
/        conservation after every accepted substep.
/
************************************************************************/

#ifndef ENZO_ROSENBROCK_SOLVER_H_
#define ENZO_ROSENBROCK_SOLVER_H_

#include <cmath>
#include <cstddef>
#include <cstdint>

#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"
#include "cooling/RateCoolKernels.h"

namespace enzo::cooling {

ENZO_BEGIN_DECLARE_TARGET

/* State vector indices in Enzo proper-scaled code units (mass densities except de). */
inline constexpr int kRosHI = 0;
inline constexpr int kRosHII = 1;
inline constexpr int kRosHeI = 2;
inline constexpr int kRosHeII = 3;
inline constexpr int kRosHeIII = 4;
inline constexpr int kRosDe = 5;
inline constexpr int kRosHM = 6;
inline constexpr int kRosH2I = 7;
inline constexpr int kRosH2II = 8;
inline constexpr int kRosDI = 9;
inline constexpr int kRosDII = 10;
inline constexpr int kRosHDI = 11;

/* L-stable ROS2 parameter gamma = 1 - 1/sqrt(2) (Verwer et al. 1999). */
inline constexpr double kRos2Gamma = 0.29289321881345248;

/* Partial-pivoting in-place LU factorization (P * A = L * U) for compile-time size kM. */
template <int kM>
inline void rc_ros_factor_lu(double A[kM][kM], int perm[kM]) noexcept {
  for (int i = 0; i < kM; ++i) {
    perm[i] = i;
  }
  for (int i = 0; i < kM; ++i) {
    int p = i;
    double max_val = enzo::abs(A[i][i]);
    for (int row = i + 1; row < kM; ++row) {
      const double val = enzo::abs(A[row][i]);
      if (val > max_val) {
        max_val = val;
        p = row;
      }
    }
    perm[i] = p;
    if (p != i) {
      for (int col = 0; col < kM; ++col) {
        const double tmp = A[i][col];
        A[i][col] = A[p][col];
        A[p][col] = tmp;
      }
    }
    double pivot = A[i][i];
    if (!(enzo::abs(pivot) >= 1.0e-30)) {
      pivot = (pivot >= 0.0) ? 1.0e-30 : -1.0e-30;
      A[i][i] = pivot;
    }
    const double inv_p = 1.0 / pivot;
    for (int row = i + 1; row < kM; ++row) {
      const double factor = A[row][i] * inv_p;
      A[row][i] = factor;
      for (int col = i + 1; col < kM; ++col) {
        A[row][col] -= factor * A[i][col];
      }
    }
  }
}

/* In-place forward/backward substitution solving A * x = b using LU factors from rc_ros_factor_lu
   (P * A = L * U, so all row permutations are applied to b before solving L * y = P * b). */
template <int kM>
inline void rc_ros_solve_lu(const double A[kM][kM], const int perm[kM], double x[kM]) noexcept {
  for (int i = 0; i < kM; ++i) {
    if (perm[i] != i) {
      const double tmp = x[i];
      x[i] = x[perm[i]];
      x[perm[i]] = tmp;
    }
  }
  for (int i = 0; i < kM; ++i) {
    for (int row = i + 1; row < kM; ++row) {
      x[row] -= A[row][i] * x[i];
    }
  }
  for (int i = kM - 1; i >= 0; --i) {
    double sum = x[i];
    for (int col = i + 1; col < kM; ++col) {
      sum -= A[i][col] * x[col];
    }
    x[i] = sum / A[i][i];
  }
}

/* Compute Enzo number-density proxy n_tot (proper code units) for gas temperature floor u_floor. */
template <int kNsp>
inline double rc_ros_ntot(const RateCoolParams &p, const double *y, double metal) noexcept {
  double n_tot = 0.25 * (enzo::max(y[kRosHeI], 0.0) + enzo::max(y[kRosHeII], 0.0) +
                         enzo::max(y[kRosHeIII], 0.0)) +
                 enzo::max(y[kRosHI], 0.0) + enzo::max(y[kRosHII], 0.0) + enzo::max(y[kRosDe], 0.0);
  if constexpr (kNsp >= 9) {
    n_tot += enzo::max(y[kRosHM], 0.0) +
             0.5 * (enzo::max(y[kRosH2I], 0.0) + enzo::max(y[kRosH2II], 0.0));
  }
  if (p.imetal == 1) {
    n_tot += enzo::max(metal, 0.0) / 16.0;
  }
  return enzo::max(n_tot, static_cast<double>(p.tiny_val));
}

/* Compute specific internal energy corresponding to p.temstart at current composition,
   accounting for molecular hydrogen internal degrees of freedom (gamma_eff) when kNsp >= 9. */
template <int kNsp>
inline double rc_ros_u_floor(const RateCoolParams &p, const double *y, double d,
                             double metal) noexcept {
  const double n_tot = rc_ros_ntot<kNsp>(p, y, metal);
  const double tiny_d = static_cast<double>(p.tiny_val);
  double gm1_eff = static_cast<double>(p.gamma) - 1.0;
  if constexpr (kNsp >= 9) {
    const Real nH2 =
        static_cast<Real>(0.5 * (enzo::max(y[kRosH2I], 0.0) + enzo::max(y[kRosH2II], 0.0)));
    const Real nother = static_cast<Real>(
        0.25 * (enzo::max(y[kRosHeI], 0.0) + enzo::max(y[kRosHeII], 0.0) +
                enzo::max(y[kRosHeIII], 0.0)) +
        enzo::max(y[kRosHI], 0.0) + enzo::max(y[kRosHII], 0.0) + enzo::max(y[kRosDe], 0.0));
    const Real gamma2 = enzo::eos::compute_h2_gamma_eff(p.temstart, nother, nH2, p.gamma);
    if (enzo::abs(p.gamma - Real(1.0)) > Real(10.0) * enzo::real_epsilon) {
      gm1_eff = static_cast<double>(gamma2) - 1.0;
    }
  }
  const double denom = enzo::max(static_cast<double>(p.utem) * gm1_eff * d, tiny_d);
  return enzo::max((static_cast<double>(p.temstart) * n_tot) / denom, tiny_d);
}

/* Load species state y[0..kNsp-1] from StiffCellWorkItem st. */
template <int kNsp>
inline void rc_ros_pack_species(const StiffCellWorkItem &st, double *y) noexcept {
  y[kRosHI] = enzo::max(static_cast<double>(st.HI), 0.0);
  y[kRosHII] = enzo::max(static_cast<double>(st.HII), 0.0);
  y[kRosHeI] = enzo::max(static_cast<double>(st.HeI), 0.0);
  y[kRosHeII] = enzo::max(static_cast<double>(st.HeII), 0.0);
  y[kRosHeIII] = enzo::max(static_cast<double>(st.HeIII), 0.0);
  y[kRosDe] = enzo::max(static_cast<double>(st.de), 0.0);
  if constexpr (kNsp >= 9) {
    y[kRosHM] = enzo::max(static_cast<double>(st.HM), 0.0);
    y[kRosH2I] = enzo::max(static_cast<double>(st.H2I), 0.0);
    y[kRosH2II] = enzo::max(static_cast<double>(st.H2II), 0.0);
  }
  if constexpr (kNsp >= 12) {
    y[kRosDI] = enzo::max(static_cast<double>(st.DI), 0.0);
    y[kRosDII] = enzo::max(static_cast<double>(st.DII), 0.0);
    y[kRosHDI] = enzo::max(static_cast<double>(st.HDI), 0.0);
  }
}

/* Enforce exact H/He/D mass conservation and charge neutrality in-place on double y[0..kNsp-1],
   matching rc_make_consistent (coupled) or rc_make_consistent_rate (rate-only). */
template <int kNsp, bool kHasEnergy>
inline void rc_ros_enforce_conservation(const RateCoolParams &p, double d, double metal,
                                        double *y) noexcept {
  const double tiny_d = static_cast<double>(p.tiny_val);
  y[kRosHI] = enzo::max(y[kRosHI], tiny_d);
  y[kRosHII] = enzo::max(y[kRosHII], tiny_d);
  y[kRosHeI] = enzo::max(y[kRosHeI], tiny_d);
  y[kRosHeII] = enzo::max(y[kRosHeII], tiny_d);
  y[kRosHeIII] = enzo::max(y[kRosHeIII], 1.0e-5 * tiny_d);
  double totalH = y[kRosHI] + y[kRosHII];
  const double totalHe = y[kRosHeI] + y[kRosHeII] + y[kRosHeIII];
  if constexpr (kNsp >= 9) {
    y[kRosHM] = enzo::max(y[kRosHM], tiny_d);
    y[kRosH2I] = enzo::max(y[kRosH2I], tiny_d);
    y[kRosH2II] = enzo::max(y[kRosH2II], tiny_d);
    totalH += y[kRosHM] + y[kRosH2I] + y[kRosH2II];
  }
  /* Renormalize H and He families to their primordial mass fractions (fh, 1 - fh). */
  const double fh = static_cast<double>(p.fh);
  const double metalfree = kHasEnergy ? ((p.imetal == 1) ? (d - metal) : d) : (totalH + totalHe);
  const double correctH = fh * metalfree / totalH;
  y[kRosHI] *= correctH;
  y[kRosHII] *= correctH;
  const double correctHe = (1.0 - fh) * metalfree / totalHe;
  y[kRosHeI] *= correctHe;
  y[kRosHeII] *= correctHe;
  y[kRosHeIII] *= correctHe;
  if constexpr (kNsp >= 9) {
    y[kRosHM] *= correctH;
    y[kRosH2I] *= correctH;
    y[kRosH2II] *= correctH;
  }
  /* Enforce deuterium mass conservation DI + DII + (2/3)*HDI = fh * dtoh * mf_d. */
  if constexpr (kNsp >= 12) {
    y[kRosDI] = enzo::max(y[kRosDI], tiny_d);
    y[kRosDII] = enzo::max(y[kRosDII], tiny_d);
    y[kRosHDI] = enzo::max(y[kRosHDI], tiny_d);
    const double totalD = y[kRosDI] + y[kRosDII] + (2.0 / 3.0) * y[kRosHDI];
    const double mf_d = kHasEnergy ? metalfree : (totalH + totalHe + totalD);
    const double correctD = fh * static_cast<double>(p.dtoh) * mf_d / totalD;
    y[kRosDI] *= correctD;
    y[kRosDII] *= correctD;
    y[kRosHDI] *= correctD;
  }
  /* Recompute charge-neutral electron density from ionic species. */
  double de_v = y[kRosHII] + 0.25 * y[kRosHeII] + 0.5 * y[kRosHeIII];
  if constexpr (kNsp >= 9) {
    de_v = de_v - y[kRosHM] + 0.5 * y[kRosH2II];
  }
  y[kRosDe] = enzo::max(de_v, tiny_d);
}

/* Store double species state y[0..kNsp-1] back into StiffCellWorkItem st. */
template <int kNsp>
inline void rc_ros_unpack_species(const double *y, StiffCellWorkItem &st) noexcept {
  st.HI = static_cast<Real>(y[kRosHI]);
  st.HII = static_cast<Real>(y[kRosHII]);
  st.HeI = static_cast<Real>(y[kRosHeI]);
  st.HeII = static_cast<Real>(y[kRosHeII]);
  st.HeIII = static_cast<Real>(y[kRosHeIII]);
  st.de = static_cast<Real>(y[kRosDe]);
  if constexpr (kNsp >= 9) {
    st.HM = static_cast<Real>(y[kRosHM]);
    st.H2I = static_cast<Real>(y[kRosH2I]);
    st.H2II = static_cast<Real>(y[kRosH2II]);
  }
  if constexpr (kNsp >= 12) {
    st.DI = static_cast<Real>(y[kRosDI]);
    st.DII = static_cast<Real>(y[kRosDII]);
    st.HDI = static_cast<Real>(y[kRosHDI]);
  }
}

/* Evaluate autonomous ODE RHS f = (dy_0/dt, ..., dy_{M-1}/dt)^T in Enzo proper-scaled code units.
   Uses clamped non-negative values inside log/pow/sqrt/table lookups while preserving unclamped
   y[s] in double-precision linear/bilinear mass-action fluxes so Stage 2 retains R(inf) = 0
   L-stability without FP32 cancellation. Every reaction flux conserves total H mass, He mass, D
   mass, and electric charge identically. */
template <int kNsp, bool kHasEnergy, int kSpecCloudyRank>
inline void rc_ros_eval_rhs(const RateCoolTableView &tv, const RateCoolParams &p, Real d,
                            Real metal, Real kphHI_v, Real kphHeI_v, Real kphHeII_v,
                            Real kdissH2I_v, Real photogamma_v, double edot_rt_he_v,
                            Real divrho_sobolev, Real tgas_fixed, double u_min_floor,
                            Real dust_nd_sigma_d, Real dust_d_to_g, Real dust_g0_cell,
                            CloudyCellCache *ENZO_RC_NOESCAPE cloudy_cache,
                            const double y[kNsp + (kHasEnergy ? 1 : 0)],
                            double f[kNsp + (kHasEnergy ? 1 : 0)]) noexcept {
  constexpr int kM = kNsp + (kHasEnergy ? 1 : 0);
  constexpr bool kCloudy9Species = (kHasEnergy && kSpecCloudyRank != 0);
  for (int i = 0; i < kM; ++i) {
    f[i] = 0.0;
  }

  /* Unclamped species in double for L-stable mass-action fluxes; clamped Real for thermo/tables. */
  const double HI = y[kRosHI];
  const double HII = y[kRosHII];
  const double HeI = y[kRosHeI];
  const double HeII = y[kRosHeII];
  const double HeIII = y[kRosHeIII];
  const double de = y[kRosDe];
  const double HM = (kNsp >= 9) ? y[kRosHM] : 0.0;
  const double H2I = (kNsp >= 9) ? y[kRosH2I] : 0.0;
  const double H2II = (kNsp >= 9) ? y[kRosH2II] : 0.0;
  const double DI = (kNsp >= 12) ? y[kRosDI] : 0.0;
  const double DII = (kNsp >= 12) ? y[kRosDII] : 0.0;
  const double HDI = (kNsp >= 12) ? y[kRosHDI] : 0.0;

  const Real HI_pos = enzo::max(static_cast<Real>(HI), p.tiny_val);
  const Real HII_pos = enzo::max(static_cast<Real>(HII), p.tiny_val);
  const Real HeI_pos = enzo::max(static_cast<Real>(HeI), p.tiny_val);
  const Real HeII_pos = enzo::max(static_cast<Real>(HeII), p.tiny_val);
  const Real HeIII_pos = enzo::max(static_cast<Real>(HeIII), Real(1.0e-5) * p.tiny_val);
  const Real de_pos = enzo::max(static_cast<Real>(de), p.tiny_val);
  const Real HM_pos = (kNsp >= 9) ? enzo::max(static_cast<Real>(HM), p.tiny_val) : Real(0.0);
  const Real H2I_pos = (kNsp >= 9) ? enzo::max(static_cast<Real>(H2I), p.tiny_val) : Real(0.0);
  const Real H2II_pos = (kNsp >= 9) ? enzo::max(static_cast<Real>(H2II), p.tiny_val) : Real(0.0);
  const Real HDI_pos = (kNsp >= 12) ? enzo::max(static_cast<Real>(HDI), p.tiny_val) : Real(0.0);

  Real tgas = tgas_fixed;
  int r_idx = 0;
  Real r_tdef = Real(0.0);
  double edot = 0.0;
  Real tdust = Real(0.0);
  Real metallicity = Real(0.0);
  Real rhoH = HI_pos + HII_pos + ((kNsp >= 9) ? (H2I_pos + H2II_pos) : Real(0.0));

  if constexpr (kHasEnergy) {
    /* Evaluate cooling at instantaneous T(y) by passing iter = 1 and ke_spec = 0 with e = ge = u.
     */
    const Real u_pos = static_cast<Real>(enzo::max(y[kNsp], u_min_floor));
    const CoolStepOut cs = rc_eval_cool_multi_cell<kSpecCloudyRank>(
        tv, p, d, u_pos, u_pos, Real(0.0), de_pos, HI_pos, HII_pos, HeI_pos, HeII_pos, HeIII_pos,
        HM_pos, H2I_pos, H2II_pos, HDI_pos, metal, photogamma_v, edot_rt_he_v, Real(0.0), 1,
        cloudy_cache, dust_nd_sigma_d, dust_d_to_g, dust_g0_cell);
    tgas = cs.tgas;
    r_idx = cs.idx;
    r_tdef = cs.tdef;
    edot = cs.edot;
    tdust = cs.tdust;
    metallicity = cs.metallicity;
    rhoH = cs.rhoH;
  } else {
    const LogTempBin r_bin =
        rc_log_temp_bin(tgas_fixed, p.logtem0, p.logtem9, p.dlogtem, p.nratec, false);
    r_idx = r_bin.idx;
    r_tdef = r_bin.tdef;
  }

  /* Interpolate primordial reaction rates at instantaneous tgas. */
  const double k1 = static_cast<double>(rc_interp1d(tv.k1, r_idx, r_tdef));
  const double k2 = static_cast<double>(rc_interp1d(tv.k2, r_idx, r_tdef));
  const double k3 = static_cast<double>(rc_interp1d(tv.k3, r_idx, r_tdef));
  const double k4 = static_cast<double>(rc_interp1d(tv.k4, r_idx, r_tdef));
  const double k5 = static_cast<double>(rc_interp1d(tv.k5, r_idx, r_tdef));
  const double k6 = static_cast<double>(rc_interp1d(tv.k6, r_idx, r_tdef));

  const Real k31_base =
      (kNsp >= 9) ? ((p.iradtrans == 0) ? p.k31 : (p.k31 + kdissH2I_v)) : Real(0.0);
  const PhotoRateEval pr =
      rc_eval_photo_rates<kCloudy9Species>(p, d, HI_pos, HII_pos, HeI_pos, HeII_pos, H2I_pos, tgas,
                                           k31_base, divrho_sobolev, kHasEnergy, kHasEnergy);
  const double k24s = static_cast<double>(pr.k24s);
  const double k25s = static_cast<double>(pr.k25s);
  const double k26s = static_cast<double>(pr.k26s);
  const double k31s = static_cast<double>(pr.k31s);
  const double rt_kphHI = (p.iradtrans == 1) ? static_cast<double>(kphHI_v) : 0.0;
  const double rt_kphHeI =
      (p.iradtrans == 1 && p.irt_honly == 0) ? static_cast<double>(kphHeI_v) : 0.0;
  const double rt_kphHeII =
      (p.iradtrans == 1 && p.irt_honly == 0) ? static_cast<double>(kphHeII_v) : 0.0;

  /* 6-species H and He ionization/recombination fluxes (mass-density units). */
  const double r_h_ion = (k1 * de + k24s + rt_kphHI) * HI;
  const double r_h_rec = k2 * HII * de;
  f[kRosHI] = r_h_rec - r_h_ion;
  f[kRosHII] = r_h_ion - r_h_rec;

  const double r_hei_ion = (k3 * de + k26s + rt_kphHeI) * HeI;
  const double r_heii_rec = k4 * HeII * de;
  const double r_heii_ion = (k5 * de + k25s + rt_kphHeII) * HeII;
  const double r_heiii_rec = k6 * HeIII * de;
  f[kRosHeI] = r_heii_rec - r_hei_ion;
  f[kRosHeII] = r_hei_ion + r_heiii_rec - r_heii_rec - r_heii_ion;
  f[kRosHeIII] = r_heii_ion - r_heiii_rec;

  /* 9-species molecular hydrogen (HM, H2I, H2II) reaction fluxes. */
  if constexpr (kNsp >= 9) {
    const double k7 = static_cast<double>(rc_interp1d(tv.k7, r_idx, r_tdef));
    const double k8 = static_cast<double>(rc_interp1d(tv.k8, r_idx, r_tdef));
    const double k9 = static_cast<double>(rc_interp1d(tv.k9, r_idx, r_tdef));
    const double k10 = static_cast<double>(rc_interp1d(tv.k10, r_idx, r_tdef));
    const double k11 = static_cast<double>(rc_interp1d(tv.k11, r_idx, r_tdef));
    const double k12 = static_cast<double>(rc_interp1d(tv.k12, r_idx, r_tdef));
    Real k13_r = rc_interp1d(tv.k13, r_idx, r_tdef);
    const double k14 = static_cast<double>(rc_interp1d(tv.k14, r_idx, r_tdef));
    const double k15 = static_cast<double>(rc_interp1d(tv.k15, r_idx, r_tdef));
    const double k16 = static_cast<double>(rc_interp1d(tv.k16, r_idx, r_tdef));
    const double k17 = static_cast<double>(rc_interp1d(tv.k17, r_idx, r_tdef));
    const double k18 = static_cast<double>(rc_interp1d(tv.k18, r_idx, r_tdef));
    const double k19 = static_cast<double>(rc_interp1d(tv.k19, r_idx, r_tdef));
    const Real k22_r = rc_interp1d(tv.k22, r_idx, r_tdef);
    if ((!kHasEnergy || p.ithreebody == 0) && tv.k13dd != nullptr) {
      k13_r = rc_eval_k13dd(tv, p, r_idx, r_tdef, tgas, HI_pos);
    }
    const double k13 = static_cast<double>(k13_r);
    const double k22 = static_cast<double>(k22_r);

    const double h2_n = 0.5 * H2I;
    const double h2ii_n = 0.5 * H2II;

    /* Number-density-equivalent reaction rates (m_H * R_i in proper code units). */
    const double r7 = k7 * HI * de;                         /* H + e -> H- + gamma */
    const double r8 = k8 * HM * HI;                         /* H- + H -> H2 + e */
    const double r9 = k9 * HI * HII;                        /* H + H+ -> H2+ + gamma */
    const double r10 = k10 * h2ii_n * HI;                   /* H2+ + H -> H2 + H+ */
    const double r11 = k11 * h2_n * HII;                    /* H2 + H+ -> H2+ + H */
    const double r12 = k12 * h2_n * de;                     /* H2 + e -> 2H + e */
    const double r13 = k13 * h2_n * HI;                     /* H2 + H -> 3H */
    const double r14 = k14 * HM * de;                       /* H- + e -> H + 2e */
    const double r15 = k15 * HM * HI;                       /* H- + H -> 2H + e */
    const double r16 = k16 * HM * HII;                      /* H- + H+ -> 2H */
    const double r17 = k17 * HM * HII;                      /* H- + H+ -> H2+ + e */
    const double r18 = k18 * h2ii_n * de;                   /* H2+ + e -> 2H */
    const double r19 = k19 * h2ii_n * HM;                   /* H2+ + H- -> H2 + H */
    const double r22 = k22 * HI * HI * HI;                  /* 3H -> H2 + H */
    const double r27 = static_cast<double>(p.k27) * HM;     /* H- + gamma -> H + e */
    const double r28 = static_cast<double>(p.k28) * h2ii_n; /* H2+ + gamma -> H + H+ */
    const double r29 = static_cast<double>(p.k29) * h2_n;   /* H2 + gamma -> H2+ + e */
    const double r30 = static_cast<double>(p.k30) * h2ii_n; /* H2+ + gamma -> 2H+ + e */
    const double r31 = k31s * h2_n;                         /* H2 + gamma -> 2H */

    /* Stoichiometrically exact mass-density derivatives (sum over H species == 0). */
    f[kRosHI] += -r7 - r8 - r9 - r10 + r11 + 2.0 * (r12 + r13 + r16 + r18 + r31 - r22) + r14 + r15 +
                 r19 + r27 + r28;
    f[kRosHII] += -r9 + r10 - r11 - r16 - r17 + r28 + 2.0 * r30;
    f[kRosHM] = r7 - r8 - r14 - r15 - r16 - r17 - r19 - r27;
    f[kRosH2I] = 2.0 * (r8 + r10 + r19 + r22 - r11 - r12 - r13 - r29 - r31);
    f[kRosH2II] = 2.0 * (r9 + r11 + r17 + r29 - r10 - r18 - r19 - r28 - r30);

    if constexpr (kHasEnergy) {
      const bool live_dust_h2 = !kCloudy9Species && (p.dust_params.enabled != 0) &&
                                (p.dust_params.couple_h2 != 0) && (dust_nd_sigma_d > Real(0.0));
      const bool include_dust = !kCloudy9Species && (p.idust > 0) && !live_dust_h2;
      Real h2dust_v = Real(0.0);
      Real live_r_h2_per_hi = Real(0.0);
      if constexpr (!kCloudy9Species) {
        if (live_dust_h2) {
          live_r_h2_per_hi = enzo::dust::DustH2FormationRateCgs(tgas, Real(1.0), dust_nd_sigma_d);
          const double r_dust_mass =
              2.0 * static_cast<double>(live_r_h2_per_hi * p.time_units_s) * HI;
          f[kRosHI] -= r_dust_mass;
          f[kRosH2I] += r_dust_mass;
        } else if (include_dust && tv.h2dust != nullptr) {
          h2dust_v = rc_eval_h2dust_rate(tv, p, tdust, metallicity, r_idx, r_tdef);
          const double r_dust_mass =
              2.0 * static_cast<double>(h2dust_v) * static_cast<double>(rhoH) * HI;
          f[kRosHI] -= r_dust_mass;
          f[kRosH2I] += r_dust_mass;
        }
      }
      const Real ncrn = rc_interp1d(tv.ncrn, r_idx, r_tdef);
      const Real ncrd1 = rc_interp1d(tv.ncrd1, r_idx, r_tdef);
      const Real ncrd2 = rc_interp1d(tv.ncrd2, r_idx, r_tdef);
      if constexpr (!kCloudy9Species) {
        if (live_dust_h2) {
          const double h2heatfac =
              1.0 / (1.0 + static_cast<double>(ncrn) /
                               (static_cast<double>(p.dom) *
                                (static_cast<double>(HI_pos) * static_cast<double>(ncrd1) +
                                 static_cast<double>(H2I_pos) * 0.5 * static_cast<double>(ncrd2))));
          const double r_h2_cgs = static_cast<double>(live_r_h2_per_hi) *
                                  static_cast<double>(HI_pos) * static_cast<double>(p.dom);
          edot += r_h2_cgs * (0.2 + 4.2 * h2heatfac) * erg_eV * p.inv_pe_conv_a3;
        }
      }
      edot += static_cast<double>(p.chunit) * rc_eval_omukai_h2_delta(HI_pos, H2I_pos, k22_r, k13_r,
                                                                      p.dom, ncrn, ncrd1, ncrd2,
                                                                      h2dust_v, rhoH, include_dust);
    }
  }

  /* 12-species deuterium (DI, DII, HDI) reaction fluxes conserving DI + DII + (2/3)*HDI. */
  if constexpr (kNsp >= 12) {
    const double k50 = static_cast<double>(rc_interp1d(tv.k50, r_idx, r_tdef));
    const double k51 = static_cast<double>(rc_interp1d(tv.k51, r_idx, r_tdef));
    const double k52 = static_cast<double>(rc_interp1d(tv.k52, r_idx, r_tdef));
    const double k53 = static_cast<double>(rc_interp1d(tv.k53, r_idx, r_tdef));
    const double k54 = static_cast<double>(rc_interp1d(tv.k54, r_idx, r_tdef));
    const double k55 = static_cast<double>(rc_interp1d(tv.k55, r_idx, r_tdef));
    const double k56 = static_cast<double>(rc_interp1d(tv.k56, r_idx, r_tdef));

    /* D-mass-equivalent fluxes (2 * m_H * R_i); HDI mass flux is (3/2) * D-mass flux. */
    const double r_d_ion = (k1 * de + k24s + rt_kphHI) * DI;
    const double r_d_rec = k2 * DII * de;
    const double r50 = k50 * HII * DI;
    const double r51 = k51 * HI * DII;
    const double r52 = 0.5 * k52 * H2I * DII;
    const double r53 = (2.0 / 3.0) * k53 * HII * HDI;
    const double r54 = 0.5 * k54 * H2I * DI;
    const double r55 = (2.0 / 3.0) * k55 * HI * HDI;
    /* Factor 2 includes [57) D- + H -> HD + e-] per calc_rates.F:668 while conserving D mass. */
    const double r56 = 2.0 * k56 * HM * DI;

    f[kRosDI] = r_d_rec - r_d_ion + r51 - r50 + r55 - r54 - r56;
    f[kRosDII] = r_d_ion - r_d_rec + r50 - r51 + r53 - r52;
    f[kRosHDI] = 1.5 * (r52 + r54 + r56 - r53 - r55);
  }

  /* Charge-neutral electron derivative matching rc_make_consistent. */
  f[kRosDe] = f[kRosHII] + 0.25 * f[kRosHeII] + 0.5 * f[kRosHeIII];
  if constexpr (kNsp >= 9) {
    f[kRosDe] += 0.5 * f[kRosH2II] - f[kRosHM];
  }

  if constexpr (kHasEnergy) {
    if (tgas <= Real(1.01) * p.temstart && edot < 0.0) {
      edot = 0.0;
    }
    f[kNsp] = edot / static_cast<double>(d);
  }
}

/* L-stable Rosenbrock-23 (ROS2) adaptive cell integrator for Enzo proper-scaled code units.
   Integrates species (and optional specific internal energy u) over full p.dt in-place on st.
   Returns true iff the cell converged to p.dt with finite, positive thermal and species state. */
template <int kNsp, bool kHasEnergy, int kSpecCloudyRank = 0>
ENZO_NOINLINE
#if defined(ENZO_OMP_OFFLOAD)
    inline
#endif
    bool rc_rosenbrock_solve_cell(const RateCoolTableView &tv, const RateCoolParams &p,
                                  StiffCellWorkItem &st, Real ke_spec, Real kphHI_v, Real kphHeI_v,
                                  Real kphHeII_v, Real kdissH2I_v, Real photogamma_v,
                                  double edot_rt_he_v, Real divrho_sobolev, Real tgas_fixed,
                                  const CloudyGridCache *gc = nullptr,
                                  Real dust_g0_cell = Real(0.0)) noexcept {
  static_assert(kNsp == 6 || kNsp == 9 || kNsp == 12, "kNsp must be 6, 9, or 12");
  constexpr int kM = kNsp + (kHasEnergy ? 1 : 0);

  if (!(p.dt > Real(0.0)) || !(st.d > Real(0.0))) {
    st.ttot = p.dt;
    st.iter = 0;
    return true;
  }

  CloudyCellCache cloudy_cache{};
  if constexpr (kHasEnergy) {
    rc_init_cloudy_cell_cache(tv, p, st.d, st.metal, cloudy_cache, gc);
  }

  const double d_val = static_cast<double>(st.d);
  const double metal_val = static_cast<double>(st.metal);
  const double metal_cool_val =
      (kSpecCloudyRank == 0 && p.dust_params.enabled != 0 && p.dust_params.couple_depletion != 0)
          ? enzo::max(0.0, metal_val - d_val * static_cast<double>(st.dust_d_to_g))
          : metal_val;
  const double tiny_d = static_cast<double>(p.tiny_val);
  const double dt_tot = static_cast<double>(p.dt);

  double y_curr[kM];
  rc_ros_pack_species<kNsp>(st, y_curr);

  const double u_min_floor = enzo::max(tiny_d, 1.0e-30);
  double u_init = 1.0;
  double u_floor_ref = u_min_floor;
  if constexpr (kHasEnergy) {
    u_floor_ref = rc_ros_u_floor<kNsp>(p, y_curr, d_val, metal_cool_val);
    if (p.imethod == static_cast<int>(Zeus_Hydro)) {
      u_init = static_cast<double>(st.e);
    } else if (p.idual == 1) {
      u_init = static_cast<double>(st.ge);
    } else {
      u_init = enzo::max(static_cast<double>(st.e) - static_cast<double>(ke_spec), u_min_floor);
    }
    y_curr[kNsp] = enzo::max(u_init, u_min_floor);
  }

  const double rtol = static_cast<double>(p.rosenbrock_rtol);
  const double atol = static_cast<double>(p.rosenbrock_atol);
  /* Use sqrt(real_epsilon) so perturbations remain representable when passed into Real cooling
     table lookups under ENZO_PRECISION=32 while retaining 1.49e-8 precision under FP64.
     Floor dt_min above FP64 ulp(dt_tot) so t_elapsed + dt_sub strictly advances across rate
     table discontinuities instead of stalling on floating-point rounding. */
  const double kEps = enzo::sqrt(static_cast<double>(enzo::real_epsilon));
  constexpr double kDblEps = 2.2204460492503131e-16;
  const double dt_min = enzo::max(64.0 * kDblEps * dt_tot, 1.0e-30);
  const double tol_t = enzo::max(1.0e-30, 16.0 * static_cast<double>(enzo::real_epsilon) * dt_tot);
  const double species_floor_j = enzo::max(tiny_d, 1.0e-20 * d_val);
  const double d_species_scale =
      enzo::max(static_cast<double>(p.dtoh) * static_cast<double>(p.fh) * d_val, tiny_d);
  const double d_species_floor_j = enzo::max(tiny_d, 1.0e-20 * d_species_scale);
  const double energy_floor_j = enzo::max(u_min_floor, 1.0e-12 * u_floor_ref);

  double t_elapsed = 0.0;
  double dt_sub = dt_tot;
  int iter = 0;
  const int max_sub = (p.rosenbrock_max_subcycles > 0) ? p.rosenbrock_max_subcycles : 1000;

  while (t_elapsed < dt_tot && iter < max_sub) {
    const double t_remain = dt_tot - t_elapsed;
    if (t_remain <= 4.0 * kDblEps * dt_tot) {
      break;
    }
    ++iter;
    dt_sub = enzo::min(dt_sub, t_remain);

    double f0[kM];
    rc_ros_eval_rhs<kNsp, kHasEnergy, kSpecCloudyRank>(
        tv, p, st.d, st.metal, kphHI_v, kphHeI_v, kphHeII_v, kdissH2I_v, photogamma_v, edot_rt_he_v,
        divrho_sobolev, tgas_fixed, u_min_floor, st.dust_nd_sigma_d, st.dust_d_to_g, dust_g0_cell,
        &cloudy_cache, y_curr, f0);

    /* Column-wise precision-aware finite-difference Jacobian J[i][j] = df_i / dy_j. */
    double J[kM][kM];
    for (int j = 0; j < kM; ++j) {
      const double orig_y = y_curr[j];
      double floor_j = species_floor_j;
      if constexpr (kHasEnergy) {
        if (j == kNsp) {
          floor_j = energy_floor_j;
        }
      }
      if constexpr (kNsp >= 12) {
        if (j >= kRosDI && j < kNsp) {
          floor_j = d_species_floor_j;
        }
      }
      const double delta = kEps * enzo::max(enzo::abs(orig_y), floor_j);
      y_curr[j] = orig_y + delta;
      double f_pert[kM];
      rc_ros_eval_rhs<kNsp, kHasEnergy, kSpecCloudyRank>(
          tv, p, st.d, st.metal, kphHI_v, kphHeI_v, kphHeII_v, kdissH2I_v, photogamma_v,
          edot_rt_he_v, divrho_sobolev, tgas_fixed, u_min_floor, st.dust_nd_sigma_d, st.dust_d_to_g,
          dust_g0_cell, &cloudy_cache, y_curr, f_pert);
      y_curr[j] = orig_y;

      const double inv_delta = 1.0 / delta;
      for (int i = 0; i < kM; ++i) {
        J[i][j] = (f_pert[i] - f0[i]) * inv_delta;
      }
    }

    /* Stage 1 matrix: A = I - gamma * dt_sub * J; solve A * k1 = f0. */
    double A[kM][kM];
    double k1[kM];
    for (int i = 0; i < kM; ++i) {
      for (int j = 0; j < kM; ++j) {
        A[i][j] = -kRos2Gamma * dt_sub * J[i][j];
      }
      A[i][i] += 1.0;
      k1[i] = f0[i];
    }

    int perm[kM];
    rc_ros_factor_lu<kM>(A, perm);
    rc_ros_solve_lu<kM>(A, perm, k1);

    /* Stage 2: y2 = y_curr + dt_sub * k1 (unclamped to preserve R(inf) = 0 L-stability). */
    double y2[kM];
    for (int i = 0; i < kM; ++i) {
      y2[i] = y_curr[i] + dt_sub * k1[i];
    }
    double f1[kM];
    rc_ros_eval_rhs<kNsp, kHasEnergy, kSpecCloudyRank>(
        tv, p, st.d, st.metal, kphHI_v, kphHeI_v, kphHeII_v, kdissH2I_v, photogamma_v, edot_rt_he_v,
        divrho_sobolev, tgas_fixed, u_min_floor, st.dust_nd_sigma_d, st.dust_d_to_g, dust_g0_cell,
        &cloudy_cache, y2, f1);

    /* Solve A * k2 = f1 - 2 * gamma * dt_sub * (J * k1). */
    double k2[kM];
    for (int i = 0; i < kM; ++i) {
      double j_k1 = 0.0;
      for (int j = 0; j < kM; ++j) {
        j_k1 += J[i][j] * k1[j];
      }
      k2[i] = f1[i] - 2.0 * kRos2Gamma * dt_sub * j_k1;
    }
    rc_ros_solve_lu<kM>(A, perm, k2);

    /* Candidate second-order update: y_new = y_curr + 0.5 * dt_sub * (k1 + k2). */
    double y_new[kM];
    bool y_new_finite = true;
    for (int i = 0; i < kM; ++i) {
      y_new[i] = y_curr[i] + 0.5 * dt_sub * (k1[i] + k2[i]);
      if (!std::isfinite(y_new[i])) {
        y_new_finite = false;
      }
    }

    /* Prevent >90% single-substep thermal energy collapse so gas temperature stays positive. */
    if constexpr (kHasEnergy) {
      if ((!y_new_finite || y_new[kNsp] <= 0.1 * y_curr[kNsp]) && dt_sub > dt_min) {
        dt_sub = enzo::max(dt_min, 0.25 * dt_sub);
        continue;
      }
    } else if (!y_new_finite && dt_sub > dt_min) {
      dt_sub = enzo::max(dt_min, 0.25 * dt_sub);
      continue;
    }

    /* Stiffly filtered embedded error estimate: A * err_vec = 0.5 * dt_sub * (k2 - k1). */
    double err_vec[kM];
    for (int i = 0; i < kM; ++i) {
      err_vec[i] = 0.5 * dt_sub * (k2[i] - k1[i]);
    }
    rc_ros_solve_lu<kM>(A, perm, err_vec);

    /* Compute max weighted error norm using species-family and energy floor tolerances. */
    double max_err = 0.0;
    for (int i = 0; i < kM; ++i) {
      double atol_i = atol * d_val;
      if constexpr (kNsp >= 12) {
        if (i >= kRosDI && i < kNsp) {
          atol_i = atol * d_species_scale;
        }
      }
      if constexpr (kHasEnergy) {
        if (i == kNsp) {
          atol_i = atol * u_floor_ref;
        }
      }
      const double scale =
          enzo::max(atol_i + rtol * enzo::max(enzo::abs(y_curr[i]), enzo::abs(y_new[i])), tiny_d);
      max_err = enzo::max(max_err, enzo::abs(err_vec[i]) / scale);
    }
    if (!y_new_finite || !std::isfinite(max_err)) {
      if (dt_sub <= dt_min) {
        break;
      }
      max_err = 100.0;
    }

    /* Accept step when within tolerance (or forced at dt_min), enforcing conservation and
       the p.temstart cooling floor before updating the adaptive substep size. */
    if (y_new_finite && (max_err <= 1.0 || dt_sub <= dt_min)) {
      double u_pre = 0.0;
      if constexpr (kHasEnergy) {
        u_pre = y_curr[kNsp];
      }
      for (int i = 0; i < kM; ++i) {
        y_curr[i] = enzo::max(0.0, y_new[i]);
      }
      rc_ros_enforce_conservation<kNsp, kHasEnergy>(p, d_val, metal_val, y_curr);
      if constexpr (kHasEnergy) {
        const double u_floor_step = rc_ros_u_floor<kNsp>(p, y_curr, d_val, metal_cool_val);
        if (f0[kNsp] < 0.0 && u_pre >= u_floor_step && y_curr[kNsp] < u_floor_step) {
          y_curr[kNsp] = u_floor_step;
        }
        y_curr[kNsp] = enzo::max(u_min_floor, y_curr[kNsp]);
      }

      if (dt_sub < t_remain && (t_elapsed + dt_sub) <= t_elapsed) {
        break;
      }
      t_elapsed += dt_sub;

      const double fac = 0.9 / enzo::sqrt(enzo::max(max_err, 1.0e-4));
      dt_sub *= enzo::min(2.0, enzo::max(0.5, fac));
    } else {
      const double fac = 0.9 / enzo::sqrt(max_err);
      dt_sub = enzo::max(dt_min, dt_sub * enzo::max(0.1, fac));
    }
  }

  /* Finalize species conservation and apply incremental thermal energy update. */
  rc_ros_enforce_conservation<kNsp, kHasEnergy>(p, d_val, metal_val, y_curr);
  bool state_ok = true;
  for (int i = 0; i < kM; ++i) {
    if (!std::isfinite(y_curr[i])) {
      state_ok = false;
    }
  }
  rc_ros_unpack_species<kNsp>(y_curr, st);
  if constexpr (kHasEnergy) {
    const double u_final = enzo::max(u_min_floor, y_curr[kNsp]);
    const Real du = static_cast<Real>(u_final - u_init);
    st.e += du;
    if (p.idual == 1) {
      st.ge += du;
    }
    state_ok = state_ok && (u_final > 0.0) && std::isfinite(static_cast<double>(st.e)) &&
               std::isfinite(static_cast<double>(st.ge));
  }

  /* Zero st.ttot on invalid state so caller reloads pristine initial bslab fields before BDF. */
  st.ttot = state_ok ? static_cast<Real>(enzo::min(t_elapsed, dt_tot)) : Real(0.0);
  st.iter = iter;

  return state_ok && ((dt_tot - t_elapsed) <= tol_t);
}

/* Dispatch coupled rate+cool Rosenbrock-23 on cell st, templated by ispecies (1->6, 2->9, 3->12).
 */
template <int kSpecCloudyRank = 0>
inline bool rc_dispatch_rosenbrock_rate_cool(const RateCoolTableView &tv, const RateCoolParams &p,
                                             StiffCellWorkItem &st, Real ke_spec, Real kphHI_v,
                                             Real kphHeI_v, Real kphHeII_v, Real kdissH2I_v,
                                             Real photogamma_v, double edot_rt_he_v,
                                             Real divrho_sobolev,
                                             const CloudyGridCache *gc = nullptr,
                                             Real dust_g0_cell = Real(0.0)) noexcept {
  if constexpr (kSpecCloudyRank != 0) {
    return rc_rosenbrock_solve_cell<9, true, kSpecCloudyRank>(
        tv, p, st, ke_spec, kphHI_v, kphHeI_v, kphHeII_v, kdissH2I_v, photogamma_v, edot_rt_he_v,
        divrho_sobolev, Real(0.0), gc, dust_g0_cell);
  } else {
    if (p.ispecies == 1) {
      return rc_rosenbrock_solve_cell<6, true, 0>(tv, p, st, ke_spec, kphHI_v, kphHeI_v, kphHeII_v,
                                                  kdissH2I_v, photogamma_v, edot_rt_he_v,
                                                  divrho_sobolev, Real(0.0), gc, dust_g0_cell);
    }
    if (p.ispecies == 2) {
      return rc_rosenbrock_solve_cell<9, true, 0>(tv, p, st, ke_spec, kphHI_v, kphHeI_v, kphHeII_v,
                                                  kdissH2I_v, photogamma_v, edot_rt_he_v,
                                                  divrho_sobolev, Real(0.0), gc, dust_g0_cell);
    }
    return rc_rosenbrock_solve_cell<12, true, 0>(tv, p, st, ke_spec, kphHI_v, kphHeI_v, kphHeII_v,
                                                 kdissH2I_v, photogamma_v, edot_rt_he_v,
                                                 divrho_sobolev, Real(0.0), gc, dust_g0_cell);
  }
}

/* Dispatch fixed-temperature rate-only Rosenbrock-23 on cell st (ispecies 1->6, 2->9, 3->12). */
inline bool rc_dispatch_rosenbrock_solve_rate(const RateCoolTableView &tv, const RateCoolParams &p,
                                              StiffCellWorkItem &st, Real tgas_fixed, Real kphHI_v,
                                              Real kphHeI_v, Real kphHeII_v,
                                              Real kdissH2I_v) noexcept {
  if (p.ispecies == 1) {
    return rc_rosenbrock_solve_cell<6, false, 0>(tv, p, st, Real(0.0), kphHI_v, kphHeI_v, kphHeII_v,
                                                 kdissH2I_v, Real(0.0), 0.0, p.tiny_val, tgas_fixed,
                                                 nullptr);
  }
  if (p.ispecies == 2) {
    return rc_rosenbrock_solve_cell<9, false, 0>(tv, p, st, Real(0.0), kphHI_v, kphHeI_v, kphHeII_v,
                                                 kdissH2I_v, Real(0.0), 0.0, p.tiny_val, tgas_fixed,
                                                 nullptr);
  }
  return rc_rosenbrock_solve_cell<12, false, 0>(tv, p, st, Real(0.0), kphHI_v, kphHeI_v, kphHeII_v,
                                                kdissH2I_v, Real(0.0), 0.0, p.tiny_val, tgas_fixed,
                                                nullptr);
}

ENZO_END_DECLARE_TARGET

#if !defined(ENZO_OMP_OFFLOAD)
extern template bool rc_rosenbrock_solve_cell<6, true, 0>(const RateCoolTableView &,
                                                          const RateCoolParams &,
                                                          StiffCellWorkItem &, Real, Real, Real,
                                                          Real, Real, Real, double, Real, Real,
                                                          const CloudyGridCache *, Real) noexcept;
extern template bool rc_rosenbrock_solve_cell<9, true, 0>(const RateCoolTableView &,
                                                          const RateCoolParams &,
                                                          StiffCellWorkItem &, Real, Real, Real,
                                                          Real, Real, Real, double, Real, Real,
                                                          const CloudyGridCache *, Real) noexcept;
extern template bool rc_rosenbrock_solve_cell<12, true, 0>(const RateCoolTableView &,
                                                           const RateCoolParams &,
                                                           StiffCellWorkItem &, Real, Real, Real,
                                                           Real, Real, Real, double, Real, Real,
                                                           const CloudyGridCache *, Real) noexcept;
extern template bool rc_rosenbrock_solve_cell<9, true, 3>(const RateCoolTableView &,
                                                          const RateCoolParams &,
                                                          StiffCellWorkItem &, Real, Real, Real,
                                                          Real, Real, Real, double, Real, Real,
                                                          const CloudyGridCache *, Real) noexcept;
extern template bool rc_rosenbrock_solve_cell<9, true, 4>(const RateCoolTableView &,
                                                          const RateCoolParams &,
                                                          StiffCellWorkItem &, Real, Real, Real,
                                                          Real, Real, Real, double, Real, Real,
                                                          const CloudyGridCache *, Real) noexcept;
extern template bool rc_rosenbrock_solve_cell<9, true, 5>(const RateCoolTableView &,
                                                          const RateCoolParams &,
                                                          StiffCellWorkItem &, Real, Real, Real,
                                                          Real, Real, Real, double, Real, Real,
                                                          const CloudyGridCache *, Real) noexcept;
extern template bool rc_rosenbrock_solve_cell<6, false, 0>(const RateCoolTableView &,
                                                           const RateCoolParams &,
                                                           StiffCellWorkItem &, Real, Real, Real,
                                                           Real, Real, Real, double, Real, Real,
                                                           const CloudyGridCache *, Real) noexcept;
extern template bool rc_rosenbrock_solve_cell<9, false, 0>(const RateCoolTableView &,
                                                           const RateCoolParams &,
                                                           StiffCellWorkItem &, Real, Real, Real,
                                                           Real, Real, Real, double, Real, Real,
                                                           const CloudyGridCache *, Real) noexcept;
extern template bool rc_rosenbrock_solve_cell<12, false, 0>(const RateCoolTableView &,
                                                            const RateCoolParams &,
                                                            StiffCellWorkItem &, Real, Real, Real,
                                                            Real, Real, Real, double, Real, Real,
                                                            const CloudyGridCache *, Real) noexcept;
#endif

}  // namespace enzo::cooling

#endif  // ENZO_ROSENBROCK_SOLVER_H_
