/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU PURE-VALUE KERNELS FOR RK HYDRO & DEDNER MHD
/
/  PURPOSE:
/    Pure POD, zero-global, zero-allocation target-offloadable kernels
/    consolidating hydro_rk/{Rec_*,Riemann_*,HydroMHDRiemannCommon,
/    Grid_SourceTerms,Grid_MHDSourceTerms,Grid_UpdatePrim,
/    Grid_UpdateMHDPrim,Grid_AddResistivity,Grid_AddAmbipolarDiffusion,
/    Grid_AddViscosity,Grid_UpdateElectronDensity}.
/
/  INVARIANT:
/    Never include this header from Grid.h, macros_and_parameters.h,
/    or EnzoLevelPipeline.h. Only include from src/enzo/rk/ sources and
/    unit tests.
/
************************************************************************/

#ifndef ENZO_RK_KERNELS_H_
#define ENZO_RK_KERNELS_H_

#include <cmath>
#include <cstddef>
#include <cstdint>

#include "EnzoEOS.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "rk/RkFOFC.h"
#include "rk/RkReconstructHP.h"
#include "rk/RkTransverseQuad.h"
#include "rk/RkTypes.h"

namespace enzo::rk {

ENZO_BEGIN_DECLARE_TARGET

/* ---------- Cyclic axis maps matching EnzoDirectionalAxis.h ---------- */
inline constexpr int kRkCyclicMap[3][3] = {
    {0, 1, 2},
    {1, 2, 0},
    {2, 0, 1},
};
inline constexpr int kRkInvCyclicMap[3][3] = {
    {0, 1, 2},
    {2, 0, 1},
    {1, 2, 0},
};

/* ---------- Limiters & Reconstruction ---------- */
inline Real minmod2(Real a, Real b) noexcept {
  return Real(0.5) * (enzo::sign(a) + enzo::sign(b)) * enzo::min(enzo::abs(a), enzo::abs(b));
}

inline Real minmod3(Real a, Real b, Real c) noexcept {
  const int sa = enzo::sign(a);
  const int sb = enzo::sign(b);
  const int sc = enzo::sign(c);
  const Real m = enzo::min(enzo::abs(a), enzo::min(enzo::abs(b), enzo::abs(c)));
  return Real(0.25) * static_cast<Real>(sa + sb) * static_cast<Real>(enzo::abs(sa + sc)) * m;
}

inline Real plm_slope(Real vm1, Real v, Real vp1, Real theta) noexcept {
  const Real dv_l = (v - vm1) * theta;
  const Real dv_r = (vp1 - v) * theta;
  const Real dv_m = Real(0.5) * (vp1 - vm1);
  return minmod3(dv_l, dv_r, dv_m);
}

inline Real plm_left_state(Real vm1, Real v, Real vp1, Real theta) noexcept {
  return v + Real(0.5) * plm_slope(vm1, v, vp1, theta);
}

inline Real plm_right_state(Real vm1, Real v, Real vp1, Real theta) noexcept {
  return v - Real(0.5) * plm_slope(vm1, v, vp1, theta);
}

inline Real plm_point(Real vm1, Real v, Real vp1, Real theta) noexcept {
  return v + Real(0.5) * plm_slope(vm1, v, vp1, theta);
}

inline Real cons_plm_limited_slope(Real vm1, Real v, Real vp1, int field_idx, Real rho_c,
                                   Real p_or_e_c, const RkStageParams &sp) noexcept {
  Real dv = plm_slope(vm1, v, vp1, sp.theta_limiter);
  if (field_idx == 0) {
    dv = static_cast<Real>(enzo::sign(dv)) * enzo::min(enzo::abs(dv), rho_c * Real(0.5));
  } else if (field_idx == 1) {
    dv = static_cast<Real>(enzo::sign(dv)) *
         enzo::min(enzo::abs(dv), p_or_e_c / (Real(1.0) + sp.gamma));
  } else if (field_idx >= 2 && field_idx < 5) {
    Real p = (sp.eos_p.eos_type > 0) ? p_or_e_c : Real(0.0);
    Real eint = (sp.eos_p.eos_type > 0) ? Real(0.0) : p_or_e_c;
    Real h = Real(0.0), cs = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0);
    const auto mode = (sp.eos_p.eos_type > 0) ? enzo::eos::Mode::FromPressureRho
                                              : enzo::eos::Mode::FromInternalEnergyRho;
    enzo::eos::eval(p, rho_c, eint, h, cs, dpdrho, dpde, mode, sp.eos_p);
    const Real max_dv = (cs > Real(0.0)) ? (Real(2.0) * cs) : Real(0.0);
    dv = static_cast<Real>(enzo::sign(dv)) * enzo::min(enzo::abs(dv), max_dv);
  }
  return dv;
}

/* Quartic PPM face value matching Rec_PPM.C::ppm_quartic at index iprim. */
inline Real ppm_quartic_edge(Real am1, Real a, Real ap1, Real ap2) noexcept {
  const Real ap2ma = ap2 - a;
  const Real ap1ma = ap1 - a;
  const Real ap2map1 = ap2 - ap1;
  Real dap1 = Real(0.0);
  if (ap2map1 * ap1ma > Real(0.0)) {
    const Real m =
        enzo::min(Real(0.5) * enzo::abs(ap2ma),
                  enzo::min(Real(2.0) * enzo::abs(ap1ma), Real(2.0) * enzo::abs(ap2map1)));
    dap1 = static_cast<Real>(enzo::sign(ap2ma)) * m;
  }

  const Real ap1mam1 = ap1 - am1;
  const Real amam1 = a - am1;
  Real da = Real(0.0);
  if (ap1ma * amam1 > Real(0.0)) {
    const Real m = enzo::min(Real(0.5) * enzo::abs(ap1mam1),
                             enzo::min(Real(2.0) * enzo::abs(amam1), Real(2.0) * enzo::abs(ap1ma)));
    da = static_cast<Real>(enzo::sign(ap1mam1)) * m;
  }
  return a + Real(0.5) * ap1ma - dap1 / Real(6.0) + da / Real(6.0);
}

/* Computes exact Rec_PPM.C::ppm_dissipation cell states (al, ar) for cell index
   i_diss in [0, active_size] (iprim = i_diss + 2).
   Caller passes raw quartic left/right values q_al = p0r[i_diss], q_ar = p0l[i_diss+1]. */
inline void ppm_dissipate_cell(Real am2, Real am1, Real a, Real ap1, Real ap2, Real rho_m1,
                               Real rho_p1, Real p_m3, Real p_m2, Real p_m1, Real p, Real p_p1,
                               Real p_p2, Real p_p3, Real v_m1, Real v_p1, int i_diss,
                               int active_size, Real gamma, int steepen, int flatten,
                               Real &al_inout, Real &ar_inout) noexcept {
  constexpr Real K0 = Real(1.0);
  constexpr Real eta1 = Real(5.0);
  constexpr Real eta2 = Real(0.05);
  constexpr Real eps1 = Real(0.1);
  constexpr Real eps2 = Real(1.0);
  constexpr Real w1 = Real(0.52);
  constexpr Real w2 = Real(10.0);

  Real ar = ar_inout;
  Real al = al_inout;

  /* 1) Contact steepening (controlled by PPMSteepeningParameter) */
  if (steepen && gamma * K0 * enzo::abs(rho_p1 - rho_m1) / enzo::min(rho_p1, rho_m1) >=
                     enzo::abs(p_p1 - p_m1) / enzo::min(p_p1, p_m1)) {
    const Real ap2ma = ap2 - a;
    const Real ap1ma = ap1 - a;
    const Real ap2map1 = ap2 - ap1;
    Real dap1 = Real(0.0);
    if (ap2map1 * ap1ma > Real(0.0)) {
      const Real m =
          enzo::min(Real(0.5) * enzo::abs(ap2ma),
                    enzo::min(Real(2.0) * enzo::abs(ap1ma), Real(2.0) * enzo::abs(ap2map1)));
      dap1 = static_cast<Real>(enzo::sign(ap2ma)) * m;
    }
    const Real amam2 = a - am2;
    const Real am1mam2 = am1 - am2;
    const Real amam1 = a - am1;
    Real dam1 = Real(0.0);
    if (amam1 * am1mam2 > Real(0.0)) {
      const Real m =
          enzo::min(Real(0.5) * enzo::abs(amam2),
                    enzo::min(Real(2.0) * enzo::abs(am1mam2), Real(2.0) * enzo::abs(amam1)));
      dam1 = static_cast<Real>(enzo::sign(amam2)) * m;
    }
    const Real adl = ap1 - Real(0.5) * dap1;
    const Real adr = am1 + Real(0.5) * dam1;
    const Real d2a = ap1 - Real(2.0) * a + am1;
    const Real d2ap1 = ap2 - Real(2.0) * ap1 + a;
    const Real d2am1 = a - Real(2.0) * am1 + am2;
    const Real ap1mam1 = ap1 - am1;
    Real eta0 = Real(0.0);
    if (-d2ap1 * d2am1 > Real(0.0) &&
        enzo::abs(ap1mam1) - eps1 * enzo::min(enzo::abs(ap1), enzo::abs(am1)) > Real(0.0)) {
      eta0 = -(d2a - d2am1) / (Real(6.0) * ap1mam1);
    }
    const Real eta = enzo::max(Real(0.0), enzo::min(eta1 * (eta0 - eta2), Real(1.0)));
    ar = ar * (Real(1.0) - eta) + adl * eta;
    al = al * (Real(1.0) - eta) + adr * eta;
  }

  /* 2) Shock flattening (controlled by PPMFlatteningParameter; Rec_PPM.C: 1..active_size) */
  if (flatten && i_diss >= 1 && i_diss <= active_size) {
    if (enzo::abs(p_p1 - p_m1) / enzo::min(p_p1, p_m1) > eps2 && v_m1 > v_p1) {
      const Real f0 =
          enzo::min(Real(1.0), enzo::max(Real(0.0), ((p_p1 - p_m1) / (p_p2 - p_m2) - w1) * w2));
      Real f = f0;
      if (p_p1 - p_m1 > Real(0.0)) {
        const Real f0p1 =
            enzo::min(Real(1.0), enzo::max(Real(0.0), ((p_p2 - p) / (p_p3 - p_m1) - w1) * w2));
        f = enzo::max(f0, f0p1);
      } else {
        const Real f0m1 =
            enzo::min(Real(1.0), enzo::max(Real(0.0), ((p - p_m2) / (p_p1 - p_m3) - w1) * w2));
        f = enzo::max(f0, f0m1);
      }
      ar = a * f + ar * (Real(1.0) - f);
      al = a * f + al * (Real(1.0) - f);
    }
  }

  /* 3) Monotonization */
  const Real ar_mon = ar;
  const Real al_mon = al;
  if ((ar_mon - a) * (a - al_mon) <= Real(0.0)) {
    ar = a;
    al = a;
  }
  if ((ar_mon - al_mon) * (a - Real(0.5) * (ar_mon + al_mon)) >
      (ar_mon - al_mon) * (ar_mon - al_mon) / Real(6.0)) {
    al = Real(3.0) * a - Real(2.0) * ar_mon;
  }
  if (-(ar_mon - al_mon) * (a - Real(0.5) * (ar_mon + al_mon)) >
      (ar_mon - al_mon) * (ar_mon - al_mon) / Real(6.0)) {
    ar = Real(3.0) * a - Real(2.0) * al_mon;
  }

  al_inout = al;
  ar_inout = ar;
}

/* ---------- EOS & Conserved/Flux Side-State Builders ---------- */
struct HydroSideState {
  Real rho = Real(0.0);
  Real eint = Real(0.0);
  Real vx = Real(0.0);
  Real vy = Real(0.0);
  Real vz = Real(0.0);
  Real p = Real(0.0);
  Real cs = Real(0.0);
  Real lp = Real(0.0);
  Real lm = Real(0.0);
};

struct MHDSideState {
  Real rho = Real(0.0);
  Real eint = Real(0.0);
  Real vx = Real(0.0);
  Real vy = Real(0.0);
  Real vz = Real(0.0);
  Real Bx = Real(0.0);
  Real By = Real(0.0);
  Real Bz = Real(0.0);
  Real Phi = Real(0.0);
  Real Ecr = Real(0.0);
  Real Pcr = Real(0.0);
  Real B2 = Real(0.0);
  Real Bv = Real(0.0);
  Real p = Real(0.0);
  Real pt = Real(0.0);
  Real etot = Real(0.0);
  Real cs = Real(0.0);
  Real cf = Real(0.0);
  Real lp = Real(0.0);
  Real lm = Real(0.0);
};

constexpr int kMaxRkCoreEq = 12;

inline HydroSideState build_hydro_side_state(const Real prim[kMaxRkCoreEq], Real U[kMaxRkCoreEq],
                                             Real F[kMaxRkCoreEq], const RkEqLayout &eq,
                                             const enzo::eos::Params &eos_p) noexcept {
  HydroSideState s{};
  s.rho = prim[0];
  s.vx = prim[2];
  s.vy = prim[3];
  s.vz = prim[4];

  Real h = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0);
  if (eos_p.eos_type > 0) {
    s.p = prim[1];
    enzo::eos::eval(s.p, s.rho, s.eint, h, s.cs, dpdrho, dpde, enzo::eos::Mode::FromPressureRho,
                    eos_p);
  } else {
    s.eint = prim[1];
    enzo::eos::eval(s.p, s.rho, s.eint, h, s.cs, dpdrho, dpde,
                    enzo::eos::Mode::FromInternalEnergyRho, eos_p);
  }
  const Real v2 = s.vx * s.vx + s.vy * s.vy + s.vz * s.vz;
  const Real etot = s.eint + Real(0.5) * v2;

  U[eq.iD] = s.rho;
  U[eq.iS1] = s.rho * s.vx;
  U[eq.iS2] = s.rho * s.vy;
  U[eq.iS3] = s.rho * s.vz;
  U[eq.iEtot] = s.rho * etot;
  if (eq.dual_energy) {
    U[eq.iEint] = s.rho * s.eint;
  }

  F[eq.iD] = s.rho * s.vx;
  F[eq.iS1] = U[eq.iS1] * s.vx + s.p;
  F[eq.iS2] = U[eq.iS2] * s.vx;
  F[eq.iS3] = U[eq.iS3] * s.vx;
  F[eq.iEtot] = s.rho * (Real(0.5) * v2 + h) * s.vx;
  if (eq.dual_energy) {
    F[eq.iEint] = U[eq.iEint] * s.vx;
  }

  s.lp = s.vx + s.cs;
  s.lm = s.vx - s.cs;
  return s;
}

inline MHDSideState build_mhd_side_state_enthalpy(const Real prim[kMaxRkCoreEq],
                                                  Real U[kMaxRkCoreEq], Real F[kMaxRkCoreEq],
                                                  const RkStageParams &sp) noexcept {
  const auto &eq = sp.eq;
  MHDSideState s{};
  s.rho = prim[0];
  s.vx = prim[2];
  s.vy = prim[3];
  s.vz = prim[4];
  s.Bx = prim[5];
  s.By = prim[6];
  s.Bz = prim[7];
  s.Phi = prim[8];
  if (eq.cr_model) {
    s.Ecr = prim[9];
    s.Pcr = s.Ecr * (sp.cr_gamma - Real(1.0));
  }

  s.B2 = s.Bx * s.Bx + s.By * s.By + s.Bz * s.Bz;
  s.Bv = s.Bx * s.vx + s.By * s.vy + s.Bz * s.vz;
  const Real v2 = s.vx * s.vx + s.vy * s.vy + s.vz * s.vz;

  Real h = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0);
  if (sp.eos_p.eos_type > 0) {
    s.p = prim[1];
    enzo::eos::eval(s.p, s.rho, s.eint, h, s.cs, dpdrho, dpde, enzo::eos::Mode::FromPressureRho,
                    sp.eos_p);
  } else {
    s.eint = prim[1];
    enzo::eos::eval(s.p, s.rho, s.eint, h, s.cs, dpdrho, dpde,
                    enzo::eos::Mode::FromInternalEnergyRho, sp.eos_p);
  }
  s.etot = s.eint + Real(0.5) * v2 + Real(0.5) * s.B2 / s.rho;
  Real cs2 = s.cs * s.cs;

  U[eq.iD] = s.rho;
  U[eq.iS1] = s.rho * s.vx;
  U[eq.iS2] = s.rho * s.vy;
  U[eq.iS3] = s.rho * s.vz;
  U[eq.iEtot] = s.rho * s.etot;
  if (eq.dual_energy) {
    U[eq.iEint] = s.rho * s.eint;
  }
  U[eq.iBx] = s.Bx;
  U[eq.iBy] = s.By;
  U[eq.iBz] = s.Bz;
  U[eq.iPhi] = s.Phi;
  if (eq.cr_model) {
    U[eq.iCR] = s.Ecr;
  }

  F[eq.iD] = s.rho * s.vx;
  F[eq.iS1] = U[eq.iS1] * s.vx + s.p + Real(0.5) * s.B2 - s.Bx * s.Bx;
  F[eq.iS2] = U[eq.iS2] * s.vx - s.Bx * s.By;
  F[eq.iS3] = U[eq.iS3] * s.vx - s.Bx * s.Bz;
  F[eq.iEtot] = s.rho * (Real(0.5) * v2 + h) * s.vx + s.B2 * s.vx - s.Bx * s.Bv;
  if (eq.dual_energy) {
    F[eq.iEint] = U[eq.iEint] * s.vx;
  }
  F[eq.iBx] = Real(0.0);
  F[eq.iBy] = s.vx * s.By - s.vy * s.Bx;
  F[eq.iBz] = -s.vz * s.Bx + s.vx * s.Bz;
  if (eq.cr_model) {
    F[eq.iS1] += s.Pcr;
    F[eq.iEtot] += s.Pcr * s.vx;
    F[eq.iCR] = (s.Ecr + s.Pcr) * s.vx;
    cs2 += sp.cr_gamma * s.Pcr / s.rho;
  }

  s.cf = enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2(s.Bx, s.B2, s.rho, cs2));
  s.lp = s.vx + s.cf;
  s.lm = s.vx - s.cf;
  return s;
}

inline MHDSideState build_mhd_side_state_total_pressure(const Real prim[kMaxRkCoreEq],
                                                        Real U[kMaxRkCoreEq], Real F[kMaxRkCoreEq],
                                                        const RkStageParams &sp) noexcept {
  const auto &eq = sp.eq;
  MHDSideState s{};
  s.rho = prim[0];
  s.vx = prim[2];
  s.vy = prim[3];
  s.vz = prim[4];
  s.Bx = prim[5];
  s.By = prim[6];
  s.Bz = prim[7];
  s.Phi = prim[8];
  if (eq.cr_model) {
    s.Ecr = prim[9];
    s.Pcr = s.Ecr * (sp.cr_gamma - Real(1.0));
  }

  s.B2 = s.Bx * s.Bx + s.By * s.By + s.Bz * s.Bz;
  s.Bv = s.Bx * s.vx + s.By * s.vy + s.Bz * s.vz;
  const Real v2 = s.vx * s.vx + s.vy * s.vy + s.vz * s.vz;

  Real h = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0);
  if (sp.eos_p.eos_type > 0) {
    s.p = prim[1];
    enzo::eos::eval(s.p, s.rho, s.eint, h, s.cs, dpdrho, dpde, enzo::eos::Mode::FromPressureRho,
                    sp.eos_p);
  } else {
    s.eint = prim[1];
    enzo::eos::eval(s.p, s.rho, s.eint, h, s.cs, dpdrho, dpde,
                    enzo::eos::Mode::FromInternalEnergyRho, sp.eos_p);
  }
  s.etot = s.rho * (s.eint + Real(0.5) * v2) + Real(0.5) * s.B2;
  s.pt = s.p + Real(0.5) * s.B2 + (eq.cr_model ? s.Pcr : Real(0.0));
  const Real gp_gas = (sp.eos_p.eos_type > 0) ? (s.rho * s.cs * s.cs) : (sp.gamma * s.p);
  const Real gp = gp_gas + (eq.cr_model ? sp.cr_gamma * s.Pcr : Real(0.0));
  const Real disc = enzo::max(Real(0.0), (gp + s.B2) * (gp + s.B2) - Real(4.0) * gp * s.Bx * s.Bx);
  s.cf = enzo::sqrt((gp + s.B2 + enzo::sqrt(disc)) / (Real(2.0) * s.rho));

  U[eq.iD] = s.rho;
  U[eq.iS1] = s.rho * s.vx;
  U[eq.iS2] = s.rho * s.vy;
  U[eq.iS3] = s.rho * s.vz;
  U[eq.iEtot] = s.etot;
  if (eq.dual_energy) {
    U[eq.iEint] = s.rho * s.eint;
  }
  U[eq.iBx] = s.Bx;
  U[eq.iBy] = s.By;
  U[eq.iBz] = s.Bz;
  U[eq.iPhi] = s.Phi;
  if (eq.cr_model) {
    U[eq.iCR] = s.Ecr;
  }

  F[eq.iD] = s.rho * s.vx;
  F[eq.iS1] = U[eq.iS1] * s.vx + s.pt - s.Bx * s.Bx;
  F[eq.iS2] = U[eq.iS2] * s.vx - s.Bx * s.By;
  F[eq.iS3] = U[eq.iS3] * s.vx - s.Bx * s.Bz;
  F[eq.iEtot] = (s.etot + s.pt) * s.vx - s.Bx * s.Bv;
  if (eq.dual_energy) {
    F[eq.iEint] = U[eq.iEint] * s.vx;
  }
  F[eq.iBx] = Real(0.0);
  F[eq.iBy] = s.vx * s.By - s.vy * s.Bx;
  F[eq.iBz] = -s.vz * s.Bx + s.vx * s.Bz;
  if (eq.cr_model) {
    F[eq.iCR] = (s.Ecr + s.Pcr) * s.vx;
  }

  s.lp = s.vx + s.cf;
  s.lm = s.vx - s.cf;
  return s;
}

inline void apply_dedner_glm_flux(Real flux[kMaxRkCoreEq], const Real Ul[kMaxRkCoreEq],
                                  const Real Ur[kMaxRkCoreEq], const RkStageParams &sp,
                                  bool accumulate_bx) noexcept {
  const auto &eq = sp.eq;
  const Real bx_glm = Ul[eq.iPhi] + Real(0.5) * (Ur[eq.iPhi] - Ul[eq.iPhi]) -
                      Real(0.5) * sp.c_h * (Ur[eq.iBx] - Ul[eq.iBx]);
  if (accumulate_bx) {
    flux[eq.iBx] += bx_glm;
  } else {
    flux[eq.iBx] = bx_glm;
  }
  const Real phi_glm = Ul[eq.iBx] + Real(0.5) * (Ur[eq.iBx] - Ul[eq.iBx]) -
                       Real(0.5) / sp.c_h * (Ur[eq.iPhi] - Ul[eq.iPhi]);
  flux[eq.iPhi] = phi_glm * (sp.c_h * sp.c_h);
}

/* ---------- HLLD Helper ---------- */
struct HLLDStarSide {
  Real rho_s = Real(0.0);
  Real vy_s = Real(0.0);
  Real vz_s = Real(0.0);
  Real By_s = Real(0.0);
  Real Bz_s = Real(0.0);
  Real Bv_s = Real(0.0);
  Real etot_s = Real(0.0);
};

inline HLLDStarSide compute_hlld_star_side(const MHDSideState &side, Real S, Real S_M, Real Bx,
                                           Real pt_s, const RkStageParams &sp) noexcept {
  HLLDStarSide st{};
  st.rho_s = side.rho * (S - side.vx) / (S - S_M);
  const Real sam = side.vx - side.cf;
  const Real sap = side.vx + side.cf;
  const Real cs2_p = (sp.eos_p.eos_type > 0) ? (side.rho * side.cs * side.cs) : (sp.gamma * side.p);
  if ((enzo::abs(S_M - side.vx) <= enzo::real_epsilon) &&
      (enzo::abs(side.By) <= enzo::real_epsilon) && (enzo::abs(side.Bz) <= enzo::real_epsilon) &&
      (Bx * Bx >= cs2_p) &&
      ((enzo::abs(S - sam) <= enzo::real_epsilon) || (enzo::abs(S - sap) <= enzo::real_epsilon))) {
    st.vy_s = side.vy;
    st.vz_s = side.vz;
    st.By_s = side.By;
    st.Bz_s = side.Bz;
  } else {
    const Real denom = side.rho * (S - side.vx) * (S - S_M) - Bx * Bx;
    const Real vv_s = (S_M - side.vx) / denom;
    const Real bb_s = (side.rho * (S - side.vx) * (S - side.vx) - Bx * Bx) / denom;
    st.vy_s = side.vy - Bx * side.By * vv_s;
    st.vz_s = side.vz - Bx * side.Bz * vv_s;
    st.By_s = side.By * bb_s;
    st.Bz_s = side.Bz * bb_s;
  }
  st.Bv_s = S_M * Bx + st.vy_s * st.By_s + st.vz_s * st.Bz_s;
  st.etot_s =
      ((S - side.vx) * side.etot - side.pt * side.vx + pt_s * S_M + Bx * (side.Bv - st.Bv_s)) /
      (S - S_M);
  return st;
}

inline void fill_hlld_conserved(Real U[kMaxRkCoreEq], Real rho, Real S_M, Real vy, Real vz,
                                Real etot, Real eint, Real Bx, Real By, Real Bz, Real Phi, Real Ecr,
                                const RkEqLayout &eq) noexcept {
  U[eq.iD] = rho;
  U[eq.iS1] = rho * S_M;
  U[eq.iS2] = rho * vy;
  U[eq.iS3] = rho * vz;
  U[eq.iEtot] = etot;
  if (eq.dual_energy) {
    U[eq.iEint] = rho * eint;
  }
  U[eq.iBx] = Bx;
  U[eq.iBy] = By;
  U[eq.iBz] = Bz;
  U[eq.iPhi] = Phi;
  if (eq.cr_model) {
    U[eq.iCR] = Ecr;
  }
}

/* ---------- Unified Riemann Interface Solver (Returns 0 = OK, 1 = NaN/Error) ---------- */
inline int solve_riemann_hydro(const Real priml[kMaxRkCoreEq], const Real primr[kMaxRkCoreEq],
                               Real flux[kMaxRkCoreEq], const RkStageParams &sp,
                               int solver_mode) noexcept {
  const auto &eq = sp.eq;
  Real Ul[kMaxRkCoreEq] = {};
  Real Ur[kMaxRkCoreEq] = {};
  Real Fl[kMaxRkCoreEq] = {};
  Real Fr[kMaxRkCoreEq] = {};
  const HydroSideState sl = build_hydro_side_state(priml, Ul, Fl, eq, sp.eos_p);
  const HydroSideState sr = build_hydro_side_state(primr, Ur, Fr, eq, sp.eos_p);

  if (solver_mode == LLF) {
    const Real ap = enzo::max(Real(0.0), enzo::max(sl.lp, sr.lp));
    const Real am = enzo::max(Real(0.0), enzo::max(-sl.lm, -sr.lm));
    const Real a0 = enzo::max(ap, am);
    for (int f = 0; f < eq.neq; ++f) {
      flux[f] = Real(0.5) * (Fl[f] + Fr[f] - a0 * (Ur[f] - Ul[f]));
    }
    return 0;
  }

  if (solver_mode == HLL) {
    const Real ap = enzo::max(Real(0.0), enzo::max(sl.lp, sr.lp));
    const Real am = enzo::max(Real(0.0), enzo::max(-sl.lm, -sr.lm));
    const Real denom = ap + am;
    for (int f = 0; f < eq.neq; ++f) {
      flux[f] = (ap * Fl[f] + am * Fr[f] - ap * am * (Ur[f] - Ul[f])) / denom;
    }
    return 0;
  }

  /* HLLC */
  const Real lam_l = enzo::min(sl.lm, sr.lm);
  const Real lam_r = enzo::max(sl.lp, sr.lp);
  const Real lam_c =
      (sr.rho * sr.vx * (lam_r - sr.vx) - sl.rho * sl.vx * (lam_l - sl.vx) + sl.p - sr.p) /
      (sr.rho * (lam_r - sr.vx) - sl.rho * (lam_l - sl.vx));

  if (lam_l >= Real(0.0)) {
    for (int f = 0; f < eq.neq; ++f) {
      flux[f] = Fl[f];
    }
  } else if (lam_r <= Real(0.0)) {
    for (int f = 0; f < eq.neq; ++f) {
      flux[f] = Fr[f];
    }
  } else {
    const HydroSideState &side = (lam_c >= Real(0.0)) ? sl : sr;
    const Real lam = (lam_c >= Real(0.0)) ? lam_l : lam_r;
    Real rho_c = side.rho * (lam - side.vx) / (lam - lam_c);
    Real p_c = side.p + side.rho * (side.vx - lam) * (side.vx - lam_c);
    const Real p_star = p_c;
    const Real vx_c = lam_c;
    const Real vy_c = side.vy * side.rho / rho_c * (lam - side.vx) / (lam - lam_c);
    const Real vz_c = side.vz * side.rho / rho_c * (lam - side.vx) / (lam - lam_c);
    const Real v2 = vx_c * vx_c + vy_c * vy_c + vz_c * vz_c;
    Real eint_c = Real(0.0), h = Real(0.0), cs_c = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0);
    enzo::eos::eval(p_c, rho_c, eint_c, h, cs_c, dpdrho, dpde, enzo::eos::Mode::FromPressureRho,
                    sp.eos_p);
    flux[eq.iD] = rho_c * vx_c;
    flux[eq.iS1] = rho_c * vx_c * vx_c + p_star;
    flux[eq.iS2] = rho_c * vy_c * vx_c;
    flux[eq.iS3] = rho_c * vz_c * vx_c;
    flux[eq.iEtot] = (rho_c * (Real(0.5) * v2 + eint_c) + p_star) * vx_c;
    if (eq.dual_energy) {
      flux[eq.iEint] = rho_c * eint_c * vx_c;
    }
  }
  return (flux[eq.iD] != flux[eq.iD]) ? 1 : 0;
}

inline int solve_riemann_mhd(const Real priml[kMaxRkCoreEq], const Real primr[kMaxRkCoreEq],
                             Real flux[kMaxRkCoreEq], const RkStageParams &sp,
                             int solver_mode) noexcept {
  const auto &eq = sp.eq;
  Real Ul[kMaxRkCoreEq] = {};
  Real Ur[kMaxRkCoreEq] = {};
  Real Fl[kMaxRkCoreEq] = {};
  Real Fr[kMaxRkCoreEq] = {};

  if (solver_mode == LLF || solver_mode == HLL) {
    const MHDSideState sl = build_mhd_side_state_enthalpy(priml, Ul, Fl, sp);
    const MHDSideState sr = build_mhd_side_state_enthalpy(primr, Ur, Fr, sp);
    const Real ap = enzo::max(Real(0.0), enzo::max(sl.lp, sr.lp));
    const Real am = enzo::max(Real(0.0), enzo::max(-sl.lm, -sr.lm));
    if (solver_mode == LLF) {
      const Real a0 = enzo::max(ap, am);
      for (int f = 0; f < eq.neq; ++f) {
        if (f == eq.iPhi) {
          continue;
        }
        flux[f] = Real(0.5) * (Fl[f] + Fr[f] - a0 * (Ur[f] - Ul[f]));
      }
    } else {
      const Real denom = ap + am;
      for (int f = 0; f < eq.neq; ++f) {
        if (f == eq.iPhi) {
          continue;
        }
        flux[f] = (ap * Fl[f] + am * Fr[f] - ap * am * (Ur[f] - Ul[f])) / denom;
      }
    }
    apply_dedner_glm_flux(flux, Ul, Ur, sp, /*accumulate_bx=*/true);
    return 0;
  }

  /* HLLD */
  const MHDSideState sl = build_mhd_side_state_total_pressure(priml, Ul, Fl, sp);
  const MHDSideState sr = build_mhd_side_state_total_pressure(primr, Ur, Fr, sp);
  const Real Bx = Real(0.5) * (sl.Bx + sr.Bx);
  const Real S_l = enzo::min(sl.vx, sr.vx) - enzo::max(sl.cf, sr.cf);
  const Real S_r = enzo::max(sl.vx, sr.vx) + enzo::max(sl.cf, sr.cf);

  if (S_l > Real(0.0)) {
    for (int f = 0; f < eq.neq; ++f) {
      if (f != eq.iPhi) {
        flux[f] = Fl[f];
      }
    }
    apply_dedner_glm_flux(flux, Ul, Ur, sp, /*accumulate_bx=*/false);
    return 0;
  }
  if (S_r < Real(0.0)) {
    for (int f = 0; f < eq.neq; ++f) {
      if (f != eq.iPhi) {
        flux[f] = Fr[f];
      }
    }
    apply_dedner_glm_flux(flux, Ul, Ur, sp, /*accumulate_bx=*/false);
    return 0;
  }

  const Real S_M =
      ((S_r - sr.vx) * sr.rho * sr.vx - (S_l - sl.vx) * sl.rho * sl.vx - sr.pt + sl.pt) /
      ((S_r - sr.vx) * sr.rho - (S_l - sl.vx) * sl.rho);
  const Real pt_s = ((S_r - sr.vx) * sr.rho * sl.pt - (S_l - sl.vx) * sl.rho * sr.pt +
                     sl.rho * sr.rho * (S_r - sr.vx) * (S_l - sl.vx) * (sr.vx - sl.vx)) /
                    ((S_r - sr.vx) * sr.rho - (S_l - sl.vx) * sl.rho);

  const HLLDStarSide ls = compute_hlld_star_side(sl, S_l, S_M, Bx, pt_s, sp);
  const HLLDStarSide rs = compute_hlld_star_side(sr, S_r, S_M, Bx, pt_s, sp);
  const Real S_ls = S_M - enzo::abs(Bx) / enzo::sqrt(ls.rho_s);
  const Real S_rs = S_M + enzo::abs(Bx) / enzo::sqrt(rs.rho_s);

  Real Us[kMaxRkCoreEq] = {};
  if ((S_l <= Real(0.0) && S_ls >= Real(0.0)) || (S_rs <= Real(0.0) && S_r >= Real(0.0))) {
    const bool is_left = (S_l <= Real(0.0) && S_ls >= Real(0.0));
    const MHDSideState &side = is_left ? sl : sr;
    const HLLDStarSide &st = is_left ? ls : rs;
    const Real S = is_left ? S_l : S_r;
    const Real *U_side = is_left ? Ul : Ur;
    const Real *F_side = is_left ? Fl : Fr;
    const Real Ecr_s = eq.cr_model ? (side.Ecr * (S - side.vx) / (S - S_M)) : Real(0.0);
    fill_hlld_conserved(Us, st.rho_s, S_M, st.vy_s, st.vz_s, st.etot_s, side.eint, Bx, st.By_s,
                        st.Bz_s, side.Phi, Ecr_s, eq);
    for (int f = 0; f < eq.neq; ++f) {
      if (f != eq.iPhi) {
        flux[f] = F_side[f] + S * (Us[f] - U_side[f]);
      }
    }
    apply_dedner_glm_flux(flux, Ul, Ur, sp, /*accumulate_bx=*/false);
    return 0;
  }

  const Real sqrt_rho_ls = enzo::sqrt(ls.rho_s);
  const Real sqrt_rho_rs = enzo::sqrt(rs.rho_s);
  const Real rho_savg = sqrt_rho_ls + sqrt_rho_rs;
  const Real sgn_bx = static_cast<Real>(enzo::sign(Bx));
  const Real vy_ss =
      (sqrt_rho_ls * ls.vy_s + sqrt_rho_rs * rs.vy_s + (rs.By_s - ls.By_s) * sgn_bx) / rho_savg;
  const Real vz_ss =
      (sqrt_rho_ls * ls.vz_s + sqrt_rho_rs * rs.vz_s + (rs.Bz_s - ls.Bz_s) * sgn_bx) / rho_savg;
  const Real By_ss = (sqrt_rho_ls * rs.By_s + sqrt_rho_rs * ls.By_s +
                      enzo::sqrt(ls.rho_s * rs.rho_s) * (rs.vy_s - ls.vy_s) * sgn_bx) /
                     rho_savg;
  const Real Bz_ss = (sqrt_rho_ls * rs.Bz_s + sqrt_rho_rs * ls.Bz_s +
                      enzo::sqrt(ls.rho_s * rs.rho_s) * (rs.vz_s - ls.vz_s) * sgn_bx) /
                     rho_savg;
  const Real Bv_ss = S_M * Bx + vy_ss * By_ss + vz_ss * Bz_ss;

  Real Uss[kMaxRkCoreEq] = {};
  if ((S_ls <= Real(0.0) && S_M >= Real(0.0)) || (S_M <= Real(0.0) && S_rs >= Real(0.0))) {
    const bool is_left = (S_ls <= Real(0.0) && S_M >= Real(0.0));
    const MHDSideState &side = is_left ? sl : sr;
    const HLLDStarSide &st = is_left ? ls : rs;
    const Real S = is_left ? S_l : S_r;
    const Real S_star = is_left ? S_ls : S_rs;
    const Real etot_ss = is_left ? (ls.etot_s - sqrt_rho_ls * (ls.Bv_s - Bv_ss) * sgn_bx)
                                 : (rs.etot_s + sqrt_rho_rs * (rs.Bv_s - Bv_ss) * sgn_bx);
    const Real *U_side = is_left ? Ul : Ur;
    const Real *F_side = is_left ? Fl : Fr;
    const Real Ecr_s = eq.cr_model ? (side.Ecr * (S - side.vx) / (S - S_M)) : Real(0.0);
    fill_hlld_conserved(Us, st.rho_s, S_M, st.vy_s, st.vz_s, st.etot_s, side.eint, Bx, st.By_s,
                        st.Bz_s, side.Phi, Ecr_s, eq);
    fill_hlld_conserved(Uss, st.rho_s, S_M, vy_ss, vz_ss, etot_ss, side.eint, Bx, By_ss, Bz_ss,
                        side.Phi, Ecr_s, eq);
    for (int f = 0; f < eq.neq; ++f) {
      if (f != eq.iPhi) {
        flux[f] = F_side[f] + S_star * Uss[f] - (S_star - S) * Us[f] - S * U_side[f];
      }
    }
    apply_dedner_glm_flux(flux, Ul, Ur, sp, /*accumulate_bx=*/false);
    return 0;
  }
  return 1;
}

/* ---------- Helper to Read/Load Primitive State From BaryonSlab (Zero-Copy) ---------- */
inline Real load_bf(const Real *slab, std::size_t stride, int f, std::size_t cell) noexcept {
  return (f >= 0) ? slab[static_cast<std::size_t>(f) * stride + cell] : Real(0.0);
}

inline Real load_species_frac(const Real *slab, std::size_t stride, int f_sp, int f_dens,
                              std::size_t cell) noexcept {
  const Real rho = slab[static_cast<std::size_t>(f_dens) * stride + cell];
  return slab[static_cast<std::size_t>(f_sp) * stride + cell] / rho;
}

/* Extracts the 1D swept primitive core state prim1[0..nprim_core-1] at cell. */
inline void load_swept_core_prim(const RkGridDesc &gd, std::size_t cell, int axis,
                                 const RkStageParams &sp, Real out[kMaxRkCoreEq]) noexcept {
  const auto &eq = sp.eq;
  const Real *slab = gd.baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const int v_fields[3] = {gd.bf_map[eq.ivx], gd.bf_map[eq.ivy], gd.bf_map[eq.ivz]};
  const Real rho = load_bf(slab, fs, gd.bf_map[eq.iden], cell);
  const Real vx = load_bf(slab, fs, v_fields[kRkCyclicMap[axis][0]], cell);
  const Real vy = load_bf(slab, fs, v_fields[kRkCyclicMap[axis][1]], cell);
  const Real vz = load_bf(slab, fs, v_fields[kRkCyclicMap[axis][2]], cell);

  Real eint = Real(0.0);
  if (eq.dual_energy) {
    eint = load_bf(slab, fs, gd.bf_map[eq.ieint], cell);
  } else {
    const Real etot = load_bf(slab, fs, gd.bf_map[eq.ietot], cell);
    eint = etot - Real(0.5) * (vx * vx + vy * vy + vz * vz);
  }

  if (eq.is_mhd) {
    const int b_fields[3] = {gd.bf_map[eq.iBx], gd.bf_map[eq.iBy], gd.bf_map[eq.iBz]};
    const Real Bx = load_bf(slab, fs, b_fields[kRkCyclicMap[axis][0]], cell);
    const Real By = load_bf(slab, fs, b_fields[kRkCyclicMap[axis][1]], cell);
    const Real Bz = load_bf(slab, fs, b_fields[kRkCyclicMap[axis][2]], cell);
    if (!eq.dual_energy) {
      eint -= Real(0.5) * (Bx * Bx + By * By + Bz * Bz) / rho;
    }
    Real p_or_e = eint;
    if (sp.eos_p.eos_type > 0) {
      Real p = Real(0.0), h = Real(0.0), cs = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0);
      enzo::eos::eval(p, rho, eint, h, cs, dpdrho, dpde, enzo::eos::Mode::Barotropic, sp.eos_p);
      p_or_e = p;
    }
    const Real p_floor = (sp.eos_p.eos_type > 0)
                             ? (gd.min_coeff * rho * rho * (sp.gamma - Real(1.0)))
                             : (gd.min_coeff * rho);
    out[0] = rho;
    out[1] = enzo::max(p_or_e, p_floor);
    out[2] = vx;
    out[3] = vy;
    out[4] = vz;
    out[5] = Bx;
    out[6] = By;
    out[7] = Bz;
    out[8] = load_bf(slab, fs, gd.bf_map[eq.iPhi], cell);
    if (eq.cr_model) {
      out[9] = load_bf(slab, fs, gd.bf_map[eq.iCR], cell);
    }
  } else {
    Real p_or_e = eint;
    if (sp.eos_p.eos_type > 0) {
      Real p = Real(0.0), h = Real(0.0), cs = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0);
      enzo::eos::eval(p, rho, eint, h, cs, dpdrho, dpde, enzo::eos::Mode::Barotropic, sp.eos_p);
      p_or_e = p;
    }
    const Real p_floor = (sp.eos_p.eos_type > 0)
                             ? (gd.min_coeff * rho * rho * (sp.gamma - Real(1.0)))
                             : (gd.min_coeff * rho);
    out[0] = rho;
    out[1] = enzo::max(p_or_e, p_floor);
    out[2] = vx;
    out[3] = vy;
    out[4] = vz;
  }
}

inline void load_clamped_swept_core(const RkGridDesc &gd, std::size_t base_cell, std::size_t s_axis,
                                    int axis, int pos, int line_dim, const RkStageParams &sp,
                                    Real dst[kMaxRkCoreEq]) noexcept {
  const int cp = (pos < 0) ? 0 : ((pos >= line_dim) ? (line_dim - 1) : pos);
  load_swept_core_prim(gd, base_cell + static_cast<std::size_t>(cp) * s_axis, axis, sp, dst);
}

/* Extracts exact cell-averaged conserved swept state U[0..ncons-1] directly from
   BaryonSlab (avoiding O(h^2) Jensen commutator error in Buchmueller & Helzel 2014 /
   Felker & Stone 2018 4th-order FV transverse quadrature):
   [0]=rho, [1]=E_tot, [2]=rho*vn, [3]=rho*vt1, [4]=rho*vt2,
   [5]=Bn, [6]=Bt1, [7]=Bt2, [8]=Phi, [9]=CR, [dual_idx]=rho*eint (when DE). */
inline int load_swept_core_cons(const RkGridDesc &gd, std::size_t cell, int axis,
                                const RkStageParams &sp, Real out[kMaxRkCoreEq]) noexcept {
  const auto &eq = sp.eq;
  const Real *slab = gd.baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const int v_fields[3] = {gd.bf_map[eq.ivx], gd.bf_map[eq.ivy], gd.bf_map[eq.ivz]};
  const Real rho = load_bf(slab, fs, gd.bf_map[eq.iden], cell);
  const Real vx = load_bf(slab, fs, v_fields[kRkCyclicMap[axis][0]], cell);
  const Real vy = load_bf(slab, fs, v_fields[kRkCyclicMap[axis][1]], cell);
  const Real vz = load_bf(slab, fs, v_fields[kRkCyclicMap[axis][2]], cell);
  const Real etot = load_bf(slab, fs, gd.bf_map[eq.ietot], cell);
  out[0] = rho;
  out[1] = rho * etot;
  out[2] = rho * vx;
  out[3] = rho * vy;
  out[4] = rho * vz;
  int ncons = 5;
  if (eq.is_mhd) {
    const int b_fields[3] = {gd.bf_map[eq.iBx], gd.bf_map[eq.iBy], gd.bf_map[eq.iBz]};
    out[5] = load_bf(slab, fs, b_fields[kRkCyclicMap[axis][0]], cell);
    out[6] = load_bf(slab, fs, b_fields[kRkCyclicMap[axis][1]], cell);
    out[7] = load_bf(slab, fs, b_fields[kRkCyclicMap[axis][2]], cell);
    out[8] = load_bf(slab, fs, gd.bf_map[eq.iPhi], cell);
    ncons = 9;
    if (eq.cr_model) {
      out[9] = load_bf(slab, fs, gd.bf_map[eq.iCR], cell);
      ncons = 10;
    }
  }
  if (eq.dual_energy) {
    out[ncons] = rho * load_bf(slab, fs, gd.bf_map[eq.ieint], cell);
    ++ncons;
  }
  return ncons;
}

inline void cons_to_swept_prim_pt(const Real u[kMaxRkCoreEq], const RkGridDesc &gd,
                                  const RkStageParams &sp, Real w[kMaxRkCoreEq]) noexcept {
  const auto &eq = sp.eq;
  const Real rho = enzo::max(u[0], sp.small_rho);
  const Real inv_rho = Real(1.0) / rho;
  const Real vx = u[2] * inv_rho;
  const Real vy = u[3] * inv_rho;
  const Real vz = u[4] * inv_rho;
  const Real ke = Real(0.5) * (vx * vx + vy * vy + vz * vz);
  Real eint = Real(0.0);
  if (eq.dual_energy) {
    const int de_slot = eq.is_mhd ? (eq.cr_model ? 10 : 9) : 5;
    eint = u[de_slot] * inv_rho;
  } else {
    Real me = Real(0.0);
    if (eq.is_mhd) {
      me = Real(0.5) * (u[5] * u[5] + u[6] * u[6] + u[7] * u[7]) * inv_rho;
    }
    eint = u[1] * inv_rho - ke - me;
  }
  Real p_or_e = eint;
  if (sp.eos_p.eos_type > 0) {
    Real p = Real(0.0), h = Real(0.0), cs = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0);
    enzo::eos::eval(p, rho, eint, h, cs, dpdrho, dpde, enzo::eos::Mode::Barotropic, sp.eos_p);
    p_or_e = p;
  }
  const Real p_floor = (sp.eos_p.eos_type > 0) ? (gd.min_coeff * rho * rho * (sp.gamma - Real(1.0)))
                                               : (gd.min_coeff * rho);
  w[0] = rho;
  w[1] = enzo::max(p_or_e, p_floor);
  w[2] = vx;
  w[3] = vy;
  w[4] = vz;
  if (eq.is_mhd) {
    w[5] = u[5];
    w[6] = u[6];
    w[7] = u[7];
    w[8] = u[8];
    if (eq.cr_model) {
      w[9] = u[9];
    }
  }
}

inline int reconstruct_interface_cons_hp(const RkGridDesc &gd, std::size_t base_cell,
                                         std::size_t s_axis, int axis, int f_idx,
                                         const RkStageParams &sp, int recon, Real ul[kMaxRkCoreEq],
                                         Real ur[kMaxRkCoreEq]) noexcept {
  const int line_dim = gd.dims[axis];
  const int c_l = f_idx + sp.nghost - 1;
  Real us[6][kMaxRkCoreEq] = {};
  int ncons = 5;
  for (int m = 0; m < 6; ++m) {
    const int pos = c_l - 2 + m;
    const int cp = (pos < 0) ? 0 : ((pos >= line_dim) ? (line_dim - 1) : pos);
    ncons = load_swept_core_cons(gd, base_cell + static_cast<std::size_t>(cp) * s_axis, axis, sp,
                                 us[m]);
  }
  for (int f = 0; f < ncons; ++f) {
    Real dr = Real(0.0);
    Real dl = Real(0.0);
    hp::reconstruct_scalar_hp(recon, us[0][f], us[1][f], us[2][f], us[3][f], us[4][f], Real(0.0),
                              ul[f], dr);
    hp::reconstruct_scalar_hp(recon, us[1][f], us[2][f], us[3][f], us[4][f], us[5][f], Real(0.0),
                              dl, ur[f]);
  }
  return ncons;
}

/* Reconstructs swept core primitive states at face f_idx using WENO3, WENO5-Z, or PPM5
   (with optional Stone et al. 2008 closed-form 5/7+2-wave characteristic projection).
   Swept layout from load_swept_core_prim: [0]=rho, [1]=eint(or P), [2]=vn, [3]=vt1,
   [4]=vt2, [5]=Bn, [6]=Bt1, [7]=Bt2, [8]=Phi, [9]=CR. */
inline void reconstruct_interface_prims_hp(const RkGridDesc &gd, std::size_t base_cell,
                                           std::size_t s_axis, int axis, int f_idx,
                                           const RkStageParams &sp, int recon,
                                           Real priml[kMaxRkCoreEq],
                                           Real primr[kMaxRkCoreEq]) noexcept {
  const auto &eq = sp.eq;
  const int nc = eq.nprim_core;
  const int line_dim = gd.dims[axis];
  const int c_l = f_idx + sp.nghost - 1;
  Real ps[6][kMaxRkCoreEq] = {};
  for (int m = 0; m < 6; ++m) {
    load_clamped_swept_core(gd, base_cell, s_axis, axis, c_l - 2 + m, line_dim, sp, ps[m]);
  }

  const bool do_char =
      (sp.use_char_proj != 0) && (recon == WENO5 || recon == PPM5) && (sp.eos_p.eos_type == 0);
  Real flat_l = Real(0.0);
  Real flat_r = Real(0.0);
  if (recon == PPM5 && sp.use_shock_flat != 0 && sp.nghost >= 4) {
    /* Convert eint -> P proxy for CW84 flattening with neighbor-max (uses p_ext[0], p_ext[7]). */
    const Real gm1 = sp.gamma - Real(1.0);
    Real p_ext[8] = {};
    Real v_ext[8] = {};
    for (int m = 0; m < 8; ++m) {
      Real tmp[kMaxRkCoreEq] = {};
      load_clamped_swept_core(gd, base_cell, s_axis, axis, c_l - 3 + m, line_dim, sp, tmp);
      p_ext[m] = (sp.eos_p.eos_type == 0) ? (gm1 * tmp[0] * tmp[1]) : tmp[1];
      v_ext[m] = tmp[2];
    }
    const Real fl_c =
        hp::cw84_flattening_factor(p_ext[1], p_ext[2], p_ext[4], p_ext[5], v_ext[2], v_ext[4]);
    const Real fl_lm1 =
        hp::cw84_flattening_factor(p_ext[0], p_ext[1], p_ext[3], p_ext[4], v_ext[1], v_ext[3]);
    const Real fl_rp1 =
        hp::cw84_flattening_factor(p_ext[3], p_ext[4], p_ext[6], p_ext[7], v_ext[4], v_ext[6]);
    const Real fl_l_nb = (p_ext[4] - p_ext[2] < Real(0.0)) ? fl_rp1 : fl_lm1;
    const Real fl_r_nb =
        (p_ext[5] - p_ext[3] < Real(0.0))
            ? hp::cw84_flattening_factor(p_ext[3], p_ext[4], p_ext[6], p_ext[7], v_ext[4], v_ext[6])
            : fl_c;
    flat_l = enzo::max(fl_c, fl_l_nb);
    flat_r = enzo::max(fl_rp1, fl_r_nb);
  }

  if (!do_char) {
    for (int f = 0; f < nc; ++f) {
      Real dummy_r = Real(0.0);
      Real dummy_l = Real(0.0);
      hp::reconstruct_scalar_hp(recon, ps[0][f], ps[1][f], ps[2][f], ps[3][f], ps[4][f], flat_l,
                                priml[f], dummy_r);
      hp::reconstruct_scalar_hp(recon, ps[1][f], ps[2][f], ps[3][f], ps[4][f], ps[5][f], flat_r,
                                dummy_l, primr[f]);
    }
  } else {
    const Real gm1 = sp.gamma - Real(1.0);
    auto to_stone_p = [gm1](const Real s[kMaxRkCoreEq]) {
      return enzo::max(gm1 * s[0] * s[1], Real(1.0e-30));
    };
    if (!eq.is_mhd) {
      for (int side = 0; side < 2; ++side) {
        const int off = side;
        const int ctr = 2 + side;
        const Real flat_s = (side == 0) ? flat_l : flat_r;
        Real *out = (side == 0) ? priml : primr;
        const Real rho0 = enzo::max(ps[ctr][0], sp.small_rho);
        const Real p0 = to_stone_p(ps[ctr]);
        const Real cs0 = enzo::sqrt(enzo::max(sp.gamma * p0 / rho0, Real(1.0e-30)));
        Real w_st[5][5] = {};
        for (int m = 0; m < 5; ++m) {
          const Real dW[5] = {ps[m + off][0] - ps[ctr][0], ps[m + off][2] - ps[ctr][2],
                              ps[m + off][3] - ps[ctr][3], ps[m + off][4] - ps[ctr][4],
                              to_stone_p(ps[m + off]) - p0};
          hp::hd_prim_to_char5(dW, rho0, cs0, w_st[m]);
        }
        Real ws[5] = {};
        for (int c = 0; c < 5; ++c) {
          Real d_unused = Real(0.0);
          if (side == 0) {
            hp::reconstruct_scalar_hp(recon, w_st[0][c], w_st[1][c], w_st[2][c], w_st[3][c],
                                      w_st[4][c], flat_s, ws[c], d_unused);
          } else {
            hp::reconstruct_scalar_hp(recon, w_st[0][c], w_st[1][c], w_st[2][c], w_st[3][c],
                                      w_st[4][c], flat_s, d_unused, ws[c]);
          }
        }
        Real dWs[5] = {};
        hp::hd_char5_to_prim(ws, rho0, cs0, dWs);
        const Real rho_s = enzo::max(ps[ctr][0] + dWs[0], sp.small_rho);
        const Real p_s = enzo::max(p0 + dWs[4], sp.p_floor);
        out[0] = rho_s;
        out[1] = p_s / (gm1 * rho_s);
        out[2] = ps[ctr][2] + dWs[1];
        out[3] = ps[ctr][3] + dWs[2];
        out[4] = ps[ctr][4] + dWs[3];
      }
    } else {
      /* Dedner MHD: 7-wave projection on (rho, vn, vt1, vt2, P, Bt1, Bt2) + 2-wave GLM (Bn, Phi).
       */
      for (int side = 0; side < 2; ++side) {
        const int off = side;
        const int ctr = 2 + side;
        const Real flat_s = (side == 0) ? flat_l : flat_r;
        Real *out = (side == 0) ? priml : primr;
        const Real rho0 = enzo::max(ps[ctr][0], sp.small_rho);
        const Real p0 = to_stone_p(ps[ctr]);
        const auto eig =
            hp::make_mhd_eigen7(rho0, p0, ps[ctr][5], ps[ctr][6], ps[ctr][7], sp.gamma);
        Real w_st[5][7] = {};
        Real wm_st[5] = {};
        Real wp_st[5] = {};
        for (int m = 0; m < 5; ++m) {
          const int k = m + off;
          const Real dW[7] = {ps[k][0] - ps[ctr][0], ps[k][2] - ps[ctr][2],  ps[k][3] - ps[ctr][3],
                              ps[k][4] - ps[ctr][4], to_stone_p(ps[k]) - p0, ps[k][6] - ps[ctr][6],
                              ps[k][7] - ps[ctr][7]};
          hp::mhd_prim_to_char7(dW, eig, w_st[m]);
          hp::glm_prim_to_char2(ps[k][5] - ps[ctr][5], ps[k][8] - ps[ctr][8], sp.c_h, wm_st[m],
                                wp_st[m]);
        }
        Real ws[7] = {};
        for (int c = 0; c < 7; ++c) {
          Real d1 = Real(0.0), d2 = Real(0.0);
          hp::reconstruct_scalar_hp(recon, w_st[0][c], w_st[1][c], w_st[2][c], w_st[3][c],
                                    w_st[4][c], flat_s, d1, d2);
          ws[c] = (side == 0) ? d1 : d2;
        }
        Real wm_s = Real(0.0), wp_s = Real(0.0), d1 = Real(0.0), d2 = Real(0.0);
        hp::reconstruct_scalar_hp(recon, wm_st[0], wm_st[1], wm_st[2], wm_st[3], wm_st[4], flat_s,
                                  d1, d2);
        wm_s = (side == 0) ? d1 : d2;
        hp::reconstruct_scalar_hp(recon, wp_st[0], wp_st[1], wp_st[2], wp_st[3], wp_st[4], flat_s,
                                  d1, d2);
        wp_s = (side == 0) ? d1 : d2;
        Real dWs[7] = {};
        hp::mhd_char7_to_prim(ws, eig, dWs);
        Real dBn = Real(0.0), dPhi = Real(0.0);
        hp::glm_char2_to_prim(wm_s, wp_s, sp.c_h, dBn, dPhi);
        const Real rho_s = enzo::max(ps[ctr][0] + dWs[0], sp.small_rho);
        const Real p_s = enzo::max(p0 + dWs[4], sp.p_floor);
        out[0] = rho_s;
        out[1] = p_s / (gm1 * rho_s);
        out[2] = ps[ctr][2] + dWs[1];
        out[3] = ps[ctr][3] + dWs[2];
        out[4] = ps[ctr][4] + dWs[3];
        out[5] = ps[ctr][5] + dBn;
        out[6] = ps[ctr][6] + dWs[5];
        out[7] = ps[ctr][7] + dWs[6];
        out[8] = ps[ctr][8] + dPhi;
        if (eq.cr_model) {
          Real cr1 = Real(0.0), cr2 = Real(0.0);
          hp::reconstruct_scalar_hp(recon, ps[off][9], ps[off + 1][9], ps[off + 2][9],
                                    ps[off + 3][9], ps[off + 4][9], flat_s, cr1, cr2);
          out[9] = enzo::max((side == 0) ? cr1 : cr2, sp.cr_dens_floor);
        }
      }
    }
  }

  priml[0] = enzo::max(priml[0], sp.small_rho);
  primr[0] = enzo::max(primr[0], sp.small_rho);
  if (sp.eos_p.eos_type == 0) {
    priml[1] = enzo::max(priml[1], sp.emin > Real(0.0) ? sp.emin : Real(1.0e-30));
    primr[1] = enzo::max(primr[1], sp.emin > Real(0.0) ? sp.emin : Real(1.0e-30));
  } else {
    priml[1] = enzo::max(priml[1], sp.p_floor);
    primr[1] = enzo::max(primr[1], sp.p_floor);
  }
}

/* Solves the Riemann problem on reconstructed swept primitives and unpermutes vector flux
   components back into the global (x, y, z) frame. */
inline int eval_core_flux_from_prims(const Real priml[kMaxRkCoreEq], const Real primr[kMaxRkCoreEq],
                                     int axis, const RkStageParams &sp, int riemann,
                                     Real flux_out[kMaxRkCoreEq]) noexcept {
  const auto &eq = sp.eq;
  Real swept_flux[kMaxRkCoreEq] = {};
  const int err = eq.is_mhd ? solve_riemann_mhd(priml, primr, swept_flux, sp, riemann)
                            : solve_riemann_hydro(priml, primr, swept_flux, sp, riemann);
  flux_out[eq.iD] = swept_flux[eq.iD];
  const int s_idx[3] = {eq.iS1, eq.iS2, eq.iS3};
  flux_out[eq.iS1] = swept_flux[s_idx[kRkInvCyclicMap[axis][0]]];
  flux_out[eq.iS2] = swept_flux[s_idx[kRkInvCyclicMap[axis][1]]];
  flux_out[eq.iS3] = swept_flux[s_idx[kRkInvCyclicMap[axis][2]]];
  flux_out[eq.iEtot] = swept_flux[eq.iEtot];
  if (eq.dual_energy) {
    flux_out[eq.iEint] = swept_flux[eq.iEint];
  }
  if (eq.is_mhd) {
    const int b_idx[3] = {eq.iBx, eq.iBy, eq.iBz};
    flux_out[eq.iBx] = swept_flux[b_idx[kRkInvCyclicMap[axis][0]]];
    flux_out[eq.iBy] = swept_flux[b_idx[kRkInvCyclicMap[axis][1]]];
    flux_out[eq.iBz] = swept_flux[b_idx[kRkInvCyclicMap[axis][2]]];
    flux_out[eq.iPhi] = swept_flux[eq.iPhi];
    if (eq.cr_model) {
      flux_out[eq.iCR] = swept_flux[eq.iCR];
    }
  }
  return err;
}

/* Evaluates 1 interface flux for all core equations at face index f_idx
   (between cells f_idx + nghost - 1 and f_idx + nghost along `axis`). */
inline int eval_interface_core_flux(const RkGridDesc &gd, int base_i, int base_j, int base_k,
                                    int axis, int f_idx, const RkStageParams &sp,
                                    Real flux_out[kMaxRkCoreEq]) noexcept {
  const auto &eq = sp.eq;
  const int d0 = gd.dims[0];
  const int d1 = gd.dims[1];
  const std::size_t s_axis =
      (axis == 0) ? std::size_t(1)
                  : ((axis == 1) ? static_cast<std::size_t>(d0)
                                 : static_cast<std::size_t>(d0) * static_cast<std::size_t>(d1));
  const std::size_t base_cell = (static_cast<std::size_t>(base_k) * static_cast<std::size_t>(d1) +
                                 static_cast<std::size_t>(base_j)) *
                                    static_cast<std::size_t>(d0) +
                                static_cast<std::size_t>(base_i);

  const int iprim = f_idx + sp.nghost - 1;
  const int recon = (sp.fallback > 0) ? ZERO : sp.recon;
  const int riemann = (sp.fallback > 0) ? LLF : sp.riemann;
  const int nc = eq.nprim_core;

  Real priml[kMaxRkCoreEq] = {};
  Real primr[kMaxRkCoreEq] = {};

  if (recon == ZERO) {
    load_swept_core_prim(gd, base_cell + static_cast<std::size_t>(iprim) * s_axis, axis, sp, priml);
    load_swept_core_prim(gd, base_cell + static_cast<std::size_t>(iprim + 1) * s_axis, axis, sp,
                         primr);
  } else if (recon == WENO3 || recon == WENO5 || recon == PPM5) {
    reconstruct_interface_prims_hp(gd, base_cell, s_axis, axis, f_idx, sp, recon, priml, primr);
  } else if (recon == PLM && !sp.cons_plm) {
    Real pm1[kMaxRkCoreEq] = {};
    Real p0[kMaxRkCoreEq] = {};
    Real pp1[kMaxRkCoreEq] = {};
    Real pp2[kMaxRkCoreEq] = {};
    load_swept_core_prim(gd, base_cell + static_cast<std::size_t>(iprim - 1) * s_axis, axis, sp,
                         pm1);
    load_swept_core_prim(gd, base_cell + static_cast<std::size_t>(iprim) * s_axis, axis, sp, p0);
    load_swept_core_prim(gd, base_cell + static_cast<std::size_t>(iprim + 1) * s_axis, axis, sp,
                         pp1);
    load_swept_core_prim(gd, base_cell + static_cast<std::size_t>(iprim + 2) * s_axis, axis, sp,
                         pp2);
    for (int f = 0; f < nc; ++f) {
      priml[f] = plm_point(pm1[f], p0[f], pp1[f], sp.theta_limiter);
      primr[f] = plm_point(pp2[f], pp1[f], p0[f], sp.theta_limiter);
    }
    priml[0] = enzo::max(priml[0], sp.small_rho);
    primr[0] = enzo::max(primr[0], sp.small_rho);
  } else if (recon == PLM && sp.cons_plm) {
    Real pm1[kMaxRkCoreEq] = {};
    Real p0[kMaxRkCoreEq] = {};
    Real pp1[kMaxRkCoreEq] = {};
    Real pp2[kMaxRkCoreEq] = {};
    load_swept_core_prim(gd, base_cell + static_cast<std::size_t>(iprim - 1) * s_axis, axis, sp,
                         pm1);
    load_swept_core_prim(gd, base_cell + static_cast<std::size_t>(iprim) * s_axis, axis, sp, p0);
    load_swept_core_prim(gd, base_cell + static_cast<std::size_t>(iprim + 1) * s_axis, axis, sp,
                         pp1);
    load_swept_core_prim(gd, base_cell + static_cast<std::size_t>(iprim + 2) * s_axis, axis, sp,
                         pp2);
    Real dv_l[kMaxRkCoreEq] = {};
    Real dv_r[kMaxRkCoreEq] = {};
    for (int f = 0; f < nc; ++f) {
      dv_l[f] = cons_plm_limited_slope(pm1[f], p0[f], pp1[f], f, p0[0], p0[1], sp);
      dv_r[f] = cons_plm_limited_slope(p0[f], pp1[f], pp2[f], f, pp1[0], pp1[1], sp);
    }
    for (int f = 0; f < 2; ++f) {
      priml[f] = p0[f] + Real(0.5) * dv_l[f];
      primr[f] = pp1[f] - Real(0.5) * dv_r[f];
    }
    for (int f = 2; f < 5; ++f) {
      priml[f] = p0[f] + (primr[0] * Real(0.5) / p0[0]) * dv_l[f];
      primr[f] = pp1[f] - (priml[0] * Real(0.5) / pp1[0]) * dv_r[f];
    }
    for (int f = 5; f < nc; ++f) {
      priml[f] = p0[f] + Real(0.5) * dv_l[f];
      primr[f] = pp1[f] - Real(0.5) * dv_r[f];
    }
  } else {
    /* Exact Rec_PPM.C stencil + boundary semantics (iprim_l = f_idx + 2, iprim_r = f_idx + 3). */
    const int n_act = gd.active[axis];
    Real ps[8][kMaxRkCoreEq] = {};
    /* ps[m] corresponds to cell offset ip_base + m, where ip_base = f_idx - 1 (max -1..+6) */
    const int c_r = f_idx + 3;
    const int line_dim = gd.dims[axis];
    /* Load window [f_idx - 1 .. f_idx + 6] (indices 0..7) */
    for (int m = 0; m < 8; ++m) {
      load_clamped_swept_core(gd, base_cell, s_axis, axis, f_idx - 1 + m, line_dim, sp, ps[m]);
    }
    /* Quartic edges needed: q(f_idx + 1), q(f_idx + 2), q(f_idx + 3) */
    Real q1[kMaxRkCoreEq] = {};
    Real q2[kMaxRkCoreEq] = {};
    Real q3[kMaxRkCoreEq] = {};
    for (int f = 0; f < nc; ++f) {
      q1[f] = ppm_quartic_edge(ps[1][f], ps[2][f], ps[3][f],
                               ps[4][f]); /* cell f_idx+1 -> edge f_idx+1 */
      q2[f] = ppm_quartic_edge(ps[2][f], ps[3][f], ps[4][f],
                               ps[5][f]); /* cell f_idx+2 -> edge f_idx+2 */
      q3[f] = ppm_quartic_edge(ps[3][f], ps[4][f], ps[5][f],
                               ps[6][f]); /* cell f_idx+3 -> edge f_idx+3 */
    }
    /* Left state comes from cell i_diss = f_idx (iprim = c_l = f_idx + 2, ps index 3). */
    for (int f = 0; f < nc; ++f) {
      Real al = q1[f];
      Real ar = q2[f];
      ppm_dissipate_cell(ps[1][f], ps[2][f], ps[3][f], ps[4][f], ps[5][f], ps[2][0], ps[4][0],
                         ps[0][1], ps[1][1], ps[2][1], ps[3][1], ps[4][1], ps[5][1], ps[6][1],
                         ps[2][2], ps[4][2], f_idx, n_act, sp.gamma, sp.ppm_steepening,
                         sp.ppm_flattening, al, ar);
      priml[f] = ar;
    }
    /* Right state comes from cell i_diss = f_idx + 1 (iprim = c_r = f_idx + 3, ps index 4).
       When f_idx == n_act, i_diss = n_act + 1 was NOT dissipated in Rec_PPM.C (keeps q2[f]). */
    if (f_idx + 1 <= n_act && c_r + 2 < line_dim) {
      Real p_p3 = (c_r + 3 < line_dim) ? ps[7][1] : ps[6][1];
      for (int f = 0; f < nc; ++f) {
        Real al = q2[f];
        Real ar = q3[f];
        ppm_dissipate_cell(ps[2][f], ps[3][f], ps[4][f], ps[5][f], ps[6][f], ps[3][0], ps[5][0],
                           ps[1][1], ps[2][1], ps[3][1], ps[4][1], ps[5][1], ps[6][1], p_p3,
                           ps[3][2], ps[5][2], f_idx + 1, n_act, sp.gamma, sp.ppm_steepening,
                           sp.ppm_flattening, al, ar);
        primr[f] = al;
      }
    } else {
      for (int f = 0; f < nc; ++f) {
        primr[f] = q2[f];
      }
    }
  }

  return eval_core_flux_from_prims(priml, primr, axis, sp, riemann, flux_out);
}

inline std::size_t rk_transverse_base_at(const RkGridDesc &gd, int base_i, int base_j, int base_k,
                                         int t1_a, int t2_a, int o1, int o2) noexcept {
  int c0 = base_i;
  int c1 = base_j;
  int c2 = base_k;
  if (t1_a < gd.rank) {
    int v = (t1_a == 0 ? c0 : (t1_a == 1 ? c1 : c2)) + o1;
    if (v < 0) {
      v = 0;
    } else if (v >= gd.dims[t1_a]) {
      v = gd.dims[t1_a] - 1;
    }
    if (t1_a == 0) {
      c0 = v;
    } else if (t1_a == 1) {
      c1 = v;
    } else {
      c2 = v;
    }
  }
  if (t2_a < gd.rank) {
    int v = (t2_a == 0 ? c0 : (t2_a == 1 ? c1 : c2)) + o2;
    if (v < 0) {
      v = 0;
    } else if (v >= gd.dims[t2_a]) {
      v = gd.dims[t2_a] - 1;
    }
    if (t2_a == 0) {
      c0 = v;
    } else if (t2_a == 1) {
      c1 = v;
    } else {
      c2 = v;
    }
  }
  return (static_cast<std::size_t>(c2) * static_cast<std::size_t>(gd.dims[1]) +
          static_cast<std::size_t>(c1)) *
             static_cast<std::size_t>(gd.dims[0]) +
         static_cast<std::size_t>(c0);
}

inline void rk_apply_transverse_deavg(const Real uc[kMaxRkCoreEq], const Real lap[kMaxRkCoreEq],
                                      int ncons, Real th, Real e_floor, const RkStageParams &sp,
                                      Real upt[kMaxRkCoreEq]) noexcept {
  const auto &eq = sp.eq;
  const Real c = th * Real(1.0 / 24.0);
  for (int f = 0; f < ncons; ++f) {
    upt[f] = uc[f] - c * lap[f];
  }
  if (th > Real(0.0) && (sp.eos_p.eos_type == 0 || sp.eos_p.eos_type == 6)) {
    const Real rho = enzo::max(upt[0], sp.small_rho);
    const Real inv_r = Real(1.0) / rho;
    Real eint_pt = Real(0.0);
    if (eq.dual_energy) {
      const int de_slot = eq.is_mhd ? (eq.cr_model ? 10 : 9) : 5;
      eint_pt = upt[de_slot] * inv_r;
    } else {
      const Real ke = Real(0.5) * (upt[2] * upt[2] + upt[3] * upt[3] + upt[4] * upt[4]) * inv_r;
      const Real me =
          eq.is_mhd ? (Real(0.5) * (upt[5] * upt[5] + upt[6] * upt[6] + upt[7] * upt[7]) * inv_r)
                    : Real(0.0);
      eint_pt = (upt[1] - ke - me) * inv_r;
    }
    if (!(eint_pt >= e_floor)) {
      for (int f = 0; f < ncons; ++f) {
        upt[f] = uc[f];
      }
    }
  }
}

inline int rk_eval_transverse_pt_flux(const RkGridDesc &gd, int base_i, int base_j, int base_k,
                                      int axis, int t1_a, int t2_a, std::size_t s_axis, int f_idx,
                                      const RkStageParams &sp, Real e_floor, int o1, int o2,
                                      Real fp_out[kMaxRkCoreEq]) noexcept {
  const int recon = sp.recon;
  const int riemann = sp.riemann;
  Real ucl[kMaxRkCoreEq] = {}, ucr[kMaxRkCoreEq] = {};
  const int ncons = reconstruct_interface_cons_hp(
      gd, rk_transverse_base_at(gd, base_i, base_j, base_k, t1_a, t2_a, o1, o2), s_axis, axis,
      f_idx, sp, recon, ucl, ucr);
  Real lap_l[kMaxRkCoreEq] = {}, lap_r[kMaxRkCoreEq] = {};
  if (t1_a < gd.rank) {
    Real u1l[kMaxRkCoreEq] = {}, u1r[kMaxRkCoreEq] = {};
    Real u2l[kMaxRkCoreEq] = {}, u2r[kMaxRkCoreEq] = {};
    reconstruct_interface_cons_hp(
        gd, rk_transverse_base_at(gd, base_i, base_j, base_k, t1_a, t2_a, o1 - 1, o2), s_axis, axis,
        f_idx, sp, recon, u1l, u1r);
    reconstruct_interface_cons_hp(
        gd, rk_transverse_base_at(gd, base_i, base_j, base_k, t1_a, t2_a, o1 + 1, o2), s_axis, axis,
        f_idx, sp, recon, u2l, u2r);
    for (int f = 0; f < ncons; ++f) {
      lap_l[f] += (u2l[f] - Real(2.0) * ucl[f] + u1l[f]);
      lap_r[f] += (u2r[f] - Real(2.0) * ucr[f] + u1r[f]);
    }
  }
  if (t2_a < gd.rank) {
    Real u1l[kMaxRkCoreEq] = {}, u1r[kMaxRkCoreEq] = {};
    Real u2l[kMaxRkCoreEq] = {}, u2r[kMaxRkCoreEq] = {};
    reconstruct_interface_cons_hp(
        gd, rk_transverse_base_at(gd, base_i, base_j, base_k, t1_a, t2_a, o1, o2 - 1), s_axis, axis,
        f_idx, sp, recon, u1l, u1r);
    reconstruct_interface_cons_hp(
        gd, rk_transverse_base_at(gd, base_i, base_j, base_k, t1_a, t2_a, o1, o2 + 1), s_axis, axis,
        f_idx, sp, recon, u2l, u2r);
    for (int f = 0; f < ncons; ++f) {
      lap_l[f] += (u2l[f] - Real(2.0) * ucl[f] + u1l[f]);
      lap_r[f] += (u2r[f] - Real(2.0) * ucr[f] + u1r[f]);
    }
  }
  const Real th_l = hp::transverse_positivity_theta(ucl[0], lap_l[0],
                                                    enzo::max(sp.small_rho, Real(0.1) * ucl[0]));
  const Real th_r = hp::transverse_positivity_theta(ucr[0], lap_r[0],
                                                    enzo::max(sp.small_rho, Real(0.1) * ucr[0]));
  Real uptl[kMaxRkCoreEq] = {}, uptr[kMaxRkCoreEq] = {};
  rk_apply_transverse_deavg(ucl, lap_l, ncons, th_l, e_floor, sp, uptl);
  rk_apply_transverse_deavg(ucr, lap_r, ncons, th_r, e_floor, sp, uptr);
  Real wptl[kMaxRkCoreEq] = {}, wptr[kMaxRkCoreEq] = {};
  cons_to_swept_prim_pt(uptl, gd, sp, wptl);
  cons_to_swept_prim_pt(uptr, gd, sp, wptr);
  return eval_core_flux_from_prims(wptl, wptr, axis, sp, riemann, fp_out);
}

/* 4th-order Buchmuller & Helzel (2014) / Felker & Stone (2018) transverse FV face flux:
     1. Reconstruct 1D face-averaged primitives <W>^{L/R} at center and transverse neighbors.
     2. De-average <W>^{L/R} -> W^{L/R,pt} via -theta/24 * sum_perp d2<W> (positivity limited).
     3. Evaluate pointwise Riemann flux F^pt at center and transverse neighbors.
     4. Re-average F^pt -> <F> = F^pt + 1/24 * sum_perp d2(F^pt). */
inline int eval_interface_core_flux_transverse(const RkGridDesc &gd, int base_i, int base_j,
                                               int base_k, int axis, int f_idx,
                                               const RkStageParams &sp,
                                               Real flux_out[kMaxRkCoreEq]) noexcept {
  const auto &eq = sp.eq;
  const int d0 = gd.dims[0];
  const int d1 = gd.dims[1];
  const std::size_t s_axis =
      (axis == 0) ? std::size_t(1)
                  : ((axis == 1) ? static_cast<std::size_t>(d0)
                                 : static_cast<std::size_t>(d0) * static_cast<std::size_t>(d1));
  const int t1_a = (axis + 1) % 3;
  const int t2_a = (axis + 2) % 3;
  const Real e_floor =
      (sp.eos_p.eos_type == 0) ? (sp.emin > Real(0.0) ? sp.emin : Real(1.0e-30)) : sp.p_floor;

  Real fc[kMaxRkCoreEq] = {};
  Real fm1[kMaxRkCoreEq] = {}, fp1[kMaxRkCoreEq] = {};
  Real fm2[kMaxRkCoreEq] = {}, fp2[kMaxRkCoreEq] = {};
  int err = rk_eval_transverse_pt_flux(gd, base_i, base_j, base_k, axis, t1_a, t2_a, s_axis, f_idx,
                                       sp, e_floor, 0, 0, fc);
  int n_t = 0;
  if (t1_a < gd.rank) {
    err |= rk_eval_transverse_pt_flux(gd, base_i, base_j, base_k, axis, t1_a, t2_a, s_axis, f_idx,
                                      sp, e_floor, -1, 0, fm1);
    err |= rk_eval_transverse_pt_flux(gd, base_i, base_j, base_k, axis, t1_a, t2_a, s_axis, f_idx,
                                      sp, e_floor, 1, 0, fp1);
    ++n_t;
  }
  if (t2_a < gd.rank) {
    if (n_t == 0) {
      err |= rk_eval_transverse_pt_flux(gd, base_i, base_j, base_k, axis, t1_a, t2_a, s_axis, f_idx,
                                        sp, e_floor, 0, -1, fm1);
      err |= rk_eval_transverse_pt_flux(gd, base_i, base_j, base_k, axis, t1_a, t2_a, s_axis, f_idx,
                                        sp, e_floor, 0, 1, fp1);
    } else {
      err |= rk_eval_transverse_pt_flux(gd, base_i, base_j, base_k, axis, t1_a, t2_a, s_axis, f_idx,
                                        sp, e_floor, 0, -1, fm2);
      err |= rk_eval_transverse_pt_flux(gd, base_i, base_j, base_k, axis, t1_a, t2_a, s_axis, f_idx,
                                        sp, e_floor, 0, 1, fp2);
    }
  }
  for (int f = 0; f < eq.neq; ++f) {
    flux_out[f] = hp::reaverage_face_flux_scalar(gd.rank, fc[f], fm1[f], fp1[f], fm2[f], fp2[f]);
  }
  return err;
}

/* Evaluates species/colour interface fluxes at face index f_idx given mass flux f_dens_flux.
   Stores Flux3D[f] for f in [eq.neq, eq.ntotal-1] in flux_dst with stride flux_stride. */
inline void eval_interface_species_flux(const RkGridDesc &gd, int base_i, int base_j, int base_k,
                                        int axis, int f_idx, const RkStageParams &sp,
                                        Real f_dens_flux, Real *flux_dst,
                                        std::size_t flux_stride) noexcept {
  const auto &eq = sp.eq;
  if (eq.nspecies <= 0 && eq.ncolor <= 0) {
    return;
  }
  const int d0 = gd.dims[0];
  const int d1 = gd.dims[1];
  const std::size_t s_axis =
      (axis == 0) ? std::size_t(1)
                  : ((axis == 1) ? static_cast<std::size_t>(d0)
                                 : static_cast<std::size_t>(d0) * static_cast<std::size_t>(d1));
  const std::size_t base_cell = (static_cast<std::size_t>(base_k) * static_cast<std::size_t>(d1) +
                                 static_cast<std::size_t>(base_j)) *
                                    static_cast<std::size_t>(d0) +
                                static_cast<std::size_t>(base_i);

  const Real *slab = gd.baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const int f_dens = gd.bf_map[eq.iden];
  const int iprim = f_idx + sp.nghost - 1;
  const bool use_zero = (sp.fallback > 0) || (sp.recon == ZERO);
  const bool use_hp_sp =
      (sp.fallback == 0) && (sp.recon == WENO3 || sp.recon == WENO5 || sp.recon == PPM5);

  if (eq.nspecies > 0) {
    Real sum = Real(0.0);
    for (int s = 0; s < eq.nspecies; ++s) {
      const int f = eq.neq + s;
      const int bf = gd.bf_map[f];
      Real val = Real(0.0);
      if (bf >= 0) {
        if (use_zero) {
          const std::size_t c =
              base_cell +
              static_cast<std::size_t>((f_dens_flux >= Real(0.0)) ? iprim : (iprim + 1)) * s_axis;
          val = load_species_frac(slab, fs, bf, f_dens, c);
        } else if (use_hp_sp) {
          const int c_ctr = (f_dens_flux >= Real(0.0)) ? iprim : (iprim + 1);
          const int ldim = gd.dims[axis];
          auto s_at = [&](int idx) noexcept {
            if (idx < 0)
              idx = 0;
            if (idx >= ldim)
              idx = ldim - 1;
            return load_species_frac(slab, fs, bf, f_dens,
                                     base_cell + static_cast<std::size_t>(idx) * s_axis);
          };
          Real vl = Real(0.0), vr = Real(0.0);
          hp::reconstruct_scalar_hp(sp.recon, s_at(c_ctr - 2), s_at(c_ctr - 1), s_at(c_ctr),
                                    s_at(c_ctr + 1), s_at(c_ctr + 2), Real(0.0), vl, vr);
          val = (f_dens_flux >= Real(0.0)) ? vl : vr;
        } else if (f_dens_flux >= Real(0.0)) {
          val = plm_left_state(
              load_species_frac(slab, fs, bf, f_dens,
                                base_cell + static_cast<std::size_t>(iprim - 1) * s_axis),
              load_species_frac(slab, fs, bf, f_dens,
                                base_cell + static_cast<std::size_t>(iprim) * s_axis),
              load_species_frac(slab, fs, bf, f_dens,
                                base_cell + static_cast<std::size_t>(iprim + 1) * s_axis),
              sp.theta_limiter);
        } else {
          val = plm_right_state(
              load_species_frac(slab, fs, bf, f_dens,
                                base_cell + static_cast<std::size_t>(iprim) * s_axis),
              load_species_frac(slab, fs, bf, f_dens,
                                base_cell + static_cast<std::size_t>(iprim + 1) * s_axis),
              load_species_frac(slab, fs, bf, f_dens,
                                base_cell + static_cast<std::size_t>(iprim + 2) * s_axis),
              sp.theta_limiter);
        }
      }
      flux_dst[static_cast<std::size_t>(f) * flux_stride] = val;
      if (eq.no_ms_but_colors == 0) {
        sum += val;
      }
    }
    if (eq.no_ms_but_colors == 0 && sum > Real(0.0)) {
      const Real inv_sum = Real(1.0) / sum;
      for (int s = 0; s < eq.nspecies; ++s) {
        const int f = eq.neq + s;
        flux_dst[static_cast<std::size_t>(f) * flux_stride] *= inv_sum * f_dens_flux;
      }
    } else {
      for (int s = 0; s < eq.nspecies; ++s) {
        const int f = eq.neq + s;
        flux_dst[static_cast<std::size_t>(f) * flux_stride] *= f_dens_flux;
      }
    }
  }

  for (int c_i = 0; c_i < eq.ncolor; ++c_i) {
    const int f = eq.neq + eq.nspecies + c_i;
    const int bf = gd.bf_map[f];
    Real val = Real(0.0);
    if (bf >= 0) {
      if (use_zero) {
        const std::size_t c =
            base_cell +
            static_cast<std::size_t>((f_dens_flux >= Real(0.0)) ? iprim : (iprim + 1)) * s_axis;
        val = load_species_frac(slab, fs, bf, f_dens, c);
      } else if (use_hp_sp) {
        const int c_ctr = (f_dens_flux >= Real(0.0)) ? iprim : (iprim + 1);
        const int ldim = gd.dims[axis];
        auto s_at = [&](int pos) noexcept {
          const int cp = (pos < 0) ? 0 : ((pos >= ldim) ? (ldim - 1) : pos);
          return load_species_frac(slab, fs, bf, f_dens,
                                   base_cell + static_cast<std::size_t>(cp) * s_axis);
        };
        Real vl = Real(0.0), vr = Real(0.0);
        hp::reconstruct_scalar_hp(sp.recon, s_at(c_ctr - 2), s_at(c_ctr - 1), s_at(c_ctr),
                                  s_at(c_ctr + 1), s_at(c_ctr + 2), Real(0.0), vl, vr);
        val = (f_dens_flux >= Real(0.0)) ? vl : vr;
      } else if (f_dens_flux >= Real(0.0)) {
        val = plm_left_state(
            load_species_frac(slab, fs, bf, f_dens,
                              base_cell + static_cast<std::size_t>(iprim - 1) * s_axis),
            load_species_frac(slab, fs, bf, f_dens,
                              base_cell + static_cast<std::size_t>(iprim) * s_axis),
            load_species_frac(slab, fs, bf, f_dens,
                              base_cell + static_cast<std::size_t>(iprim + 1) * s_axis),
            sp.theta_limiter);
      } else {
        val = plm_right_state(
            load_species_frac(slab, fs, bf, f_dens,
                              base_cell + static_cast<std::size_t>(iprim) * s_axis),
            load_species_frac(slab, fs, bf, f_dens,
                              base_cell + static_cast<std::size_t>(iprim + 1) * s_axis),
            load_species_frac(slab, fs, bf, f_dens,
                              base_cell + static_cast<std::size_t>(iprim + 2) * s_axis),
            sp.theta_limiter);
      }
    }
    flux_dst[static_cast<std::size_t>(f) * flux_stride] = val * f_dens_flux;
  }
}

/* ---------- Source Terms (Per Active Cell) ---------- */
inline void apply_cell_source_terms(const RkGridDesc &gd, int i, int j, int k,
                                    const RkStageParams &sp, Real *dU_all,
                                    std::size_t cell_active_idx) noexcept {
  const auto &eq = sp.eq;
  const Real *slab = gd.baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const int d0 = gd.dims[0];
  const int d1 = gd.dims[1];
  const int plane = d0 * d1;
  const std::size_t igrid =
      (static_cast<std::size_t>(k) * static_cast<std::size_t>(d1) + static_cast<std::size_t>(j)) *
          static_cast<std::size_t>(d0) +
      static_cast<std::size_t>(i);
  const std::size_t du_stride = static_cast<std::size_t>(gd.active_size);
  Real *dU_base = dU_all + gd.du_offset + cell_active_idx;

  const int f_d = gd.bf_map[eq.iden];
  const int f_te = gd.bf_map[eq.ietot];
  const int f_ge = eq.dual_energy ? gd.bf_map[eq.ieint] : -1;
  const int f_v1 = gd.bf_map[eq.ivx];
  const int f_v2 = gd.bf_map[eq.ivy];
  const int f_v3 = gd.bf_map[eq.ivz];
  const int f_b1 = eq.is_mhd ? gd.bf_map[eq.iBx] : -1;
  const int f_b2 = eq.is_mhd ? gd.bf_map[eq.iBy] : -1;
  const int f_b3 = eq.is_mhd ? gd.bf_map[eq.iBz] : -1;
  const int f_cr = (eq.is_mhd && eq.cr_model) ? gd.bf_map[eq.iCR] : -1;

  const Real rho = load_bf(slab, fs, f_d, igrid);
  const Real vx = load_bf(slab, fs, f_v1, igrid);
  const Real vy = load_bf(slab, fs, f_v2, igrid);
  const Real vz = load_bf(slab, fs, f_v3, igrid);
  const Real bx = eq.is_mhd ? load_bf(slab, fs, f_b1, igrid) : Real(0.0);
  const Real by = eq.is_mhd ? load_bf(slab, fs, f_b2, igrid) : Real(0.0);
  const Real bz = eq.is_mhd ? load_bf(slab, fs, f_b3, igrid) : Real(0.0);

  const FLOAT a = gd.a;
  const Real dt = gd.dt;
  const FLOAT dx = gd.cell_width[0];
  const FLOAT dy = (gd.rank > 1) ? gd.cell_width[1] : FLOAT(1.0);
  const FLOAT dz = (gd.rank > 2) ? gd.cell_width[2] : FLOAT(1.0);

  if (eq.dual_energy) {
    if (sp.coordinate == 0 || eq.is_mhd) {
      const bool use_4th_div = (sp.use_transverse_lap != 0) &&
                               (sp.recon == WENO5 || sp.recon == PPM5) && (sp.fallback == 0) &&
                               (sp.nghost >= 2);
      Real divVdt = Real(0.0);
      if (use_4th_div) {
        const Real dtdx4 = static_cast<Real>(FLOAT(dt) / (dx * a));
        divVdt = dtdx4 * hp::deriv_4th_centered(load_bf(slab, fs, f_v1, igrid - 2),
                                                load_bf(slab, fs, f_v1, igrid - 1),
                                                load_bf(slab, fs, f_v1, igrid + 1),
                                                load_bf(slab, fs, f_v1, igrid + 2), Real(1.0));
        if (gd.rank > 1) {
          const Real dtdy4 = static_cast<Real>(FLOAT(dt) / (dy * a));
          divVdt +=
              dtdy4 * hp::deriv_4th_centered(load_bf(slab, fs, f_v2, igrid - 2 * d0),
                                             load_bf(slab, fs, f_v2, igrid - d0),
                                             load_bf(slab, fs, f_v2, igrid + d0),
                                             load_bf(slab, fs, f_v2, igrid + 2 * d0), Real(1.0));
        }
        if (gd.rank > 2) {
          const Real dtdz4 = static_cast<Real>(FLOAT(dt) / (dz * a));
          divVdt +=
              dtdz4 * hp::deriv_4th_centered(load_bf(slab, fs, f_v3, igrid - 2 * plane),
                                             load_bf(slab, fs, f_v3, igrid - plane),
                                             load_bf(slab, fs, f_v3, igrid + plane),
                                             load_bf(slab, fs, f_v3, igrid + 2 * plane), Real(1.0));
        }
      } else {
        const FLOAT dtdx = FLOAT(0.5) * dt / dx / a;
        const FLOAT dtdy = (gd.rank > 1) ? (FLOAT(0.5) * dt / dy / a) : FLOAT(0.0);
        const FLOAT dtdz = (gd.rank > 2) ? (FLOAT(0.5) * dt / dz / a) : FLOAT(0.0);
        divVdt = static_cast<Real>(
            dtdx * (load_bf(slab, fs, f_v1, igrid + 1) - load_bf(slab, fs, f_v1, igrid - 1)));
        if (gd.rank > 1) {
          divVdt += static_cast<Real>(
              dtdy * (load_bf(slab, fs, f_v2, igrid + d0) - load_bf(slab, fs, f_v2, igrid - d0)));
        }
        if (gd.rank > 2) {
          divVdt += static_cast<Real>(dtdz * (load_bf(slab, fs, f_v3, igrid + plane) -
                                              load_bf(slab, fs, f_v3, igrid - plane)));
        }
      }
      Real eint = enzo::max(load_bf(slab, fs, f_ge, igrid), gd.min_coeff * rho);
      Real p = Real(0.0), h = Real(0.0), cs = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0);
      enzo::eos::eval(p, rho, eint, h, cs, dpdrho, dpde, enzo::eos::Mode::FromInternalEnergyRho,
                      sp.eos_p);
      dU_base[static_cast<std::size_t>(eq.iEint) * du_stride] -= p * divVdt;
    } else if (sp.coordinate == 1) {
      /* Spherical HD_RK PdV (matches Grid_SourceTerms.C: without /a or min_coeff floor). */
      const FLOAT xl = gd.left_edge[0] + (FLOAT(i) - FLOAT(0.5)) * dx;
      const FLOAT xc = xl + dx;
      const FLOAT xr = xc + dx;
      const FLOAT yl =
          (gd.rank > 1) ? (gd.left_edge[1] + (FLOAT(j) - FLOAT(0.5)) * dy) : FLOAT(0.0);
      const FLOAT yc = yl + dy;
      const FLOAT yr = yc + dy;
      const FLOAT dtdx = FLOAT(0.5) * dt / dx;
      const FLOAT dtdy = (gd.rank > 1) ? (FLOAT(0.5) * dt / dy) : FLOAT(0.0);
      const FLOAT dtdz = (gd.rank > 2) ? (FLOAT(0.5) * dt / dz) : FLOAT(0.0);
      const Real sin_yc = std::sin(static_cast<Real>(yc));
      Real divVdt = static_cast<Real>(dtdx *
                                      (xr * xr * load_bf(slab, fs, f_v1, igrid + 1) -
                                       xl * xl * load_bf(slab, fs, f_v1, igrid - 1)) /
                                      (xc * xc));
      if (gd.rank > 1) {
        divVdt += static_cast<Real>(
            dtdy *
            (std::sin(static_cast<Real>(yr)) * load_bf(slab, fs, f_v2, igrid + d0) -
             std::sin(static_cast<Real>(yl)) * load_bf(slab, fs, f_v2, igrid - d0)) /
            (xc * sin_yc));
      }
      if (gd.rank > 2) {
        divVdt += static_cast<Real>(
            dtdz *
            (load_bf(slab, fs, f_v3, igrid + plane) - load_bf(slab, fs, f_v3, igrid - plane)) /
            (xc * sin_yc));
      }
      Real eint = load_bf(slab, fs, f_ge, igrid);
      Real p = Real(0.0), h = Real(0.0), cs = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0);
      enzo::eos::eval(p, rho, eint, h, cs, dpdrho, dpde, enzo::eos::Mode::FromInternalEnergyRho,
                      sp.eos_p);
      dU_base[static_cast<std::size_t>(eq.iEint) * du_stride] -= p * divVdt;
    }
  }

  /* Cosmic-ray advection, PdV, and streaming heating (MHD_RK only). */
  if (eq.is_mhd && eq.cr_model) {
    const Real dtdx = static_cast<Real>(FLOAT(0.5) * dt / dx / a);
    const Real dtdy = (gd.rank > 1) ? static_cast<Real>(FLOAT(0.5) * dt / dy / a) : Real(0.0);
    const Real dtdz = (gd.rank > 2) ? static_cast<Real>(FLOAT(0.5) * dt / dz / a) : Real(0.0);
    const Real dEcrx =
        dtdx * (load_bf(slab, fs, f_cr, igrid + 1) - load_bf(slab, fs, f_cr, igrid - 1));
    const Real dEcry =
        (gd.rank > 1)
            ? dtdy * (load_bf(slab, fs, f_cr, igrid + d0) - load_bf(slab, fs, f_cr, igrid - d0))
            : Real(0.0);
    const Real dEcrz = (gd.rank > 2) ? dtdz * (load_bf(slab, fs, f_cr, igrid + plane) -
                                               load_bf(slab, fs, f_cr, igrid - plane))
                                     : Real(0.0);
    Real divVdt = dtdx * (load_bf(slab, fs, f_v1, igrid + 1) - load_bf(slab, fs, f_v1, igrid - 1));
    if (gd.rank > 1) {
      divVdt += dtdy * (load_bf(slab, fs, f_v2, igrid + d0) - load_bf(slab, fs, f_v2, igrid - d0));
    }
    if (gd.rank > 2) {
      divVdt +=
          dtdz * (load_bf(slab, fs, f_v3, igrid + plane) - load_bf(slab, fs, f_v3, igrid - plane));
    }
    const Real cr_gm1 = sp.cr_gamma - Real(1.0);
    const Real ecr_c = load_bf(slab, fs, f_cr, igrid);
    dU_base[static_cast<std::size_t>(eq.iCR) * du_stride] +=
        cr_gm1 * (vx * dEcrx + vy * dEcry + vz * dEcrz);
    dU_base[static_cast<std::size_t>(eq.iEtot) * du_stride] += cr_gm1 * ecr_c * divVdt;
    if (eq.dual_energy) {
      dU_base[static_cast<std::size_t>(eq.iEint) * du_stride] += cr_gm1 * ecr_c * divVdt;
    }
    if (sp.cr_heating) {
      const Real inv_srho = Real(1.0) / enzo::sqrt(rho);
      Real dHeat = cr_gm1 * (bx * inv_srho * dEcrx + by * inv_srho * dEcry + bz * inv_srho * dEcrz);
      if (sp.cr_stream_factor < Real(1.0)) {
        dHeat *= sp.cr_stream_factor;
      }
      const Real adH = enzo::abs(dHeat);
      dU_base[static_cast<std::size_t>(eq.iCR) * du_stride] -= adH;
      dU_base[static_cast<std::size_t>(eq.iEtot) * du_stride] += adH;
      if (eq.dual_energy) {
        dU_base[static_cast<std::size_t>(eq.iEint) * du_stride] += adH;
      }
    }
  }

  /* Spherical (HD_RK) / Cylindrical (MHD_RK) geometric momentum sources. */
  if (!eq.is_mhd && sp.coordinate == 1) {
    const Real x = static_cast<Real>(gd.left_edge[0] + (FLOAT(i) + FLOAT(0.5)) * dx);
    const Real half_pi = Real(1.57079632679489661923);
    const Real y =
        (gd.rank > 1) ? static_cast<Real>(gd.left_edge[1] + (FLOAT(j) + FLOAT(0.5)) * dy) : half_pi;
    Real eint = enzo::eos::extract_internal_energy(
        load_bf(slab, fs, f_te, igrid), eq.dual_energy ? load_bf(slab, fs, f_ge, igrid) : Real(0.0),
        rho, vx, vy, vz, Real(0.0), Real(0.0), Real(0.0), eq.dual_energy != 0, false);
    Real p = Real(0.0), h = Real(0.0), cs = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0);
    enzo::eos::eval(p, rho, eint, h, cs, dpdrho, dpde, enzo::eos::Mode::FromInternalEnergyRho,
                    sp.eos_p);
    const Real coty = Real(1.0) / std::tan(y);
    const Real dtxinv = dt / x;
    dU_base[static_cast<std::size_t>(eq.iS1) * du_stride] +=
        dtxinv * (Real(2.0) * p + rho * (vy * vy + vz * vz));
    if (gd.rank > 1) {
      dU_base[static_cast<std::size_t>(eq.iS2) * du_stride] +=
          dtxinv * (coty * p + rho * (vz * vz * coty - vx * vy));
    }
    if (gd.rank > 2) {
      dU_base[static_cast<std::size_t>(eq.iS3) * du_stride] +=
          -dtxinv * rho * vz * (vx + vy * coty);
    }
  } else if (eq.is_mhd && sp.coordinate == 2) {
    const Real x = static_cast<Real>(gd.left_edge[0] + (FLOAT(i) + FLOAT(0.5)) * dx);
    Real eint = enzo::eos::extract_internal_energy(
        load_bf(slab, fs, f_te, igrid), eq.dual_energy ? load_bf(slab, fs, f_ge, igrid) : Real(0.0),
        rho, vx, vy, vz, bx, by, bz, eq.dual_energy != 0, true);
    Real p = Real(0.0), h = Real(0.0), cs = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0);
    enzo::eos::eval(p, rho, eint, h, cs, dpdrho, dpde, enzo::eos::Mode::FromInternalEnergyRho,
                    sp.eos_p);
    const Real dtxinv = dt / x;
    dU_base[static_cast<std::size_t>(eq.iS1) * du_stride] += dtxinv * (p + rho * vz * vz);
    dU_base[static_cast<std::size_t>(eq.iS3) * du_stride] += -dtxinv * rho * vx * vz;
  }

  /* Gas drag (MHD_RK only). */
  if (eq.is_mhd && sp.has_gas_drag) {
    const Real gdc = sp.gas_drag_coeff;
    dU_base[static_cast<std::size_t>(eq.iS1) * du_stride] -= dt * gdc * vx * rho;
    dU_base[static_cast<std::size_t>(eq.iS2) * du_stride] -= dt * gdc * vy * rho;
    dU_base[static_cast<std::size_t>(eq.iS3) * du_stride] -= dt * gdc * vz * rho;
    dU_base[static_cast<std::size_t>(eq.iEtot) * du_stride] -=
        dt * rho * gdc * (vx * vx + vy * vy + vz * vz);
  }

  /* Gravity source terms. */
  if (sp.has_gravity_src && gd.has_accel && gd.accel_slab != nullptr) {
    const Real gx = gd.accel_slab[igrid];
    const Real gy = (gd.rank > 1) ? gd.accel_slab[gd.accel_stride + igrid] : Real(0.0);
    const Real gz =
        (gd.rank > 2) ? gd.accel_slab[std::size_t(2) * gd.accel_stride + igrid] : Real(0.0);
    dU_base[static_cast<std::size_t>(eq.iS1) * du_stride] += dt * gx * rho;
    dU_base[static_cast<std::size_t>(eq.iS2) * du_stride] += dt * gy * rho;
    dU_base[static_cast<std::size_t>(eq.iS3) * du_stride] += dt * gz * rho;
    dU_base[static_cast<std::size_t>(eq.iEtot) * du_stride] +=
        dt * rho * (gx * vx + gy * vy + gz * vz);
  }

  /* Comoving magnetic expansion (MHD_RK only). */
  if (eq.is_mhd && sp.comoving) {
    const Real coef = static_cast<Real>(FLOAT(-0.5) * gd.dadt / gd.a);
    dU_base[static_cast<std::size_t>(eq.iBx) * du_stride] += dt * coef * bx;
    dU_base[static_cast<std::size_t>(eq.iBy) * du_stride] += dt * coef * by;
    dU_base[static_cast<std::size_t>(eq.iBz) * du_stride] += dt * coef * bz;
    dU_base[static_cast<std::size_t>(eq.iEtot) * du_stride] -=
        dt * coef * (bx * bx + by * by + bz * bz);
  }

  /* Driving force. */
  if (sp.has_driving && gd.drive_map[0] >= 0) {
    const Real drx = load_bf(slab, fs, gd.drive_map[0], igrid);
    const Real dry = load_bf(slab, fs, gd.drive_map[1], igrid);
    const Real drz = load_bf(slab, fs, gd.drive_map[2], igrid);
    const Real eff = sp.driving_efficiency;
    dU_base[static_cast<std::size_t>(eq.iS1) * du_stride] += dt * rho * drx * eff;
    dU_base[static_cast<std::size_t>(eq.iS2) * du_stride] += dt * rho * dry * eff;
    dU_base[static_cast<std::size_t>(eq.iS3) * du_stride] += dt * rho * drz * eff;
    dU_base[static_cast<std::size_t>(eq.iEtot) * du_stride] +=
        dt * rho *
        (drx * vx + dry * vy + drz * vz + Real(0.5) * dt * (drx * drx + dry * dry + drz * drz)) *
        eff;
  }

  /* Shearing box centrifugal & Coriolis terms. */
  if (sp.has_shearing && sp.shearing_dir >= 0 && sp.shearing_other_dir >= 0) {
    Real A[3] = {Real(0.0), Real(0.0), Real(0.0)};
    A[sp.shearing_other_dir] = sp.angular_velocity;
    Real xPos[3] = {
        static_cast<Real>(gd.left_edge[0] + (FLOAT(i) + FLOAT(0.5)) * dx) -
            Real(0.5) * sp.domain_len[0],
        static_cast<Real>(gd.left_edge[1] + (FLOAT(j) + FLOAT(0.5)) * dy) -
            Real(0.5) * sp.domain_len[1],
        (gd.rank == 3) ? (static_cast<Real>(gd.left_edge[2] + (FLOAT(k) + FLOAT(0.5)) * dz) -
                          Real(0.5) * sp.domain_len[2])
                       : Real(0.0),
    };
    const Real vels[3] = {vx, vy, (gd.rank == 3) ? vz : Real(0.0)};
    dU_base[static_cast<std::size_t>(eq.iS1) * du_stride] -=
        dt * Real(2.0) * rho * (A[1] * vels[2] - A[2] * vels[1]);
    dU_base[static_cast<std::size_t>(eq.iS2) * du_stride] -=
        dt * Real(2.0) * rho * (A[2] * vels[0] - A[0] * vels[2]);
    if (gd.rank == 3) {
      dU_base[static_cast<std::size_t>(eq.iS3) * du_stride] -=
          dt * Real(2.0) * rho * (A[0] * vels[1] - A[1] * vels[0]);
    }
    const int sdir = sp.shearing_dir;
    const int s_field = (sdir == 0) ? eq.iS1 : ((sdir == 1) ? eq.iS2 : eq.iS3);
    const Real shear_term = dt * Real(2.0) * rho * sp.velocity_gradient * sp.angular_velocity *
                            sp.angular_velocity * xPos[sdir];
    dU_base[static_cast<std::size_t>(s_field) * du_stride] += shear_term;
    dU_base[static_cast<std::size_t>(eq.iEtot) * du_stride] += shear_term * vels[sdir];
  }
}

/* ---------- Primitive Update + 1-Pass Species Renorm + Electron Density ---------- */
/* Returns 0 = OK, 1 = fallback required (D_new < 0/NaN, or MHD eint < 0). */
inline int update_prim_cell(const RkGridDesc &gd, std::size_t igrid, std::size_t cell_active_idx,
                            const RkStageParams &sp, const Real *dU_all) noexcept {
  const auto &eq = sp.eq;
  Real *slab = gd.baryon_slab;
  const Real *old_slab = gd.old_baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const std::size_t ofs = gd.old_baryon_stride;
  const std::size_t du_stride = static_cast<std::size_t>(gd.active_size);
  const Real *du_base = dU_all + gd.du_offset + cell_active_idx;

  const int f_d = gd.bf_map[eq.iden];
  const int f_v1 = gd.bf_map[eq.ivx];
  const int f_v2 = gd.bf_map[eq.ivy];
  const int f_v3 = gd.bf_map[eq.ivz];
  const int f_te = gd.bf_map[eq.ietot];
  const int f_ge = eq.dual_energy ? gd.bf_map[eq.ieint] : -1;

  const Real rho_old = old_slab[static_cast<std::size_t>(f_d) * ofs + igrid];
  const Real vx_old = old_slab[static_cast<std::size_t>(f_v1) * ofs + igrid];
  const Real vy_old =
      (f_v2 >= 0) ? old_slab[static_cast<std::size_t>(f_v2) * ofs + igrid] : Real(0.0);
  const Real vz_old =
      (f_v3 >= 0) ? old_slab[static_cast<std::size_t>(f_v3) * ofs + igrid] : Real(0.0);
  const Real etot_old = old_slab[static_cast<std::size_t>(f_te) * ofs + igrid];
  const Real eint_old =
      eq.dual_energy ? old_slab[static_cast<std::size_t>(f_ge) * ofs + igrid] : Real(0.0);

  const Real rho = slab[static_cast<std::size_t>(f_d) * fs + igrid];
  const Real vx = slab[static_cast<std::size_t>(f_v1) * fs + igrid];
  const Real vy = (f_v2 >= 0) ? slab[static_cast<std::size_t>(f_v2) * fs + igrid] : Real(0.0);
  const Real vz = (f_v3 >= 0) ? slab[static_cast<std::size_t>(f_v3) * fs + igrid] : Real(0.0);
  const Real etot = slab[static_cast<std::size_t>(f_te) * fs + igrid];
  const Real eint = eq.dual_energy ? slab[static_cast<std::size_t>(f_ge) * fs + igrid] : Real(0.0);

  const Real c1 = sp.c1;
  const Real omc1 = Real(1.0) - c1;
  const Real c2 = sp.c2;

  const Real D_new =
      c1 * rho_old + omc1 * rho + c2 * du_base[static_cast<std::size_t>(eq.iD) * du_stride];
  if (D_new < Real(0.0) || D_new != D_new) {
    return 1;
  }

  const Real S1_new = c1 * rho_old * vx_old + omc1 * rho * vx +
                      c2 * du_base[static_cast<std::size_t>(eq.iS1) * du_stride];
  const Real S2_new = c1 * rho_old * vy_old + omc1 * rho * vy +
                      c2 * du_base[static_cast<std::size_t>(eq.iS2) * du_stride];
  const Real S3_new = c1 * rho_old * vz_old + omc1 * rho * vz +
                      c2 * du_base[static_cast<std::size_t>(eq.iS3) * du_stride];
  const Real Tau_new = c1 * rho_old * etot_old + omc1 * rho * etot +
                       c2 * du_base[static_cast<std::size_t>(eq.iEtot) * du_stride];
  const Real Eint_new = eq.dual_energy
                            ? (c1 * rho_old * eint_old + omc1 * rho * eint +
                               c2 * du_base[static_cast<std::size_t>(eq.iEint) * du_stride])
                            : Real(0.0);

  const Real vx_new = S1_new / D_new;
  const Real vy_new = S2_new / D_new;
  const Real vz_new = S3_new / D_new;
  Real etot_new = Tau_new / D_new;

  Real bx_new = Real(0.0), by_new = Real(0.0), bz_new = Real(0.0);
  Real b2_over_rho = Real(0.0);
  if (eq.is_mhd) {
    const int f_b1 = gd.bf_map[eq.iBx];
    const int f_b2 = gd.bf_map[eq.iBy];
    const int f_b3 = gd.bf_map[eq.iBz];
    const int f_phi = gd.bf_map[eq.iPhi];
    bx_new = c1 * old_slab[static_cast<std::size_t>(f_b1) * ofs + igrid] +
             omc1 * slab[static_cast<std::size_t>(f_b1) * fs + igrid] +
             c2 * du_base[static_cast<std::size_t>(eq.iBx) * du_stride];
    by_new = c1 * old_slab[static_cast<std::size_t>(f_b2) * ofs + igrid] +
             omc1 * slab[static_cast<std::size_t>(f_b2) * fs + igrid] +
             c2 * du_base[static_cast<std::size_t>(eq.iBy) * du_stride];
    bz_new = c1 * old_slab[static_cast<std::size_t>(f_b3) * ofs + igrid] +
             omc1 * slab[static_cast<std::size_t>(f_b3) * fs + igrid] +
             c2 * du_base[static_cast<std::size_t>(eq.iBz) * du_stride];
    const Real phi_new = c1 * old_slab[static_cast<std::size_t>(f_phi) * ofs + igrid] +
                         omc1 * slab[static_cast<std::size_t>(f_phi) * fs + igrid] +
                         c2 * du_base[static_cast<std::size_t>(eq.iPhi) * du_stride];
    slab[static_cast<std::size_t>(f_b1) * fs + igrid] = bx_new;
    slab[static_cast<std::size_t>(f_b2) * fs + igrid] = by_new;
    slab[static_cast<std::size_t>(f_b3) * fs + igrid] = bz_new;
    slab[static_cast<std::size_t>(f_phi) * fs + igrid] = phi_new * gd.phi_damp;
    b2_over_rho = (bx_new * bx_new + by_new * by_new + bz_new * bz_new) / D_new;

    if (eq.cr_model) {
      const int f_cr = gd.bf_map[eq.iCR];
      const Real ecr_new = c1 * old_slab[static_cast<std::size_t>(f_cr) * ofs + igrid] +
                           omc1 * slab[static_cast<std::size_t>(f_cr) * fs + igrid] +
                           c2 * du_base[static_cast<std::size_t>(eq.iCR) * du_stride];
      slab[static_cast<std::size_t>(f_cr) * fs + igrid] =
          (ecr_new < sp.cr_dens_floor || ecr_new != ecr_new) ? sp.cr_dens_floor : ecr_new;
    }
  }

  /* 1-pass per-cell species update & renormalization (matches UpdateAndRenormalizeSpecies
     + ConvertSpeciesMassFractionsToDensity with zero extra 3D scratch). */
  if (eq.nspecies_renorm > 0) {
    Real D_sum = Real(0.0);
    for (int f = eq.neq; f < eq.neq + eq.nspecies_renorm; ++f) {
      const int bf = gd.bf_map[f];
      if (bf < 0) {
        continue;
      }
      const Real val = c1 * old_slab[static_cast<std::size_t>(bf) * ofs + igrid] +
                       omc1 * slab[static_cast<std::size_t>(bf) * fs + igrid] +
                       c2 * du_base[static_cast<std::size_t>(f) * du_stride];
      slab[static_cast<std::size_t>(bf) * fs + igrid] = val;
      if (eq.no_ms_but_colors != 1) {
        D_sum += val;
      }
    }
    if (eq.no_ms_but_colors != 1) {
      Real sum = Real(0.0);
      for (int f = eq.neq; f < eq.neq + eq.nspecies_renorm; ++f) {
        const int bf = gd.bf_map[f];
        if (bf < 0) {
          continue;
        }
        Real v = (D_sum > Real(0.0)) ? (slab[static_cast<std::size_t>(bf) * fs + igrid] / D_sum)
                                     : sp.small_x;
        v = enzo::min(Real(1.0), enzo::max(v, sp.small_x));
        slab[static_cast<std::size_t>(bf) * fs + igrid] = v;
        sum += v;
      }
      for (int f = eq.neq; f < eq.neq + eq.nspecies_renorm; ++f) {
        const int bf = gd.bf_map[f];
        if (bf < 0) {
          continue;
        }
        Real v = slab[static_cast<std::size_t>(bf) * fs + igrid];
        if (sum > Real(0.0)) {
          v /= sum;
        }
        slab[static_cast<std::size_t>(bf) * fs + igrid] = v * D_new;
      }
      /* Renormalized fields updated above; keep un-renormalized passive/colour fields updated
         conservatively below without multiplying density-valued colours by D_new. */
    }
  }
  /* Conservatively update all non-renormalized passive/colour fields (covers
     MultiSpecies == 0 with NColor > 0 and NoMultiSpeciesButColors == 1). */
  const int unrenorm_start =
      (eq.nspecies_renorm > 0 && eq.no_ms_but_colors == 1) ? eq.neq : (eq.neq + eq.nspecies_renorm);
  if (eq.no_ms_but_colors == 1 && eq.nspecies_renorm > 0) {
    /* Fields [eq.neq, eq.neq + eq.nspecies_renorm) were already updated above. */
    for (int f = eq.neq + eq.nspecies_renorm; f < eq.ntotal; ++f) {
      const int bf = gd.bf_map[f];
      if (bf < 0) {
        continue;
      }
      slab[static_cast<std::size_t>(bf) * fs + igrid] =
          c1 * old_slab[static_cast<std::size_t>(bf) * ofs + igrid] +
          omc1 * slab[static_cast<std::size_t>(bf) * fs + igrid] +
          c2 * du_base[static_cast<std::size_t>(f) * du_stride];
    }
  } else {
    for (int f = unrenorm_start; f < eq.ntotal; ++f) {
      const int bf = gd.bf_map[f];
      if (bf < 0) {
        continue;
      }
      slab[static_cast<std::size_t>(bf) * fs + igrid] =
          c1 * old_slab[static_cast<std::size_t>(bf) * ofs + igrid] +
          omc1 * slab[static_cast<std::size_t>(bf) * fs + igrid] +
          c2 * du_base[static_cast<std::size_t>(f) * du_stride];
    }
  }

  const Real v2 = vx_new * vx_new + vy_new * vy_new + vz_new * vz_new;
  if (sp.eos_p.eos_type > 0) {
    Real p = Real(0.0), ei_b = Real(0.0), h = Real(0.0), cs = Real(0.0);
    Real dpdrho = Real(0.0), dpde = Real(0.0);
    enzo::eos::eval(p, D_new, ei_b, h, cs, dpdrho, dpde, enzo::eos::Mode::Barotropic, sp.eos_p);
    etot_new = ei_b + Real(0.5) * v2 + Real(0.5) * b2_over_rho;
  }

  slab[static_cast<std::size_t>(f_d) * fs + igrid] = D_new;
  slab[static_cast<std::size_t>(f_v1) * fs + igrid] = vx_new;
  if (f_v2 >= 0) {
    slab[static_cast<std::size_t>(f_v2) * fs + igrid] = vy_new;
  }
  if (f_v3 >= 0) {
    slab[static_cast<std::size_t>(f_v3) * fs + igrid] = vz_new;
  }
  slab[static_cast<std::size_t>(f_te) * fs + igrid] = etot_new;

  if (eq.dual_energy) {
    const Real eint_du = Eint_new / D_new;
    const Real eint1 = etot_new - Real(0.5) * v2 - Real(0.5) * b2_over_rho;
    Real cs_out = Real(0.0);
    if (eint1 > Real(0.0)) {
      Real p = Real(0.0), h = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0);
      Real e_tmp = eint1;
      enzo::eos::eval(p, D_new, e_tmp, h, cs_out, dpdrho, dpde,
                      enzo::eos::Mode::FromInternalEnergyRho, sp.eos_p);
    }
    Real eint_sync = eint_du;
    const Real cs2 = cs_out * cs_out;
    if (cs2 > sp.de_eta1 * v2 && (!eq.is_mhd || cs2 > sp.de_eta1 * b2_over_rho) &&
        eint1 > Real(0.5) * eint_sync) {
      eint_sync = eint1;
    }
    if (eint_sync != eint_sync) {
      return 1;
    }
    eint_sync = enzo::max(eint_sync, sp.emin);
    const Real etot_sync = eint_sync + Real(0.5) * v2 + Real(0.5) * b2_over_rho;
    if (etot_sync != etot_sync) {
      return 1;
    }
    slab[static_cast<std::size_t>(f_ge) * fs + igrid] = eint_sync;
    slab[static_cast<std::size_t>(f_te) * fs + igrid] = etot_sync;

    if (eq.is_mhd && sp.problem_type == 251) {
      slab[static_cast<std::size_t>(f_v1) * fs + igrid] = Real(0.0);
      slab[static_cast<std::size_t>(f_v2) * fs + igrid] = Real(0.0);
      slab[static_cast<std::size_t>(f_v3) * fs + igrid] = Real(0.0);
    }
    if (eint_sync < Real(0.0)) {
      if (eq.is_mhd) {
        return 1;
      }
      slab[static_cast<std::size_t>(f_ge) * fs + igrid] = eint_old;
      slab[static_cast<std::size_t>(f_te) * fs + igrid] = etot_old;
    }
  }

  /* Update electron density on this active cell if MultiSpecies > 0. */
  if (sp.multispecies > 0 && gd.de_idx >= 0 && gd.hii_idx >= 0 && gd.heii_idx >= 0 &&
      gd.heiii_idx >= 0) {
    Real de = slab[static_cast<std::size_t>(gd.hii_idx) * fs + igrid] +
              Real(0.25) * slab[static_cast<std::size_t>(gd.heii_idx) * fs + igrid] +
              Real(0.5) * slab[static_cast<std::size_t>(gd.heiii_idx) * fs + igrid];
    if (sp.multispecies > 1) {
      de += Real(0.5) * slab[static_cast<std::size_t>(gd.h2ii_idx) * fs + igrid] -
            slab[static_cast<std::size_t>(gd.hm_idx) * fs + igrid];
    }
    if (sp.multispecies > 2) {
      de += Real(0.5) * slab[static_cast<std::size_t>(gd.dii_idx) * fs + igrid];
    }
    slab[static_cast<std::size_t>(gd.de_idx) * fs + igrid] = de;
  }

  return 0;
}

/* ---------- Non-Ideal MHD Pointwise Kernels ---------- */
inline Real compute_resistivity_cell(const NonIdealGridDesc &gd, std::size_t igrid,
                                     const NonIdealMHDParams &np) noexcept {
  const Real *slab = gd.baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const Real rho = slab[static_cast<std::size_t>(gd.dens) * fs + igrid];
  const Real vx = slab[static_cast<std::size_t>(gd.v1) * fs + igrid];
  const Real vy = (gd.v2 >= 0) ? slab[static_cast<std::size_t>(gd.v2) * fs + igrid] : Real(0.0);
  const Real vz = (gd.v3 >= 0) ? slab[static_cast<std::size_t>(gd.v3) * fs + igrid] : Real(0.0);
  const Real bx =
      (gd.is_mhd && gd.b1 >= 0) ? slab[static_cast<std::size_t>(gd.b1) * fs + igrid] : Real(0.0);
  const Real by =
      (gd.is_mhd && gd.b2 >= 0) ? slab[static_cast<std::size_t>(gd.b2) * fs + igrid] : Real(0.0);
  const Real bz =
      (gd.is_mhd && gd.b3 >= 0) ? slab[static_cast<std::size_t>(gd.b3) * fs + igrid] : Real(0.0);
  const Real ge = (gd.dual_energy && gd.ge >= 0)
                      ? slab[static_cast<std::size_t>(gd.ge) * fs + igrid]
                      : Real(0.0);
  Real eint = enzo::eos::extract_internal_energy(slab[static_cast<std::size_t>(gd.te) * fs + igrid],
                                                 ge, rho, vx, vy, vz, bx, by, bz,
                                                 gd.dual_energy != 0, gd.is_mhd != 0);
  Real p = Real(0.0), h = Real(0.0), cs = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0);
  enzo::eos::eval(p, rho, eint, h, cs, dpdrho, dpde, enzo::eos::Mode::FromInternalEnergyRho,
                  np.eos_p);
  const double nH2 = static_cast<double>(rho) * np.nH2_pref;
  const double T = static_cast<double>(p) * static_cast<double>(np.mu) / static_cast<double>(rho) *
                   np.temp_units;
  const double eta_cgs =
      (740.0 / 5.7e-4) * nH2 * enzo::sqrt(T / 10.0) * (1.0 - std::tanh(nH2 / 1.0e15));
  return static_cast<Real>(eta_cgs * np.inv_res_units);
}

inline Real compute_viscosity_cell(const NonIdealGridDesc &gd, int i, int j, std::size_t igrid,
                                   const NonIdealMHDParams &np) noexcept {
  if (np.use_viscosity == 1) {
    return np.viscosity_coeff;
  }
  const double alpha = 0.1;
  const double x = static_cast<double>(gd.left_edge[0]) +
                   (static_cast<double>(i) + 0.5) * static_cast<double>(gd.dx[0]);
  const double y = (gd.rank > 1) ? (static_cast<double>(gd.left_edge[1]) +
                                    (static_cast<double>(j) + 0.5) * static_cast<double>(gd.dx[1]))
                                 : 0.5;
  double R = enzo::sqrt((x - 0.5) * (x - 0.5) + (y - 0.5) * (y - 0.5));
  const double rmin = 0.5 * static_cast<double>(gd.dx[0]);
  if (R < rmin) {
    R = rmin;
  }
  const Real *slab = gd.baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const Real rho = slab[static_cast<std::size_t>(gd.dens) * fs + igrid];
  const Real vx = slab[static_cast<std::size_t>(gd.v1) * fs + igrid];
  const Real vy = (gd.v2 >= 0) ? slab[static_cast<std::size_t>(gd.v2) * fs + igrid] : Real(0.0);
  const Real vz = (gd.v3 >= 0) ? slab[static_cast<std::size_t>(gd.v3) * fs + igrid] : Real(0.0);
  const Real bx =
      (gd.is_mhd && gd.b1 >= 0) ? slab[static_cast<std::size_t>(gd.b1) * fs + igrid] : Real(0.0);
  const Real by =
      (gd.is_mhd && gd.b2 >= 0) ? slab[static_cast<std::size_t>(gd.b2) * fs + igrid] : Real(0.0);
  const Real bz =
      (gd.is_mhd && gd.b3 >= 0) ? slab[static_cast<std::size_t>(gd.b3) * fs + igrid] : Real(0.0);
  const Real ge = (gd.dual_energy && gd.ge >= 0)
                      ? slab[static_cast<std::size_t>(gd.ge) * fs + igrid]
                      : Real(0.0);
  Real eint = enzo::eos::extract_internal_energy(slab[static_cast<std::size_t>(gd.te) * fs + igrid],
                                                 ge, rho, vx, vy, vz, bx, by, bz,
                                                 gd.dual_energy != 0, gd.is_mhd != 0);
  Real p = Real(0.0), h = Real(0.0), cs = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0);
  enzo::eos::eval(p, rho, eint, h, cs, dpdrho, dpde, enzo::eos::Mode::FromInternalEnergyRho,
                  np.eos_p);
  const double Omega = enzo::sqrt(np.omega_gm_len3 / (R * R * R)) * np.time_units;
  return (Omega > 0.0)
             ? static_cast<Real>(alpha * static_cast<double>(cs) * static_cast<double>(cs) / Omega)
             : Real(0.0);
}

inline void resistivity_stencil_cell(const NonIdealGridDesc &gd, int n, int ax, int ay, int d0,
                                     int plane, Real *slab, std::size_t fs, double *d2bx0,
                                     double *d2bx1, double *d2bx2, double *d2by0, double *d2by1,
                                     double *d2by2, double *d2bz0, double *d2bz1, double *d2bz2,
                                     double *j2_buf) noexcept {
  const int ak = n / (ax * ay);
  const int rem = n - ak * ax * ay;
  const int aj = rem / ax;
  const int ai = rem - aj * ax;
  const std::size_t ig = static_cast<std::size_t>((gd.start[0] + ai) + (gd.start[1] + aj) * d0 +
                                                  (gd.start[2] + ak) * plane);
  const Real *b1 = slab + static_cast<std::size_t>(gd.b1) * fs;
  const Real *b2 = slab + static_cast<std::size_t>(gd.b2) * fs;
  const Real *b3 = slab + static_cast<std::size_t>(gd.b3) * fs;
  d2bx0[n] = (b1[ig + 1] - Real(2.0) * b1[ig] + b1[ig - 1]) * gd.inv_dx2[0];
  d2by0[n] = (b2[ig + 1] - Real(2.0) * b2[ig] + b2[ig - 1]) * gd.inv_dx2[0];
  d2bz0[n] = (b3[ig + 1] - Real(2.0) * b3[ig] + b3[ig - 1]) * gd.inv_dx2[0];
  const Real dBydx = Real(0.5) * (b2[ig + 1] - b2[ig - 1]) / gd.dx[0];
  const Real dBzdx = Real(0.5) * (b3[ig + 1] - b3[ig - 1]) / gd.dx[0];
  Real dBxdy = Real(0.0), dBzdy = Real(0.0), dBxdz = Real(0.0), dBydz = Real(0.0);
  if (gd.rank > 1) {
    d2bx1[n] = (b1[ig + d0] - Real(2.0) * b1[ig] + b1[ig - d0]) * gd.inv_dx2[1];
    d2by1[n] = (b2[ig + d0] - Real(2.0) * b2[ig] + b2[ig - d0]) * gd.inv_dx2[1];
    d2bz1[n] = (b3[ig + d0] - Real(2.0) * b3[ig] + b3[ig - d0]) * gd.inv_dx2[1];
    dBxdy = Real(0.5) * (b1[ig + d0] - b1[ig - d0]) / gd.dx[1];
    dBzdy = Real(0.5) * (b3[ig + d0] - b3[ig - d0]) / gd.dx[1];
  } else {
    d2bx1[n] = 0.0;
    d2by1[n] = 0.0;
    d2bz1[n] = 0.0;
  }
  if (gd.rank > 2) {
    d2bx2[n] = (b1[ig + plane] - Real(2.0) * b1[ig] + b1[ig - plane]) * gd.inv_dx2[2];
    d2by2[n] = (b2[ig + plane] - Real(2.0) * b2[ig] + b2[ig - plane]) * gd.inv_dx2[2];
    d2bz2[n] = (b3[ig + plane] - Real(2.0) * b3[ig] + b3[ig - plane]) * gd.inv_dx2[2];
    dBxdz = Real(0.5) * (b1[ig + plane] - b1[ig - plane]) / gd.dx[2];
    dBydz = Real(0.5) * (b2[ig + plane] - b2[ig - plane]) / gd.dx[2];
  } else {
    d2bx2[n] = 0.0;
    d2by2[n] = 0.0;
    d2bz2[n] = 0.0;
  }
  const Real jx = dBzdy - dBydz;
  const Real jy = dBxdz - dBzdx;
  const Real jz = dBydx - dBxdy;
  j2_buf[n] = static_cast<double>(jx * jx + jy * jy + jz * jz);
}

inline void resistivity_update_cell(const NonIdealGridDesc &gd, int n, int ax, int ay, int d0,
                                    int plane, Real rdt, Real *slab, std::size_t fs,
                                    const double *eta_buf, const double *d2bx0, const double *d2bx1,
                                    const double *d2bx2, const double *d2by0, const double *d2by1,
                                    const double *d2by2, const double *d2bz0, const double *d2bz1,
                                    const double *d2bz2, const double *j2_buf) noexcept {
  const int ak = n / (ax * ay);
  const int rem = n - ak * ax * ay;
  const int aj = rem / ax;
  const int ai = rem - aj * ax;
  const std::size_t ig = static_cast<std::size_t>((gd.start[0] + ai) + (gd.start[1] + aj) * d0 +
                                                  (gd.start[2] + ak) * plane);
  const Real rho = slab[static_cast<std::size_t>(gd.dens) * fs + ig];
  const Real bx_o = slab[static_cast<std::size_t>(gd.b1) * fs + ig];
  const Real by_o = slab[static_cast<std::size_t>(gd.b2) * fs + ig];
  const Real bz_o = slab[static_cast<std::size_t>(gd.b3) * fs + ig];
  const Real eta = static_cast<Real>(eta_buf[n]);
  const Real dBx = rdt * eta * static_cast<Real>(d2bx0[n] + d2bx1[n] + d2bx2[n]);
  const Real dBy = rdt * eta * static_cast<Real>(d2by0[n] + d2by1[n] + d2by2[n]);
  const Real dBz = rdt * eta * static_cast<Real>(d2bz0[n] + d2bz1[n] + d2bz2[n]);
  slab[static_cast<std::size_t>(gd.b1) * fs + ig] = bx_o + dBx;
  slab[static_cast<std::size_t>(gd.b2) * fs + ig] = by_o + dBy;
  slab[static_cast<std::size_t>(gd.b3) * fs + ig] = bz_o + dBz;
  const Real d_mag = (bx_o * dBx + Real(0.5) * dBx * dBx + by_o * dBy + Real(0.5) * dBy * dBy +
                      bz_o * dBz + Real(0.5) * dBz * dBz) /
                     rho;
  const Real d_eint = rdt * eta * static_cast<Real>(j2_buf[n]) / rho;
  slab[static_cast<std::size_t>(gd.te) * fs + ig] += d_mag + d_eint;
  if (gd.dual_energy && gd.ge >= 0) {
    slab[static_cast<std::size_t>(gd.ge) * fs + ig] += d_eint;
  }
}

inline void ambipolar_D_cell(const NonIdealGridDesc &gd, int m, int ex, int ey, int jmp, int kmp,
                             int d0, int plane, double A, const Real *slab, std::size_t fs,
                             double *D0, double *D1, double *D2, double *jcb2) noexcept {
  const int ek = m / (ex * ey);
  const int rem = m - ek * ex * ey;
  const int ej = rem / ex;
  const int ei = rem - ej * ex;
  const std::size_t ig = static_cast<std::size_t>(
      (gd.start[0] - 1 + ei) + (gd.start[1] - jmp + ej) * d0 + (gd.start[2] - kmp + ek) * plane);
  const Real *b1 = slab + static_cast<std::size_t>(gd.b1) * fs;
  const Real *b2 = slab + static_cast<std::size_t>(gd.b2) * fs;
  const Real *b3 = slab + static_cast<std::size_t>(gd.b3) * fs;
  const double rho = static_cast<double>(slab[static_cast<std::size_t>(gd.dens) * fs + ig]);
  const double bx = static_cast<double>(b1[ig]);
  const double by = static_cast<double>(b2[ig]);
  const double bz = static_cast<double>(b3[ig]);
  const double dBydx = 0.5 * (b2[ig + 1] - b2[ig - 1]) / gd.dx[0];
  const double dBzdx = 0.5 * (b3[ig + 1] - b3[ig - 1]) / gd.dx[0];
  const double dBxdy = (gd.rank > 1) ? (0.5 * (b1[ig + d0] - b1[ig - d0]) / gd.dx[1]) : 0.0;
  const double dBzdy = (gd.rank > 1) ? (0.5 * (b3[ig + d0] - b3[ig - d0]) / gd.dx[1]) : 0.0;
  const double dBxdz = (gd.rank > 2) ? (0.5 * (b1[ig + plane] - b1[ig - plane]) / gd.dx[2]) : 0.0;
  const double dBydz = (gd.rank > 2) ? (0.5 * (b2[ig + plane] - b2[ig - plane]) / gd.dx[2]) : 0.0;
  const double jx = dBzdy - dBydz;
  const double jy = dBxdz - dBzdx;
  const double jz = dBydx - dBxdy;
  const double pref = A / std::pow(rho, 1.5);
  D0[ig] = (bx * bz * jz - (by * by + bz * bz) * jx + bx * by * jy) * pref;
  D1[ig] = (bx * by * jx - (bx * bx + bz * bz) * jy + by * bz * jz) * pref;
  D2[ig] = (by * bz * jy - (bx * bx + by * by) * jz + bx * bz * jx) * pref;
  const double cx = jy * bz - jz * by;
  const double cy = jz * bx - jx * bz;
  const double cz = jx * by - jy * bx;
  jcb2[ig] = cx * cx + cy * cy + cz * cz;
}

inline void ambipolar_update_cell(const NonIdealGridDesc &gd, int n, int ax, int ay, int d0,
                                  int plane, Real rdt, double A, Real *slab, std::size_t fs,
                                  const double *D0, const double *D1, const double *D2,
                                  const double *jcb2) noexcept {
  const int ak = n / (ax * ay);
  const int rem = n - ak * ax * ay;
  const int aj = rem / ax;
  const int ai = rem - aj * ax;
  const std::size_t ig = static_cast<std::size_t>((gd.start[0] + ai) + (gd.start[1] + aj) * d0 +
                                                  (gd.start[2] + ak) * plane);
  const double dD2dy = (gd.rank > 1) ? (0.5 * (D2[ig + d0] - D2[ig - d0]) / gd.dx[1]) : 0.0;
  const double dD1dz = (gd.rank > 2) ? (0.5 * (D1[ig + plane] - D1[ig - plane]) / gd.dx[2]) : 0.0;
  const double dD0dz = (gd.rank > 2) ? (0.5 * (D0[ig + plane] - D0[ig - plane]) / gd.dx[2]) : 0.0;
  const double dD2dx = 0.5 * (D2[ig + 1] - D2[ig - 1]) / gd.dx[0];
  const double dD1dx = 0.5 * (D1[ig + 1] - D1[ig - 1]) / gd.dx[0];
  const double dD0dy = (gd.rank > 1) ? (0.5 * (D0[ig + d0] - D0[ig - d0]) / gd.dx[1]) : 0.0;
  const Real rho = slab[static_cast<std::size_t>(gd.dens) * fs + ig];
  const Real bx_o = slab[static_cast<std::size_t>(gd.b1) * fs + ig];
  const Real by_o = slab[static_cast<std::size_t>(gd.b2) * fs + ig];
  const Real bz_o = slab[static_cast<std::size_t>(gd.b3) * fs + ig];
  const Real dBx = rdt * static_cast<Real>(dD2dy - dD1dz);
  const Real dBy = rdt * static_cast<Real>(dD0dz - dD2dx);
  const Real dBz = rdt * static_cast<Real>(dD1dx - dD0dy);
  slab[static_cast<std::size_t>(gd.b1) * fs + ig] = bx_o + dBx;
  slab[static_cast<std::size_t>(gd.b2) * fs + ig] = by_o + dBy;
  slab[static_cast<std::size_t>(gd.b3) * fs + ig] = bz_o + dBz;
  const Real d_mag = (bx_o * dBx + Real(0.5) * dBx * dBx + by_o * dBy + Real(0.5) * dBy * dBy +
                      bz_o * dBz + Real(0.5) * dBz * dBz) /
                     rho;
  const Real d_eint =
      rdt * static_cast<Real>((A / std::pow(static_cast<double>(rho), 2.5)) * jcb2[ig]);
  slab[static_cast<std::size_t>(gd.te) * fs + ig] += d_mag + d_eint;
  if (gd.dual_energy && gd.ge >= 0) {
    slab[static_cast<std::size_t>(gd.ge) * fs + ig] += d_eint;
  }
}

inline void viscosity_stencil_cell(const NonIdealGridDesc &gd, int n, int n_act, int ax, int ay,
                                   int d0, int plane, const Real *slab, std::size_t fs,
                                   double *phi_buf, double *d2vx, double *d2vy,
                                   double *d2vz) noexcept {
  const int ak = n / (ax * ay);
  const int rem = n - ak * ax * ay;
  const int aj = rem / ax;
  const int ai = rem - aj * ax;
  const std::size_t ig = static_cast<std::size_t>((gd.start[0] + ai) + (gd.start[1] + aj) * d0 +
                                                  (gd.start[2] + ak) * plane);
  const Real *v1 = slab + static_cast<std::size_t>(gd.v1) * fs;
  const Real *v2 = slab + static_cast<std::size_t>(gd.v2) * fs;
  const Real *v3 = slab + static_cast<std::size_t>(gd.v3) * fs;
  d2vx[0 * n_act + n] = (v1[ig + 1] - Real(2.0) * v1[ig] + v1[ig - 1]) * gd.inv_dx2[0];
  d2vy[0 * n_act + n] = (v2[ig + 1] - Real(2.0) * v2[ig] + v2[ig - 1]) * gd.inv_dx2[0];
  d2vz[0 * n_act + n] = (v3[ig + 1] - Real(2.0) * v3[ig] + v3[ig - 1]) * gd.inv_dx2[0];
  const Real ux = Real(0.5) * (v1[ig + 1] - v1[ig - 1]) / gd.dx[0];
  const Real vx = Real(0.5) * (v2[ig + 1] - v2[ig - 1]) / gd.dx[0];
  const Real wx = Real(0.5) * (v3[ig + 1] - v3[ig - 1]) / gd.dx[0];
  Real uy = Real(0.0), vy = Real(0.0), wy = Real(0.0);
  Real uz = Real(0.0), vz = Real(0.0), wz = Real(0.0);
  if (gd.rank > 1) {
    d2vx[1 * n_act + n] = (v1[ig + d0] - Real(2.0) * v1[ig] + v1[ig - d0]) * gd.inv_dx2[1];
    d2vy[1 * n_act + n] = (v2[ig + d0] - Real(2.0) * v2[ig] + v2[ig - d0]) * gd.inv_dx2[1];
    d2vz[1 * n_act + n] = (v3[ig + d0] - Real(2.0) * v3[ig] + v3[ig - d0]) * gd.inv_dx2[1];
    uy = Real(0.5) * (v1[ig + d0] - v1[ig - d0]) / gd.dx[1];
    vy = Real(0.5) * (v2[ig + d0] - v2[ig - d0]) / gd.dx[1];
    wy = Real(0.5) * (v3[ig + d0] - v3[ig - d0]) / gd.dx[1];
    d2vx[3 * n_act + n] =
        (v1[ig + 1 + d0] + v1[ig - 1 - d0] - v1[ig + 1 - d0] - v1[ig - 1 + d0]) * gd.inv_4dxdy;
    d2vy[3 * n_act + n] =
        (v2[ig + 1 + d0] + v2[ig - 1 - d0] - v2[ig + 1 - d0] - v2[ig - 1 + d0]) * gd.inv_4dxdy;
  } else {
    d2vx[1 * n_act + n] = 0.0;
    d2vy[1 * n_act + n] = 0.0;
    d2vz[1 * n_act + n] = 0.0;
    d2vx[3 * n_act + n] = 0.0;
    d2vy[3 * n_act + n] = 0.0;
  }
  if (gd.rank > 2) {
    d2vx[2 * n_act + n] = (v1[ig + plane] - Real(2.0) * v1[ig] + v1[ig - plane]) * gd.inv_dx2[2];
    d2vy[2 * n_act + n] = (v2[ig + plane] - Real(2.0) * v2[ig] + v2[ig - plane]) * gd.inv_dx2[2];
    d2vz[2 * n_act + n] = (v3[ig + plane] - Real(2.0) * v3[ig] + v3[ig - plane]) * gd.inv_dx2[2];
    uz = Real(0.5) * (v1[ig + plane] - v1[ig - plane]) / gd.dx[2];
    vz = Real(0.5) * (v2[ig + plane] - v2[ig - plane]) / gd.dx[2];
    wz = Real(0.5) * (v3[ig + plane] - v3[ig - plane]) / gd.dx[2];
    d2vx[4 * n_act + n] =
        (v1[ig + 1 + plane] + v1[ig - 1 - plane] - v1[ig + 1 - plane] - v1[ig - 1 + plane]) *
        gd.inv_4dxdz;
    d2vz[3 * n_act + n] =
        (v3[ig + 1 + plane] + v3[ig - 1 - plane] - v3[ig + 1 - plane] - v3[ig - 1 + plane]) *
        gd.inv_4dxdz;
    d2vy[4 * n_act + n] =
        (v2[ig + d0 + plane] + v2[ig - d0 - plane] - v2[ig + d0 - plane] - v2[ig - d0 + plane]) *
        gd.inv_4dydz;
    d2vz[4 * n_act + n] =
        (v3[ig + d0 + plane] + v3[ig - d0 - plane] - v3[ig + d0 - plane] - v3[ig - d0 + plane]) *
        gd.inv_4dydz;
  } else {
    d2vx[2 * n_act + n] = 0.0;
    d2vy[2 * n_act + n] = 0.0;
    d2vz[2 * n_act + n] = 0.0;
    d2vx[4 * n_act + n] = 0.0;
    d2vy[4 * n_act + n] = 0.0;
    d2vz[3 * n_act + n] = 0.0;
    d2vz[4 * n_act + n] = 0.0;
  }
  const Real div_v = ux + vy + wz;
  phi_buf[n] = static_cast<double>(Real(2.0) * (ux * ux + vy * vy + wz * wz) +
                                   (uy + vx) * (uy + vx) + (uz + wx) * (uz + wx) +
                                   (vz + wy) * (vz + wy) - (Real(2.0) / Real(3.0)) * div_v * div_v);
}

inline void viscosity_update_cell(const NonIdealGridDesc &gd, int n, int n_act, int ax, int ay,
                                  int d0, int plane, Real rdt, Real *slab, std::size_t fs,
                                  const double *visc_buf, const double *phi_buf, const double *d2vx,
                                  const double *d2vy, const double *d2vz) noexcept {
  const int ak = n / (ax * ay);
  const int rem = n - ak * ax * ay;
  const int aj = rem / ax;
  const int ai = rem - aj * ax;
  const std::size_t ig = static_cast<std::size_t>((gd.start[0] + ai) + (gd.start[1] + aj) * d0 +
                                                  (gd.start[2] + ak) * plane);
  const Real vx_o = slab[static_cast<std::size_t>(gd.v1) * fs + ig];
  const Real vy_o = slab[static_cast<std::size_t>(gd.v2) * fs + ig];
  const Real vz_o = slab[static_cast<std::size_t>(gd.v3) * fs + ig];
  const Real nu = static_cast<Real>(visc_buf[n]);
  const Real third = Real(1.0) / Real(3.0);
  const Real dvx =
      rdt * nu *
      static_cast<Real>((d2vx[0 * n_act + n] + d2vx[1 * n_act + n] + d2vx[2 * n_act + n]) +
                        third * (d2vx[0 * n_act + n] + d2vy[3 * n_act + n] + d2vz[3 * n_act + n]));
  const Real dvy =
      rdt * nu *
      static_cast<Real>((d2vy[0 * n_act + n] + d2vy[1 * n_act + n] + d2vy[2 * n_act + n]) +
                        third * (d2vx[3 * n_act + n] + d2vy[1 * n_act + n] + d2vz[4 * n_act + n]));
  const Real dvz =
      rdt * nu *
      static_cast<Real>((d2vz[0 * n_act + n] + d2vz[1 * n_act + n] + d2vz[2 * n_act + n]) +
                        third * (d2vx[4 * n_act + n] + d2vy[4 * n_act + n] + d2vz[2 * n_act + n]));
  slab[static_cast<std::size_t>(gd.v1) * fs + ig] = vx_o + dvx;
  slab[static_cast<std::size_t>(gd.v2) * fs + ig] = vy_o + dvy;
  slab[static_cast<std::size_t>(gd.v3) * fs + ig] = vz_o + dvz;
  const Real d_ke = vx_o * dvx + Real(0.5) * dvx * dvx + vy_o * dvy + Real(0.5) * dvy * dvy +
                    vz_o * dvz + Real(0.5) * dvz * dvz;
  const Real d_eint = rdt * nu * static_cast<Real>(phi_buf[n]);
  slab[static_cast<std::size_t>(gd.te) * fs + ig] += d_ke + d_eint;
  if (gd.dual_energy && gd.ge >= 0) {
    slab[static_cast<std::size_t>(gd.ge) * fs + ig] += d_eint;
  }
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::rk

#endif  // ENZO_RK_KERNELS_H_
