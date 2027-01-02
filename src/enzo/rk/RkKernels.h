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

#include "EnzoAccelKernels.h"
#include "EnzoEOS.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "rk/RkBoris.h"
#include "rk/RkCTKernels.h"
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
inline constexpr bool prim_uses_pressure(const RkStageParams &sp) noexcept {
  return (sp.eos_p.eos_type > 0) || (sp.gamma > Real(1.0));
}

inline constexpr Real effective_p_floor(const RkStageParams &sp) noexcept {
  constexpr Real kTinyP = (sizeof(Real) == 4) ? Real(1.0e-30) : Real(1.0e-300);
  return (sp.p_floor > kTinyP) ? sp.p_floor : kTinyP;
}

// Return true when Kappeli & Mishra (2016) well-balanced hydrostatic reconstruction is active
// for the current stage, grid, and sweep axis.
inline constexpr bool is_well_balanced_active(const RkGridDesc &gd, const RkStageParams &sp,
                                              int axis) noexcept {
  return (sp.well_balanced_gravity != 0) && (sp.fallback == 0) && (gd.has_accel != 0) &&
         (gd.accel_slab != nullptr) && prim_uses_pressure(sp) && (axis < gd.rank);
}

// Load gravitational potential at padded baryon cell (i, j, k), mapping via pot_offset and
// clamping to [0, pot_dims[d] - 1].
inline Real load_bar_potential(const RkGridDesc &gd, int i, int j, int k) noexcept {
  const int pd0 = gd.pot_dims[0];
  const int pd1 = gd.pot_dims[1];
  const int pd2 = gd.pot_dims[2];
  const int xi = i + gd.pot_offset[0];
  const int yi = ((gd.rank > 1) ? j : 0) + gd.pot_offset[1];
  const int zi = ((gd.rank > 2) ? k : 0) + gd.pot_offset[2];
  const int px = (xi < 0) ? 0 : ((xi >= pd0) ? (pd0 - 1) : xi);
  const int py = (yi < 0) ? 0 : ((yi >= pd1) ? (pd1 - 1) : yi);
  const int pz = (zi < 0) ? 0 : ((zi >= pd2) ? (pd2 - 1) : zi);
  const std::size_t sidx = (static_cast<std::size_t>(pz) * static_cast<std::size_t>(pd1) +
                            static_cast<std::size_t>(py)) *
                               static_cast<std::size_t>(pd0) +
                           static_cast<std::size_t>(px);
  return gd.pot_slab[sidx];
}

// Compute Mullen et al. (2021) face-paired conservative gravitational energy work contribution
// along `axis` for cell (i, j, k):
//   -scale * 0.5 * ((Phi_{i+e_a} - Phi_i) * (geofacr * fr_dens) +
//                   (Phi_i - Phi_{i-e_a}) * (geofacl * fl_dens)).
// Evaluates in FLOAT for MHD to match accumulate_axis_divergence precision.
inline Real eval_potential_grav_work_axis(const RkGridDesc &gd, const RkStageParams &sp, int axis,
                                          int i, int j, int k, Real geofacl, Real geofacr,
                                          FLOAT scale_d, Real scale_r, Real fl_dens,
                                          Real fr_dens) noexcept {
  const int dx = (axis == 0) ? 1 : 0;
  const int dy = (axis == 1) ? 1 : 0;
  const int dz = (axis == 2) ? 1 : 0;
  const Real phi_c = load_bar_potential(gd, i, j, k);
  const Real phi_l = load_bar_potential(gd, i - dx, j - dy, k - dz);
  const Real phi_r = load_bar_potential(gd, i + dx, j + dy, k + dz);
  if (sp.eq.is_mhd) {
    const FLOAT work = FLOAT(-0.5) * scale_d *
                       (static_cast<FLOAT>(phi_r - phi_c) * static_cast<FLOAT>(geofacr * fr_dens) +
                        static_cast<FLOAT>(phi_c - phi_l) * static_cast<FLOAT>(geofacl * fl_dens));
    return static_cast<Real>(work);
  }
  return -scale_r * Real(0.5) *
         ((phi_r - phi_c) * (geofacr * fr_dens) + (phi_c - phi_l) * (geofacl * fl_dens));
}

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
  return hp::plm_slope_limited(vm1, v, vp1, theta);
}

inline Real plm_left_state(Real vm1, Real v, Real vp1, Real theta) noexcept {
  return v + Real(0.5) * hp::plm_slope_limited(vm1, v, vp1, theta);
}

inline Real plm_right_state(Real vm1, Real v, Real vp1, Real theta) noexcept {
  return v - Real(0.5) * hp::plm_slope_limited(vm1, v, vp1, theta);
}

inline Real plm_point(Real vm1, Real v, Real vp1, Real theta) noexcept {
  return v + Real(0.5) * hp::plm_slope_limited(vm1, v, vp1, theta);
}

/* Computes the limited PLM slope for swept primitive slot `field_idx` (`0`=rho, `1`=P/eint,
   `2..4`=velocity) in code units. Caps density slopes at `0.5*rho_c`, pressure/energy slopes at
   `p_or_e_c/(1+gamma)`, and velocity slopes at `2*cs` via ideal or general EOS sound speed. */
inline Real cons_plm_limited_slope(Real vm1, Real v, Real vp1, int field_idx, Real rho_c,
                                   Real p_or_e_c, const RkStageParams &sp) noexcept {
  Real dv = plm_slope(vm1, v, vp1, sp.theta_limiter);
  const bool uses_p = prim_uses_pressure(sp);
  if (field_idx == 0) {
    dv = static_cast<Real>(enzo::sign(dv)) * enzo::min(enzo::abs(dv), rho_c * Real(0.5));
  } else if (field_idx == 1) {
    dv = static_cast<Real>(enzo::sign(dv)) *
         enzo::min(enzo::abs(dv), p_or_e_c / (Real(1.0) + sp.gamma));
  } else if (field_idx >= 2 && field_idx < 5) {
    Real cs = Real(0.0);
    if (sp.eos_p.eos_type == 0 && sp.gamma > Real(1.0)) {
      cs = enzo::sqrt(enzo::max(sp.gamma * p_or_e_c / rho_c, Real(0.0)));
    } else {
      Real p = uses_p ? p_or_e_c : Real(0.0);
      Real eint = uses_p ? Real(0.0) : p_or_e_c;
      Real h = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0);
      const auto mode =
          uses_p ? enzo::eos::Mode::FromPressureRho : enzo::eos::Mode::FromInternalEnergyRho;
      enzo::eos::eval(p, rho_c, eint, h, cs, dpdrho, dpde, mode, sp.eos_p);
    }
    const Real max_dv = (cs > Real(0.0)) ? (Real(2.0) * cs) : Real(0.0);
    dv = static_cast<Real>(enzo::sign(dv)) * enzo::min(enzo::abs(dv), max_dv);
  }
  return dv;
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

/* ---------- All-Speed Low-Mach & Carbuncle-Guard Riemann Helpers ---------- */

// Fast-math-proof IEEE-754 finiteness check (delegates to enzo::is_finite_bits in EnzoTypes.h).
template <typename T>
inline bool rk_is_finite_bits(T val) noexcept {
  return enzo::is_finite_bits(val);
}

// Fast-math-proof finiteness check for core mass, normal-momentum, and total-energy fluxes.
inline int rk_flux_nonfinite(Real fD, Real fS1, Real fEtot) noexcept {
  return (!rk_is_finite_bits(fD) || !rk_is_finite_bits(fS1) || !rk_is_finite_bits(fEtot)) ? 1 : 0;
}

// Computes the low-Mach acoustic pressure-jump dissipation scaling factor phi in (0, 1].
// Mode 1 uses the Galilean-invariant 3D velocity-jump indicator max(|v_R - v_L|/c_max, 1e-3);
// mode 2 uses lab-frame max(|v_L|, |v_R|)/c_max. Returns 1.0 when disabled or non-positive.
template <typename T>
inline T low_mach_pressure_factor(int mode, T dv_mag, T v_max, T c_max, T ma_limit) noexcept {
  if (mode == 0 || !rk_is_finite_bits(c_max) || !rk_is_finite_bits(ma_limit) || !(c_max > T(0.0)) ||
      !(ma_limit > T(0.0))) {
    return T(1.0);
  }
  const T num = (mode == 1) ? dv_mag : v_max;
  if (!rk_is_finite_bits(num)) {
    return T(1.0);
  }
  const T ratio = num / c_max;
  if (!rk_is_finite_bits(ratio)) {
    return T(1.0);
  }
  const T ma_raw = (mode == 1) ? enzo::max(ratio, T(1.0e-3)) : enzo::max(ratio, T(0.0));
  const T scaled = ma_raw / ma_limit;
  if (!rk_is_finite_bits(scaled)) {
    return T(1.0);
  }
  return enzo::min(T(1.0), scaled);
}

// Computes symmetric pressure-jump ratio |p_a - p_b| / min(p_a, p_b) with floor protection.
template <typename T>
inline T pressure_jump_ratio(T p_a, T p_b, T p_floor) noexcept {
  if (!rk_is_finite_bits(p_a) || !rk_is_finite_bits(p_b) || !rk_is_finite_bits(p_floor)) {
    return T(0.0);
  }
  const T pa = enzo::max(p_a, p_floor);
  const T pb = enzo::max(p_b, p_floor);
  const T p_min = enzo::min(pa, pb);
  return (p_min > T(0.0)) ? (enzo::abs(pa - pb) / p_min) : T(0.0);
}

// Maps maximum local pressure-jump ratio r_max = max(|dp| / p_min) to a smooth HLL blending
// weight alpha in [0, 1] on compressing shock stencils. Returns 0.0 for smooth flows,
// constant-pressure contacts, and rarefactions; saturates at 1.0 for p_max / p_min >= 5.
template <typename T>
inline T carbuncle_blend_weight(T r_max, bool compressing) noexcept {
  constexpr T kJumpStart = T(0.5);
  constexpr T kInvJumpSpan = T(1.0) / T(3.5);
  if (!compressing || !rk_is_finite_bits(r_max) || !(r_max > kJumpStart)) {
    return T(0.0);
  }
  return enzo::min(T(1.0), (r_max - kJumpStart) * kInvJumpSpan);
}

// Evaluates impedance-weighted contact pressure with optional low-Mach scaling phi in (0, 1].
// Normalizes weights w_K = z_K * inv_zsum before multiplying pressures or impedance products so
// FP32 near-floor and large-scale states never suffer z*p or z_l*z_r underflow/overflow.
template <typename T>
inline T low_mach_contact_pressure(T z_l, T z_r, T p_l, T p_r, T du_normal, T phi,
                                   T inv_zsum) noexcept {
  const T w_l = z_l * inv_zsum;
  const T w_r = z_r * inv_zsum;
  const T z_harm = (z_l <= z_r) ? (w_r * z_l) : (w_l * z_r);
  return w_r * p_l + w_l * p_r - (phi * z_harm) * du_normal;
}

// Evaluates low-Mach acoustic-scaled contact pressure p_star (or total pressure pt_s in MHD)
// across all Hydro/MHD Riemann paths while computing only the single velocity norm required
// by `mode` (1 sqrt per subsonic face instead of 3).
template <typename T>
inline T eval_low_mach_pstar(int mode, T ceiling, T z_l, T z_r, T inv_zsum, T p_l, T p_r, T vxl,
                             T vyl, T vzl, T vxr, T vyr, T vzr, T c_l, T c_r) noexcept {
  const T dvx = vxr - vxl;
  T phi = T(1.0);
  if (mode != 0 && rk_is_finite_bits(c_l) && rk_is_finite_bits(c_r)) {
    T dv_mag = T(0.0);
    T v_max = T(0.0);
    bool vel_ok = true;
    if (mode == 1) {
      const T dvy = vyr - vyl;
      const T dvz = vzr - vzl;
      const T dv2 = dvx * dvx + dvy * dvy + dvz * dvz;
      vel_ok = rk_is_finite_bits(dv2);
      if (vel_ok) {
        dv_mag = enzo::sqrt(dv2);
      }
    } else {
      const T v2_l = vxl * vxl + vyl * vyl + vzl * vzl;
      const T v2_r = vxr * vxr + vyr * vyr + vzr * vzr;
      vel_ok = rk_is_finite_bits(v2_l) && rk_is_finite_bits(v2_r);
      if (vel_ok) {
        v_max = enzo::sqrt(enzo::max(v2_l, v2_r));
      }
    }
    if (vel_ok) {
      phi = low_mach_pressure_factor(mode, dv_mag, v_max, enzo::max(c_l, c_r), ceiling);
    }
  }
  return low_mach_contact_pressure(z_l, z_r, p_l, p_r, dvx, phi, inv_zsum);
}

/* Builds a swept 1D hydro primitive/EOS state, conserved vector U, physical flux F, and
   acoustic characteristic speeds (lm, lp) = vx -/+ cs in code units. Uses an ideal-gas fast
   path when `eos_type == 0 && gamma > 1` and delegates non-ideal/isothermal EOS modes to
   `enzo::eos::eval`. Pure-value, zero-allocation kernel safe inside target regions. */
inline HydroSideState build_hydro_side_state(const Real prim[kMaxRkCoreEq], Real U[kMaxRkCoreEq],
                                             Real F[kMaxRkCoreEq],
                                             const RkStageParams &sp) noexcept {
  const auto &eq = sp.eq;
  HydroSideState s{};
  s.rho = prim[0];
  s.vx = prim[2];
  s.vy = prim[3];
  s.vz = prim[4];

  const Real v2 = s.vx * s.vx + s.vy * s.vy + s.vz * s.vz;
  Real etot_vol = Real(0.0);
  if (sp.eos_p.eos_type == 0 && sp.gamma > Real(1.0)) {
    s.p = prim[1];
    const Real gm1 = sp.gamma - Real(1.0);
    const Real inv_rho = Real(1.0) / s.rho;
    const Real p_over_gm1 = s.p / gm1;
    s.eint = p_over_gm1 * inv_rho;
    s.cs = enzo::sqrt(sp.gamma * s.p * inv_rho);
    etot_vol = p_over_gm1 + Real(0.5) * s.rho * v2;
  } else {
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
    etot_vol = s.rho * (s.eint + Real(0.5) * v2);
  }

  /* Pack swept conserved state and normal flux; optional dual-energy slot advects rho*eint. */
  U[eq.iD] = s.rho;
  U[eq.iS1] = s.rho * s.vx;
  U[eq.iS2] = s.rho * s.vy;
  U[eq.iS3] = s.rho * s.vz;
  U[eq.iEtot] = etot_vol;
  if (eq.dual_energy) {
    U[eq.iEint] = s.rho * s.eint;
  }

  F[eq.iD] = U[eq.iS1];
  F[eq.iS1] = U[eq.iS1] * s.vx + s.p;
  F[eq.iS2] = U[eq.iS2] * s.vx;
  F[eq.iS3] = U[eq.iS3] * s.vx;
  F[eq.iEtot] = (etot_vol + s.p) * s.vx;
  if (eq.dual_energy) {
    F[eq.iEint] = U[eq.iEint] * s.vx;
  }

  s.lp = s.vx + s.cs;
  s.lm = s.vx - s.cs;
  return s;
}

/* Builds an enthalpy-form Dedner MHD swept state, conserved vector U, physical flux F, and
   fast magnetosonic speeds (lm, lp) = vx -/+ cf in code units for LLF/HLL solvers. Stores
   specific total energy `s.etot` (unlike the total-pressure builder) and adds cosmic-ray
   pressure and effective sound-speed stiffness when `cr_model` is enabled. */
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
  s.Phi = eq.is_mhd_ct ? Real(0.0) : prim[8];
  if (eq.cr_model) {
    s.Ecr = prim[9];
    s.Pcr = s.Ecr * (sp.cr_gamma - Real(1.0));
  }

  s.B2 = s.Bx * s.Bx + s.By * s.By + s.Bz * s.Bz;
  s.Bv = s.Bx * s.vx + s.By * s.vy + s.Bz * s.vz;
  const Real v2 = s.vx * s.vx + s.vy * s.vy + s.vz * s.vz;

  /* Ideal-gas enthalpy h = e + p/rho fast path, or general EOS fallback; etot is specific. */
  Real h = Real(0.0);
  if (sp.eos_p.eos_type == 0 && sp.gamma > Real(1.0)) {
    s.p = prim[1];
    const Real inv_rho = Real(1.0) / s.rho;
    const Real p_over_rho = s.p * inv_rho;
    s.eint = p_over_rho / (sp.gamma - Real(1.0));
    h = s.eint + p_over_rho;
    s.cs = enzo::sqrt(sp.gamma * p_over_rho);
  } else {
    Real dpdrho = Real(0.0), dpde = Real(0.0);
    if (sp.eos_p.eos_type > 0) {
      s.p = prim[1];
      enzo::eos::eval(s.p, s.rho, s.eint, h, s.cs, dpdrho, dpde, enzo::eos::Mode::FromPressureRho,
                      sp.eos_p);
    } else {
      s.eint = prim[1];
      enzo::eos::eval(s.p, s.rho, s.eint, h, s.cs, dpdrho, dpde,
                      enzo::eos::Mode::FromInternalEnergyRho, sp.eos_p);
    }
  }
  s.etot = s.eint + Real(0.5) * v2 + Real(0.5) * s.B2 / s.rho;
  Real cs2 = s.cs * s.cs;

  /* Populate conserved MHD/GLM/CR slots before computing physical fluxes. */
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
  if (!eq.is_mhd_ct) {
    U[eq.iPhi] = s.Phi;
  }
  if (eq.cr_model) {
    U[eq.iCR] = s.Ecr;
  }

  /* F[iBx] stays zero here; Dedner GLM normal-field/psi terms apply in apply_dedner_glm_flux. */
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

/* Builds a total-pressure-form Dedner MHD swept state, conserved vector U, physical flux F,
   and fast magnetosonic speeds (lm, lp) = vx -/+ cf in code units for HLLD. Stores volumetric
   total energy `etot` and total pressure `pt = p + 0.5*B^2 (+ Pcr)` to match Miyoshi & Kusano
   (2005) jump relations. Pure-value kernel safe inside target regions. */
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
  s.Phi = eq.is_mhd_ct ? Real(0.0) : prim[8];
  if (eq.cr_model) {
    s.Ecr = prim[9];
    s.Pcr = s.Ecr * (sp.cr_gamma - Real(1.0));
  }

  s.B2 = s.Bx * s.Bx + s.By * s.By + s.Bz * s.Bz;
  s.Bv = s.Bx * s.vx + s.By * s.vy + s.Bz * s.vz;
  const Real v2 = s.vx * s.vx + s.vy * s.vy + s.vz * s.vz;

  /* Evaluate gas EOS and fast magnetosonic speed including optional CR effective stiffness. */
  if (sp.eos_p.eos_type == 0 && sp.gamma > Real(1.0)) {
    s.p = prim[1];
    const Real inv_rho = Real(1.0) / s.rho;
    s.eint = s.p * inv_rho / (sp.gamma - Real(1.0));
    s.cs = enzo::sqrt(sp.gamma * s.p * inv_rho);
  } else {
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
  }
  s.etot = s.rho * (s.eint + Real(0.5) * v2) + Real(0.5) * s.B2;
  s.pt = s.p + Real(0.5) * s.B2 + (eq.cr_model ? s.Pcr : Real(0.0));
  const Real gp_gas = (sp.eos_p.eos_type > 0) ? (s.rho * s.cs * s.cs) : (sp.gamma * s.p);
  const Real gp = gp_gas + (eq.cr_model ? sp.cr_gamma * s.Pcr : Real(0.0));
  const Real disc = enzo::max(Real(0.0), (gp + s.B2) * (gp + s.B2) - Real(4.0) * gp * s.Bx * s.Bx);
  s.cf = enzo::sqrt((gp + s.B2 + enzo::sqrt(disc)) / (Real(2.0) * s.rho));

  /* Pack volumetric conserved state U and physical flux F; GLM owns F[iBx] and F[iPhi]. */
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
  if (!eq.is_mhd_ct) {
    U[eq.iPhi] = s.Phi;
  }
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

/* Applies the Dedner et al. (2002) GLM 2x2 Riemann flux at hyperbolic cleaning speed `c_h`
   for (Bn, Phi) in code units. `accumulate_bx=true` adds `bx_glm` onto HLL/LLF dissipative Bx
   flux; `false` overwrites it for HLLD. Falls back to centered `bn_star` when `c_h == 0`. */
inline void apply_dedner_glm_flux(Real flux[kMaxRkCoreEq], const Real Ul[kMaxRkCoreEq],
                                  const Real Ur[kMaxRkCoreEq], const RkStageParams &sp,
                                  bool accumulate_bx) noexcept {
  const auto &eq = sp.eq;
  if (eq.is_mhd_ct) {
    flux[eq.iBx] = Real(0.0);
    return;
  }
  const Real bx_glm = Ul[eq.iPhi] + Real(0.5) * (Ur[eq.iPhi] - Ul[eq.iPhi]) -
                      Real(0.5) * sp.c_h * (Ur[eq.iBx] - Ul[eq.iBx]);
  if (accumulate_bx) {
    flux[eq.iBx] += bx_glm;
  } else {
    flux[eq.iBx] = bx_glm;
  }
  const Real bn_star = (sp.c_h > Real(0.0)) ? (Ul[eq.iBx] + Real(0.5) * (Ur[eq.iBx] - Ul[eq.iBx]) -
                                               Real(0.5) / sp.c_h * (Ur[eq.iPhi] - Ul[eq.iPhi]))
                                            : (Real(0.5) * (Ul[eq.iBx] + Ur[eq.iBx]));
  flux[eq.iPhi] = bn_star * (sp.c_h * sp.c_h);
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

/* Computes one Miyoshi & Kusano (2005, JCP 208, 315, eqs. 43-48) HLLD single-star state
   between fast wave `S` and contact `S_M` for shared interface normal field `Bx` and star
   total pressure `pt_s` (code units). Falls back to the outer transverse state at near-zero
   denominators or switch-on/parallel-shock degeneracies. */
inline HLLDStarSide compute_hlld_star_side(const MHDSideState &side, Real S, Real S_M, Real Bx,
                                           Real pt_s, const RkStageParams &sp) noexcept {
  HLLDStarSide st{};
  const Real dS = S - S_M;
  st.rho_s = (enzo::abs(dS) > enzo::real_epsilon) ? (side.rho * (S - side.vx) / dS) : side.rho;
  const Real sam = side.vx - side.cf;
  const Real sap = side.vx + side.cf;
  const Real cs2_p = (sp.eos_p.eos_type > 0) ? (side.rho * side.cs * side.cs) : (sp.gamma * side.p);
  const Real rho_ds = side.rho * (S - side.vx) * dS;
  const Real denom = rho_ds - Bx * Bx;
  const Real denom_scale = enzo::max(enzo::abs(rho_ds), Bx * Bx);
  /* Guard switch-on / parallel-shock degeneracies where rho*(S-vx)*(S-S_M) approaches Bx^2. */
  if ((enzo::abs(denom) <= Real(1.0e2) * enzo::real_epsilon * denom_scale) ||
      ((enzo::abs(S_M - side.vx) <= enzo::real_epsilon) &&
       (enzo::abs(side.By) <= enzo::real_epsilon) && (enzo::abs(side.Bz) <= enzo::real_epsilon) &&
       (Bx * Bx >= cs2_p) &&
       ((enzo::abs(S - sam) <= enzo::real_epsilon) ||
        (enzo::abs(S - sap) <= enzo::real_epsilon)))) {
    st.vy_s = side.vy;
    st.vz_s = side.vz;
    st.By_s = side.By;
    st.Bz_s = side.Bz;
  } else {
    const Real vv_s = (S_M - side.vx) / denom;
    const Real bb_s = (side.rho * (S - side.vx) * (S - side.vx) - Bx * Bx) / denom;
    st.vy_s = side.vy - Bx * side.By * vv_s;
    st.vz_s = side.vz - Bx * side.Bz * vv_s;
    st.By_s = side.By * bb_s;
    st.Bz_s = side.Bz * bb_s;
  }
  st.Bv_s = S_M * Bx + st.vy_s * st.By_s + st.vz_s * st.Bz_s;
  st.etot_s = (enzo::abs(dS) > enzo::real_epsilon)
                  ? (((S - side.vx) * side.etot - side.pt * side.vx + pt_s * S_M +
                      Bx * (side.Bv - st.Bv_s)) /
                     dS)
                  : side.etot;
  return st;
}

/* Packs an HLLD star or double-star state at contact speed `S_M` and normal field `Bx` into
   conserved vector `U` (volumetric `etot`, specific `eint` scaled by `rho`, optional `Phi`
   and `Ecr` slots). Pure-value helper called inside `solve_riemann_mhd`. */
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
  if (!eq.is_mhd_ct) {
    U[eq.iPhi] = Phi;
  }
  if (eq.cr_model) {
    U[eq.iCR] = Ecr;
  }
}

/* ---------- Unified Riemann Interface Solver (Returns 0 = OK, 1 = NaN/Error) ---------- */
inline void compute_hydro_wave_speeds(const HydroSideState &sl, const HydroSideState &sr,
                                      Real el_vol, Real er_vol, const RkStageParams &sp, Real &S_l,
                                      Real &S_r) noexcept {
  if (sp.eos_p.eos_type == 0 && sp.gamma > Real(1.0)) {
    /* Einfeldt (1988) / Batten et al. (1997) Roe-averaged signal speeds:
       positively conservative and exact for isolated shocks/contacts across all Mach numbers. */
    const Real sq_l = enzo::sqrt(sl.rho);
    const Real sq_r = enzo::sqrt(sr.rho);
    const Real inv_sq = Real(1.0) / (sq_l + sq_r);
    const Real v_roe = (sq_l * sl.vx + sq_r * sr.vx) * inv_sq;
    const Real vy_roe = (sq_l * sl.vy + sq_r * sr.vy) * inv_sq;
    const Real vz_roe = (sq_l * sl.vz + sq_r * sr.vz) * inv_sq;
    const Real h_roe = ((el_vol + sl.p) / sq_l + (er_vol + sr.p) / sq_r) * inv_sq;
    const Real ke_roe = Real(0.5) * (v_roe * v_roe + vy_roe * vy_roe + vz_roe * vz_roe);
    const Real cs_roe = enzo::sqrt(enzo::max((sp.gamma - Real(1.0)) * (h_roe - ke_roe), Real(0.0)));
    S_l = enzo::min(sl.lm, v_roe - cs_roe);
    S_r = enzo::max(sr.lp, v_roe + cs_roe);
  } else {
    S_l = enzo::min(sl.lm, sr.lm);
    S_r = enzo::max(sl.lp, sr.lp);
  }
}

/* Solves the 1D swept hydrodynamic Riemann problem for LLF, Einfeldt/Batten HLL, or exact
   Rankine-Hugoniot HLLC (Toro et al. 1994; Batten et al. 1997) in code units. Reads swept
   primitives `priml`/`primr` and writes conserved interface flux `flux[0..neq-1]`. Returns 0
   on success or 1 on non-positive denominator / NaN mass flux to trigger fallback. */
inline int solve_riemann_hydro(const Real priml[kMaxRkCoreEq], const Real primr[kMaxRkCoreEq],
                               Real flux[kMaxRkCoreEq], const RkStageParams &sp,
                               int solver_mode) noexcept {
  const auto &eq = sp.eq;
  Real Ul[kMaxRkCoreEq] = {};
  Real Ur[kMaxRkCoreEq] = {};
  Real Fl[kMaxRkCoreEq] = {};
  Real Fr[kMaxRkCoreEq] = {};
  const HydroSideState sl = build_hydro_side_state(priml, Ul, Fl, sp);
  const HydroSideState sr = build_hydro_side_state(primr, Ur, Fr, sp);

  if (solver_mode == LLF) {
    const Real ap = enzo::max(Real(0.0), enzo::max(sl.lp, sr.lp));
    const Real am = enzo::max(Real(0.0), enzo::max(-sl.lm, -sr.lm));
    const Real a0 = enzo::max(ap, am);
    for (int f = 0; f < eq.neq; ++f) {
      flux[f] = Real(0.5) * (Fl[f] + Fr[f] - a0 * (Ur[f] - Ul[f]));
    }
    return 0;
  }

  Real S_l = Real(0.0);
  Real S_r = Real(0.0);
  compute_hydro_wave_speeds(sl, sr, Ul[eq.iEtot], Ur[eq.iEtot], sp, S_l, S_r);

  /* HLL two-wave flux from Roe/Einfeldt signal speeds; central average if ap + am <= 0. */
  if (solver_mode == HLL) {
    const Real ap = enzo::max(Real(0.0), S_r);
    const Real am = enzo::max(Real(0.0), -S_l);
    const Real denom = ap + am;
    if (denom <= Real(0.0)) {
      for (int f = 0; f < eq.neq; ++f) {
        flux[f] = Real(0.5) * (Fl[f] + Fr[f]);
      }
    } else {
      const Real inv_denom = Real(1.0) / denom;
      const Real ap_am = ap * am;
      for (int f = 0; f < eq.neq; ++f) {
        flux[f] = (ap * Fl[f] + am * Fr[f] - ap_am * (Ur[f] - Ul[f])) * inv_denom;
      }
    }
    return rk_flux_nonfinite(flux[eq.iD], flux[eq.iS1], flux[eq.iEtot]);
  }

  /* Exact Rankine-Hugoniot HLLC (Toro et al. 1994; Batten et al. 1997) */
  if (S_l >= Real(0.0)) {
    for (int f = 0; f < eq.neq; ++f) {
      flux[f] = Fl[f];
    }
    return rk_flux_nonfinite(flux[eq.iD], flux[eq.iS1], flux[eq.iEtot]);
  }
  if (S_r <= Real(0.0)) {
    for (int f = 0; f < eq.neq; ++f) {
      flux[f] = Fr[f];
    }
    return rk_flux_nonfinite(flux[eq.iD], flux[eq.iS1], flux[eq.iEtot]);
  }

  const Real vf_l = sl.vx - S_l;
  const Real vf_r = sr.vx - S_r;
  const Real mom_l = sl.rho * vf_l;
  const Real mom_r = -(sr.rho * vf_r);
  const Real denom_m = mom_l + mom_r;
  if (!(denom_m > Real(0.0))) {
    return 1;
  }
  const Real inv_mom = Real(1.0) / denom_m;
  const Real p_l_term = sl.p + mom_l * sl.vx;
  const Real p_r_term = sr.p - mom_r * sr.vx;
  const Real S_m = (p_l_term - p_r_term) * inv_mom;
  Real p_star = (mom_l * p_r_term + mom_r * p_l_term) * inv_mom;
  if (sp.low_mach_fix != 0) {
    p_star = eval_low_mach_pstar(sp.low_mach_fix, sp.low_mach_ceiling, mom_l, mom_r, inv_mom, sl.p,
                                 sr.p, sl.vx, sl.vy, sl.vz, sr.vx, sr.vy, sr.vz, sl.cs, sr.cs);
  }

  /* Combine F_K + S_K*(U_*K - U_K) analytically using s_l/s_r and s_m without forming U_*. */
  if (S_m >= Real(0.0)) {
    const Real inv_d = Real(1.0) / (S_m - S_l);
    const Real s_l = S_m * inv_d;
    const Real s_m = -S_l * inv_d;
    const Real fd_v = s_l * mom_l;
    flux[eq.iD] = fd_v;
    /* Use p_star directly for LM-HLLC so scaled pressure jump is not cancelled by identity. */
    flux[eq.iS1] = (sp.low_mach_fix != 0) ? (fd_v * S_m + p_star)
                                          : (s_l * (mom_l * sl.vx + sl.p) + s_m * p_star);
    flux[eq.iS2] = s_l * mom_l * sl.vy;
    flux[eq.iS3] = s_l * mom_l * sl.vz;
    flux[eq.iEtot] = s_l * (Ul[eq.iEtot] * vf_l + sl.p * sl.vx) + s_m * p_star * S_m;
    if (eq.dual_energy) {
      flux[eq.iEint] = s_l * mom_l * sl.eint;
    }
  } else {
    const Real inv_d = Real(1.0) / (S_r - S_m);
    const Real s_r = -S_m * inv_d;
    const Real s_m = S_r * inv_d;
    const Real m1_r = sr.rho * vf_r;
    const Real fd_v = s_r * m1_r;
    flux[eq.iD] = fd_v;
    flux[eq.iS1] = (sp.low_mach_fix != 0) ? (fd_v * S_m + p_star)
                                          : (s_r * (m1_r * sr.vx + sr.p) + s_m * p_star);
    flux[eq.iS2] = s_r * m1_r * sr.vy;
    flux[eq.iS3] = s_r * m1_r * sr.vz;
    flux[eq.iEtot] = s_r * (Ur[eq.iEtot] * vf_r + sr.p * sr.vx) + s_m * p_star * S_m;
    if (eq.dual_energy) {
      flux[eq.iEint] = s_r * m1_r * sr.eint;
    }
  }
  return rk_flux_nonfinite(flux[eq.iD], flux[eq.iS1], flux[eq.iEtot]);
}

/* Purpose:
     Solves the 1D swept Dedner MHD Riemann problem (LLF, HLL, or 5-wave HLLD) in code units
     from reconstructed left/right swept primitives `priml`/`primr` into `flux[0..neq-1]`.
     Returns 0 on success or 1 on degenerate denominators / NaN energy or mass flux.

   Governing Physics & References:
     HLLD implements the Miyoshi & Kusano (2005, JCP 208, 315) jump relations across fast
     waves (S_L, S_R), Alfven waves (S_L*, S_R*), and contact (S_M). Following Mignone &
     Tzeferacos (2010, JCP 229, 2117, eq. 19), both outer states use the shared GLM interface
     normal field B_n* so monopole flux jumps vanish across all five MHD waves.

   Algorithm Steps:
     Step 1: Dispatch LLF/HLL on enthalpy-form side states and overlay Dedner GLM flux.
     Step 2: Build HLLD side states with shared B_n* and short-circuit supersonic faces.
     Step 3: Compute S_M, total star pressure pt_s, and single-star (U_*) fluxes.
     Step 4: Compute rotational double-star (U_**) state and assemble inner-wave fluxes.

   Residency & Invariants:
     Pure-value, zero-allocation GPU-safe kernel inside `ENZO_BEGIN_DECLARE_TARGET`. Original
     outer Bx values are preserved in Ul/Ur so `apply_dedner_glm_flux` sees the true jump. */
inline int solve_riemann_mhd(const Real priml[kMaxRkCoreEq], const Real primr[kMaxRkCoreEq],
                             Real flux[kMaxRkCoreEq], const RkStageParams &sp,
                             int solver_mode) noexcept {
  const auto &eq = sp.eq;
  Real Ul[kMaxRkCoreEq] = {};
  Real Ur[kMaxRkCoreEq] = {};
  Real Fl[kMaxRkCoreEq] = {};
  Real Fr[kMaxRkCoreEq] = {};

  /* Step 1: LLF/HLL enthalpy-form path; Phi slot is filled by apply_dedner_glm_flux. */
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
      /* Two-wave HLL average; central flux guard prevents division by zero. */
      const Real denom = ap + am;
      if (denom <= Real(0.0)) {
        for (int f = 0; f < eq.neq; ++f) {
          if (f == eq.iPhi) {
            continue;
          }
          flux[f] = Real(0.5) * (Fl[f] + Fr[f]);
        }
      } else {
        const Real inv_denom = Real(1.0) / denom;
        const Real ap_am = ap * am;
        for (int f = 0; f < eq.neq; ++f) {
          if (f == eq.iPhi) {
            continue;
          }
          flux[f] = (ap * Fl[f] + am * Fr[f] - ap_am * (Ur[f] - Ul[f])) * inv_denom;
        }
      }
    }
    apply_dedner_glm_flux(flux, Ul, Ur, sp, /*accumulate_bx=*/true);
    return rk_flux_nonfinite(flux[eq.iD], flux[eq.iS1], flux[eq.iEtot]);
  }

  /* Step 2: HLLD (Miyoshi & Kusano 2005) with Dedner GLM consistent interface B_n*
     (Mignone & Tzeferacos 2010, JCP 229, 2117, eq. 19): both left and right states
     share the GLM Riemann normal field B_n* so Rankine-Hugoniot jumps hold across
     all 5 HLLD waves without monopole flux mismatch. */
  const Real bx_l_orig = priml[5];
  const Real bx_r_orig = primr[5];
  const Real phi_l_orig = eq.is_mhd_ct ? Real(0.0) : priml[8];
  const Real phi_r_orig = eq.is_mhd_ct ? Real(0.0) : primr[8];
  const Real Bx = eq.is_mhd_ct
                      ? bx_l_orig
                      : ((sp.c_h > Real(0.0)) ? (Real(0.5) * (bx_l_orig + bx_r_orig) -
                                                 Real(0.5) / sp.c_h * (phi_r_orig - phi_l_orig))
                                              : (Real(0.5) * (bx_l_orig + bx_r_orig)));
  Real pl_glm[kMaxRkCoreEq] = {};
  Real pr_glm[kMaxRkCoreEq] = {};
  for (int f = 0; f < eq.nprim_core; ++f) {
    pl_glm[f] = priml[f];
    pr_glm[f] = primr[f];
  }
  pl_glm[5] = Bx;
  pr_glm[5] = Bx;
  const MHDSideState sl = build_mhd_side_state_total_pressure(pl_glm, Ul, Fl, sp);
  const MHDSideState sr = build_mhd_side_state_total_pressure(pr_glm, Ur, Fr, sp);
  /* Preserve original left/right Bx in Ul/Ur for apply_dedner_glm_flux. */
  Ul[eq.iBx] = bx_l_orig;
  Ur[eq.iBx] = bx_r_orig;
  const Real S_l = enzo::min(sl.vx, sr.vx) - enzo::max(sl.cf, sr.cf);
  const Real S_r = enzo::max(sl.vx, sr.vx) + enzo::max(sl.cf, sr.cf);

  if (S_l > Real(0.0)) {
    for (int f = 0; f < eq.neq; ++f) {
      if (f != eq.iPhi) {
        flux[f] = Fl[f];
      }
    }
    apply_dedner_glm_flux(flux, Ul, Ur, sp, /*accumulate_bx=*/false);
    return rk_flux_nonfinite(flux[eq.iD], flux[eq.iS1], flux[eq.iEtot]);
  }
  if (S_r < Real(0.0)) {
    for (int f = 0; f < eq.neq; ++f) {
      if (f != eq.iPhi) {
        flux[f] = Fr[f];
      }
    }
    apply_dedner_glm_flux(flux, Ul, Ur, sp, /*accumulate_bx=*/false);
    return rk_flux_nonfinite(flux[eq.iD], flux[eq.iS1], flux[eq.iEtot]);
  }

  /* Step 3: Contact speed S_M, star total pressure pt_s, and single-star U_* states. */
  const Real denom_sm = (S_r - sr.vx) * sr.rho - (S_l - sl.vx) * sl.rho;
  if (!(denom_sm > Real(0.0))) {
    return 1;
  }
  const Real inv_sm = Real(1.0) / denom_sm;
  const Real S_M =
      ((S_r - sr.vx) * sr.rho * sr.vx - (S_l - sl.vx) * sl.rho * sl.vx - sr.pt + sl.pt) * inv_sm;
  Real pt_s = ((S_r - sr.vx) * sr.rho * sl.pt - (S_l - sl.vx) * sl.rho * sr.pt +
               sl.rho * sr.rho * (S_r - sr.vx) * (S_l - sl.vx) * (sr.vx - sl.vx)) *
              inv_sm;
  if (sp.low_mach_fix != 0) {
    const Real z_l = (sl.vx - S_l) * sl.rho;
    const Real z_r = (S_r - sr.vx) * sr.rho;
    pt_s = eval_low_mach_pstar(sp.low_mach_fix, sp.low_mach_ceiling, z_l, z_r, inv_sm, sl.pt, sr.pt,
                               sl.vx, sl.vy, sl.vz, sr.vx, sr.vy, sr.vz, sl.cf, sr.cf);
  }

  const HLLDStarSide ls = compute_hlld_star_side(sl, S_l, S_M, Bx, pt_s, sp);
  const HLLDStarSide rs = compute_hlld_star_side(sr, S_r, S_M, Bx, pt_s, sp);
  if (!(ls.rho_s > Real(0.0) && rs.rho_s > Real(0.0))) {
    return 1;
  }
  const Real sqrt_rho_ls = enzo::sqrt(ls.rho_s);
  const Real sqrt_rho_rs = enzo::sqrt(rs.rho_s);
  const Real S_ls = S_M - enzo::abs(Bx) / sqrt_rho_ls;
  const Real S_rs = S_M + enzo::abs(Bx) / sqrt_rho_rs;

  /* Single-star regions (S_L <= 0 <= S_L* or S_R* <= 0 <= S_R); passive CR scales by dS. */
  Real Us[kMaxRkCoreEq] = {};
  if ((S_l <= Real(0.0) && S_ls >= Real(0.0)) || (S_rs <= Real(0.0) && S_r >= Real(0.0))) {
    const bool is_left = (S_l <= Real(0.0) && S_ls >= Real(0.0));
    const MHDSideState &side = is_left ? sl : sr;
    const HLLDStarSide &st = is_left ? ls : rs;
    const Real S = is_left ? S_l : S_r;
    const Real *U_side = is_left ? Ul : Ur;
    const Real *F_side = is_left ? Fl : Fr;
    const Real dS_cr = S - S_M;
    const Real Ecr_s =
        eq.cr_model ? ((enzo::abs(dS_cr) > enzo::real_epsilon) ? (side.Ecr * (S - side.vx) / dS_cr)
                                                               : side.Ecr)
                    : Real(0.0);
    fill_hlld_conserved(Us, st.rho_s, S_M, st.vy_s, st.vz_s, st.etot_s, side.eint, Bx, st.By_s,
                        st.Bz_s, side.Phi, Ecr_s, eq);
    for (int f = 0; f < eq.neq; ++f) {
      if (f != eq.iPhi) {
        flux[f] = F_side[f] + S * (Us[f] - U_side[f]);
      }
    }
    if (sp.low_mach_fix != 0) {
      flux[eq.iS1] = flux[eq.iD] * S_M + pt_s - Bx * Bx;
    }
    apply_dedner_glm_flux(flux, Ul, Ur, sp, /*accumulate_bx=*/false);
    return rk_flux_nonfinite(flux[eq.iD], flux[eq.iS1], flux[eq.iEtot]);
  }

  /* Step 4: Rotational double-star U_** jump across S_L* / S_R* weighted by sqrt(rho_*). */
  const Real rho_savg = sqrt_rho_ls + sqrt_rho_rs;
  if (!(rho_savg > Real(0.0))) {
    return 1;
  }
  const Real sgn_bx = static_cast<Real>(enzo::sign(Bx));
  const Real vy_ss =
      (sqrt_rho_ls * ls.vy_s + sqrt_rho_rs * rs.vy_s + (rs.By_s - ls.By_s) * sgn_bx) / rho_savg;
  const Real vz_ss =
      (sqrt_rho_ls * ls.vz_s + sqrt_rho_rs * rs.vz_s + (rs.Bz_s - ls.Bz_s) * sgn_bx) / rho_savg;
  const Real By_ss = (sqrt_rho_ls * rs.By_s + sqrt_rho_rs * ls.By_s +
                      (sqrt_rho_ls * sqrt_rho_rs) * (rs.vy_s - ls.vy_s) * sgn_bx) /
                     rho_savg;
  const Real Bz_ss = (sqrt_rho_ls * rs.Bz_s + sqrt_rho_rs * ls.Bz_s +
                      (sqrt_rho_ls * sqrt_rho_rs) * (rs.vz_s - ls.vz_s) * sgn_bx) /
                     rho_savg;
  const Real Bv_ss = S_M * Bx + vy_ss * By_ss + vz_ss * Bz_ss;

  /* Inner double-star flux F_K + S_* U_** - (S_* - S) U_* - S U_K; sign follows sgn(Bx). */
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
    const Real dS_cr = S - S_M;
    const Real Ecr_s =
        eq.cr_model ? ((enzo::abs(dS_cr) > enzo::real_epsilon) ? (side.Ecr * (S - side.vx) / dS_cr)
                                                               : side.Ecr)
                    : Real(0.0);
    fill_hlld_conserved(Us, st.rho_s, S_M, st.vy_s, st.vz_s, st.etot_s, side.eint, Bx, st.By_s,
                        st.Bz_s, side.Phi, Ecr_s, eq);
    fill_hlld_conserved(Uss, st.rho_s, S_M, vy_ss, vz_ss, etot_ss, side.eint, Bx, By_ss, Bz_ss,
                        side.Phi, Ecr_s, eq);
    for (int f = 0; f < eq.neq; ++f) {
      if (f != eq.iPhi) {
        flux[f] = F_side[f] + S_star * Uss[f] - (S_star - S) * Us[f] - S * U_side[f];
      }
    }
    if (sp.low_mach_fix != 0) {
      flux[eq.iS1] = flux[eq.iD] * S_M + pt_s - Bx * Bx;
    }
    apply_dedner_glm_flux(flux, Ul, Ur, sp, /*accumulate_bx=*/false);
    return rk_flux_nonfinite(flux[eq.iD], flux[eq.iS1], flux[eq.iEtot]);
  }
  return 1;
}

/* ---------- Two-Inertia Adaptive Boris MHD Riemann Solvers (He 2026) ---------- */
struct BorisHLLDStarSide {
  Real rho_s = Real(0.0);
  Real vy_s = Real(0.0);
  Real vz_s = Real(0.0);
  Real By_s = Real(0.0);
  Real Bz_s = Real(0.0);
  Real Bv_s = Real(0.0);
  Real eb_s = Real(0.0);
  Real v2_s = Real(0.0);
};

/* Packs an auxiliary time-weighted Boris state Q = (rho, (rho+rho_A)*u, e_B, B) into `Q`. */
inline void fill_hlld_conserved_boris(Real Q[kMaxRkCoreEq], Real rho, Real rho_a, Real S_M, Real vy,
                                      Real vz, Real eb, Real eint, Real Bx, Real By, Real Bz,
                                      Real Phi, Real Ecr, const RkEqLayout &eq) noexcept {
  const Real rho_eff = rho + rho_a;
  Q[eq.iD] = rho;
  Q[eq.iS1] = rho_eff * S_M;
  Q[eq.iS2] = rho_eff * vy;
  Q[eq.iS3] = rho_eff * vz;
  Q[eq.iEtot] = eb;
  if (eq.dual_energy) {
    Q[eq.iEint] = rho * eint;
  }
  Q[eq.iBx] = Bx;
  Q[eq.iBy] = By;
  Q[eq.iBz] = Bz;
  if (!eq.is_mhd_ct) {
    Q[eq.iPhi] = Phi;
  }
  if (eq.cr_model) {
    Q[eq.iCR] = Ecr;
  }
}

/* Computes one single-star state of the two-inertia HLLD Riemann solver (He 2026, Eq. 69). */
inline BorisHLLDStarSide compute_hlld_star_side_boris(const MHDSideState &side, Real rho_a,
                                                      Real eb_side, Real C_alpha, Real S, Real S_M,
                                                      Real Bx, Real pt_s,
                                                      const RkStageParams &sp) noexcept {
  BorisHLLDStarSide st{};
  const Real dS = S - S_M;
  st.rho_s = (enzo::abs(dS) > enzo::real_epsilon) ? (side.rho * (S - side.vx) / dS) : side.rho;
  const Real cs2_p = (sp.eos_p.eos_type > 0) ? (side.rho * side.cs * side.cs) : (sp.gamma * side.p);
  const Real c_ds = C_alpha * dS;
  const Real denom = c_ds - Bx * Bx;
  const Real denom_scale = enzo::max(enzo::abs(c_ds), Bx * Bx);
  const Real mu_a = Real(1.0) + rho_a / side.rho;
  Real lam_m = Real(0.0), lam_p = Real(0.0);
  boris::fast_roots(mu_a, side.vx, side.cf, lam_m, lam_p);
  if ((enzo::abs(denom) <= Real(1.0e2) * enzo::real_epsilon * denom_scale) ||
      ((enzo::abs(S_M - side.vx) <= enzo::real_epsilon) &&
       (enzo::abs(side.By) <= enzo::real_epsilon) && (enzo::abs(side.Bz) <= enzo::real_epsilon) &&
       (Bx * Bx >= cs2_p) &&
       ((enzo::abs(S - lam_m) <= enzo::real_epsilon) ||
        (enzo::abs(S - lam_p) <= enzo::real_epsilon)))) {
    st.vy_s = side.vy;
    st.vz_s = side.vz;
    st.By_s = side.By;
    st.Bz_s = side.Bz;
  } else {
    const Real vv_s = Bx * (S_M - side.vx) / denom;
    const Real bb_s = (C_alpha * (S - side.vx) - Bx * Bx) / denom;
    st.vy_s = side.vy - vv_s * side.By;
    st.vz_s = side.vz - vv_s * side.Bz;
    st.By_s = side.By * bb_s;
    st.Bz_s = side.Bz * bb_s;
  }
  st.Bv_s = S_M * Bx + st.vy_s * st.By_s + st.vz_s * st.Bz_s;
  st.v2_s = S_M * S_M + st.vy_s * st.vy_s + st.vz_s * st.vz_s;
  st.eb_s = (enzo::abs(dS) > enzo::real_epsilon)
                ? ((S * eb_side - side.vx * (side.etot + side.pt) + pt_s * S_M +
                    Bx * (side.Bv - st.Bv_s) - Real(0.5) * rho_a * S_M * st.v2_s) /
                   dS)
                : eb_side;
  return st;
}

/* Evaluates the two-inertia HLL / LLF flux (He 2026, Eqs. 45-47). Exact on uniform states
   even across discontinuous inertia jumps (rho_a_l != rho_a_r). */
inline int solve_riemann_mhd_boris_hll(const MHDSideState &sl, const MHDSideState &sr,
                                       const Real Ul[kMaxRkCoreEq], const Real Ur[kMaxRkCoreEq],
                                       const Real Fl[kMaxRkCoreEq], const Real Fr[kMaxRkCoreEq],
                                       Real rho_a_l, Real rho_a_r, Real S_l, Real S_r,
                                       Real flux[kMaxRkCoreEq], const RkStageParams &sp) noexcept {
  const auto &eq = sp.eq;
  if (S_l >= Real(0.0)) {
    for (int f = 0; f < eq.neq; ++f) {
      if (f != eq.iPhi) {
        flux[f] = Fl[f];
      }
    }
    apply_dedner_glm_flux(flux, Ul, Ur, sp, /*accumulate_bx=*/true);
    return rk_flux_nonfinite(flux[eq.iD], flux[eq.iS1], flux[eq.iEtot]);
  }
  if (S_r <= Real(0.0)) {
    for (int f = 0; f < eq.neq; ++f) {
      if (f != eq.iPhi) {
        flux[f] = Fr[f];
      }
    }
    apply_dedner_glm_flux(flux, Ul, Ur, sp, /*accumulate_bx=*/true);
    return rk_flux_nonfinite(flux[eq.iD], flux[eq.iS1], flux[eq.iEtot]);
  }
  const Real v2_l = sl.vx * sl.vx + sl.vy * sl.vy + sl.vz * sl.vz;
  const Real v2_r = sr.vx * sr.vx + sr.vy * sr.vy + sr.vz * sr.vz;
  Real Ql[kMaxRkCoreEq] = {};
  Real Qr[kMaxRkCoreEq] = {};
  for (int f = 0; f < eq.neq; ++f) {
    Ql[f] = Ul[f];
    Qr[f] = Ur[f];
  }
  Ql[eq.iS1] = (sl.rho + rho_a_l) * sl.vx;
  Ql[eq.iS2] = (sl.rho + rho_a_l) * sl.vy;
  Ql[eq.iS3] = (sl.rho + rho_a_l) * sl.vz;
  Ql[eq.iEtot] = sl.etot + Real(0.5) * rho_a_l * v2_l;
  Qr[eq.iS1] = (sr.rho + rho_a_r) * sr.vx;
  Qr[eq.iS2] = (sr.rho + rho_a_r) * sr.vy;
  Qr[eq.iS3] = (sr.rho + rho_a_r) * sr.vz;
  Qr[eq.iEtot] = sr.etot + Real(0.5) * rho_a_r * v2_r;

  const Real dS = S_r - S_l;
  if (!(dS > Real(0.0))) {
    for (int f = 0; f < eq.neq; ++f) {
      if (f != eq.iPhi) {
        flux[f] = Real(0.5) * (Fl[f] + Fr[f]);
      }
    }
    apply_dedner_glm_flux(flux, Ul, Ur, sp, /*accumulate_bx=*/true);
    return rk_flux_nonfinite(flux[eq.iD], flux[eq.iS1], flux[eq.iEtot]);
  }
  Real R[kMaxRkCoreEq] = {};
  for (int f = 0; f < eq.neq; ++f) {
    if (f != eq.iPhi) {
      R[f] = S_r * Qr[f] - S_l * Ql[f] - (Fr[f] - Fl[f]);
    }
  }
  const Real I_A = S_r * rho_a_r - S_l * rho_a_l;
  const Real rho_s = R[eq.iD] / dS;
  const Real denom_m = dS * rho_s + I_A;
  if (!enzo::is_finite_bits(denom_m) || !(denom_m > Real(0.0))) {
    return 1;
  }
  const Real vx_s = R[eq.iS1] / denom_m;
  const Real vy_s = R[eq.iS2] / denom_m;
  const Real vz_s = R[eq.iS3] / denom_m;
  const Real v2_s = vx_s * vx_s + vy_s * vy_s + vz_s * vz_s;
  const Real e_s = (R[eq.iEtot] - Real(0.5) * I_A * v2_s) / dS;

  Real QsL[kMaxRkCoreEq] = {};
  for (int f = 0; f < eq.neq; ++f) {
    if (f != eq.iPhi) {
      QsL[f] = R[f] / dS;
    }
  }
  QsL[eq.iD] = rho_s;
  QsL[eq.iS1] = (rho_s + rho_a_l) * vx_s;
  QsL[eq.iS2] = (rho_s + rho_a_l) * vy_s;
  QsL[eq.iS3] = (rho_s + rho_a_l) * vz_s;
  QsL[eq.iEtot] = e_s + Real(0.5) * rho_a_l * v2_s;
  for (int f = 0; f < eq.neq; ++f) {
    if (f != eq.iPhi) {
      flux[f] = Fl[f] + S_l * (QsL[f] - Ql[f]);
    }
  }
  apply_dedner_glm_flux(flux, Ul, Ur, sp, /*accumulate_bx=*/true);
  return rk_flux_nonfinite(flux[eq.iD], flux[eq.iS1], flux[eq.iEtot]);
}

/* Two-inertia adaptive Boris MHD Riemann solver (He 2026, Appendix C.2 & E.5).
   Fast path: delegates verbatim to ideal solve_riemann_mhd whenever rho_a_l == 0 && rho_a_r == 0
   for bitwise identical ideal-MHD behavior. */
inline int solve_riemann_mhd_boris(const Real priml[kMaxRkCoreEq], const Real primr[kMaxRkCoreEq],
                                   Real rho_a_l, Real rho_a_r, Real flux[kMaxRkCoreEq],
                                   const RkStageParams &sp, int solver_mode) noexcept {
  if (!(rho_a_l > Real(0.0)) && !(rho_a_r > Real(0.0))) {
    return solve_riemann_mhd(priml, primr, flux, sp, solver_mode);
  }
  const auto &eq = sp.eq;
  const Real ra_l = (rho_a_l > Real(0.0)) ? rho_a_l : Real(0.0);
  const Real ra_r = (rho_a_r > Real(0.0)) ? rho_a_r : Real(0.0);
  Real Ul[kMaxRkCoreEq] = {};
  Real Ur[kMaxRkCoreEq] = {};
  Real Fl[kMaxRkCoreEq] = {};
  Real Fr[kMaxRkCoreEq] = {};

  if (solver_mode == LLF || solver_mode == HLL) {
    const MHDSideState sl = build_mhd_side_state_total_pressure(priml, Ul, Fl, sp);
    const MHDSideState sr = build_mhd_side_state_total_pressure(primr, Ur, Fr, sp);
    const Real mu_l = Real(1.0) + ra_l / sl.rho;
    const Real mu_r = Real(1.0) + ra_r / sr.rho;
    Real lm_l = Real(0.0), lp_l = Real(0.0), lm_r = Real(0.0), lp_r = Real(0.0);
    boris::fast_roots(mu_l, sl.vx, sl.cf, lm_l, lp_l);
    boris::fast_roots(mu_r, sr.vx, sr.cf, lm_r, lp_r);
    Real S_l = enzo::min(Real(0.0), enzo::min(lm_l, lm_r));
    Real S_r = enzo::max(Real(0.0), enzo::max(lp_l, lp_r));
    if (solver_mode == LLF) {
      const Real a0 = enzo::max(-S_l, S_r);
      S_l = -a0;
      S_r = a0;
    }
    return solve_riemann_mhd_boris_hll(sl, sr, Ul, Ur, Fl, Fr, ra_l, ra_r, S_l, S_r, flux, sp);
  }

  /* Two-inertia HLLD with GLM-consistent interface B_n* (or staggered face B_n under CT). */
  const Real bx_l_orig = priml[5];
  const Real bx_r_orig = primr[5];
  const Real phi_l_orig = eq.is_mhd_ct ? Real(0.0) : priml[8];
  const Real phi_r_orig = eq.is_mhd_ct ? Real(0.0) : primr[8];
  const Real Bx = eq.is_mhd_ct
                      ? bx_l_orig
                      : ((sp.c_h > Real(0.0)) ? (Real(0.5) * (bx_l_orig + bx_r_orig) -
                                                 Real(0.5) / sp.c_h * (phi_r_orig - phi_l_orig))
                                              : (Real(0.5) * (bx_l_orig + bx_r_orig)));
  Real pl_glm[kMaxRkCoreEq] = {};
  Real pr_glm[kMaxRkCoreEq] = {};
  for (int f = 0; f < eq.nprim_core; ++f) {
    pl_glm[f] = priml[f];
    pr_glm[f] = primr[f];
  }
  pl_glm[5] = Bx;
  pr_glm[5] = Bx;
  const MHDSideState sl = build_mhd_side_state_total_pressure(pl_glm, Ul, Fl, sp);
  const MHDSideState sr = build_mhd_side_state_total_pressure(pr_glm, Ur, Fr, sp);
  Ul[eq.iBx] = bx_l_orig;
  Ur[eq.iBx] = bx_r_orig;

  const Real mu_l = Real(1.0) + ra_l / sl.rho;
  const Real mu_r = Real(1.0) + ra_r / sr.rho;
  Real lm_l = Real(0.0), lp_l = Real(0.0), lm_r = Real(0.0), lp_r = Real(0.0);
  boris::fast_roots(mu_l, sl.vx, sl.cf, lm_l, lp_l);
  boris::fast_roots(mu_r, sr.vx, sr.cf, lm_r, lp_r);
  const Real S_l = enzo::min(Real(0.0), enzo::min(lm_l, lm_r));
  const Real S_r = enzo::max(Real(0.0), enzo::max(lp_l, lp_r));

  if (S_l >= Real(0.0)) {
    for (int f = 0; f < eq.neq; ++f) {
      if (f != eq.iPhi) {
        flux[f] = Fl[f];
      }
    }
    apply_dedner_glm_flux(flux, Ul, Ur, sp, /*accumulate_bx=*/false);
    return rk_flux_nonfinite(flux[eq.iD], flux[eq.iS1], flux[eq.iEtot]);
  }
  if (S_r <= Real(0.0)) {
    for (int f = 0; f < eq.neq; ++f) {
      if (f != eq.iPhi) {
        flux[f] = Fr[f];
      }
    }
    apply_dedner_glm_flux(flux, Ul, Ur, sp, /*accumulate_bx=*/false);
    return rk_flux_nonfinite(flux[eq.iD], flux[eq.iS1], flux[eq.iEtot]);
  }

  /* Outer impedance C_alpha, contact speed S_M, and star total pressure p_T* (Eqs. 41, 67-68). */
  const Real C_l = sl.rho * (S_l - sl.vx) + ra_l * S_l;
  const Real C_r = sr.rho * (S_r - sr.vx) + ra_r * S_r;
  const Real dC = C_r - C_l;
  if (!(dC > Real(0.0))) {
    return solve_riemann_mhd_boris_hll(sl, sr, Ul, Ur, Fl, Fr, ra_l, ra_r, S_l, S_r, flux, sp);
  }
  const Real inv_dC = Real(1.0) / dC;
  const Real S_M = (C_r * sr.vx - C_l * sl.vx - sr.pt + sl.pt) * inv_dC;
  Real pt_s = (C_r * sl.pt - C_l * sr.pt + C_l * C_r * (sr.vx - sl.vx)) * inv_dC;
  if (sp.low_mach_fix != 0) {
    pt_s = eval_low_mach_pstar(sp.low_mach_fix, sp.low_mach_ceiling, -C_l, C_r, inv_dC, sl.pt,
                               sr.pt, sl.vx, sl.vy, sl.vz, sr.vx, sr.vy, sr.vz, sl.cf, sr.cf);
  }

  const Real v2_l = sl.vx * sl.vx + sl.vy * sl.vy + sl.vz * sl.vz;
  const Real v2_r = sr.vx * sr.vx + sr.vy * sr.vy + sr.vz * sr.vz;
  const Real eb_l = sl.etot + Real(0.5) * ra_l * v2_l;
  const Real eb_r = sr.etot + Real(0.5) * ra_r * v2_r;
  const BorisHLLDStarSide ls =
      compute_hlld_star_side_boris(sl, ra_l, eb_l, C_l, S_l, S_M, Bx, pt_s, sp);
  const BorisHLLDStarSide rs =
      compute_hlld_star_side_boris(sr, ra_r, eb_r, C_r, S_r, S_M, Bx, pt_s, sp);
  if (!(ls.rho_s > Real(0.0) && rs.rho_s > Real(0.0))) {
    return solve_riemann_mhd_boris_hll(sl, sr, Ul, Ur, Fl, Fr, ra_l, ra_r, S_l, S_r, flux, sp);
  }

  /* Inner Alfvén speeds S_L*, S_R* from Eq. (42) using cancellation-free quadratic roots. */
  const Real A_l = ls.rho_s + ra_l;
  const Real B_l = ra_l * S_M;
  const Real disc_l = enzo::sqrt(B_l * B_l + Real(4.0) * A_l * Bx * Bx);
  const Real delta_l = (B_l <= Real(0.0) && (disc_l - B_l) > Real(0.0))
                           ? (-(Real(2.0) * Bx * Bx) / (disc_l - B_l))
                           : ((-B_l - disc_l) / (Real(2.0) * A_l));
  const Real S_ls = enzo::max(S_l, enzo::min(S_M, S_M + delta_l));

  const Real A_r = rs.rho_s + ra_r;
  const Real B_r = ra_r * S_M;
  const Real disc_r = enzo::sqrt(B_r * B_r + Real(4.0) * A_r * Bx * Bx);
  const Real delta_r = (B_r >= Real(0.0) && (disc_r + B_r) > Real(0.0))
                           ? ((Real(2.0) * Bx * Bx) / (disc_r + B_r))
                           : ((-B_r + disc_r) / (Real(2.0) * A_r));
  const Real S_rs = enzo::min(S_r, enzo::max(S_M, S_M + delta_r));

  if (!(S_M >= S_ls && S_M <= S_rs)) {
    return solve_riemann_mhd_boris_hll(sl, sr, Ul, Ur, Fl, Fr, ra_l, ra_r, S_l, S_r, flux, sp);
  }

  Real Ql[kMaxRkCoreEq] = {};
  Real Qr[kMaxRkCoreEq] = {};
  fill_hlld_conserved_boris(Ql, sl.rho, ra_l, sl.vx, sl.vy, sl.vz, eb_l, sl.eint, bx_l_orig, sl.By,
                            sl.Bz, sl.Phi, sl.Ecr, eq);
  fill_hlld_conserved_boris(Qr, sr.rho, ra_r, sr.vx, sr.vy, sr.vz, eb_r, sr.eint, bx_r_orig, sr.By,
                            sr.Bz, sr.Phi, sr.Ecr, eq);

  /* Single-star regions (S_L < 0 <= S_L* or S_R* < 0 <= S_R). */
  Real Qs[kMaxRkCoreEq] = {};
  if ((S_l < Real(0.0) && S_ls >= Real(0.0)) || (S_rs < Real(0.0) && S_r >= Real(0.0))) {
    const bool is_left = (S_l < Real(0.0) && S_ls >= Real(0.0));
    const MHDSideState &side = is_left ? sl : sr;
    const BorisHLLDStarSide &st = is_left ? ls : rs;
    const Real ra = is_left ? ra_l : ra_r;
    const Real S = is_left ? S_l : S_r;
    const Real *Q_side = is_left ? Ql : Qr;
    const Real *F_side = is_left ? Fl : Fr;
    const Real dS_cr = S - S_M;
    const Real Ecr_s =
        eq.cr_model ? ((enzo::abs(dS_cr) > enzo::real_epsilon) ? (side.Ecr * (S - side.vx) / dS_cr)
                                                               : side.Ecr)
                    : Real(0.0);
    fill_hlld_conserved_boris(Qs, st.rho_s, ra, S_M, st.vy_s, st.vz_s, st.eb_s, side.eint, Bx,
                              st.By_s, st.Bz_s, side.Phi, Ecr_s, eq);
    for (int f = 0; f < eq.neq; ++f) {
      if (f != eq.iPhi) {
        flux[f] = F_side[f] + S * (Qs[f] - Q_side[f]);
      }
    }
    if (sp.low_mach_fix != 0) {
      flux[eq.iS1] = flux[eq.iD] * S_M + pt_s - Bx * Bx;
    }
    apply_dedner_glm_flux(flux, Ul, Ur, sp, /*accumulate_bx=*/false);
    return rk_flux_nonfinite(flux[eq.iD], flux[eq.iS1], flux[eq.iEtot]);
  }

  /* Double-star regions (S_L* < 0 <= S_M or S_M < 0 <= S_R*). */
  const Real K_l = ls.rho_s * (S_ls - S_M) + ra_l * S_ls;
  const Real K_r = rs.rho_s * (S_rs - S_M) + ra_r * S_rs;
  const Real dK = K_r - K_l;
  const Real dS_l = S_ls - S_M;
  const Real dS_r = S_rs - S_M;
  const bool have_ss = (enzo::abs(Bx) > enzo::real_epsilon) && (dK > Real(0.0)) &&
                       (enzo::abs(dS_l) > enzo::real_epsilon) &&
                       (enzo::abs(dS_r) > enzo::real_epsilon);
  const bool is_left = (S_ls < Real(0.0) && S_M >= Real(0.0));
  const MHDSideState &side = is_left ? sl : sr;
  const BorisHLLDStarSide &st = is_left ? ls : rs;
  const Real ra = is_left ? ra_l : ra_r;
  const Real S = is_left ? S_l : S_r;
  const Real S_star = is_left ? S_ls : S_rs;
  const Real dS_star = is_left ? dS_l : dS_r;
  const Real *Q_side = is_left ? Ql : Qr;
  const Real *F_side = is_left ? Fl : Fr;
  const Real dS_cr = S - S_M;
  const Real Ecr_s =
      eq.cr_model ? ((enzo::abs(dS_cr) > enzo::real_epsilon) ? (side.Ecr * (S - side.vx) / dS_cr)
                                                             : side.Ecr)
                  : Real(0.0);
  fill_hlld_conserved_boris(Qs, st.rho_s, ra, S_M, st.vy_s, st.vz_s, st.eb_s, side.eint, Bx,
                            st.By_s, st.Bz_s, side.Phi, Ecr_s, eq);
  if (!have_ss) {
    for (int f = 0; f < eq.neq; ++f) {
      if (f != eq.iPhi) {
        flux[f] = F_side[f] + S * (Qs[f] - Q_side[f]);
      }
    }
    if (sp.low_mach_fix != 0) {
      flux[eq.iS1] = flux[eq.iD] * S_M + pt_s - Bx * Bx;
    }
    apply_dedner_glm_flux(flux, Ul, Ur, sp, /*accumulate_bx=*/false);
    return rk_flux_nonfinite(flux[eq.iD], flux[eq.iS1], flux[eq.iEtot]);
  }
  const Real inv_dK = Real(1.0) / dK;
  const Real vy_ss = (K_r * rs.vy_s - K_l * ls.vy_s + Bx * (rs.By_s - ls.By_s)) * inv_dK;
  const Real vz_ss = (K_r * rs.vz_s - K_l * ls.vz_s + Bx * (rs.Bz_s - ls.Bz_s)) * inv_dK;
  const Real k_over_b_l = K_l / Bx;
  const Real k_over_b_r = K_r / Bx;
  const Real By_ss = Real(0.5) * ((ls.By_s - k_over_b_l * (vy_ss - ls.vy_s)) +
                                  (rs.By_s - k_over_b_r * (vy_ss - rs.vy_s)));
  const Real Bz_ss = Real(0.5) * ((ls.Bz_s - k_over_b_l * (vz_ss - ls.vz_s)) +
                                  (rs.Bz_s - k_over_b_r * (vz_ss - rs.vz_s)));
  const Real v2_ss = S_M * S_M + vy_ss * vy_ss + vz_ss * vz_ss;
  const Real vt_dot_bt_ss = vy_ss * By_ss + vz_ss * Bz_ss;
  const Real vt_dot_bt_s = st.vy_s * st.By_s + st.vz_s * st.Bz_s;
  const Real eb_ss =
      st.eb_s -
      (Real(0.5) * ra * S_M * (v2_ss - st.v2_s) + Bx * (vt_dot_bt_ss - vt_dot_bt_s)) / dS_star;
  Real Qss[kMaxRkCoreEq] = {};
  fill_hlld_conserved_boris(Qss, st.rho_s, ra, S_M, vy_ss, vz_ss, eb_ss, side.eint, Bx, By_ss,
                            Bz_ss, side.Phi, Ecr_s, eq);
  for (int f = 0; f < eq.neq; ++f) {
    if (f != eq.iPhi) {
      flux[f] = F_side[f] + S * (Qs[f] - Q_side[f]) + S_star * (Qss[f] - Qs[f]);
    }
  }
  if (sp.low_mach_fix != 0) {
    flux[eq.iS1] = flux[eq.iD] * S_M + pt_s - Bx * Bx;
  }
  apply_dedner_glm_flux(flux, Ul, Ur, sp, /*accumulate_bx=*/false);
  return rk_flux_nonfinite(flux[eq.iD], flux[eq.iS1], flux[eq.iEtot]);
}

/* Evaluates the frozen per-cell adaptive Boris inertia rho_A >= 0 from a single cell's
   own physical state (called for BOTH active and ghost cells at stage 0, zero MPI comms). */
inline Real boris_compute_grid_rho_a_cell(const RkGridDesc &gd, std::size_t cell,
                                          const RkStageParams &sp) noexcept {
  if (sp.use_adaptive_boris == 0 || !sp.eq.is_mhd || !(sp.c_boris_floor > Real(0.0)) ||
      !(gd.boris_s_star > Real(0.0))) {
    return Real(0.0);
  }
  const auto &eq = sp.eq;
  const Real *slab = gd.baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const Real rho = slab[static_cast<std::size_t>(gd.bf_map[eq.iden]) * fs + cell];
  if (!enzo::is_finite_bits(rho) || !(rho > Real(0.0))) {
    return Real(0.0);
  }
  const Real vx = slab[static_cast<std::size_t>(gd.bf_map[eq.ivx]) * fs + cell];
  const Real vy = (gd.bf_map[eq.ivy] >= 0)
                      ? slab[static_cast<std::size_t>(gd.bf_map[eq.ivy]) * fs + cell]
                      : Real(0.0);
  const Real vz = (gd.bf_map[eq.ivz] >= 0)
                      ? slab[static_cast<std::size_t>(gd.bf_map[eq.ivz]) * fs + cell]
                      : Real(0.0);
  const Real bx = slab[static_cast<std::size_t>(gd.bf_map[eq.iBx]) * fs + cell];
  const Real by = slab[static_cast<std::size_t>(gd.bf_map[eq.iBy]) * fs + cell];
  const Real bz = slab[static_cast<std::size_t>(gd.bf_map[eq.iBz]) * fs + cell];
  const Real v2 = vx * vx + vy * vy + vz * vz;
  const Real b2 = bx * bx + by * by + bz * bz;
  Real eint = Real(0.0);
  if (eq.dual_energy) {
    eint = slab[static_cast<std::size_t>(gd.bf_map[eq.ieint]) * fs + cell];
  } else {
    eint = slab[static_cast<std::size_t>(gd.bf_map[eq.ietot]) * fs + cell] - Real(0.5) * v2 -
           Real(0.5) * b2 / rho;
  }
  Real cs2 = Real(0.0);
  if (sp.eos_p.eos_type == 0 && sp.gamma > Real(1.0)) {
    const Real p = enzo::max((sp.gamma - Real(1.0)) * rho * eint, effective_p_floor(sp));
    cs2 = sp.gamma * p / rho;
  } else {
    Real p = Real(0.0), h = Real(0.0), cs = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0);
    Real e_tmp = eint;
    enzo::eos::eval(p, rho, e_tmp, h, cs, dpdrho, dpde, enzo::eos::Mode::FromInternalEnergyRho,
                    sp.eos_p);
    cs2 = cs * cs;
  }
  if (eq.cr_model) {
    const Real ecr = slab[static_cast<std::size_t>(gd.bf_map[eq.iCR]) * fs + cell];
    const Real pcr = (sp.cr_gamma - Real(1.0)) * ecr;
    cs2 += sp.cr_gamma * pcr / rho;
  }
  const Real cfx = enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2(bx, b2, rho, cs2));
  const Real cfy =
      (gd.rank > 1) ? enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2(by, b2, rho, cs2)) : Real(0.0);
  const Real cfz =
      (gd.rank > 2) ? enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2(bz, b2, rho, cs2)) : Real(0.0);
  const Real cf_max = enzo::max(cfx, enzo::max(cfy, cfz));
  const Real w = enzo::sqrt(v2);
  const Real rho_a = boris::compute_rho_a(rho, b2, w, cf_max, gd.boris_s_star, sp.c_boris_floor);
  return enzo::is_finite_bits(rho_a) ? rho_a : Real(0.0);
}

/* ---------- Helper to Read/Load Primitive State From BaryonSlab (Zero-Copy) ---------- */
inline Real load_bf(const Real *slab, std::size_t stride, int f, std::size_t cell) noexcept {
  return (f >= 0) ? slab[static_cast<std::size_t>(f) * stride + cell] : Real(0.0);
}

inline Real load_species_frac(const Real *slab, std::size_t stride, int f_sp, int f_dens,
                              std::size_t cell) noexcept {
  if (f_sp < 0 || f_dens < 0) {
    return Real(0.0);
  }
  const Real rho = slab[static_cast<std::size_t>(f_dens) * stride + cell];
  const Real rho_sp = slab[static_cast<std::size_t>(f_sp) * stride + cell];
  if (!enzo::is_finite_bits(rho) || !(rho > Real(0.0)) || !enzo::is_finite_bits(rho_sp)) {
    return Real(0.0);
  }
  return rho_sp / rho;
}

/* Extracts the 1D swept primitive core state prim1[0..nprim_core-1] at cell. */
inline void load_swept_core_prim(const RkGridDesc &gd, std::size_t cell, int axis,
                                 const RkStageParams &sp, Real out[kMaxRkCoreEq]) noexcept {
  const auto &eq = sp.eq;
  const Real *slab = gd.baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const int v_fields[3] = {gd.bf_map[eq.ivx], gd.bf_map[eq.ivy], gd.bf_map[eq.ivz]};
  const Real rho = load_bf(slab, fs, gd.bf_map[eq.iden], cell);
  const Real v_glob[3] = {
      load_bf(slab, fs, v_fields[0], cell),
      load_bf(slab, fs, v_fields[1], cell),
      load_bf(slab, fs, v_fields[2], cell),
  };
  const Real vx = v_glob[kRkCyclicMap[axis][0]];
  const Real vy = v_glob[kRkCyclicMap[axis][1]];
  const Real vz = v_glob[kRkCyclicMap[axis][2]];

  /* Recover specific internal energy from dual-energy slot or by subtracting global KE. */
  Real eint = Real(0.0);
  if (eq.dual_energy) {
    eint = load_bf(slab, fs, gd.bf_map[eq.ieint], cell);
  } else {
    const Real etot = load_bf(slab, fs, gd.bf_map[eq.ietot], cell);
    eint =
        etot - Real(0.5) * (v_glob[0] * v_glob[0] + v_glob[1] * v_glob[1] + v_glob[2] * v_glob[2]);
  }

  /* MHD branch: permute B, subtract B^2/(2*rho) when !dual_energy, then apply EOS/floor. */
  const Real p_floor_base = effective_p_floor(sp);
  if (eq.is_mhd) {
    const int b_fields[3] = {gd.bf_map[eq.iBx], gd.bf_map[eq.iBy], gd.bf_map[eq.iBz]};
    const Real b_glob[3] = {
        load_bf(slab, fs, b_fields[0], cell),
        load_bf(slab, fs, b_fields[1], cell),
        load_bf(slab, fs, b_fields[2], cell),
    };
    const Real Bx = b_glob[kRkCyclicMap[axis][0]];
    const Real By = b_glob[kRkCyclicMap[axis][1]];
    const Real Bz = b_glob[kRkCyclicMap[axis][2]];
    if (!eq.dual_energy) {
      eint -=
          Real(0.5) * (b_glob[0] * b_glob[0] + b_glob[1] * b_glob[1] + b_glob[2] * b_glob[2]) / rho;
    }
    /* Convert internal energy to pressure (or keep eint if gamma <= 1) and enforce floor. */
    Real p_or_e = eint;
    Real p_floor = gd.min_coeff * rho;
    if (sp.eos_p.eos_type > 0) {
      Real p = Real(0.0), h = Real(0.0), cs = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0);
      enzo::eos::eval(p, rho, eint, h, cs, dpdrho, dpde, enzo::eos::Mode::Barotropic, sp.eos_p);
      p_or_e = p;
      p_floor = enzo::max(gd.min_coeff * rho * rho * (sp.gamma - Real(1.0)), p_floor_base);
    } else if (sp.gamma > Real(1.0)) {
      const Real gm1 = sp.gamma - Real(1.0);
      p_or_e = gm1 * rho * eint;
      p_floor = enzo::max(gd.min_coeff * rho * rho * gm1, p_floor_base);
    }
    out[0] = rho;
    out[1] = enzo::max(p_or_e, p_floor);
    out[2] = vx;
    out[3] = vy;
    out[4] = vz;
    out[5] = Bx;
    out[6] = By;
    out[7] = Bz;
    out[8] = eq.is_mhd_ct ? Real(0.0) : load_bf(slab, fs, gd.bf_map[eq.iPhi], cell);
    if (eq.cr_model) {
      out[9] = load_bf(slab, fs, gd.bf_map[eq.iCR], cell);
    }
  } else {
    /* Hydro branch: convert eint to pressure (or retain eint) and enforce floor. */
    Real p_or_e = eint;
    Real p_floor = gd.min_coeff * rho;
    if (sp.eos_p.eos_type > 0) {
      Real p = Real(0.0), h = Real(0.0), cs = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0);
      enzo::eos::eval(p, rho, eint, h, cs, dpdrho, dpde, enzo::eos::Mode::Barotropic, sp.eos_p);
      p_or_e = p;
      p_floor = enzo::max(gd.min_coeff * rho * rho * (sp.gamma - Real(1.0)), p_floor_base);
    } else if (sp.gamma > Real(1.0)) {
      const Real gm1 = sp.gamma - Real(1.0);
      p_or_e = gm1 * rho * eint;
      p_floor = enzo::max(gd.min_coeff * rho * rho * gm1, p_floor_base);
    }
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
    out[8] = eq.is_mhd_ct ? Real(0.0) : load_bf(slab, fs, gd.bf_map[eq.iPhi], cell);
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

/* Converts pointwise de-averaged conserved swept state `u` (from `rk_apply_transverse_deavg`)
   back into primitive swept state `w` in code units, clamping density at `small_rho` and
   pressure/energy at the active EOS floor. Dual of `load_swept_core_cons`. */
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
  /* Map conserved energy to pressure (or eint for gamma <= 1) and copy MHD/GLM/CR slots. */
  Real p_or_e = eint;
  Real p_floor = gd.min_coeff * rho;
  const Real p_floor_base = effective_p_floor(sp);
  if (sp.eos_p.eos_type > 0) {
    Real p = Real(0.0), h = Real(0.0), cs = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0);
    enzo::eos::eval(p, rho, eint, h, cs, dpdrho, dpde, enzo::eos::Mode::Barotropic, sp.eos_p);
    p_or_e = p;
    p_floor = enzo::max(gd.min_coeff * rho * rho * (sp.gamma - Real(1.0)), p_floor_base);
  } else if (sp.gamma > Real(1.0)) {
    const Real gm1 = sp.gamma - Real(1.0);
    p_or_e = gm1 * rho * eint;
    p_floor = enzo::max(gd.min_coeff * rho * rho * gm1, p_floor_base);
  }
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

inline void populated_axis_bounds(const RkGridDesc &gd, int axis, int &g_lo, int &g_hi) noexcept {
  const int line_dim = gd.dims[axis];
  const int eff_g = (gd.eff_nghost > 0) ? gd.eff_nghost : gd.start[axis];
  g_lo = (gd.start[axis] - eff_g > 0) ? (gd.start[axis] - eff_g) : 0;
  g_hi = (gd.end[axis] + eff_g < line_dim - 1) ? (gd.end[axis] + eff_g) : (line_dim - 1);
}

inline int clamp_populated_pos(int pos, int g_lo, int g_hi) noexcept {
  return (pos < g_lo) ? g_lo : ((pos > g_hi) ? g_hi : pos);
}

/* Reconstructs cell-averaged conserved swept states from a 6-cell stencil centered on face
   `f_idx` (`c_l = f_idx + start - 1`), clamped to populated ghost bounds `[g_lo, g_hi]`.
   Writes left/right face averages into `ul`/`ur` and returns `ncons`. Marked `ENZO_NOINLINE`
   to bound register pressure on 4th-order GPU transverse paths. */
ENZO_NOINLINE inline int reconstruct_interface_cons_hp(const RkGridDesc &gd, std::size_t base_cell,
                                                       std::size_t s_axis, int axis, int f_idx,
                                                       const RkStageParams &sp, int recon,
                                                       Real ul[kMaxRkCoreEq],
                                                       Real ur[kMaxRkCoreEq]) noexcept {
  int g_lo = 0, g_hi = gd.dims[axis] - 1;
  populated_axis_bounds(gd, axis, g_lo, g_hi);
  const int c_l = f_idx + gd.start[axis] - 1;
  Real us[6][kMaxRkCoreEq] = {};
  int ncons = 5;
  for (int m = 0; m < 6; ++m) {
    const int cp = clamp_populated_pos(c_l - 2 + m, g_lo, g_hi);
    ncons = load_swept_core_cons(gd, base_cell + static_cast<std::size_t>(cp) * s_axis, axis, sp,
                                 us[m]);
  }
  for (int f = 0; f < ncons; ++f) {
    if (sp.eq.is_mhd_ct != 0 && f == 8) {
      ul[8] = Real(0.0);
      ur[8] = Real(0.0);
      continue;
    }
    Real dr = Real(0.0);
    Real dl = Real(0.0);
    hp::reconstruct_scalar_hp(recon, us[0][f], us[1][f], us[2][f], us[3][f], us[4][f], Real(0.0),
                              ul[f], dr);
    hp::reconstruct_scalar_hp(recon, us[1][f], us[2][f], us[3][f], us[4][f], us[5][f], Real(0.0),
                              dl, ur[f]);
  }
  return ncons;
}

/* Reconstructs swept core primitive states at face f_idx using PLM, PPM, WENO3, WENO5-Z, PPM5,
   or MP5 (with optional Stone et al. 2008 closed-form 5/7+2-wave characteristic projection).
   Swept layout from load_swept_core_prim: [0]=rho, [1]=P (or eint when gamma<=1 & eos_type==0),
   [2]=vn, [3]=vt1, [4]=vt2, [5]=Bn, [6]=Bt1, [7]=Bt2, [8]=Phi, [9]=CR. */
inline void reconstruct_interface_prims_hp(const RkGridDesc &gd, std::size_t base_cell,
                                           std::size_t s_axis, int axis, int f_idx,
                                           const RkStageParams &sp, int recon,
                                           Real priml[kMaxRkCoreEq], Real primr[kMaxRkCoreEq],
                                           bool *force_plm_out = nullptr) noexcept {
  const auto &eq = sp.eq;
  const int nc = eq.nprim_core;
  const int line_dim = gd.dims[axis];
  int g_lo = 0, g_hi = line_dim - 1;
  populated_axis_bounds(gd, axis, g_lo, g_hi);
  const int eff_g = (gd.eff_nghost > 0) ? gd.eff_nghost : gd.start[axis];
  const int c_l = f_idx + gd.start[axis] - 1;
  Real ps[6][kMaxRkCoreEq] = {};
  for (int m = 0; m < 6; ++m) {
    const int cp = clamp_populated_pos(c_l - 2 + m, g_lo, g_hi);
    load_clamped_swept_core(gd, base_cell, s_axis, axis, cp, line_dim, sp, ps[m]);
  }

  const bool uses_p = prim_uses_pressure(sp);
  const bool do_char = (sp.use_char_proj != 0) &&
                       (recon == PLM || recon == PPM || recon == WENO3 || recon == WENO5 ||
                        recon == PPM5 || recon == MP5) &&
                       (sp.eos_p.eos_type == 0) && (sp.gamma > Real(1.0));
  const bool do_flat = ((recon == PPM && sp.ppm_flattening != 0) ||
                        ((recon == WENO3 || recon == WENO5 || recon == PPM5 || recon == MP5) &&
                         sp.use_shock_flat != 0)) &&
                       uses_p;
  Real flat_l = Real(0.0);
  Real flat_r = Real(0.0);
  if (do_flat) {
    /* Load extended 8-cell window [c_l - 3 .. c_l + 4] clamped to populated ghost range.
       Cells: [0]=c_l-3, [1]=c_l-2, [2]=c_l-1, [3]=c_l, [4]=c_l+1, [5]=c_l+2, [6]=c_l+3, [7]=c_l+4. */
    Real p_ext[8] = {};
    Real v_ext[8] = {};
    Real tmp_lo[kMaxRkCoreEq] = {};
    Real tmp_hi[kMaxRkCoreEq] = {};
    load_clamped_swept_core(gd, base_cell, s_axis, axis, clamp_populated_pos(c_l - 3, g_lo, g_hi),
                            line_dim, sp, tmp_lo);
    load_clamped_swept_core(gd, base_cell, s_axis, axis, clamp_populated_pos(c_l + 4, g_lo, g_hi),
                            line_dim, sp, tmp_hi);
    p_ext[0] = tmp_lo[1];
    v_ext[0] = tmp_lo[2];
    for (int m = 0; m < 6; ++m) {
      p_ext[m + 1] = ps[m][1];
      v_ext[m + 1] = ps[m][2];
    }
    p_ext[7] = tmp_hi[1];
    v_ext[7] = tmp_hi[2];

    /* Restrict neighbor flattening shift when eff_g < 4 avoids unpopulated guard cells. */
    const Real ft_l =
        hp::cw84_flattening_factor(p_ext[1], p_ext[2], p_ext[4], p_ext[5], v_ext[2], v_ext[4]);
    const Real ft_r =
        hp::cw84_flattening_factor(p_ext[2], p_ext[3], p_ext[5], p_ext[6], v_ext[3], v_ext[5]);
    const Real ft_lm1 = (c_l - 3 >= g_lo) ? hp::cw84_flattening_factor(p_ext[0], p_ext[1], p_ext[3],
                                                                       p_ext[4], v_ext[1], v_ext[3])
                                          : ft_l;
    const Real ft_rp1 = (c_l + 4 <= g_hi) ? hp::cw84_flattening_factor(p_ext[3], p_ext[4], p_ext[6],
                                                                       p_ext[7], v_ext[4], v_ext[6])
                                          : ft_r;
    const int c_r = c_l + 1;
    flat_l = (eff_g < 4 && (c_l <= gd.start[axis] || c_l >= gd.end[axis]))
                 ? ft_l
                 : enzo::max(ft_l, (p_ext[4] < p_ext[2]) ? ft_r : ft_lm1);
    flat_r = (eff_g < 4 && (c_r <= gd.start[axis] || c_r >= gd.end[axis]))
                 ? ft_r
                 : enzo::max(ft_r, (p_ext[5] < p_ext[3]) ? ft_rp1 : ft_l);
  }

  /* CW84 contact steepening eta only runs in pressure-primitive mode (`uses_p`). */
  Real steep_l = Real(0.0);
  Real steep_r = Real(0.0);
  if (recon == PPM && sp.ppm_steepening != 0 && uses_p) {
    steep_l = hp::ppm_steepen_eta(ps[0][0], ps[1][0], ps[2][0], ps[3][0], ps[4][0], ps[1][1],
                                  ps[3][1], sp.gamma);
    steep_r = hp::ppm_steepen_eta(ps[1][0], ps[2][0], ps[3][0], ps[4][0], ps[5][0], ps[2][1],
                                  ps[4][1], sp.gamma);
  }

  /* Component-wise path applies contact steepening solely to density (f == 0). */
  const Real p_floor_eff = effective_p_floor(sp);
  const bool wb_active = is_well_balanced_active(gd, sp, axis);
  const Real h_phys = wb_active ? static_cast<Real>(gd.a * gd.cell_width[axis]) : Real(0.0);
  Real dp_side[2][5] = {};
  Real peq_r_side[2] = {};
  Real peq_l_side[2] = {};
  if (wb_active) {
    const Real *g_axis = gd.accel_slab + static_cast<std::size_t>(axis) * gd.accel_stride;
    Real g6[6] = {};
    for (int m = 0; m < 6; ++m) {
      const int cp = clamp_populated_pos(c_l - 2 + m, g_lo, g_hi);
      g6[m] = g_axis[base_cell + static_cast<std::size_t>(cp) * s_axis];
    }
    for (int side = 0; side < 2; ++side) {
      Real rho5[5] = {};
      Real p5[5] = {};
      Real g5[5] = {};
      for (int m = 0; m < 5; ++m) {
        rho5[m] = ps[m + side][0];
        p5[m] = (m == 2) ? enzo::max(ps[m + side][1], p_floor_eff) : ps[m + side][1];
        g5[m] = g6[m + side];
      }
      hp::build_hydrostatic_dp_stencil(rho5, p5, g5, h_phys, dp_side[side], peq_r_side[side],
                                       peq_l_side[side]);
    }
  }
  if (!do_char) {
    for (int f = 0; f < nc; ++f) {
      Real dummy_r = Real(0.0);
      Real dummy_l = Real(0.0);
      // Reconstruct pressure perturbation dp around peq or fall back to full scalar.
      if (wb_active && f == 1) {
        hp::reconstruct_scalar_hp(recon, dp_side[0][0], dp_side[0][1], Real(0.0), dp_side[0][3],
                                  dp_side[0][4], flat_l, priml[1], dummy_r, sp.theta_limiter,
                                  Real(0.0));
        hp::reconstruct_scalar_hp(recon, dp_side[1][0], dp_side[1][1], Real(0.0), dp_side[1][3],
                                  dp_side[1][4], flat_r, dummy_l, primr[1], sp.theta_limiter,
                                  Real(0.0));
        priml[1] += peq_r_side[0];
        primr[1] += peq_l_side[1];
      } else {
        const Real sl_f = (f == 0) ? steep_l : Real(0.0);
        const Real sr_f = (f == 0) ? steep_r : Real(0.0);
        hp::reconstruct_scalar_hp(recon, ps[0][f], ps[1][f], ps[2][f], ps[3][f], ps[4][f], flat_l,
                                  priml[f], dummy_r, sp.theta_limiter, sl_f);
        hp::reconstruct_scalar_hp(recon, ps[1][f], ps[2][f], ps[3][f], ps[4][f], ps[5][f], flat_r,
                                  dummy_l, primr[f], sp.theta_limiter, sr_f);
      }
    }
  } else {
    /* Hydro 5-wave characteristic projection (Stone et al. 2008) in cell-local eigenbasis. */
    if (!eq.is_mhd) {
      for (int side = 0; side < 2; ++side) {
        const int off = side;
        const int ctr = 2 + side;
        const Real flat_s = (side == 0) ? flat_l : flat_r;
        const Real steep_s = (side == 0) ? steep_l : steep_r;
        Real *out = (side == 0) ? priml : primr;
        const Real rho0 = enzo::max(ps[ctr][0], sp.small_rho);
        const Real p0 = enzo::max(ps[ctr][1], p_floor_eff);
        const Real p_st_max = enzo::max(enzo::max(ps[off][1], ps[off + 1][1]),
                                        enzo::max(p0, enzo::max(ps[off + 3][1], ps[off + 4][1])));
        const Real v2_c =
            ps[ctr][2] * ps[ctr][2] + ps[ctr][3] * ps[ctr][3] + ps[ctr][4] * ps[ctr][4];
        /* Hypersonic WENO safeguard: revert to bounded primitive recon if P < 1e-3*rho*v^2. */
        if ((recon == WENO3 || recon == WENO5) && p_st_max < Real(1.0e-3) * rho0 * v2_c) {
          for (int f = 0; f < 5; ++f) {
            Real qp = Real(0.0), qm = Real(0.0);
            // Blend reconstructed pressure perturbation toward zero under shock flattening.
            // Reconstruct pressure perturbation dp around peq or fall back to full scalar.
            if (wb_active && f == 1) {
              hp::reconstruct_scalar_hp(recon, dp_side[side][0], dp_side[side][1], Real(0.0),
                                        dp_side[side][3], dp_side[side][4], Real(0.0), qp, qm,
                                        sp.theta_limiter, Real(0.0));
              hp::weno_enforce_prim_bounds(dp_side[side][0], dp_side[side][1], Real(0.0),
                                           dp_side[side][3], dp_side[side][4], qp, qm);
              if (flat_s > Real(0.0)) {
                qp *= (Real(1.0) - flat_s);
                qm *= (Real(1.0) - flat_s);
              }
              out[1] = (side == 0) ? (peq_r_side[side] + qp) : (peq_l_side[side] + qm);
            } else {
              const Real q_c = (f == 1) ? p0 : ps[ctr][f];
              hp::reconstruct_scalar_hp(recon, ps[off][f], ps[off + 1][f], q_c, ps[off + 3][f],
                                        ps[off + 4][f], Real(0.0), qp, qm, sp.theta_limiter,
                                        Real(0.0));
              hp::weno_enforce_prim_bounds(ps[off][f], ps[off + 1][f], q_c, ps[off + 3][f],
                                           ps[off + 4][f], qp, qm);
              if (flat_s > Real(0.0)) {
                qp = flat_s * q_c + (Real(1.0) - flat_s) * qp;
                qm = flat_s * q_c + (Real(1.0) - flat_s) * qm;
              }
              out[f] = (side == 0) ? qp : qm;
            }
          }
          out[0] = enzo::max(out[0], sp.small_rho);
          out[1] = enzo::max(out[1], p_floor_eff);
          continue;
        }
        /* Project stencil deltas onto 5-wave characteristic variables; defer flattening. */
        const Real cs0 = enzo::sqrt(enzo::max(sp.gamma * p0 / rho0, Real(1.0e-30)));
        Real w_st[5][5] = {};
        for (int m = 0; m < 5; ++m) {
          const Real dp_m = wb_active ? dp_side[side][m] : (ps[m + off][1] - p0);
          const Real dW[5] = {ps[m + off][0] - ps[ctr][0], ps[m + off][2] - ps[ctr][2],
                              ps[m + off][3] - ps[ctr][3], ps[m + off][4] - ps[ctr][4], dp_m};
          hp::hd_prim_to_char5(dW, rho0, cs0, w_st[m]);
        }
        Real wp[5] = {};
        Real wm[5] = {};
        for (int c = 0; c < 5; ++c) {
          hp::reconstruct_scalar_hp(recon, w_st[0][c], w_st[1][c], w_st[2][c], w_st[3][c],
                                    w_st[4][c], Real(0.0), wp[c], wm[c], sp.theta_limiter,
                                    Real(0.0));
        }
        Real dWp[5] = {};
        Real dWm[5] = {};
        hp::hd_char5_to_prim(wp, rho0, cs0, dWp);
        hp::hd_char5_to_prim(wm, rho0, cs0, dWm);
        /* Map characteristic slots {0,4,1,2,3} back to {rho,P,vn,vt1,vt2} and limit. */
        const int map_c[5] = {0, 4, 1, 2, 3};
        if (recon == PLM) {
          for (int f = 0; f < 5; ++f) {
            // Blend reconstructed pressure perturbation toward zero under shock flattening.
            // Reconstruct pressure perturbation dp around peq or fall back to full scalar.
            if (wb_active && f == 1) {
              const Real hdq = hp::plm_enforce_prim_monotonicity(dp_side[side][1], Real(0.0),
                                                                 dp_side[side][3], dWp[map_c[1]]);
              out[1] = (side == 0) ? (peq_r_side[side] + hdq) : (peq_l_side[side] - hdq);
            } else {
              const Real q_c = (f == 1) ? p0 : ps[ctr][f];
              const Real hdq = hp::plm_enforce_prim_monotonicity(ps[ctr - 1][f], q_c,
                                                                 ps[ctr + 1][f], dWp[map_c[f]]);
              out[f] = (side == 0) ? (q_c + hdq) : (q_c - hdq);
            }
          }
          // Apply WENO3/WENO5 primitive bounds and flattening to characteristic deltas.
        } else if (recon == WENO3 || recon == WENO5) {
          for (int f = 0; f < 5; ++f) {
            // Blend reconstructed pressure perturbation toward zero under shock flattening.
            // Reconstruct pressure perturbation dp around peq or fall back to full scalar.
            if (wb_active && f == 1) {
              Real qp = dWp[map_c[1]];
              Real qm = dWm[map_c[1]];
              hp::weno_enforce_prim_bounds(dp_side[side][0], dp_side[side][1], Real(0.0),
                                           dp_side[side][3], dp_side[side][4], qp, qm);
              if (flat_s > Real(0.0)) {
                qp *= (Real(1.0) - flat_s);
                qm *= (Real(1.0) - flat_s);
              }
              out[1] = (side == 0) ? (peq_r_side[side] + qp) : (peq_l_side[side] + qm);
            } else {
              const Real q_c = (f == 1) ? p0 : ps[ctr][f];
              Real qp = q_c + dWp[map_c[f]];
              Real qm = q_c + dWm[map_c[f]];
              hp::weno_enforce_prim_bounds(ps[off][f], ps[off + 1][f], q_c, ps[off + 3][f],
                                           ps[off + 4][f], qp, qm);
              if (flat_s > Real(0.0)) {
                qp = flat_s * q_c + (Real(1.0) - flat_s) * qp;
                qm = flat_s * q_c + (Real(1.0) - flat_s) * qm;
              }
              out[f] = (side == 0) ? qp : qm;
            }
          }
        } else if (recon == MP5) {
          for (int f = 0; f < 5; ++f) {
            // Blend reconstructed pressure perturbation toward zero under shock flattening.
            // Reconstruct pressure perturbation dp around peq or fall back to full scalar.
            if (wb_active && f == 1) {
              Real qp = dWp[map_c[1]];
              Real qm = dWm[map_c[1]];
              hp::mp5_enforce_prim_bounds(dp_side[side][0], dp_side[side][1], Real(0.0),
                                          dp_side[side][3], dp_side[side][4], qp, qm);
              if (flat_s > Real(0.0)) {
                qp *= (Real(1.0) - flat_s);
                qm *= (Real(1.0) - flat_s);
              }
              out[1] = (side == 0) ? (peq_r_side[side] + qp) : (peq_l_side[side] + qm);
            } else {
              const Real q_c = (f == 1) ? p0 : ps[ctr][f];
              Real qp = q_c + dWp[map_c[f]];
              Real qm = q_c + dWm[map_c[f]];
              hp::mp5_enforce_prim_bounds(ps[off][f], ps[off + 1][f], q_c, ps[off + 3][f],
                                          ps[off + 4][f], qp, qm);
              if (flat_s > Real(0.0)) {
                qp = flat_s * q_c + (Real(1.0) - flat_s) * qp;
                qm = flat_s * q_c + (Real(1.0) - flat_s) * qm;
              }
              out[f] = (side == 0) ? qp : qm;
            }
          }
        } else {
          /* PPM/PPM5 path: steepen contact on density (f == 0), then monotonicity & flatten. */
          for (int f = 0; f < 5; ++f) {
            // Blend reconstructed pressure perturbation toward zero under shock flattening.
            // Reconstruct pressure perturbation dp around peq or fall back to full scalar.
            if (wb_active && f == 1) {
              Real qp = dWp[map_c[1]];
              Real qm = dWm[map_c[1]];
              hp::ppm_enforce_prim_monotonicity(dp_side[side][0], dp_side[side][1], Real(0.0),
                                                dp_side[side][3], dp_side[side][4], qp, qm);
              if (flat_s > Real(0.0)) {
                qp *= (Real(1.0) - flat_s);
                qm *= (Real(1.0) - flat_s);
              }
              out[1] = (side == 0) ? (peq_r_side[side] + qp) : (peq_l_side[side] + qm);
            } else {
              const Real q_c = (f == 1) ? p0 : ps[ctr][f];
              Real qp = q_c + dWp[map_c[f]];
              Real qm = q_c + dWm[map_c[f]];
              if (f == 0 && steep_s > Real(0.0)) {
                hp::ppm_apply_contact_steepening(ps[off][0], ps[off + 1][0], q_c, ps[off + 3][0],
                                                 ps[off + 4][0], steep_s, qp, qm);
              }
              hp::ppm_enforce_prim_monotonicity(ps[off][f], ps[off + 1][f], q_c, ps[off + 3][f],
                                                ps[off + 4][f], qp, qm);
              if (flat_s > Real(0.0)) {
                qp = flat_s * q_c + (Real(1.0) - flat_s) * qp;
                qm = flat_s * q_c + (Real(1.0) - flat_s) * qm;
              }
              out[f] = (side == 0) ? qp : qm;
            }
          }
        }
        out[0] = enzo::max(out[0], sp.small_rho);
        out[1] = enzo::max(out[1], p_floor_eff);
      }
    } else {
      /* Dedner MHD: 7-wave projection on (rho, vn, vt1, vt2, P, Bt1, Bt2) + 2-wave GLM (Bn, Phi).
       */
      for (int side = 0; side < 2; ++side) {
        const int off = side;
        const int ctr = 2 + side;
        const Real flat_s = (side == 0) ? flat_l : flat_r;
        const Real steep_s = (side == 0) ? steep_l : steep_r;
        Real *out = (side == 0) ? priml : primr;
        const Real rho0 = enzo::max(ps[ctr][0], sp.small_rho);
        const Real p0 = enzo::max(ps[ctr][1], p_floor_eff);
        const auto eig =
            hp::make_mhd_eigen7(rho0, p0, ps[ctr][5], ps[ctr][6], ps[ctr][7], sp.gamma);
        Real w_st[5][7] = {};
        Real wm_st[5] = {};
        Real wp_st[5] = {};
        for (int m = 0; m < 5; ++m) {
          const int k = m + off;
          const Real dp_m = wb_active ? dp_side[side][m] : (ps[k][1] - p0);
          const Real dW[7] = {ps[k][0] - ps[ctr][0],
                              ps[k][2] - ps[ctr][2],
                              ps[k][3] - ps[ctr][3],
                              ps[k][4] - ps[ctr][4],
                              dp_m,
                              ps[k][6] - ps[ctr][6],
                              ps[k][7] - ps[ctr][7]};
          hp::mhd_prim_to_char7(dW, eig, w_st[m]);
          if (!eq.is_mhd_ct) {
            hp::glm_prim_to_char2(ps[k][5] - ps[ctr][5], ps[k][8] - ps[ctr][8], sp.c_h, wm_st[m],
                                  wp_st[m]);
          }
        }
        /* Reconstruct 7 MHD waves and 2 decoupled GLM (Bn, Phi) waves at speed c_h. */
        Real w_plus[7] = {}, w_minus[7] = {};
        for (int c = 0; c < 7; ++c) {
          hp::reconstruct_scalar_hp(recon, w_st[0][c], w_st[1][c], w_st[2][c], w_st[3][c],
                                    w_st[4][c], Real(0.0), w_plus[c], w_minus[c], sp.theta_limiter,
                                    Real(0.0));
        }
        Real dBn_p = Real(0.0), dPhi_p = Real(0.0), dBn_m = Real(0.0), dPhi_m = Real(0.0);
        if (!eq.is_mhd_ct) {
          Real wm_p = Real(0.0), wm_m = Real(0.0), wp_p = Real(0.0), wp_m = Real(0.0);
          hp::reconstruct_scalar_hp(recon, wm_st[0], wm_st[1], wm_st[2], wm_st[3], wm_st[4],
                                    Real(0.0), wm_p, wm_m, sp.theta_limiter);
          hp::reconstruct_scalar_hp(recon, wp_st[0], wp_st[1], wp_st[2], wp_st[3], wp_st[4],
                                    Real(0.0), wp_p, wp_m, sp.theta_limiter);
          hp::glm_char2_to_prim(wm_p, wp_p, sp.c_h, dBn_p, dPhi_p);
          hp::glm_char2_to_prim(wm_m, wp_m, sp.c_h, dBn_m, dPhi_m);
        }
        Real dWp[7] = {}, dWm[7] = {};
        hp::mhd_char7_to_prim(w_plus, eig, dWp);
        hp::mhd_char7_to_prim(w_minus, eig, dWm);
        const Real dp_all[9] = {dWp[0], dWp[4], dWp[1], dWp[2], dWp[3],
                                dBn_p,  dWp[5], dWp[6], dPhi_p};
        const Real dm_all[9] = {dWm[0], dWm[4], dWm[1], dWm[2], dWm[3],
                                dBn_m,  dWm[5], dWm[6], dPhi_m};
        const int n_char_f = eq.is_mhd_ct ? 8 : 9;
        /* Apply primitive-space monotonicity/bounds and CW84 flattening across 8 or 9 slots. */
        if (recon == PLM) {
          for (int f = 0; f < n_char_f; ++f) {
            // Blend reconstructed pressure perturbation toward zero under shock flattening.
            // Reconstruct pressure perturbation dp around peq or fall back to full scalar.
            if (wb_active && f == 1) {
              const Real hdq = hp::plm_enforce_prim_monotonicity(dp_side[side][1], Real(0.0),
                                                                 dp_side[side][3], dp_all[1]);
              out[1] = (side == 0) ? (peq_r_side[side] + hdq) : (peq_l_side[side] - hdq);
            } else {
              const Real q_c = (f == 1) ? p0 : ps[ctr][f];
              const Real hdq =
                  hp::plm_enforce_prim_monotonicity(ps[ctr - 1][f], q_c, ps[ctr + 1][f], dp_all[f]);
              out[f] = (side == 0) ? (q_c + hdq) : (q_c - hdq);
            }
          }
          // Apply WENO3/WENO5 primitive bounds and flattening to characteristic deltas.
        } else if (recon == WENO3 || recon == WENO5) {
          for (int f = 0; f < n_char_f; ++f) {
            // Blend reconstructed pressure perturbation toward zero under shock flattening.
            // Reconstruct pressure perturbation dp around peq or fall back to full scalar.
            if (wb_active && f == 1) {
              Real qp = dp_all[1];
              Real qm = dm_all[1];
              hp::weno_enforce_prim_bounds(dp_side[side][0], dp_side[side][1], Real(0.0),
                                           dp_side[side][3], dp_side[side][4], qp, qm);
              if (flat_s > Real(0.0)) {
                qp *= (Real(1.0) - flat_s);
                qm *= (Real(1.0) - flat_s);
              }
              out[1] = (side == 0) ? (peq_r_side[side] + qp) : (peq_l_side[side] + qm);
            } else {
              const Real q_c = (f == 1) ? p0 : ps[ctr][f];
              Real qp = q_c + dp_all[f];
              Real qm = q_c + dm_all[f];
              hp::weno_enforce_prim_bounds(ps[off][f], ps[off + 1][f], q_c, ps[off + 3][f],
                                           ps[off + 4][f], qp, qm);
              if (flat_s > Real(0.0)) {
                qp = flat_s * q_c + (Real(1.0) - flat_s) * qp;
                qm = flat_s * q_c + (Real(1.0) - flat_s) * qm;
              }
              out[f] = (side == 0) ? qp : qm;
            }
          }
        } else if (recon == MP5) {
          for (int f = 0; f < n_char_f; ++f) {
            // Blend reconstructed pressure perturbation toward zero under shock flattening.
            // Reconstruct pressure perturbation dp around peq or fall back to full scalar.
            if (wb_active && f == 1) {
              Real qp = dp_all[1];
              Real qm = dm_all[1];
              hp::mp5_enforce_prim_bounds(dp_side[side][0], dp_side[side][1], Real(0.0),
                                          dp_side[side][3], dp_side[side][4], qp, qm);
              if (flat_s > Real(0.0)) {
                qp *= (Real(1.0) - flat_s);
                qm *= (Real(1.0) - flat_s);
              }
              out[1] = (side == 0) ? (peq_r_side[side] + qp) : (peq_l_side[side] + qm);
            } else {
              const Real q_c = (f == 1) ? p0 : ps[ctr][f];
              Real qp = q_c + dp_all[f];
              Real qm = q_c + dm_all[f];
              hp::mp5_enforce_prim_bounds(ps[off][f], ps[off + 1][f], q_c, ps[off + 3][f],
                                          ps[off + 4][f], qp, qm);
              if (flat_s > Real(0.0)) {
                qp = flat_s * q_c + (Real(1.0) - flat_s) * qp;
                qm = flat_s * q_c + (Real(1.0) - flat_s) * qm;
              }
              out[f] = (side == 0) ? qp : qm;
            }
          }
        } else {
          /* PPM/PPM5 applies contact steepening solely to density before limiting/flatten. */
          for (int f = 0; f < n_char_f; ++f) {
            // Blend reconstructed pressure perturbation toward zero under shock flattening.
            // Reconstruct pressure perturbation dp around peq or fall back to full scalar.
            if (wb_active && f == 1) {
              Real qp = dp_all[1];
              Real qm = dm_all[1];
              hp::ppm_enforce_prim_monotonicity(dp_side[side][0], dp_side[side][1], Real(0.0),
                                                dp_side[side][3], dp_side[side][4], qp, qm);
              if (flat_s > Real(0.0)) {
                qp *= (Real(1.0) - flat_s);
                qm *= (Real(1.0) - flat_s);
              }
              out[1] = (side == 0) ? (peq_r_side[side] + qp) : (peq_l_side[side] + qm);
            } else {
              const Real q_c = (f == 1) ? p0 : ps[ctr][f];
              Real qp = q_c + dp_all[f];
              Real qm = q_c + dm_all[f];
              if (f == 0 && steep_s > Real(0.0)) {
                hp::ppm_apply_contact_steepening(ps[off][0], ps[off + 1][0], q_c, ps[off + 3][0],
                                                 ps[off + 4][0], steep_s, qp, qm);
              }
              hp::ppm_enforce_prim_monotonicity(ps[off][f], ps[off + 1][f], q_c, ps[off + 3][f],
                                                ps[off + 4][f], qp, qm);
              if (flat_s > Real(0.0)) {
                qp = flat_s * q_c + (Real(1.0) - flat_s) * qp;
                qm = flat_s * q_c + (Real(1.0) - flat_s) * qm;
              }
              out[f] = (side == 0) ? qp : qm;
            }
          }
        }
        out[0] = enzo::max(out[0], sp.small_rho);
        out[1] = enzo::max(out[1], p_floor_eff);
        /* Reconstruct cosmic-ray energy density as scalar outside 7+2 MHD/GLM eigenbasis. */
        if (eq.cr_model) {
          Real cr1 = Real(0.0), cr2 = Real(0.0);
          hp::reconstruct_scalar_hp(recon, ps[off][9], ps[off + 1][9], ps[off + 2][9],
                                    ps[off + 3][9], ps[off + 4][9], flat_s, cr1, cr2,
                                    sp.theta_limiter);
          out[9] = enzo::max((side == 0) ? cr1 : cr2, sp.cr_dens_floor);
        }
      }
    }
  }

  // Step 2b: Cell-local shock PLM fallback on c_l and c_l+1 (zero extra memory loads).
  if (force_plm_out != nullptr) {
    *force_plm_out = false;
  }
  const bool allow_cell_fb =
      (sp.cell_shock_fallback != 0) &&
      (recon == PPM || recon == WENO3 || recon == WENO5 || recon == PPM5 || recon == MP5);
  if (allow_cell_fb) {
    const Real s_p_floor = uses_p ? p_floor_eff : ((sp.emin > Real(0.0)) ? sp.emin : Real(1.0e-30));
    const bool shock_l = hp::cell_shock_plm_triggered(
        ps[0][0], ps[1][0], ps[2][0], ps[3][0], ps[4][0], ps[0][1], ps[1][1], ps[2][1], ps[3][1],
        ps[4][1], ps[1][2], ps[3][2], sp.small_rho, s_p_floor, sp.cell_shock_threshold);
    const bool shock_r = hp::cell_shock_plm_triggered(
        ps[1][0], ps[2][0], ps[3][0], ps[4][0], ps[5][0], ps[1][1], ps[2][1], ps[3][1], ps[4][1],
        ps[5][1], ps[2][2], ps[4][2], sp.small_rho, s_p_floor, sp.cell_shock_threshold);
    if (shock_l) {
      for (int f = 0; f < nc; ++f) {
        // Reconstruct pressure perturbation dp around peq or fall back to full scalar.
        if (wb_active && f == 1) {
          priml[1] = plm_left_state(dp_side[0][1], Real(0.0), dp_side[0][3], sp.theta_limiter) +
                     peq_r_side[0];
        } else {
          priml[f] = plm_left_state(ps[1][f], ps[2][f], ps[3][f], sp.theta_limiter);
        }
      }
      if (eq.cr_model) {
        priml[9] = enzo::max(priml[9], sp.cr_dens_floor);
      }
    }
    if (shock_r) {
      for (int f = 0; f < nc; ++f) {
        // Reconstruct pressure perturbation dp around peq or fall back to full scalar.
        if (wb_active && f == 1) {
          primr[1] = plm_right_state(dp_side[1][1], Real(0.0), dp_side[1][3], sp.theta_limiter) +
                     peq_l_side[1];
        } else {
          primr[f] = plm_right_state(ps[2][f], ps[3][f], ps[4][f], sp.theta_limiter);
        }
      }
      if (eq.cr_model) {
        primr[9] = enzo::max(primr[9], sp.cr_dens_floor);
      }
    }
    if (force_plm_out != nullptr) {
      *force_plm_out = (shock_l || shock_r);
    }
  }

  // Step 3: Clamp density/pressure floors, solve 1D Riemann problem, and unpermute fluxes.
  priml[0] = enzo::max(priml[0], sp.small_rho);
  primr[0] = enzo::max(primr[0], sp.small_rho);
  if (uses_p) {
    priml[1] = enzo::max(priml[1], p_floor_eff);
    primr[1] = enzo::max(primr[1], p_floor_eff);
  } else {
    const Real e_fl = (sp.emin > Real(0.0)) ? sp.emin : Real(1.0e-30);
    priml[1] = enzo::max(priml[1], e_fl);
    primr[1] = enzo::max(primr[1], e_fl);
  }
}

/* Solves the Riemann problem on reconstructed swept primitives and unpermutes vector flux
   components back into the global (x, y, z) frame. When carb_alpha > 0 on HLLC/HLLD, blends
   smoothly toward HLL: (1 - alpha) * F_contact + alpha * F_HLL. */
inline int eval_core_flux_from_prims(const Real priml[kMaxRkCoreEq], const Real primr[kMaxRkCoreEq],
                                     int axis, const RkStageParams &sp, int riemann,
                                     Real flux_out[kMaxRkCoreEq], Real carb_alpha = Real(0.0),
                                     Real rho_a_l = Real(0.0), Real rho_a_r = Real(0.0)) noexcept {
  const auto &eq = sp.eq;
  Real swept_flux[kMaxRkCoreEq] = {};
  int err =
      eq.is_mhd
          ? ((sp.use_adaptive_boris != 0)
                 ? solve_riemann_mhd_boris(priml, primr, rho_a_l, rho_a_r, swept_flux, sp, riemann)
                 : solve_riemann_mhd(priml, primr, swept_flux, sp, riemann))
          : solve_riemann_hydro(priml, primr, swept_flux, sp, riemann);
  if (carb_alpha > Real(0.0) && (riemann == HLLC || riemann == HLLD)) {
    Real hll_flux[kMaxRkCoreEq] = {};
    const int hll_err =
        eq.is_mhd
            ? ((sp.use_adaptive_boris != 0)
                   ? solve_riemann_mhd_boris(priml, primr, rho_a_l, rho_a_r, hll_flux, sp, HLL)
                   : solve_riemann_mhd(priml, primr, hll_flux, sp, HLL))
            : solve_riemann_hydro(priml, primr, hll_flux, sp, HLL);
    if (hll_err != 0) {
      err = 1;
    }
    const Real oma = Real(1.0) - carb_alpha;
    for (int f = 0; f < eq.neq; ++f) {
      swept_flux[f] = oma * swept_flux[f] + carb_alpha * hll_flux[f];
    }
  }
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
    if (!eq.is_mhd_ct) {
      flux_out[eq.iPhi] = swept_flux[eq.iPhi];
    }
    if (eq.cr_model) {
      flux_out[eq.iCR] = swept_flux[eq.iCR];
    }
  }
  return err;
}

/* Lean, single-source specialized interface core-flux evaluator for ideal-gas,
   non-characteristic-projected, non-transverse GPU face sweeps. Reuses the exact
   same scalar reconstructors and Riemann solvers as eval_interface_core_flux while
   pruning dead solver branches and avoiding large ps[6][kMaxRkCoreEq] stack arrays
   so GPU kernels stay register-resident across Intel, NVIDIA, and AMD devices. */
/* Loads ideal-gas Hydro swept primitives [0]=rho, [1]=P, [2]=vn, [3]=vt1, [4]=vt2
   in a single memory pass (5 loads/cell instead of 9). */
inline void load_swept_ideal_hydro5(const RkGridDesc &gd, std::size_t cell, int axis,
                                    const RkStageParams &sp, Real p_floor_base,
                                    Real out[5]) noexcept {
  const auto &eq = sp.eq;
  const Real *slab = gd.baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const Real rho = load_bf(slab, fs, gd.bf_map[eq.iden], cell);
  const Real v_glob[3] = {
      load_bf(slab, fs, gd.bf_map[eq.ivx], cell),
      load_bf(slab, fs, gd.bf_map[eq.ivy], cell),
      load_bf(slab, fs, gd.bf_map[eq.ivz], cell),
  };
  Real eint = Real(0.0);
  if (eq.dual_energy) {
    eint = load_bf(slab, fs, gd.bf_map[eq.ieint], cell);
  } else {
    eint = load_bf(slab, fs, gd.bf_map[eq.ietot], cell) -
           Real(0.5) * (v_glob[0] * v_glob[0] + v_glob[1] * v_glob[1] + v_glob[2] * v_glob[2]);
  }
  const Real gm1 = sp.gamma - Real(1.0);
  const Real p_floor = enzo::max(gd.min_coeff * rho * rho * gm1, p_floor_base);
  out[0] = rho;
  out[1] = enzo::max(gm1 * rho * eint, p_floor);
  out[2] = v_glob[kRkCyclicMap[axis][0]];
  out[3] = v_glob[kRkCyclicMap[axis][1]];
  out[4] = v_glob[kRkCyclicMap[axis][2]];
}

/* Register-only ideal-gas Hydro HLL/HLLC solver (zero stack arrays, 100% SROA). */
inline int solve_riemann_hydro_ideal_reg(Real rl, Real pl, Real uxl, Real uyl, Real uzl, Real rr,
                                         Real pr, Real uxr, Real uyr, Real uzr,
                                         const RkStageParams &sp, int riemann, Real &fD, Real &fS1,
                                         Real &fS2, Real &fS3, Real &fEtot, Real &fEint) noexcept {
  const Real gamma = sp.gamma;
  const bool dual_energy = (sp.eq.dual_energy != 0);
  const Real inv_gm1 = Real(1.0) / (gamma - Real(1.0));
  const Real inv_rl = Real(1.0) / rl;
  const Real inv_rr = Real(1.0) / rr;
  const Real csl = enzo::sqrt(gamma * pl * inv_rl);
  const Real csr = enzo::sqrt(gamma * pr * inv_rr);
  const Real el_int = pl * inv_gm1 * inv_rl;
  const Real er_int = pr * inv_gm1 * inv_rr;
  const Real El = pl * inv_gm1 + Real(0.5) * rl * (uxl * uxl + uyl * uyl + uzl * uzl);
  const Real Er = pr * inv_gm1 + Real(0.5) * rr * (uxr * uxr + uyr * uyr + uzr * uzr);

  /* Populate scalarized HydroSideState descriptors for SROA wave-speed computation. */
  HydroSideState sl{};
  sl.rho = rl;
  sl.p = pl;
  sl.vx = uxl;
  sl.vy = uyl;
  sl.vz = uzl;
  sl.eint = el_int;
  sl.cs = csl;
  sl.lp = uxl + csl;
  sl.lm = uxl - csl;

  HydroSideState sr{};
  sr.rho = rr;
  sr.p = pr;
  sr.vx = uxr;
  sr.vy = uyr;
  sr.vz = uzr;
  sr.eint = er_int;
  sr.cs = csr;
  sr.lp = uxr + csr;
  sr.lm = uxr - csr;

  Real S_l = Real(0.0);
  Real S_r = Real(0.0);
  compute_hydro_wave_speeds(sl, sr, El, Er, sp, S_l, S_r);

  /* Two-wave HLL branch; central average guards ap + am <= 0, fEint kept 0 if !DE. */
  if (riemann == HLL) {
    const Real ap = enzo::max(Real(0.0), S_r);
    const Real am = enzo::max(Real(0.0), -S_l);
    const Real denom = ap + am;
    const Real flD = rl * uxl, frD = rr * uxr;
    const Real flS1 = flD * uxl + pl, frS1 = frD * uxr + pr;
    const Real flS2 = flD * uyl, frS2 = frD * uyr;
    const Real flS3 = flD * uzl, frS3 = frD * uzr;
    const Real flE = (El + pl) * uxl, frE = (Er + pr) * uxr;
    if (denom <= Real(0.0)) {
      fD = Real(0.5) * (flD + frD);
      fS1 = Real(0.5) * (flS1 + frS1);
      fS2 = Real(0.5) * (flS2 + frS2);
      fS3 = Real(0.5) * (flS3 + frS3);
      fEtot = Real(0.5) * (flE + frE);
      fEint = dual_energy ? Real(0.5) * (rl * el_int * uxl + rr * er_int * uxr) : Real(0.0);
    } else {
      const Real inv_d = Real(1.0) / denom;
      const Real ap_am = ap * am;
      fD = (ap * flD + am * frD - ap_am * (rr - rl)) * inv_d;
      fS1 = (ap * flS1 + am * frS1 - ap_am * (frD - flD)) * inv_d;
      fS2 = (ap * flS2 + am * frS2 - ap_am * (rr * uyr - rl * uyl)) * inv_d;
      fS3 = (ap * flS3 + am * frS3 - ap_am * (rr * uzr - rl * uzl)) * inv_d;
      fEtot = (ap * flE + am * frE - ap_am * (Er - El)) * inv_d;
      if (dual_energy) {
        const Real Ul_ge = rl * el_int, Ur_ge = rr * er_int;
        fEint = (ap * (Ul_ge * uxl) + am * (Ur_ge * uxr) - ap_am * (Ur_ge - Ul_ge)) * inv_d;
      } else {
        fEint = Real(0.0);
      }
    }
    return rk_flux_nonfinite(fD, fS1, fEtot);
  }

  /* Exact Rankine-Hugoniot HLLC (Toro et al. 1994; Batten et al. 1997) */
  if (S_l >= Real(0.0)) {
    fD = rl * uxl;
    fS1 = fD * uxl + pl;
    fS2 = fD * uyl;
    fS3 = fD * uzl;
    fEtot = (El + pl) * uxl;
    fEint = dual_energy ? (rl * el_int * uxl) : Real(0.0);
    return rk_flux_nonfinite(fD, fS1, fEtot);
  }
  if (S_r <= Real(0.0)) {
    fD = rr * uxr;
    fS1 = fD * uxr + pr;
    fS2 = fD * uyr;
    fS3 = fD * uzr;
    fEtot = (Er + pr) * uxr;
    fEint = dual_energy ? (rr * er_int * uxr) : Real(0.0);
    return rk_flux_nonfinite(fD, fS1, fEtot);
  }

  const Real vf_l = uxl - S_l;
  const Real vf_r = uxr - S_r;
  const Real mom_l = rl * vf_l;
  const Real mom_r = -(rr * vf_r);
  const Real denom_m = mom_l + mom_r;
  if (!(denom_m > Real(0.0))) {
    return 1;
  }
  const Real inv_mom = Real(1.0) / denom_m;
  const Real p_l_term = pl + mom_l * uxl;
  const Real p_r_term = pr - mom_r * uxr;
  const Real S_m = (p_l_term - p_r_term) * inv_mom;
  Real p_star = (mom_l * p_r_term + mom_r * p_l_term) * inv_mom;
  if (sp.low_mach_fix != 0) {
    p_star = eval_low_mach_pstar(sp.low_mach_fix, sp.low_mach_ceiling, mom_l, mom_r, inv_mom, pl,
                                 pr, uxl, uyl, uzl, uxr, uyr, uzr, csl, csr);
  }

  /* Upwinded HLLC flux combining F_K + S_K*(U_*K - U_K) without materializing U_*. */
  if (S_m >= Real(0.0)) {
    const Real inv_d = Real(1.0) / (S_m - S_l);
    const Real s_l = S_m * inv_d;
    const Real s_m = -S_l * inv_d;
    fD = s_l * mom_l;
    fS1 = (sp.low_mach_fix != 0) ? (fD * S_m + p_star) : (s_l * (mom_l * uxl + pl) + s_m * p_star);
    fS2 = s_l * mom_l * uyl;
    fS3 = s_l * mom_l * uzl;
    fEtot = s_l * (El * vf_l + pl * uxl) + s_m * p_star * S_m;
    fEint = dual_energy ? (s_l * mom_l * el_int) : Real(0.0);
  } else {
    const Real inv_d = Real(1.0) / (S_r - S_m);
    const Real s_r = -S_m * inv_d;
    const Real s_m = S_r * inv_d;
    const Real m1_r = rr * vf_r;
    fD = s_r * m1_r;
    fS1 = (sp.low_mach_fix != 0) ? (fD * S_m + p_star) : (s_r * (m1_r * uxr + pr) + s_m * p_star);
    fS2 = s_r * m1_r * uyr;
    fS3 = s_r * m1_r * uzr;
    fEtot = s_r * (Er * vf_r + pr * uxr) + s_m * p_star * S_m;
    fEint = dual_energy ? (s_r * m1_r * er_int) : Real(0.0);
  }
  return rk_flux_nonfinite(fD, fS1, fEtot);
}

/* Loads ideal-gas MHD swept primitives [0]=rho, [1]=P, [2]=vn, [3]=vt1, [4]=vt2,
   [5]=Bn, [6]=Bt1, [7]=Bt2, [8]=Phi in a single pass (9 loads/cell instead of 16). */
inline void load_swept_ideal_mhd9(const RkGridDesc &gd, std::size_t cell, int axis,
                                  const RkStageParams &sp, Real p_floor_base,
                                  Real out[9]) noexcept {
  const auto &eq = sp.eq;
  const Real *slab = gd.baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const Real rho = load_bf(slab, fs, gd.bf_map[eq.iden], cell);
  const Real v_glob[3] = {
      load_bf(slab, fs, gd.bf_map[eq.ivx], cell),
      load_bf(slab, fs, gd.bf_map[eq.ivy], cell),
      load_bf(slab, fs, gd.bf_map[eq.ivz], cell),
  };
  const Real b_glob[3] = {
      load_bf(slab, fs, gd.bf_map[eq.iBx], cell),
      load_bf(slab, fs, gd.bf_map[eq.iBy], cell),
      load_bf(slab, fs, gd.bf_map[eq.iBz], cell),
  };
  const Real phi = eq.is_mhd_ct ? Real(0.0) : load_bf(slab, fs, gd.bf_map[eq.iPhi], cell);
  /* Subtract KE (+ magnetic energy if !dual_energy), floor P, and permute into swept frame. */
  Real eint = Real(0.0);
  if (eq.dual_energy) {
    eint = load_bf(slab, fs, gd.bf_map[eq.ieint], cell);
  } else {
    eint =
        load_bf(slab, fs, gd.bf_map[eq.ietot], cell) -
        Real(0.5) * (v_glob[0] * v_glob[0] + v_glob[1] * v_glob[1] + v_glob[2] * v_glob[2]) -
        Real(0.5) * (b_glob[0] * b_glob[0] + b_glob[1] * b_glob[1] + b_glob[2] * b_glob[2]) / rho;
  }
  const Real gm1 = sp.gamma - Real(1.0);
  const Real p_floor = enzo::max(gd.min_coeff * rho * rho * gm1, p_floor_base);
  out[0] = rho;
  out[1] = enzo::max(gm1 * rho * eint, p_floor);
  out[2] = v_glob[kRkCyclicMap[axis][0]];
  out[3] = v_glob[kRkCyclicMap[axis][1]];
  out[4] = v_glob[kRkCyclicMap[axis][2]];
  out[5] = b_glob[kRkCyclicMap[axis][0]];
  out[6] = b_glob[kRkCyclicMap[axis][1]];
  out[7] = b_glob[kRkCyclicMap[axis][2]];
  out[8] = phi;
}

/* Builds ideal-gas MHDSideState (no CR, EOSType==0, gamma>1) purely in registers. */
inline MHDSideState build_mhd_ideal_side_reg(const Real prim[9], Real gamma) noexcept {
  MHDSideState s{};
  s.rho = prim[0];
  s.p = prim[1];
  s.vx = prim[2];
  s.vy = prim[3];
  s.vz = prim[4];
  s.Bx = prim[5];
  s.By = prim[6];
  s.Bz = prim[7];
  s.Phi = prim[8];
  s.B2 = s.Bx * s.Bx + s.By * s.By + s.Bz * s.Bz;
  s.Bv = s.Bx * s.vx + s.By * s.vy + s.Bz * s.vz;
  const Real v2 = s.vx * s.vx + s.vy * s.vy + s.vz * s.vz;
  const Real inv_rho = Real(1.0) / s.rho;
  const Real p_over_rho = s.p * inv_rho;
  s.eint = p_over_rho / (gamma - Real(1.0));
  s.cs = enzo::sqrt(gamma * p_over_rho);
  s.etot = s.rho * (s.eint + Real(0.5) * v2) + Real(0.5) * s.B2;
  s.pt = s.p + Real(0.5) * s.B2;
  const Real gp = gamma * s.p;
  const Real disc = enzo::max(Real(0.0), (gp + s.B2) * (gp + s.B2) - Real(4.0) * gp * s.Bx * s.Bx);
  s.cf = enzo::sqrt((gp + s.B2 + enzo::sqrt(disc)) / (Real(2.0) * s.rho));
  s.lp = s.vx + s.cf;
  s.lm = s.vx - s.cf;
  return s;
}

/* Register-only ideal-gas Dedner or CT MHD HLL/HLLD solver (zero [12] stack arrays, 100% SROA). */
template <int RiemannMode, bool IsMhdCT = false>
inline int solve_riemann_mhd_ideal_reg(const Real priml[9], const Real primr[9],
                                       const RkStageParams &sp, Real &fD, Real &fS1, Real &fS2,
                                       Real &fS3, Real &fEtot, Real &fEint, Real &fBx, Real &fBy,
                                       Real &fBz, Real &fPhi) noexcept {
  const bool dual_energy = (sp.eq.dual_energy != 0);
  const Real bx_l_orig = priml[5];
  const Real bx_r_orig = primr[5];
  const Real phi_l_orig = IsMhdCT ? Real(0.0) : priml[8];
  const Real phi_r_orig = IsMhdCT ? Real(0.0) : primr[8];
  const Real bx_glm = IsMhdCT ? Real(0.0)
                              : (phi_l_orig + Real(0.5) * (phi_r_orig - phi_l_orig) -
                                 Real(0.5) * sp.c_h * (bx_r_orig - bx_l_orig));
  const Real bn_star =
      IsMhdCT ? bx_l_orig
              : ((sp.c_h > Real(0.0)) ? (bx_l_orig + Real(0.5) * (bx_r_orig - bx_l_orig) -
                                         Real(0.5) / sp.c_h * (phi_r_orig - phi_l_orig))
                                      : (Real(0.5) * (bx_l_orig + bx_r_orig)));
  const Real phi_glm = IsMhdCT ? Real(0.0) : (bn_star * (sp.c_h * sp.c_h));

  Real pl_eff[9];
  Real pr_eff[9];
  for (int f = 0; f < 9; ++f) {
    pl_eff[f] = priml[f];
    pr_eff[f] = primr[f];
  }
  if constexpr (IsMhdCT) {
    pl_eff[8] = Real(0.0);
    pr_eff[8] = Real(0.0);
  }
  if constexpr (RiemannMode != HLL) {
    pl_eff[5] = bn_star;
    pr_eff[5] = bn_star;
  }
  /* HLL keeps outer Bx for jump dissipation; HLLD shares GLM bn_star (Mignone 2010 eq. 19). */
  const MHDSideState sl = build_mhd_ideal_side_reg(pl_eff, sp.gamma);
  const MHDSideState sr = build_mhd_ideal_side_reg(pr_eff, sp.gamma);

  const Real flD = sl.rho * sl.vx, frD = sr.rho * sr.vx;
  const Real flS1 = flD * sl.vx + sl.pt - sl.Bx * sl.Bx;
  const Real frS1 = frD * sr.vx + sr.pt - sr.Bx * sr.Bx;
  const Real flS2 = flD * sl.vy - sl.Bx * sl.By;
  const Real frS2 = frD * sr.vy - sr.Bx * sr.By;
  const Real flS3 = flD * sl.vz - sl.Bx * sl.Bz;
  const Real frS3 = frD * sr.vz - sr.Bx * sr.Bz;
  const Real flEtot = (sl.etot + sl.pt) * sl.vx - sl.Bx * sl.Bv;
  const Real frEtot = (sr.etot + sr.pt) * sr.vx - sr.Bx * sr.Bv;
  const Real flEint = dual_energy ? (sl.rho * sl.eint * sl.vx) : Real(0.0);
  const Real frEint = dual_energy ? (sr.rho * sr.eint * sr.vx) : Real(0.0);
  const Real flBy = sl.vx * sl.By - sl.vy * sl.Bx;
  const Real frBy = sr.vx * sr.By - sr.vy * sr.Bx;
  const Real flBz = sl.vx * sl.Bz - sl.vz * sl.Bx;
  const Real frBz = sr.vx * sr.Bz - sr.vz * sr.Bx;

  /* Compile-time pruned HLL path; fBx carries only diffusive jump + bx_glm. */
  if constexpr (RiemannMode == HLL) {
    const Real ap = enzo::max(Real(0.0), enzo::max(sl.lp, sr.lp));
    const Real am = enzo::max(Real(0.0), enzo::max(-sl.lm, -sr.lm));
    const Real denom = ap + am;
    if (denom <= Real(0.0)) {
      fD = Real(0.5) * (flD + frD);
      fS1 = Real(0.5) * (flS1 + frS1);
      fS2 = Real(0.5) * (flS2 + frS2);
      fS3 = Real(0.5) * (flS3 + frS3);
      fEtot = Real(0.5) * (flEtot + frEtot);
      fEint = dual_energy ? (Real(0.5) * (flEint + frEint)) : Real(0.0);
      fBx = bx_glm;
      fBy = Real(0.5) * (flBy + frBy);
      fBz = Real(0.5) * (flBz + frBz);
      fPhi = phi_glm;
    } else {
      const Real inv_d = Real(1.0) / denom;
      const Real ap_am = ap * am;
      fD = (ap * flD + am * frD - ap_am * (sr.rho - sl.rho)) * inv_d;
      fS1 = (ap * flS1 + am * frS1 - ap_am * (sr.rho * sr.vx - sl.rho * sl.vx)) * inv_d;
      fS2 = (ap * flS2 + am * frS2 - ap_am * (sr.rho * sr.vy - sl.rho * sl.vy)) * inv_d;
      fS3 = (ap * flS3 + am * frS3 - ap_am * (sr.rho * sr.vz - sl.rho * sl.vz)) * inv_d;
      fEtot = (ap * flEtot + am * frEtot - ap_am * (sr.etot - sl.etot)) * inv_d;
      fEint = dual_energy
                  ? ((ap * flEint + am * frEint - ap_am * (sr.rho * sr.eint - sl.rho * sl.eint)) *
                     inv_d)
                  : Real(0.0);
      fBx = (-ap_am * (sr.Bx - sl.Bx)) * inv_d + bx_glm;
      fBy = (ap * flBy + am * frBy - ap_am * (sr.By - sl.By)) * inv_d;
      fBz = (ap * flBz + am * frBz - ap_am * (sr.Bz - sl.Bz)) * inv_d;
      fPhi = phi_glm;
    }
    return rk_flux_nonfinite(fD, fS1, fEtot);
  } else {
    /* HLLD (Miyoshi & Kusano 2005) with GLM-consistent interface B_n* */
    const Real Bx = bn_star;
    const Real S_l = enzo::min(sl.vx, sr.vx) - enzo::max(sl.cf, sr.cf);
    const Real S_r = enzo::max(sl.vx, sr.vx) + enzo::max(sl.cf, sr.cf);
    fBx = bx_glm;
    fPhi = phi_glm;

    if (S_l > Real(0.0)) {
      fD = flD;
      fS1 = flS1;
      fS2 = flS2;
      fS3 = flS3;
      fEtot = flEtot;
      fEint = flEint;
      fBy = flBy;
      fBz = flBz;
      return rk_flux_nonfinite(fD, fS1, fEtot);
    }
    if (S_r < Real(0.0)) {
      fD = frD;
      fS1 = frS1;
      fS2 = frS2;
      fS3 = frS3;
      fEtot = frEtot;
      fEint = frEint;
      fBy = frBy;
      fBz = frBz;
      return rk_flux_nonfinite(fD, fS1, fEtot);
    }

    /* Compute contact speed S_M, star total pressure pt_s, and single-star states. */
    const Real denom_sm = (S_r - sr.vx) * sr.rho - (S_l - sl.vx) * sl.rho;
    if (!(denom_sm > Real(0.0))) {
      return 1;
    }
    const Real inv_sm = Real(1.0) / denom_sm;
    const Real S_M =
        ((S_r - sr.vx) * sr.rho * sr.vx - (S_l - sl.vx) * sl.rho * sl.vx - sr.pt + sl.pt) * inv_sm;
    Real pt_s = ((S_r - sr.vx) * sr.rho * sl.pt - (S_l - sl.vx) * sl.rho * sr.pt +
                 sl.rho * sr.rho * (S_r - sr.vx) * (S_l - sl.vx) * (sr.vx - sl.vx)) *
                inv_sm;
    if (sp.low_mach_fix != 0) {
      const Real z_l = (sl.vx - S_l) * sl.rho;
      const Real z_r = (S_r - sr.vx) * sr.rho;
      pt_s = eval_low_mach_pstar(sp.low_mach_fix, sp.low_mach_ceiling, z_l, z_r, inv_sm, sl.pt,
                                 sr.pt, sl.vx, sl.vy, sl.vz, sr.vx, sr.vy, sr.vz, sl.cf, sr.cf);
    }

    const HLLDStarSide ls = compute_hlld_star_side(sl, S_l, S_M, Bx, pt_s, sp);
    const HLLDStarSide rs = compute_hlld_star_side(sr, S_r, S_M, Bx, pt_s, sp);
    if (!(ls.rho_s > Real(0.0) && rs.rho_s > Real(0.0))) {
      return 1;
    }
    const Real sqrt_rho_ls = enzo::sqrt(ls.rho_s);
    const Real sqrt_rho_rs = enzo::sqrt(rs.rho_s);
    const Real S_ls = S_M - enzo::abs(Bx) / sqrt_rho_ls;
    const Real S_rs = S_M + enzo::abs(Bx) / sqrt_rho_rs;

    /* Single-star wave region (S_l <= 0 <= S_ls or S_rs <= 0 <= S_r), scalar SROA form. */
    if ((S_l <= Real(0.0) && S_ls >= Real(0.0)) || (S_rs <= Real(0.0) && S_r >= Real(0.0))) {
      const bool is_left = (S_l <= Real(0.0) && S_ls >= Real(0.0));
      const MHDSideState &side = is_left ? sl : sr;
      const HLLDStarSide &st = is_left ? ls : rs;
      const Real S = is_left ? S_l : S_r;
      fD = (is_left ? flD : frD) + S * (st.rho_s - side.rho);
      fS1 = (sp.low_mach_fix != 0)
                ? (fD * S_M + pt_s - Bx * Bx)
                : ((is_left ? flS1 : frS1) + S * (st.rho_s * S_M - side.rho * side.vx));
      fS2 = (is_left ? flS2 : frS2) + S * (st.rho_s * st.vy_s - side.rho * side.vy);
      fS3 = (is_left ? flS3 : frS3) + S * (st.rho_s * st.vz_s - side.rho * side.vz);
      fEtot = (is_left ? flEtot : frEtot) + S * (st.etot_s - side.etot);
      fEint =
          dual_energy
              ? ((is_left ? flEint : frEint) + S * (st.rho_s * side.eint - side.rho * side.eint))
              : Real(0.0);
      fBy = (is_left ? flBy : frBy) + S * (st.By_s - side.By);
      fBz = (is_left ? flBz : frBz) + S * (st.Bz_s - side.Bz);
      return rk_flux_nonfinite(fD, fS1, fEtot);
    }

    /* Rotational double-star (U_**) jump across Alfven waves weighted by sqrt(rho_*). */
    const Real rho_savg = sqrt_rho_ls + sqrt_rho_rs;
    if (!(rho_savg > Real(0.0))) {
      return 1;
    }
    const Real inv_savg = Real(1.0) / rho_savg;
    const Real sgn_bx = static_cast<Real>(enzo::sign(Bx));
    const Real sqrt_prod = sqrt_rho_ls * sqrt_rho_rs;
    const Real vy_ss =
        (sqrt_rho_ls * ls.vy_s + sqrt_rho_rs * rs.vy_s + (rs.By_s - ls.By_s) * sgn_bx) * inv_savg;
    const Real vz_ss =
        (sqrt_rho_ls * ls.vz_s + sqrt_rho_rs * rs.vz_s + (rs.Bz_s - ls.Bz_s) * sgn_bx) * inv_savg;
    const Real By_ss =
        (sqrt_rho_ls * rs.By_s + sqrt_rho_rs * ls.By_s + sqrt_prod * (rs.vy_s - ls.vy_s) * sgn_bx) *
        inv_savg;
    const Real Bz_ss =
        (sqrt_rho_ls * rs.Bz_s + sqrt_rho_rs * ls.Bz_s + sqrt_prod * (rs.vz_s - ls.vz_s) * sgn_bx) *
        inv_savg;
    const Real Bv_ss = S_M * Bx + vy_ss * By_ss + vz_ss * Bz_ss;

    /* Double-star flux F_K + S_* U_** - (S_* - S) U_* - S U_K; returns 1 on NaN/wave error. */
    if ((S_ls <= Real(0.0) && S_M >= Real(0.0)) || (S_M <= Real(0.0) && S_rs >= Real(0.0))) {
      const bool is_left = (S_ls <= Real(0.0) && S_M >= Real(0.0));
      const MHDSideState &side = is_left ? sl : sr;
      const HLLDStarSide &st = is_left ? ls : rs;
      const Real S = is_left ? S_l : S_r;
      const Real S_star = is_left ? S_ls : S_rs;
      const Real dS = S_star - S;
      const Real etot_ss = is_left ? (ls.etot_s - sqrt_rho_ls * (ls.Bv_s - Bv_ss) * sgn_bx)
                                   : (rs.etot_s + sqrt_rho_rs * (rs.Bv_s - Bv_ss) * sgn_bx);
      fD = (is_left ? flD : frD) + S * (st.rho_s - side.rho);
      fS1 = (sp.low_mach_fix != 0)
                ? (fD * S_M + pt_s - Bx * Bx)
                : ((is_left ? flS1 : frS1) + S * (st.rho_s * S_M - side.rho * side.vx));
      fS2 = (is_left ? flS2 : frS2) + S_star * (st.rho_s * vy_ss) - dS * (st.rho_s * st.vy_s) -
            S * (side.rho * side.vy);
      fS3 = (is_left ? flS3 : frS3) + S_star * (st.rho_s * vz_ss) - dS * (st.rho_s * st.vz_s) -
            S * (side.rho * side.vz);
      fEtot = (is_left ? flEtot : frEtot) + S_star * etot_ss - dS * st.etot_s - S * side.etot;
      fEint =
          dual_energy
              ? ((is_left ? flEint : frEint) + S * (st.rho_s * side.eint - side.rho * side.eint))
              : Real(0.0);
      fBy = (is_left ? flBy : frBy) + S_star * By_ss - dS * st.By_s - S * side.By;
      fBz = (is_left ? flBz : frBz) + S_star * Bz_ss - dS * st.Bz_s - S * side.Bz;
      return rk_flux_nonfinite(fD, fS1, fEtot);
    }
    return 1;
  }
}

/* Loads floored ideal-gas thermal pressure (`eos_type == 0, gamma > 1`) at `cell` in code
   units without fetching full swept primitive vectors (used on guard cells for CW84 shock
   flattening). Template parameter `IsMHD` deducts `B^2/(2*rho)` when `!dual_energy`. */
template <bool IsMHD>
inline Real load_swept_ideal_pressure(const RkGridDesc &gd, std::size_t cell,
                                      const RkStageParams &sp, Real p_floor_base) noexcept {
  const auto &eq = sp.eq;
  const Real *slab = gd.baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const Real rho = load_bf(slab, fs, gd.bf_map[eq.iden], cell);
  Real eint = Real(0.0);
  if (eq.dual_energy) {
    eint = load_bf(slab, fs, gd.bf_map[eq.ieint], cell);
  } else {
    const Real vx = load_bf(slab, fs, gd.bf_map[eq.ivx], cell);
    const Real vy = load_bf(slab, fs, gd.bf_map[eq.ivy], cell);
    const Real vz = load_bf(slab, fs, gd.bf_map[eq.ivz], cell);
    eint = load_bf(slab, fs, gd.bf_map[eq.ietot], cell) - Real(0.5) * (vx * vx + vy * vy + vz * vz);
    if constexpr (IsMHD) {
      const Real bx = load_bf(slab, fs, gd.bf_map[eq.iBx], cell);
      const Real by = load_bf(slab, fs, gd.bf_map[eq.iBy], cell);
      const Real bz = load_bf(slab, fs, gd.bf_map[eq.iBz], cell);
      eint -= Real(0.5) * (bx * bx + by * by + bz * bz) / rho;
    }
  }
  const Real gm1 = sp.gamma - Real(1.0);
  const Real p_floor = enzo::max(gd.min_coeff * rho * rho * gm1, p_floor_base);
  return enzo::max(gm1 * rho * eint, p_floor);
}

/* Loads floored thermal pressure at `cell` for multidimensional carbuncle sensing across
   ideal-gas and general EOS modes (Hydro or Dedner MHD). */
inline Real load_cell_pressure_carbuncle(const RkGridDesc &gd, std::size_t cell,
                                         const RkStageParams &sp, Real p_floor_base) noexcept {
  if (sp.eos_p.eos_type == 0 && sp.gamma > Real(1.0)) {
    return sp.eq.is_mhd ? load_swept_ideal_pressure<true>(gd, cell, sp, p_floor_base)
                        : load_swept_ideal_pressure<false>(gd, cell, sp, p_floor_base);
  }
  Real tmp[kMaxRkCoreEq] = {};
  load_swept_core_prim(gd, cell, 0, sp, tmp);
  return prim_uses_pressure(sp) ? enzo::max(tmp[1], p_floor_base) : p_floor_base;
}

/* Computes the multidimensional shock pressure-jump HLLC/HLLD -> HLL blending weight
   alpha in [0, 1] at face `f_idx` along `axis` (Nishikawa & Kitamura 2008; Sanders et al.
   1998 H-correction). Returns 0 immediately when disabled, in 1D, or in fallback mode so
   default runs perform zero transverse neighbor loads. */
ENZO_NOINLINE inline Real compute_carbuncle_hll_alpha(const RkGridDesc &gd, int base_i, int base_j,
                                                      int base_k, int axis, int f_idx,
                                                      const RkStageParams &sp) noexcept {
  if (sp.carbuncle_fix == 0 || gd.rank <= 1 || sp.fallback != 0 || !prim_uses_pressure(sp)) {
    return Real(0.0);
  }
  const int d0 = gd.dims[0];
  const int d1 = gd.dims[1];
  const std::size_t strides[3] = {std::size_t(1), static_cast<std::size_t>(d0),
                                  static_cast<std::size_t>(d0) * static_cast<std::size_t>(d1)};
  int coords[3] = {base_i, base_j, base_k};
  const int c_l = f_idx + gd.start[axis] - 1;
  int g_lo_n = 0, g_hi_n = gd.dims[axis] - 1;
  populated_axis_bounds(gd, axis, g_lo_n, g_hi_n);
  coords[axis] = clamp_populated_pos(c_l, g_lo_n, g_hi_n);
  const std::size_t idx_l = (static_cast<std::size_t>(coords[2]) * static_cast<std::size_t>(d1) +
                             static_cast<std::size_t>(coords[1])) *
                                static_cast<std::size_t>(d0) +
                            static_cast<std::size_t>(coords[0]);
  coords[axis] = clamp_populated_pos(c_l + 1, g_lo_n, g_hi_n);
  const std::size_t idx_r = (static_cast<std::size_t>(coords[2]) * static_cast<std::size_t>(d1) +
                             static_cast<std::size_t>(coords[1])) *
                                static_cast<std::size_t>(d0) +
                            static_cast<std::size_t>(coords[0]);

  const Real p_fl = effective_p_floor(sp);
  const Real p_l = load_cell_pressure_carbuncle(gd, idx_l, sp, p_fl);
  const Real p_r = load_cell_pressure_carbuncle(gd, idx_r, sp, p_fl);
  Real r_max = pressure_jump_ratio(p_l, p_r, p_fl);

  // Check compression across the normal face first, then scan transverse H-stencil edges.
  const auto &eq = sp.eq;
  const int v_fields[3] = {gd.bf_map[eq.ivx], gd.bf_map[eq.ivy], gd.bf_map[eq.ivz]};
  const Real *slab = gd.baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const int f_vn = v_fields[axis];
  bool compressing =
      (f_vn >= 0) && (load_bf(slab, fs, f_vn, idx_r) < load_bf(slab, fs, f_vn, idx_l));

  // Scan +/-1 neighbors on each active transverse axis so Quirk-type shocks trigger HLL.
  for (int step = 1; step <= 2; ++step) {
    const int ta = (axis + step) % 3;
    if (ta >= gd.rank || gd.dims[ta] <= 1) {
      continue;
    }
    int g_lo_t = 0, g_hi_t = gd.dims[ta] - 1;
    populated_axis_bounds(gd, ta, g_lo_t, g_hi_t);
    const int ct = coords[ta];
    const int ct_m = clamp_populated_pos(ct - 1, g_lo_t, g_hi_t);
    const int ct_p = clamp_populated_pos(ct + 1, g_lo_t, g_hi_t);
    const std::ptrdiff_t dm =
        static_cast<std::ptrdiff_t>(ct_m - ct) * static_cast<std::ptrdiff_t>(strides[ta]);
    const std::ptrdiff_t dp =
        static_cast<std::ptrdiff_t>(ct_p - ct) * static_cast<std::ptrdiff_t>(strides[ta]);
    const std::size_t lm = static_cast<std::size_t>(static_cast<std::ptrdiff_t>(idx_l) + dm);
    const std::size_t lp = static_cast<std::size_t>(static_cast<std::ptrdiff_t>(idx_l) + dp);
    const std::size_t rm = static_cast<std::size_t>(static_cast<std::ptrdiff_t>(idx_r) + dm);
    const std::size_t rp = static_cast<std::size_t>(static_cast<std::ptrdiff_t>(idx_r) + dp);
    const Real p_lm = load_cell_pressure_carbuncle(gd, lm, sp, p_fl);
    const Real p_lp = load_cell_pressure_carbuncle(gd, lp, sp, p_fl);
    const Real p_rm = load_cell_pressure_carbuncle(gd, rm, sp, p_fl);
    const Real p_rp = load_cell_pressure_carbuncle(gd, rp, sp, p_fl);
    r_max = enzo::max(r_max, enzo::max(pressure_jump_ratio(p_lm, p_l, p_fl),
                                       pressure_jump_ratio(p_lp, p_l, p_fl)));
    r_max = enzo::max(r_max, enzo::max(pressure_jump_ratio(p_rm, p_r, p_fl),
                                       pressure_jump_ratio(p_rp, p_r, p_fl)));
    const int f_vt = v_fields[ta];
    if (!compressing && f_vt >= 0) {
      compressing = (load_bf(slab, fs, f_vt, lp) < load_bf(slab, fs, f_vt, lm)) ||
                    (load_bf(slab, fs, f_vt, rp) < load_bf(slab, fs, f_vt, rm));
    }
  }
  return carbuncle_blend_weight(r_max, compressing);
}

/* Compile-time specialized 1D interface flux evaluator for ideal-gas Hydro (`IsMHD=false`,
   5 core vars) and Dedner MHD (`IsMHD=true`, 9 core vars) at face `f_idx` along `axis`.
   Reconstructs left/right states via PLM or 6-cell PPM/WENO3/WENO5/PPM5/MP5 (primitive or
   characteristic-projected when `CharProj=true`), enforces density/pressure floors, solves the
   register-resident Riemann problem (maxLOCAL = 0 for GPU SROA), and unpermutes directional
   momentum/B-field fluxes into `flux_out` (code units). Returns 0 on success or non-zero on
   Riemann failure. */
// Plain value-returning 6-cell HP reconstruction helpers (no [&] captures) so LLVM OpenMP
// GPU offload keeps all locals register-resident instead of globalizing them via
// __kmpc_alloc_shared -> CUDA device malloc().
struct RkReconPair {
  Real l;
  Real r;
};

inline RkReconPair rk_reconstruct_6cell_pair(int recon_val, Real q0, Real q1, Real q2, Real q3,
                                             Real q4, Real q5, Real flat_l, Real flat_r,
                                             bool shock_l, bool shock_r, Real theta, Real sl,
                                             Real sr) noexcept {
  RkReconPair out{Real(0.0), Real(0.0)};
  Real dummy_r = Real(0.0);
  Real dummy_l = Real(0.0);
  if (shock_l) {
    out.l = plm_left_state(q1, q2, q3, theta);
  } else {
    hp::reconstruct_scalar_hp(recon_val, q0, q1, q2, q3, q4, flat_l, out.l, dummy_r, theta, sl);
  }
  if (shock_r) {
    out.r = plm_right_state(q2, q3, q4, theta);
  } else {
    hp::reconstruct_scalar_hp(recon_val, q1, q2, q3, q4, q5, flat_r, dummy_l, out.r, theta, sr);
  }
  return out;
}

inline RkReconPair rk_reconstruct_6cell_bf_pair(const Real *slab, std::size_t fs, int bf,
                                                const std::size_t cs[6], int recon_val, Real flat_l,
                                                Real flat_r, bool shock_l, bool shock_r,
                                                Real theta) noexcept {
  return rk_reconstruct_6cell_pair(
      recon_val, load_bf(slab, fs, bf, cs[0]), load_bf(slab, fs, bf, cs[1]),
      load_bf(slab, fs, bf, cs[2]), load_bf(slab, fs, bf, cs[3]), load_bf(slab, fs, bf, cs[4]),
      load_bf(slab, fs, bf, cs[5]), flat_l, flat_r, shock_l, shock_r, theta, Real(0.0), Real(0.0));
}

template <bool IsMHD, int ReconMode, int RiemannMode, bool CharProj = false, bool IsMhdCT = false>
inline int eval_interface_core_flux_fast(const RkGridDesc &gd, int base_i, int base_j, int base_k,
                                         int axis, int f_idx, const RkStageParams &sp,
                                         Real flux_out[kMaxRkCoreEq],
                                         bool *force_plm_out = nullptr) noexcept {
  if (force_plm_out != nullptr) {
    *force_plm_out = false;
  }
  // Step 1: Compute axis stride, base cell offset, and clamped populated stencil bounds.
  const auto &eq = sp.eq;
  const int d0 = gd.dims[0];
  const int d1 = gd.dims[1];
  const int line_dim = gd.dims[axis];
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
  int g_lo = 0, g_hi = line_dim - 1;
  populated_axis_bounds(gd, axis, g_lo, g_hi);
  const int eff_g = (gd.eff_nghost > 0) ? gd.eff_nghost : gd.start[axis];
  const int c_l = f_idx + gd.start[axis] - 1;
  const Real p_floor_base = effective_p_floor(sp);

  auto cell_at = [base_cell, s_axis, g_lo, g_hi](int pos) noexcept -> std::size_t {
    const int cp = clamp_populated_pos(pos, g_lo, g_hi);
    return base_cell + static_cast<std::size_t>(cp) * s_axis;
  };

  Real priml[kMaxRkCoreEq] = {};
  Real primr[kMaxRkCoreEq] = {};
  const bool wb_active = is_well_balanced_active(gd, sp, axis);
  const Real h_phys = wb_active ? static_cast<Real>(gd.a * gd.cell_width[axis]) : Real(0.0);

  // Step 2: Reconstruct left/right primitive states along `axis` (PLM, CharProj, or 6-cell).
  if constexpr (!CharProj && ReconMode == PLM) {
    const std::size_t c0 = cell_at(c_l - 1);
    const std::size_t c1 = cell_at(c_l);
    const std::size_t c2 = cell_at(c_l + 1);
    const std::size_t c3 = cell_at(c_l + 2);
    const Real th = sp.theta_limiter;
    Real r4[4] = {};
    Real p4[4] = {};
    if constexpr (!IsMHD) {
      Real q0[5], q1[5], q2[5], q3[5];
      load_swept_ideal_hydro5(gd, c0, axis, sp, p_floor_base, q0);
      load_swept_ideal_hydro5(gd, c1, axis, sp, p_floor_base, q1);
      load_swept_ideal_hydro5(gd, c2, axis, sp, p_floor_base, q2);
      load_swept_ideal_hydro5(gd, c3, axis, sp, p_floor_base, q3);
      for (int f = 0; f < 5; ++f) {
        if (wb_active && f == 1) {
          continue;
        }
        priml[f] = plm_left_state(q0[f], q1[f], q2[f], th);
        primr[f] = plm_right_state(q1[f], q2[f], q3[f], th);
      }
      if (wb_active) {
        r4[0] = q0[0];
        r4[1] = q1[0];
        r4[2] = q2[0];
        r4[3] = q3[0];
        p4[0] = q0[1];
        p4[1] = q1[1];
        p4[2] = q2[1];
        p4[3] = q3[1];
      }
    } else {
      // Load ideal-gas MHD swept 9-variable stencil for component-wise PLM.
      Real q0[9], q1[9], q2[9], q3[9];
      load_swept_ideal_mhd9(gd, c0, axis, sp, p_floor_base, q0);
      load_swept_ideal_mhd9(gd, c1, axis, sp, p_floor_base, q1);
      load_swept_ideal_mhd9(gd, c2, axis, sp, p_floor_base, q2);
      load_swept_ideal_mhd9(gd, c3, axis, sp, p_floor_base, q3);
      for (int f = 0; f < 9; ++f) {
        if (wb_active && f == 1) {
          continue;
        }
        if constexpr (IsMhdCT) {
          if (f == 5 || f == 8) {
            continue;
          }
        }
        priml[f] = plm_left_state(q0[f], q1[f], q2[f], th);
        primr[f] = plm_right_state(q1[f], q2[f], q3[f], th);
      }
      if constexpr (IsMhdCT) {
        const Real bn_face =
            ct::load_staggered_face_bn(gd, axis, base_i, base_j, base_k, f_idx,
                                       sp.ct_method == CT_FourthOrder && sp.fallback == 0);
        priml[5] = bn_face;
        primr[5] = bn_face;
        priml[8] = Real(0.0);
        primr[8] = Real(0.0);
      }
      if (wb_active) {
        r4[0] = q0[0];
        r4[1] = q1[0];
        r4[2] = q2[0];
        r4[3] = q3[0];
        p4[0] = q0[1];
        p4[1] = q1[1];
        p4[2] = q2[1];
        p4[3] = q3[1];
      }
    }
    if (wb_active) {
      // Reconstruct hydrostatic pressure perturbation around peq_l_r / peq_r_l.
      const Real *g_axis = gd.accel_slab + static_cast<std::size_t>(axis) * gd.accel_stride;
      const Real g4[4] = {g_axis[c0], g_axis[c1], g_axis[c2], g_axis[c3]};
      Real dp_l[5] = {}, dp_r[5] = {};
      Real peq_l_r = Real(0.0), peq_l_l = Real(0.0), peq_r_r = Real(0.0), peq_r_l = Real(0.0);
      const Real rl5[5] = {r4[0], r4[0], r4[1], r4[2], r4[2]};
      const Real pl5[5] = {p4[0], p4[0], p4[1], p4[2], p4[2]};
      const Real gl5[5] = {g4[0], g4[0], g4[1], g4[2], g4[2]};
      hp::build_hydrostatic_dp_stencil(rl5, pl5, gl5, h_phys, dp_l, peq_l_r, peq_l_l);
      const Real rr5[5] = {r4[1], r4[1], r4[2], r4[3], r4[3]};
      const Real pr5[5] = {p4[1], p4[1], p4[2], p4[3], p4[3]};
      const Real gr5[5] = {g4[1], g4[1], g4[2], g4[3], g4[3]};
      hp::build_hydrostatic_dp_stencil(rr5, pr5, gr5, h_phys, dp_r, peq_r_r, peq_r_l);
      priml[1] = plm_left_state(dp_l[1], Real(0.0), dp_l[3], th) + peq_l_r;
      primr[1] = plm_right_state(dp_r[1], Real(0.0), dp_r[3], th) + peq_r_l;
    }
  } else if constexpr (CharProj && !IsMHD && ReconMode == PLM) {
    /* Lean 4-cell, 5-variable char-projected PLM for ideal-gas Hydro (single-pass load). */
    const std::size_t cs[4] = {cell_at(c_l - 1), cell_at(c_l), cell_at(c_l + 1), cell_at(c_l + 2)};
    Real ps[4][5];
    for (int m = 0; m < 4; ++m) {
      load_swept_ideal_hydro5(gd, cs[m], axis, sp, p_floor_base, ps[m]);
    }
    Real g4[4] = {};
    if (wb_active) {
      // Reconstruct hydrostatic pressure perturbation around peq_l_r / peq_r_l.
      const Real *g_axis = gd.accel_slab + static_cast<std::size_t>(axis) * gd.accel_stride;
      for (int m = 0; m < 4; ++m) {
        g4[m] = g_axis[cs[m]];
      }
    }
    const int map_c[5] = {0, 4, 1, 2, 3};
    for (int side = 0; side < 2; ++side) {
      const int ctr = 1 + side;
      Real *out = (side == 0) ? priml : primr;
      const Real rho0 = enzo::max(ps[ctr][0], sp.small_rho);
      const Real p0 = enzo::max(ps[ctr][1], p_floor_base);
      Real dp5[5] = {};
      Real peq_r = Real(0.0), peq_l = Real(0.0);
      if (wb_active) {
        const Real r5[5] = {ps[ctr - 1][0], ps[ctr - 1][0], ps[ctr][0], ps[ctr + 1][0],
                            ps[ctr + 1][0]};
        const Real p5[5] = {ps[ctr - 1][1], ps[ctr - 1][1], p0, ps[ctr + 1][1], ps[ctr + 1][1]};
        const Real g5[5] = {g4[ctr - 1], g4[ctr - 1], g4[ctr], g4[ctr + 1], g4[ctr + 1]};
        hp::build_hydrostatic_dp_stencil(r5, p5, g5, h_phys, dp5, peq_r, peq_l);
      }
      const Real cs0 = enzo::sqrt(enzo::max(sp.gamma * p0 / rho0, Real(1.0e-30)));
      const Real dWm[5] = {ps[ctr - 1][0] - ps[ctr][0], ps[ctr - 1][2] - ps[ctr][2],
                           ps[ctr - 1][3] - ps[ctr][3], ps[ctr - 1][4] - ps[ctr][4],
                           wb_active ? dp5[1] : (ps[ctr - 1][1] - p0)};
      const Real dWp_in[5] = {ps[ctr + 1][0] - ps[ctr][0], ps[ctr + 1][2] - ps[ctr][2],
                              ps[ctr + 1][3] - ps[ctr][3], ps[ctr + 1][4] - ps[ctr][4],
                              wb_active ? dp5[3] : (ps[ctr + 1][1] - p0)};
      Real wm[5], wp_in[5], w_slope[5];
      hp::hd_prim_to_char5(dWm, rho0, cs0, wm);
      hp::hd_prim_to_char5(dWp_in, rho0, cs0, wp_in);
      for (int c = 0; c < 5; ++c) {
        Real qp = Real(0.0), qm = Real(0.0);
        hp::reconstruct_scalar_hp(PLM, Real(0.0), wm[c], Real(0.0), wp_in[c], Real(0.0), Real(0.0),
                                  qp, qm, sp.theta_limiter, Real(0.0));
        w_slope[c] = qp;
      }
      Real dWp[5];
      hp::hd_char5_to_prim(w_slope, rho0, cs0, dWp);
      for (int f = 0; f < 5; ++f) {
        // Reconstruct pressure perturbation dp around peq or fall back to full scalar.
        if (wb_active && f == 1) {
          const Real hdq =
              hp::plm_enforce_prim_monotonicity(dp5[1], Real(0.0), dp5[3], dWp[map_c[1]]);
          out[1] = (side == 0) ? (peq_r + hdq) : (peq_l - hdq);
        } else {
          const Real q_c = (f == 1) ? p0 : ps[ctr][f];
          const Real hdq =
              hp::plm_enforce_prim_monotonicity(ps[ctr - 1][f], q_c, ps[ctr + 1][f], dWp[map_c[f]]);
          out[f] = (side == 0) ? (q_c + hdq) : (q_c - hdq);
        }
      }
    }
  } else if constexpr (CharProj && !IsMHD) {
    /* Lean 6-cell, 5-variable characteristic-projected PPM/WENO3/WENO5/PPM5/MP5 for Hydro. */
    const int recon_val = (ReconMode >= 0) ? ReconMode : sp.recon;
    const std::size_t cs[6] = {cell_at(c_l - 2), cell_at(c_l - 1), cell_at(c_l),
                               cell_at(c_l + 1), cell_at(c_l + 2), cell_at(c_l + 3)};
    Real ps[6][5];
    for (int m = 0; m < 6; ++m) {
      load_swept_ideal_hydro5(gd, cs[m], axis, sp, p_floor_base, ps[m]);
    }
    Real dp_side[2][5] = {};
    Real peq_r_side[2] = {};
    Real peq_l_side[2] = {};
    if (wb_active) {
      // Reconstruct hydrostatic pressure perturbation around peq_l_r / peq_r_l.
      const Real *g_axis = gd.accel_slab + static_cast<std::size_t>(axis) * gd.accel_stride;
      Real g6[6] = {};
      for (int m = 0; m < 6; ++m) {
        g6[m] = g_axis[cs[m]];
      }
      for (int side = 0; side < 2; ++side) {
        Real r5[5], p5[5], g5[5];
        for (int m = 0; m < 5; ++m) {
          r5[m] = ps[m + side][0];
          p5[m] = (m == 2) ? enzo::max(ps[m + side][1], p_floor_base) : ps[m + side][1];
          g5[m] = g6[m + side];
        }
        hp::build_hydrostatic_dp_stencil(r5, p5, g5, h_phys, dp_side[side], peq_r_side[side],
                                         peq_l_side[side]);
      }
    }

    // Compute CW84 shock flattening coefficients for left (c_l) and right (c_l+1) cells.
    const bool do_flat =
        ((recon_val == PPM && sp.ppm_flattening != 0) ||
         ((recon_val == WENO3 || recon_val == WENO5 || recon_val == PPM5 || recon_val == MP5) &&
          sp.use_shock_flat != 0));
    Real flat_l = Real(0.0);
    Real flat_r = Real(0.0);
    if (do_flat) {
      const std::size_t clo = cell_at(c_l - 3);
      const std::size_t chi = cell_at(c_l + 4);
      const Real p_lo = load_swept_ideal_pressure<false>(gd, clo, sp, p_floor_base);
      const Real p_hi = load_swept_ideal_pressure<false>(gd, chi, sp, p_floor_base);
      const Real ft_l =
          hp::cw84_flattening_factor(ps[0][1], ps[1][1], ps[3][1], ps[4][1], ps[1][2], ps[3][2]);
      const Real ft_r =
          hp::cw84_flattening_factor(ps[1][1], ps[2][1], ps[4][1], ps[5][1], ps[2][2], ps[4][2]);
      const Real ft_lm1 =
          (c_l - 3 >= g_lo)
              ? hp::cw84_flattening_factor(p_lo, ps[0][1], ps[2][1], ps[3][1], ps[0][2], ps[2][2])
              : ft_l;
      const Real ft_rp1 =
          (c_l + 4 <= g_hi)
              ? hp::cw84_flattening_factor(ps[2][1], ps[3][1], ps[5][1], p_hi, ps[3][2], ps[5][2])
              : ft_r;
      const int c_r = c_l + 1;
      flat_l = (eff_g < 4 && (c_l <= gd.start[axis] || c_l >= gd.end[axis]))
                   ? ft_l
                   : enzo::max(ft_l, (ps[3][1] < ps[1][1]) ? ft_r : ft_lm1);
      flat_r = (eff_g < 4 && (c_r <= gd.start[axis] || c_r >= gd.end[axis]))
                   ? ft_r
                   : enzo::max(ft_r, (ps[4][1] < ps[2][1]) ? ft_rp1 : ft_l);
    }

    // Compute optional PPM contact-discontinuity steepening factors eta for left/right cells.
    Real steep_l = Real(0.0);
    Real steep_r = Real(0.0);
    if constexpr (ReconMode == PPM || ReconMode < 0) {
      if (recon_val == PPM && sp.ppm_steepening != 0) {
        steep_l = hp::ppm_steepen_eta(ps[0][0], ps[1][0], ps[2][0], ps[3][0], ps[4][0], ps[1][1],
                                      ps[3][1], sp.gamma);
        steep_r = hp::ppm_steepen_eta(ps[1][0], ps[2][0], ps[3][0], ps[4][0], ps[5][0], ps[2][1],
                                      ps[4][1], sp.gamma);
      }
    }

    const int map_c[5] = {0, 4, 1, 2, 3};
    for (int side = 0; side < 2; ++side) {
      const int off = side;
      const int ctr = 2 + side;
      const Real flat_s = (side == 0) ? flat_l : flat_r;
      const Real steep_s = (side == 0) ? steep_l : steep_r;
      Real *out = (side == 0) ? priml : primr;
      const Real rho0 = enzo::max(ps[ctr][0], sp.small_rho);
      const Real p0 = enzo::max(ps[ctr][1], p_floor_base);
      // Highly supersonic WENO fallback: bypass characteristic projection when p << rho*v^2.
      if constexpr (ReconMode == WENO3 || ReconMode == WENO5 || ReconMode < 0) {
        if (recon_val == WENO3 || recon_val == WENO5) {
          const Real p_st_max = enzo::max(enzo::max(ps[off][1], ps[off + 1][1]),
                                          enzo::max(p0, enzo::max(ps[off + 3][1], ps[off + 4][1])));
          const Real v2_c =
              ps[ctr][2] * ps[ctr][2] + ps[ctr][3] * ps[ctr][3] + ps[ctr][4] * ps[ctr][4];
          if (p_st_max < Real(1.0e-3) * rho0 * v2_c) {
            for (int f = 0; f < 5; ++f) {
              Real qp = Real(0.0), qm = Real(0.0);
              // Blend reconstructed pressure perturbation toward zero under shock flattening.
              // Reconstruct pressure perturbation dp around peq or fall back to full scalar.
              if (wb_active && f == 1) {
                hp::reconstruct_scalar_hp(recon_val, dp_side[side][0], dp_side[side][1], Real(0.0),
                                          dp_side[side][3], dp_side[side][4], Real(0.0), qp, qm,
                                          sp.theta_limiter, Real(0.0));
                hp::weno_enforce_prim_bounds(dp_side[side][0], dp_side[side][1], Real(0.0),
                                             dp_side[side][3], dp_side[side][4], qp, qm);
                if (flat_s > Real(0.0)) {
                  qp *= (Real(1.0) - flat_s);
                  qm *= (Real(1.0) - flat_s);
                }
                out[1] = (side == 0) ? (peq_r_side[side] + qp) : (peq_l_side[side] + qm);
              } else {
                const Real q_c = (f == 1) ? p0 : ps[ctr][f];
                hp::reconstruct_scalar_hp(recon_val, ps[off][f], ps[off + 1][f], q_c,
                                          ps[off + 3][f], ps[off + 4][f], Real(0.0), qp, qm,
                                          sp.theta_limiter, Real(0.0));
                hp::weno_enforce_prim_bounds(ps[off][f], ps[off + 1][f], q_c, ps[off + 3][f],
                                             ps[off + 4][f], qp, qm);
                if (flat_s > Real(0.0)) {
                  qp = flat_s * q_c + (Real(1.0) - flat_s) * qp;
                  qm = flat_s * q_c + (Real(1.0) - flat_s) * qm;
                }
                out[f] = (side == 0) ? qp : qm;
              }
            }
            continue;
          }
        }
      }
      // Project 5-cell primitive differences into characteristic fields and reconstruct.
      const Real cs0 = enzo::sqrt(enzo::max(sp.gamma * p0 / rho0, Real(1.0e-30)));
      Real w_st[5][5];
      for (int m = 0; m < 5; ++m) {
        const Real dp_m = wb_active ? dp_side[side][m] : (ps[m + off][1] - p0);
        const Real dW[5] = {ps[m + off][0] - ps[ctr][0], ps[m + off][2] - ps[ctr][2],
                            ps[m + off][3] - ps[ctr][3], ps[m + off][4] - ps[ctr][4], dp_m};
        hp::hd_prim_to_char5(dW, rho0, cs0, w_st[m]);
      }
      Real wp[5], wm[5];
      for (int c = 0; c < 5; ++c) {
        hp::reconstruct_scalar_hp(recon_val, w_st[0][c], w_st[1][c], w_st[2][c], w_st[3][c],
                                  w_st[4][c], Real(0.0), wp[c], wm[c], sp.theta_limiter, Real(0.0));
      }
      Real dWp[5], dWm[5];
      hp::hd_char5_to_prim(wp, rho0, cs0, dWp);
      hp::hd_char5_to_prim(wm, rho0, cs0, dWm);
      // Enforce primitive monotonicity/steepening/flattening bounds on projected states.
      for (int f = 0; f < 5; ++f) {
        // Reconstruct pressure perturbation dp around peq or fall back to full scalar.
        if (wb_active && f == 1) {
          Real qp = dWp[map_c[1]];
          Real qm = dWm[map_c[1]];
          // Apply non-WB primitive bounds and optional shock flattening for slot f.
          if constexpr (ReconMode == WENO3 || ReconMode == WENO5) {
            hp::weno_enforce_prim_bounds(dp_side[side][0], dp_side[side][1], Real(0.0),
                                         dp_side[side][3], dp_side[side][4], qp, qm);
          } else if constexpr (ReconMode == MP5) {
            hp::mp5_enforce_prim_bounds(dp_side[side][0], dp_side[side][1], Real(0.0),
                                        dp_side[side][3], dp_side[side][4], qp, qm);
          } else if constexpr (ReconMode == PPM || ReconMode == PPM5) {
            hp::ppm_enforce_prim_monotonicity(dp_side[side][0], dp_side[side][1], Real(0.0),
                                              dp_side[side][3], dp_side[side][4], qp, qm);
          } else {
            if (recon_val == WENO3 || recon_val == WENO5) {
              hp::weno_enforce_prim_bounds(dp_side[side][0], dp_side[side][1], Real(0.0),
                                           dp_side[side][3], dp_side[side][4], qp, qm);
            } else if (recon_val == MP5) {
              hp::mp5_enforce_prim_bounds(dp_side[side][0], dp_side[side][1], Real(0.0),
                                          dp_side[side][3], dp_side[side][4], qp, qm);
            } else {
              hp::ppm_enforce_prim_monotonicity(dp_side[side][0], dp_side[side][1], Real(0.0),
                                                dp_side[side][3], dp_side[side][4], qp, qm);
            }
          }
          if (flat_s > Real(0.0)) {
            qp *= (Real(1.0) - flat_s);
            qm *= (Real(1.0) - flat_s);
          }
          out[1] = (side == 0) ? (peq_r_side[side] + qp) : (peq_l_side[side] + qm);
          continue;
        }
        const Real q_c = (f == 1) ? p0 : ps[ctr][f];
        Real qp = q_c + dWp[map_c[f]];
        Real qm = q_c + dWm[map_c[f]];
        // Apply non-WB primitive bounds and optional shock flattening for slot f.
        if constexpr (ReconMode == WENO3 || ReconMode == WENO5) {
          hp::weno_enforce_prim_bounds(ps[off][f], ps[off + 1][f], q_c, ps[off + 3][f],
                                       ps[off + 4][f], qp, qm);
        } else if constexpr (ReconMode == MP5) {
          hp::mp5_enforce_prim_bounds(ps[off][f], ps[off + 1][f], q_c, ps[off + 3][f],
                                      ps[off + 4][f], qp, qm);
        } else if constexpr (ReconMode == PPM || ReconMode == PPM5) {
          if constexpr (ReconMode == PPM) {
            if (f == 0 && steep_s > Real(0.0)) {
              hp::ppm_apply_contact_steepening(ps[off][0], ps[off + 1][0], q_c, ps[off + 3][0],
                                               ps[off + 4][0], steep_s, qp, qm);
            }
          }
          hp::ppm_enforce_prim_monotonicity(ps[off][f], ps[off + 1][f], q_c, ps[off + 3][f],
                                            ps[off + 4][f], qp, qm);
        } else {
          if (recon_val == WENO3 || recon_val == WENO5) {
            hp::weno_enforce_prim_bounds(ps[off][f], ps[off + 1][f], q_c, ps[off + 3][f],
                                         ps[off + 4][f], qp, qm);
          } else if (recon_val == MP5) {
            hp::mp5_enforce_prim_bounds(ps[off][f], ps[off + 1][f], q_c, ps[off + 3][f],
                                        ps[off + 4][f], qp, qm);
          } else {
            if (f == 0 && steep_s > Real(0.0)) {
              hp::ppm_apply_contact_steepening(ps[off][0], ps[off + 1][0], q_c, ps[off + 3][0],
                                               ps[off + 4][0], steep_s, qp, qm);
            }
            hp::ppm_enforce_prim_monotonicity(ps[off][f], ps[off + 1][f], q_c, ps[off + 3][f],
                                              ps[off + 4][f], qp, qm);
          }
        }
        if (flat_s > Real(0.0)) {
          qp = flat_s * q_c + (Real(1.0) - flat_s) * qp;
          qm = flat_s * q_c + (Real(1.0) - flat_s) * qm;
        }
        out[f] = (side == 0) ? qp : qm;
      }
    }
    // Apply cell-local shock PLM fallback on c_l and c_l+1 (zero extra memory loads).
    if (sp.cell_shock_fallback != 0 &&
        (recon_val == PPM || recon_val == WENO3 || recon_val == WENO5 || recon_val == PPM5 ||
         recon_val == MP5)) {
      const bool shock_l = hp::cell_shock_plm_triggered(
          ps[0][0], ps[1][0], ps[2][0], ps[3][0], ps[4][0], ps[0][1], ps[1][1], ps[2][1], ps[3][1],
          ps[4][1], ps[1][2], ps[3][2], sp.small_rho, p_floor_base, sp.cell_shock_threshold);
      const bool shock_r = hp::cell_shock_plm_triggered(
          ps[1][0], ps[2][0], ps[3][0], ps[4][0], ps[5][0], ps[1][1], ps[2][1], ps[3][1], ps[4][1],
          ps[5][1], ps[2][2], ps[4][2], sp.small_rho, p_floor_base, sp.cell_shock_threshold);
      if (shock_l) {
        for (int f = 0; f < 5; ++f) {
          // Reconstruct pressure perturbation dp around peq or fall back to full scalar.
          if (wb_active && f == 1) {
            priml[1] = plm_left_state(dp_side[0][1], Real(0.0), dp_side[0][3], sp.theta_limiter) +
                       peq_r_side[0];
          } else {
            priml[f] = plm_left_state(ps[1][f], ps[2][f], ps[3][f], sp.theta_limiter);
          }
        }
      }
      if (shock_r) {
        for (int f = 0; f < 5; ++f) {
          // Reconstruct pressure perturbation dp around peq or fall back to full scalar.
          if (wb_active && f == 1) {
            primr[1] = plm_right_state(dp_side[1][1], Real(0.0), dp_side[1][3], sp.theta_limiter) +
                       peq_l_side[1];
          } else {
            primr[f] = plm_right_state(ps[2][f], ps[3][f], ps[4][f], sp.theta_limiter);
          }
        }
      }
      if (force_plm_out != nullptr) {
        *force_plm_out = (shock_l || shock_r);
      }
    }
  } else {
    // Component-wise 6-cell PPM/WENO3/WENO5/PPM5/MP5 reconstruction for Hydro or Dedner MHD.
    const int v_fields[3] = {gd.bf_map[eq.ivx], gd.bf_map[eq.ivy], gd.bf_map[eq.ivz]};
    const int f_vn = v_fields[kRkCyclicMap[axis][0]];
    const int f_vt1 = v_fields[kRkCyclicMap[axis][1]];
    const int f_vt2 = v_fields[kRkCyclicMap[axis][2]];
    const int recon_val = (ReconMode >= 0) ? ReconMode : sp.recon;
    const std::size_t cs[6] = {cell_at(c_l - 2), cell_at(c_l - 1), cell_at(c_l),
                               cell_at(c_l + 1), cell_at(c_l + 2), cell_at(c_l + 3)};
    Real p6[6];
    Real vn6[6];
    Real rho6[6];
    for (int m = 0; m < 6; ++m) {
      rho6[m] = load_bf(slab, fs, gd.bf_map[eq.iden], cs[m]);
      p6[m] = load_swept_ideal_pressure<IsMHD>(gd, cs[m], sp, p_floor_base);
      vn6[m] = load_bf(slab, fs, f_vn, cs[m]);
    }

    // Evaluate CW84 shock flattening and optional PPM contact steepening on 6-cell stencil.
    const bool do_flat =
        ((recon_val == PPM && sp.ppm_flattening != 0) ||
         ((recon_val == WENO3 || recon_val == WENO5 || recon_val == PPM5 || recon_val == MP5) &&
          sp.use_shock_flat != 0));
    Real flat_l = Real(0.0);
    Real flat_r = Real(0.0);
    if (do_flat) {
      const std::size_t clo = cell_at(c_l - 3);
      const std::size_t chi = cell_at(c_l + 4);
      const Real p_lo = load_swept_ideal_pressure<IsMHD>(gd, clo, sp, p_floor_base);
      const Real p_hi = load_swept_ideal_pressure<IsMHD>(gd, chi, sp, p_floor_base);
      const Real ft_l = hp::cw84_flattening_factor(p6[0], p6[1], p6[3], p6[4], vn6[1], vn6[3]);
      const Real ft_r = hp::cw84_flattening_factor(p6[1], p6[2], p6[4], p6[5], vn6[2], vn6[4]);
      const Real ft_lm1 =
          (c_l - 3 >= g_lo) ? hp::cw84_flattening_factor(p_lo, p6[0], p6[2], p6[3], vn6[0], vn6[2])
                            : ft_l;
      const Real ft_rp1 =
          (c_l + 4 <= g_hi) ? hp::cw84_flattening_factor(p6[2], p6[3], p6[5], p_hi, vn6[3], vn6[5])
                            : ft_r;
      const int c_r = c_l + 1;
      flat_l = (eff_g < 4 && (c_l <= gd.start[axis] || c_l >= gd.end[axis]))
                   ? ft_l
                   : enzo::max(ft_l, (p6[3] < p6[1]) ? ft_r : ft_lm1);
      flat_r = (eff_g < 4 && (c_r <= gd.start[axis] || c_r >= gd.end[axis]))
                   ? ft_r
                   : enzo::max(ft_r, (p6[4] < p6[2]) ? ft_rp1 : ft_l);
    }

    Real steep_l = Real(0.0);
    Real steep_r = Real(0.0);
    if constexpr (ReconMode == PPM || ReconMode < 0) {
      if (recon_val == PPM && sp.ppm_steepening != 0) {
        steep_l = hp::ppm_steepen_eta(rho6[0], rho6[1], rho6[2], rho6[3], rho6[4], p6[1], p6[3],
                                      sp.gamma);
        steep_r = hp::ppm_steepen_eta(rho6[1], rho6[2], rho6[3], rho6[4], rho6[5], p6[2], p6[4],
                                      sp.gamma);
      }
    }

    // Optional cell-local shock PLM fallback using already-loaded rho6, p6, vn6 registers.
    bool shock_l = false;
    bool shock_r = false;
    if (sp.cell_shock_fallback != 0 &&
        (recon_val == PPM || recon_val == WENO3 || recon_val == WENO5 || recon_val == PPM5 ||
         recon_val == MP5)) {
      shock_l = hp::cell_shock_plm_triggered(rho6[0], rho6[1], rho6[2], rho6[3], rho6[4], p6[0],
                                             p6[1], p6[2], p6[3], p6[4], vn6[1], vn6[3],
                                             sp.small_rho, p_floor_base, sp.cell_shock_threshold);
      shock_r = hp::cell_shock_plm_triggered(rho6[1], rho6[2], rho6[3], rho6[4], rho6[5], p6[1],
                                             p6[2], p6[3], p6[4], p6[5], vn6[2], vn6[4],
                                             sp.small_rho, p_floor_base, sp.cell_shock_threshold);
      if (force_plm_out != nullptr) {
        *force_plm_out = (shock_l || shock_r);
      }
    }

    // Reconstruct scalar primitives (rho, p, vn, vt1, vt2, and B/Phi for MHD) at the face.
    const Real theta = sp.theta_limiter;
    {
      const RkReconPair r =
          rk_reconstruct_6cell_pair(recon_val, rho6[0], rho6[1], rho6[2], rho6[3], rho6[4], rho6[5],
                                    flat_l, flat_r, shock_l, shock_r, theta, steep_l, steep_r);
      priml[0] = r.l;
      primr[0] = r.r;
    }
    if (wb_active) {
      // Reconstruct hydrostatic pressure perturbation around peq_l_r / peq_r_l.
      const Real *g_axis = gd.accel_slab + static_cast<std::size_t>(axis) * gd.accel_stride;
      Real g6[6] = {};
      for (int m = 0; m < 6; ++m) {
        g6[m] = g_axis[cs[m]];
      }
      Real dp_l[5] = {}, dp_r[5] = {};
      Real peq_l_r = Real(0.0), peq_l_l = Real(0.0), peq_r_r = Real(0.0), peq_r_l = Real(0.0);
      hp::build_hydrostatic_dp_stencil(rho6, p6, g6, h_phys, dp_l, peq_l_r, peq_l_l);
      hp::build_hydrostatic_dp_stencil(rho6 + 1, p6 + 1, g6 + 1, h_phys, dp_r, peq_r_r, peq_r_l);
      Real dummy_r = Real(0.0), dummy_l = Real(0.0);
      if (shock_l) {
        priml[1] = plm_left_state(dp_l[1], Real(0.0), dp_l[3], sp.theta_limiter) + peq_l_r;
      } else {
        hp::reconstruct_scalar_hp(recon_val, dp_l[0], dp_l[1], Real(0.0), dp_l[3], dp_l[4], flat_l,
                                  priml[1], dummy_r, sp.theta_limiter, Real(0.0));
        priml[1] += peq_l_r;
      }
      if (shock_r) {
        primr[1] = plm_right_state(dp_r[1], Real(0.0), dp_r[3], sp.theta_limiter) + peq_r_l;
      } else {
        hp::reconstruct_scalar_hp(recon_val, dp_r[0], dp_r[1], Real(0.0), dp_r[3], dp_r[4], flat_r,
                                  dummy_l, primr[1], sp.theta_limiter, Real(0.0));
        primr[1] += peq_r_l;
      }
    } else {
      const RkReconPair p =
          rk_reconstruct_6cell_pair(recon_val, p6[0], p6[1], p6[2], p6[3], p6[4], p6[5], flat_l,
                                    flat_r, shock_l, shock_r, theta, Real(0.0), Real(0.0));
      priml[1] = p.l;
      primr[1] = p.r;
    }
    {
      const RkReconPair vn =
          rk_reconstruct_6cell_pair(recon_val, vn6[0], vn6[1], vn6[2], vn6[3], vn6[4], vn6[5],
                                    flat_l, flat_r, shock_l, shock_r, theta, Real(0.0), Real(0.0));
      priml[2] = vn.l;
      primr[2] = vn.r;
    }
    {
      const RkReconPair vt1 = rk_reconstruct_6cell_bf_pair(slab, fs, f_vt1, cs, recon_val, flat_l,
                                                           flat_r, shock_l, shock_r, theta);
      const RkReconPair vt2 = rk_reconstruct_6cell_bf_pair(slab, fs, f_vt2, cs, recon_val, flat_l,
                                                           flat_r, shock_l, shock_r, theta);
      priml[3] = vt1.l;
      primr[3] = vt1.r;
      priml[4] = vt2.l;
      primr[4] = vt2.r;
    }
    if constexpr (IsMHD) {
      const int b_fields[3] = {gd.bf_map[eq.iBx], gd.bf_map[eq.iBy], gd.bf_map[eq.iBz]};
      if constexpr (IsMhdCT) {
        const Real bn_face =
            ct::load_staggered_face_bn(gd, axis, base_i, base_j, base_k, f_idx,
                                       sp.ct_method == CT_FourthOrder && sp.fallback == 0);
        priml[5] = bn_face;
        primr[5] = bn_face;
        const RkReconPair b1 =
            rk_reconstruct_6cell_bf_pair(slab, fs, b_fields[kRkCyclicMap[axis][1]], cs, recon_val,
                                         flat_l, flat_r, shock_l, shock_r, theta);
        const RkReconPair b2 =
            rk_reconstruct_6cell_bf_pair(slab, fs, b_fields[kRkCyclicMap[axis][2]], cs, recon_val,
                                         flat_l, flat_r, shock_l, shock_r, theta);
        priml[6] = b1.l;
        primr[6] = b1.r;
        priml[7] = b2.l;
        primr[7] = b2.r;
        priml[8] = Real(0.0);
        primr[8] = Real(0.0);
      } else {
        const RkReconPair b0 =
            rk_reconstruct_6cell_bf_pair(slab, fs, b_fields[kRkCyclicMap[axis][0]], cs, recon_val,
                                         flat_l, flat_r, shock_l, shock_r, theta);
        const RkReconPair b1 =
            rk_reconstruct_6cell_bf_pair(slab, fs, b_fields[kRkCyclicMap[axis][1]], cs, recon_val,
                                         flat_l, flat_r, shock_l, shock_r, theta);
        const RkReconPair b2 =
            rk_reconstruct_6cell_bf_pair(slab, fs, b_fields[kRkCyclicMap[axis][2]], cs, recon_val,
                                         flat_l, flat_r, shock_l, shock_r, theta);
        const RkReconPair phi = rk_reconstruct_6cell_bf_pair(
            slab, fs, gd.bf_map[eq.iPhi], cs, recon_val, flat_l, flat_r, shock_l, shock_r, theta);
        priml[5] = b0.l;
        primr[5] = b0.r;
        priml[6] = b1.l;
        primr[6] = b1.r;
        priml[7] = b2.l;
        primr[7] = b2.r;
        priml[8] = phi.l;
        primr[8] = phi.r;
      }
    }
  }

  // Step 3: Clamp density/pressure floors, solve 1D Riemann problem, and unpermute fluxes.
  priml[0] = enzo::max(priml[0], sp.small_rho);
  primr[0] = enzo::max(primr[0], sp.small_rho);
  priml[1] = enzo::max(priml[1], p_floor_base);
  primr[1] = enzo::max(primr[1], p_floor_base);

  const int riemann = (RiemannMode >= 0) ? RiemannMode : sp.riemann;
  if constexpr (!IsMHD) {
    Real fD = Real(0.0), fS1 = Real(0.0), fS2 = Real(0.0), fS3 = Real(0.0);
    Real fEtot = Real(0.0), fEint = Real(0.0);
    int err = solve_riemann_hydro_ideal_reg(priml[0], priml[1], priml[2], priml[3], priml[4],
                                            primr[0], primr[1], primr[2], primr[3], primr[4], sp,
                                            riemann, fD, fS1, fS2, fS3, fEtot, fEint);
    if (sp.carbuncle_fix != 0 && gd.rank > 1 && sp.fallback == 0 && riemann == HLLC) {
      const Real alpha = compute_carbuncle_hll_alpha(gd, base_i, base_j, base_k, axis, f_idx, sp);
      if (alpha > Real(0.0)) {
        Real hD = Real(0.0), hS1 = Real(0.0), hS2 = Real(0.0), hS3 = Real(0.0);
        Real hEtot = Real(0.0), hEint = Real(0.0);
        if (solve_riemann_hydro_ideal_reg(priml[0], priml[1], priml[2], priml[3], priml[4],
                                          primr[0], primr[1], primr[2], primr[3], primr[4], sp, HLL,
                                          hD, hS1, hS2, hS3, hEtot, hEint) != 0) {
          err = 1;
        }
        const Real oma = Real(1.0) - alpha;
        fD = oma * fD + alpha * hD;
        fS1 = oma * fS1 + alpha * hS1;
        fS2 = oma * fS2 + alpha * hS2;
        fS3 = oma * fS3 + alpha * hS3;
        fEtot = oma * fEtot + alpha * hEtot;
        fEint = oma * fEint + alpha * hEint;
      }
    }
    // Unpermute swept Hydro momentum fluxes into global (x, y, z) components.
    flux_out[0] = fD;
    if (axis == 0) {
      flux_out[1] = fS1;
      flux_out[2] = fS2;
      flux_out[3] = fS3;
    } else if (axis == 1) {
      flux_out[1] = fS3;
      flux_out[2] = fS1;
      flux_out[3] = fS2;
    } else {
      flux_out[1] = fS2;
      flux_out[2] = fS3;
      flux_out[3] = fS1;
    }
    flux_out[4] = fEtot;
    if (eq.dual_energy) {
      flux_out[5] = fEint;
    }
    return err;
  } else {
    // Dedner or CT MHD Riemann solve and cyclic axis unpermutation for momentum and B-field fluxes.
    Real fD = Real(0.0), fS1 = Real(0.0), fS2 = Real(0.0), fS3 = Real(0.0);
    Real fEtot = Real(0.0), fEint = Real(0.0);
    Real fBx = Real(0.0), fBy = Real(0.0), fBz = Real(0.0), fPhi = Real(0.0);
    int err = solve_riemann_mhd_ideal_reg<RiemannMode, IsMhdCT>(priml, primr, sp, fD, fS1, fS2, fS3,
                                                                fEtot, fEint, fBx, fBy, fBz, fPhi);
    if constexpr (RiemannMode == HLLD) {
      if (sp.carbuncle_fix != 0 && gd.rank > 1 && sp.fallback == 0) {
        const Real alpha = compute_carbuncle_hll_alpha(gd, base_i, base_j, base_k, axis, f_idx, sp);
        if (alpha > Real(0.0)) {
          Real hD = Real(0.0), hS1 = Real(0.0), hS2 = Real(0.0), hS3 = Real(0.0);
          Real hEtot = Real(0.0), hEint = Real(0.0);
          Real hBx = Real(0.0), hBy = Real(0.0), hBz = Real(0.0), hPhi = Real(0.0);
          if (solve_riemann_mhd_ideal_reg<HLL, IsMhdCT>(priml, primr, sp, hD, hS1, hS2, hS3, hEtot,
                                                        hEint, hBx, hBy, hBz, hPhi) != 0) {
            err = 1;
          }
          const Real oma = Real(1.0) - alpha;
          fD = oma * fD + alpha * hD;
          fS1 = oma * fS1 + alpha * hS1;
          fS2 = oma * fS2 + alpha * hS2;
          fS3 = oma * fS3 + alpha * hS3;
          fEtot = oma * fEtot + alpha * hEtot;
          fEint = oma * fEint + alpha * hEint;
          fBx = oma * fBx + alpha * hBx;
          fBy = oma * fBy + alpha * hBy;
          fBz = oma * fBz + alpha * hBz;
          if constexpr (!IsMhdCT) {
            fPhi = oma * fPhi + alpha * hPhi;
          }
        }
      }
    }
    // Unpermute swept momentum and magnetic-field fluxes back into global (x, y, z) slots.
    flux_out[0] = fD;
    if (axis == 0) {
      flux_out[1] = fS1;
      flux_out[2] = fS2;
      flux_out[3] = fS3;
    } else if (axis == 1) {
      flux_out[1] = fS3;
      flux_out[2] = fS1;
      flux_out[3] = fS2;
    } else {
      flux_out[1] = fS2;
      flux_out[2] = fS3;
      flux_out[3] = fS1;
    }
    flux_out[4] = fEtot;
    if (eq.dual_energy) {
      flux_out[5] = fEint;
    }
    const int bm = eq.dual_energy ? 6 : 5;
    if (axis == 0) {
      flux_out[bm] = fBx;
      flux_out[bm + 1] = fBy;
      flux_out[bm + 2] = fBz;
    } else if (axis == 1) {
      flux_out[bm] = fBz;
      flux_out[bm + 1] = fBx;
      flux_out[bm + 2] = fBy;
    } else {
      flux_out[bm] = fBy;
      flux_out[bm + 1] = fBz;
      flux_out[bm + 2] = fBx;
    }
    if constexpr (!IsMhdCT) {
      flux_out[bm + 3] = fPhi;
    }
    return err;
  }
}

/* Evaluates 1 interface flux for all core equations at face index f_idx
   (between cells f_idx + nghost - 1 and f_idx + nghost along `axis`). */
inline int eval_interface_core_flux(const RkGridDesc &gd, int base_i, int base_j, int base_k,
                                    int axis, int f_idx, const RkStageParams &sp,
                                    Real flux_out[kMaxRkCoreEq],
                                    bool *force_plm_out = nullptr) noexcept {
  if (force_plm_out != nullptr) {
    *force_plm_out = false;
  }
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

  int g_lo = 0, g_hi = gd.dims[axis] - 1;
  populated_axis_bounds(gd, axis, g_lo, g_hi);
  auto clamped_cell = [base_cell, s_axis, g_lo, g_hi](int pos) noexcept -> std::size_t {
    return base_cell + static_cast<std::size_t>(clamp_populated_pos(pos, g_lo, g_hi)) * s_axis;
  };
  const int iprim = f_idx + gd.start[axis] - 1;
  const int recon = (sp.fallback > 0) ? ZERO : sp.recon;
  const int riemann = (sp.fallback > 0) ? LLF : sp.riemann;
  const int nc = eq.nprim_core;

  Real priml[kMaxRkCoreEq] = {};
  Real primr[kMaxRkCoreEq] = {};

  /* Dispatch ZERO (forced on fallback), conservative-slope PLM, plain PLM, or HP recon. */
  if (recon == ZERO) {
    load_swept_core_prim(gd, clamped_cell(iprim), axis, sp, priml);
    load_swept_core_prim(gd, clamped_cell(iprim + 1), axis, sp, primr);
  } else if (recon == PLM && sp.cons_plm) {
    Real pm1[kMaxRkCoreEq] = {};
    Real p0[kMaxRkCoreEq] = {};
    Real pp1[kMaxRkCoreEq] = {};
    Real pp2[kMaxRkCoreEq] = {};
    load_swept_core_prim(gd, clamped_cell(iprim - 1), axis, sp, pm1);
    load_swept_core_prim(gd, clamped_cell(iprim), axis, sp, p0);
    load_swept_core_prim(gd, clamped_cell(iprim + 1), axis, sp, pp1);
    load_swept_core_prim(gd, clamped_cell(iprim + 2), axis, sp, pp2);
    Real dv_l[kMaxRkCoreEq] = {};
    Real dv_r[kMaxRkCoreEq] = {};
    for (int f = 0; f < nc; ++f) {
      dv_l[f] = cons_plm_limited_slope(pm1[f], p0[f], pp1[f], f, p0[0], p0[1], sp);
      dv_r[f] = cons_plm_limited_slope(p0[f], pp1[f], pp2[f], f, pp1[0], pp1[1], sp);
    }
    /* Weight velocity slopes by opposing density ratio to keep momentum slopes consistent. */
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
    priml[0] = enzo::max(priml[0], sp.small_rho);
    primr[0] = enzo::max(primr[0], sp.small_rho);
    if (prim_uses_pressure(sp)) {
      const Real pf = effective_p_floor(sp);
      priml[1] = enzo::max(priml[1], pf);
      primr[1] = enzo::max(primr[1], pf);
    }
    /* Plain component-wise PLM without characteristic projection; enforce rho/P floors. */
  } else if (recon == PLM && sp.use_char_proj == 0) {
    Real pm1[kMaxRkCoreEq] = {};
    Real p0[kMaxRkCoreEq] = {};
    Real pp1[kMaxRkCoreEq] = {};
    Real pp2[kMaxRkCoreEq] = {};
    const std::size_t c0 = clamped_cell(iprim - 1);
    const std::size_t c1 = clamped_cell(iprim);
    const std::size_t c2 = clamped_cell(iprim + 1);
    const std::size_t c3 = clamped_cell(iprim + 2);
    load_swept_core_prim(gd, c0, axis, sp, pm1);
    load_swept_core_prim(gd, c1, axis, sp, p0);
    load_swept_core_prim(gd, c2, axis, sp, pp1);
    load_swept_core_prim(gd, c3, axis, sp, pp2);
    const bool wb_active = is_well_balanced_active(gd, sp, axis);
    for (int f = 0; f < nc; ++f) {
      if (wb_active && f == 1) {
        continue;
      }
      priml[f] = plm_left_state(pm1[f], p0[f], pp1[f], sp.theta_limiter);
      primr[f] = plm_right_state(p0[f], pp1[f], pp2[f], sp.theta_limiter);
    }
    if (wb_active) {
      const Real h_phys = static_cast<Real>(gd.a * gd.cell_width[axis]);
      // Reconstruct hydrostatic pressure perturbation around peq_l_r / peq_r_l.
      const Real *g_axis = gd.accel_slab + static_cast<std::size_t>(axis) * gd.accel_stride;
      const Real g4[4] = {g_axis[c0], g_axis[c1], g_axis[c2], g_axis[c3]};
      Real dp_l[5] = {}, dp_r[5] = {};
      Real peq_l_r = Real(0.0), peq_l_l = Real(0.0), peq_r_r = Real(0.0), peq_r_l = Real(0.0);
      const Real rl5[5] = {pm1[0], pm1[0], p0[0], pp1[0], pp1[0]};
      const Real pl5[5] = {pm1[1], pm1[1], p0[1], pp1[1], pp1[1]};
      const Real gl5[5] = {g4[0], g4[0], g4[1], g4[2], g4[2]};
      hp::build_hydrostatic_dp_stencil(rl5, pl5, gl5, h_phys, dp_l, peq_l_r, peq_l_l);
      const Real rr5[5] = {p0[0], p0[0], pp1[0], pp2[0], pp2[0]};
      const Real pr5[5] = {p0[1], p0[1], pp1[1], pp2[1], pp2[1]};
      const Real gr5[5] = {g4[1], g4[1], g4[2], g4[3], g4[3]};
      hp::build_hydrostatic_dp_stencil(rr5, pr5, gr5, h_phys, dp_r, peq_r_r, peq_r_l);
      priml[1] = plm_left_state(dp_l[1], Real(0.0), dp_l[3], sp.theta_limiter) + peq_l_r;
      primr[1] = plm_right_state(dp_r[1], Real(0.0), dp_r[3], sp.theta_limiter) + peq_r_l;
    }
    priml[0] = enzo::max(priml[0], sp.small_rho);
    primr[0] = enzo::max(primr[0], sp.small_rho);
    if (prim_uses_pressure(sp)) {
      const Real pf = effective_p_floor(sp);
      priml[1] = enzo::max(priml[1], pf);
      primr[1] = enzo::max(primr[1], pf);
    }
  } else {
    /* Unified single-cell reconstruction: PPM, WENO3, WENO5-Z, PPM5, MP5, and char-projected PLM. */
    reconstruct_interface_prims_hp(gd, base_cell, s_axis, axis, f_idx, sp, recon, priml, primr,
                                   force_plm_out);
  }

  if (eq.is_mhd_ct != 0) {
    const Real bn_face =
        ct::load_staggered_face_bn(gd, axis, base_i, base_j, base_k, f_idx,
                                   sp.ct_method == CT_FourthOrder && sp.fallback == 0);
    priml[5] = bn_face;
    primr[5] = bn_face;
  }
  const Real carb_alpha =
      (sp.carbuncle_fix != 0 && gd.rank > 1 && sp.fallback == 0 &&
       (riemann == HLLC || riemann == HLLD))
          ? compute_carbuncle_hll_alpha(gd, base_i, base_j, base_k, axis, f_idx, sp)
          : Real(0.0);
  const Real rho_a_l = (sp.use_adaptive_boris != 0 && gd.boris_rho_a_slab != nullptr)
                           ? gd.boris_rho_a_slab[clamped_cell(iprim)]
                           : Real(0.0);
  const Real rho_a_r = (sp.use_adaptive_boris != 0 && gd.boris_rho_a_slab != nullptr)
                           ? gd.boris_rho_a_slab[clamped_cell(iprim + 1)]
                           : Real(0.0);
  return eval_core_flux_from_prims(priml, primr, axis, sp, riemann, flux_out, carb_alpha, rho_a_l,
                                   rho_a_r);
}

/* Returns linearized slab index shifted by `(o1, o2)` along transverse axes `(t1_a, t2_a)`,
   clamped to `[0, dims[a]-1]` for each active axis `a < gd.rank`. Pure-value stencil helper
   for 4th-order transverse face-quadrature evaluations. */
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
  /* Clamp and apply second transverse offset o2 before linearizing (c0, c1, c2). */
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

/* Applies positivity-limited 4th-order transverse de-averaging `U_pt = <U> - (th/24)*Lap`
   (Buchmuller & Helzel 2014; Felker & Stone 2018) in code units. Reverts the whole vector
   to `<U>` if ideal/isothermal specific internal energy drops below `e_floor`. */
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

/* Evaluates pointwise Riemann flux `F^pt` at transverse offset `(o1, o2)` by reconstructing
   conserved face averages on a 5-point cross stencil, de-averaging with positivity limiter
   `transverse_positivity_theta`, converting to primitives, and solving the Riemann problem.
   Marked `ENZO_NOINLINE` to cap register pressure on GPU transverse kernels. */
ENZO_NOINLINE inline int rk_eval_transverse_pt_flux(const RkGridDesc &gd, int base_i, int base_j,
                                                    int base_k, int axis, int t1_a, int t2_a,
                                                    std::size_t s_axis, int f_idx,
                                                    const RkStageParams &sp, Real e_floor, int o1,
                                                    int o2, Real fp_out[kMaxRkCoreEq]) noexcept {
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
  /* Add second transverse Laplacian term, then de-average targeting >= 0.1*rho_c. */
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
  // Lock continuous staggered face-normal B_n on CT runs and optional carbuncle blend.
  int sh[3] = {base_i, base_j, base_k};
  if (t1_a < gd.rank && gd.dims[t1_a] > 1) {
    int glo = 0, ghi = gd.dims[t1_a] - 1;
    populated_axis_bounds(gd, t1_a, glo, ghi);
    sh[t1_a] = clamp_populated_pos(sh[t1_a] + o1, glo, ghi);
  }
  if (t2_a < gd.rank && gd.dims[t2_a] > 1) {
    int glo = 0, ghi = gd.dims[t2_a] - 1;
    populated_axis_bounds(gd, t2_a, glo, ghi);
    sh[t2_a] = clamp_populated_pos(sh[t2_a] + o2, glo, ghi);
  }
  if (sp.eq.is_mhd_ct != 0) {
    const Real bn_pt = ct::load_staggered_face_bn(
        gd, axis, sh[0], sh[1], sh[2], f_idx, sp.ct_method == CT_FourthOrder && sp.fallback == 0);
    wptl[5] = bn_pt;
    wptr[5] = bn_pt;
  }
  Real carb_alpha = Real(0.0);
  if (sp.carbuncle_fix != 0 && gd.rank > 1 && sp.fallback == 0 &&
      (riemann == HLLC || riemann == HLLD)) {
    carb_alpha = compute_carbuncle_hll_alpha(gd, sh[0], sh[1], sh[2], axis, f_idx, sp);
  }
  Real rho_a_l = Real(0.0), rho_a_r = Real(0.0);
  if (sp.use_adaptive_boris != 0 && gd.boris_rho_a_slab != nullptr) {
    int n_lo = 0, n_hi = gd.dims[axis] - 1;
    populated_axis_bounds(gd, axis, n_lo, n_hi);
    const int c_l = f_idx + gd.start[axis] - 1;
    int slc[3] = {sh[0], sh[1], sh[2]};
    int src[3] = {sh[0], sh[1], sh[2]};
    slc[axis] = clamp_populated_pos(c_l, n_lo, n_hi);
    src[axis] = clamp_populated_pos(c_l + 1, n_lo, n_hi);
    const std::size_t il =
        (static_cast<std::size_t>(slc[2]) * static_cast<std::size_t>(gd.dims[1]) +
         static_cast<std::size_t>(slc[1])) *
            static_cast<std::size_t>(gd.dims[0]) +
        static_cast<std::size_t>(slc[0]);
    const std::size_t ir =
        (static_cast<std::size_t>(src[2]) * static_cast<std::size_t>(gd.dims[1]) +
         static_cast<std::size_t>(src[1])) *
            static_cast<std::size_t>(gd.dims[0]) +
        static_cast<std::size_t>(src[0]);
    rho_a_l = gd.boris_rho_a_slab[il];
    rho_a_r = gd.boris_rho_a_slab[ir];
  }
  return eval_core_flux_from_prims(wptl, wptr, axis, sp, riemann, fp_out, carb_alpha, rho_a_l,
                                   rho_a_r);
}

// Evaluates whether c_l or c_l+1 at face f_idx along axis triggers cell-local shock PLM fallback.
inline bool rk_face_shock_triggered(const RkGridDesc &gd, std::size_t base_cell, std::size_t s_axis,
                                    int axis, int f_idx, const RkStageParams &sp) noexcept {
  const int line_dim = gd.dims[axis];
  int g_lo = 0, g_hi = line_dim - 1;
  populated_axis_bounds(gd, axis, g_lo, g_hi);
  const int c_l = f_idx + gd.start[axis] - 1;
  Real rho6[6] = {}, p6[6] = {}, vn6[6] = {};
  Real tmp[kMaxRkCoreEq] = {};
  for (int m = 0; m < 6; ++m) {
    const int cp = clamp_populated_pos(c_l - 2 + m, g_lo, g_hi);
    load_clamped_swept_core(gd, base_cell, s_axis, axis, cp, line_dim, sp, tmp);
    rho6[m] = tmp[0];
    p6[m] = tmp[1];
    vn6[m] = tmp[2];
  }
  const Real s_p_floor = prim_uses_pressure(sp) ? effective_p_floor(sp)
                                                : ((sp.emin > Real(0.0)) ? sp.emin : Real(1.0e-30));
  const bool shock_l = hp::cell_shock_plm_triggered(
      rho6[0], rho6[1], rho6[2], rho6[3], rho6[4], p6[0], p6[1], p6[2], p6[3], p6[4], vn6[1],
      vn6[3], sp.small_rho, s_p_floor, sp.cell_shock_threshold);
  const bool shock_r = hp::cell_shock_plm_triggered(
      rho6[1], rho6[2], rho6[3], rho6[4], rho6[5], p6[1], p6[2], p6[3], p6[4], p6[5], vn6[2],
      vn6[4], sp.small_rho, s_p_floor, sp.cell_shock_threshold);
  return shock_l || shock_r;
}

/* 4th-order Buchmuller & Helzel (2014) / Felker & Stone (2018) transverse FV face flux:
     1. Reconstruct 1D face-averaged primitives <W>^{L/R} at center and transverse neighbors.
     2. De-average <W>^{L/R} -> W^{L/R,pt} via -theta/24 * sum_perp d2<W> (positivity limited).
     3. Evaluate pointwise Riemann flux F^pt at center and transverse neighbors.
     4. Re-average F^pt -> <F> = F^pt + 1/24 * sum_perp d2(F^pt).
   When sp.cell_shock_fallback != 0 and any evaluated transverse stencil face triggers shock
   fallback, suppresses both Step-2 transverse de-averaging and Step-4 flux re-averaging by
   delegating to 1D eval_interface_core_flux (with primitive PLM demotion on shocked c_l/c_l+1). */
ENZO_NOINLINE inline int eval_interface_core_flux_transverse(
    const RkGridDesc &gd, int base_i, int base_j, int base_k, int axis, int f_idx,
    const RkStageParams &sp, Real flux_out[kMaxRkCoreEq], bool *force_plm_out = nullptr) noexcept {
  if (force_plm_out != nullptr) {
    *force_plm_out = false;
  }
  const auto &eq = sp.eq;
  const int d0 = gd.dims[0];
  const int d1 = gd.dims[1];
  const std::size_t s_axis =
      (axis == 0) ? std::size_t(1)
                  : ((axis == 1) ? static_cast<std::size_t>(d0)
                                 : static_cast<std::size_t>(d0) * static_cast<std::size_t>(d1));
  const int t1_a = (axis + 1) % 3;
  const int t2_a = (axis + 2) % 3;

  // Test the transverse cross before any point-flux evaluation so shocked faces skip all 5
  // transverse reconstructions and delegate cleanly to 1D eval_interface_core_flux.
  if (sp.cell_shock_fallback != 0) {
    bool shock_any = rk_face_shock_triggered(
        gd, rk_transverse_base_at(gd, base_i, base_j, base_k, t1_a, t2_a, 0, 0), s_axis, axis,
        f_idx, sp);
    if (!shock_any && t1_a < gd.rank) {
      shock_any = rk_face_shock_triggered(
                      gd, rk_transverse_base_at(gd, base_i, base_j, base_k, t1_a, t2_a, -1, 0),
                      s_axis, axis, f_idx, sp) ||
                  rk_face_shock_triggered(
                      gd, rk_transverse_base_at(gd, base_i, base_j, base_k, t1_a, t2_a, 1, 0),
                      s_axis, axis, f_idx, sp);
    }
    if (!shock_any && t2_a < gd.rank) {
      shock_any = rk_face_shock_triggered(
                      gd, rk_transverse_base_at(gd, base_i, base_j, base_k, t1_a, t2_a, 0, -1),
                      s_axis, axis, f_idx, sp) ||
                  rk_face_shock_triggered(
                      gd, rk_transverse_base_at(gd, base_i, base_j, base_k, t1_a, t2_a, 0, 1),
                      s_axis, axis, f_idx, sp);
    }
    if (shock_any) {
      return eval_interface_core_flux(gd, base_i, base_j, base_k, axis, f_idx, sp, flux_out,
                                      force_plm_out);
    }
  }

  const Real e_floor =
      (sp.eos_p.eos_type == 0) ? (sp.emin > Real(0.0) ? sp.emin : Real(1.0e-30)) : sp.p_floor;

  Real fc[kMaxRkCoreEq] = {};
  Real fm1[kMaxRkCoreEq] = {}, fp1[kMaxRkCoreEq] = {};
  Real fm2[kMaxRkCoreEq] = {}, fp2[kMaxRkCoreEq] = {};
  int err = rk_eval_transverse_pt_flux(gd, base_i, base_j, base_k, axis, t1_a, t2_a, s_axis, f_idx,
                                       sp, e_floor, 0, 0, fc);
  /* Evaluate transverse neighbor fluxes (`n_t` maps t2_a into fm1/fp1 in 2D) and re-average. */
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

/* Reconstructs upwind passive-scalar mass fraction (rho_s / rho) at face index f_idx. */
inline Real reconstruct_passive_interface_frac(const RkGridDesc &gd, std::size_t base_cell,
                                               std::size_t s_axis, int axis, int iprim,
                                               const RkStageParams &sp, Real f_dens_flux, int bf,
                                               bool force_plm = false) noexcept {
  if (bf < 0) {
    return Real(0.0);
  }
  const Real *slab = gd.baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const int f_dens = gd.bf_map[sp.eq.iden];
  const bool use_zero = (sp.fallback > 0) || (sp.recon == ZERO);
  const bool use_hp_sp =
      !force_plm && (sp.fallback == 0) &&
      (sp.recon == WENO3 || sp.recon == WENO5 || sp.recon == PPM5 || sp.recon == MP5);

  const int c_ctr = (f_dens_flux >= Real(0.0)) ? iprim : (iprim + 1);
  int g_lo = 0, g_hi = gd.dims[axis] - 1;
  populated_axis_bounds(gd, axis, g_lo, g_hi);
  auto s_at = [&](int pos) noexcept {
    const int cp = clamp_populated_pos(pos, g_lo, g_hi);
    return load_species_frac(slab, fs, bf, f_dens,
                             base_cell + static_cast<std::size_t>(cp) * s_axis);
  };
  const Real x0 = s_at(c_ctr);
  if (!enzo::is_finite_bits(x0) || !(x0 > Real(0.0))) {
    return Real(0.0);
  }
  if (use_zero) {
    return x0;
  }
  /* Upwind-centered 5-cell WENO3/WENO5/PPM5/MP5 stencil with Zhang-Shu + MP5 limiting. */
  if (use_hp_sp) {
    const Real xm2 = s_at(c_ctr - 2);
    const Real xm1 = s_at(c_ctr - 1);
    const Real xp1 = s_at(c_ctr + 1);
    const Real xp2 = s_at(c_ctr + 2);
    Real vl = Real(0.0), vr = Real(0.0);
    hp::reconstruct_scalar_hp(sp.recon, xm2, xm1, x0, xp1, xp2, Real(0.0), vl, vr);
    hp::limit_passive_scalar_cell_zhang_shu(xm2, xm1, x0, xp1, xp2, vl, vr);
    return (f_dens_flux >= Real(0.0)) ? vl : vr;
  }
  const Real xm1 = s_at(c_ctr - 1);
  const Real xp1 = s_at(c_ctr + 1);
  if (!enzo::is_finite_bits(xm1) || !enzo::is_finite_bits(xp1)) {
    return x0;
  }
  const Real x_plm = (f_dens_flux >= Real(0.0)) ? plm_left_state(xm1, x0, xp1, sp.theta_limiter)
                                                : plm_right_state(xm1, x0, xp1, sp.theta_limiter);
  const Real x_hi3 = enzo::max(x0, enzo::max(xm1, xp1));
  return enzo::max(Real(0.0), enzo::min(x_plm, x_hi3));
}

// Loads the upwind donor-cell mass fraction at interface `iprim`/`iprim+1` with populated ghost
// clamping. Identical on both abutting grids at a shared sibling/MPI seam after halo exchange.
inline Real load_upwind_species_frac(const RkGridDesc &gd, std::size_t base_cell,
                                     std::size_t s_axis, int axis, int iprim,
                                     const RkStageParams &sp, Real f_dens_flux, int bf) noexcept {
  if (bf < 0) {
    return Real(0.0);
  }
  int g_lo = 0, g_hi = gd.dims[axis] - 1;
  populated_axis_bounds(gd, axis, g_lo, g_hi);
  const int c_ctr = (f_dens_flux >= Real(0.0)) ? iprim : (iprim + 1);
  const int cp = clamp_populated_pos(c_ctr, g_lo, g_hi);
  return load_species_frac(gd.baryon_slab, gd.baryon_stride, bf, gd.bf_map[sp.eq.iden],
                           base_cell + static_cast<std::size_t>(cp) * s_axis);
}

// Computes the deterministic local CFL-bounded upwind mass-fraction cap multiplier on outer grid
// seam faces (`f_idx == 0` or `f_idx == gd.active[axis]`) when `HPUseSpeciesFOFC == 1`. Uses only
// shared ghost-stencil data (`dt`, `a`, `dx`, `rank`, upwind `rho`, `f_dens_flux`) so abutting
// sibling/MPI grids compute bit-identical seam fluxes with zero communication. Always returns
// >= 1.0 so constant-fraction advection is never clipped below donor-cell upwind.
inline Real compute_seam_passive_cap_mult(const RkGridDesc &gd, std::size_t base_cell,
                                          std::size_t s_axis, int axis, int iprim,
                                          const RkStageParams &sp, Real f_dens_flux) noexcept {
  if (!enzo::is_finite_bits(f_dens_flux) || !enzo::is_finite_bits(gd.dt) || !(gd.dt > Real(0.0))) {
    return Real(1.0);
  }
  const Real abs_f = enzo::abs(f_dens_flux);
  if (!(abs_f > Real(0.0))) {
    return Real(1.0);
  }
  int g_lo = 0, g_hi = gd.dims[axis] - 1;
  populated_axis_bounds(gd, axis, g_lo, g_hi);
  const int c_ctr = (f_dens_flux >= Real(0.0)) ? iprim : (iprim + 1);
  const int cp = clamp_populated_pos(c_ctr, g_lo, g_hi);
  const Real rho_up = load_bf(gd.baryon_slab, gd.baryon_stride, gd.bf_map[sp.eq.iden],
                              base_cell + static_cast<std::size_t>(cp) * s_axis);
  const Real a_dx = static_cast<Real>(gd.a * gd.cell_width[axis]);
  if (!enzo::is_finite_bits(rho_up) || !(rho_up > Real(0.0)) || !enzo::is_finite_bits(a_dx) ||
      !(a_dx > Real(0.0))) {
    return Real(1.0);
  }
  const Real nu_out = (gd.dt * abs_f) / (a_dx * rho_up);
  if (!enzo::is_finite_bits(nu_out) || !(nu_out > Real(0.0))) {
    return Real(1.0);
  }
  const Real denom = static_cast<Real>(2 * gd.rank) * nu_out;
  if (!enzo::is_finite_bits(denom) || !(denom > Real(0.0))) {
    return Real(1.0);
  }
  if (denom <= Real(1.0e-6)) {
    return Real(1.0e6);
  }
  return enzo::max(Real(1.0), Real(0.95) / denom);
}

/* Evaluates a single non-renormalized passive colour interface flux at face f_idx. */
inline Real eval_single_color_interface_flux(const RkGridDesc &gd, int base_i, int base_j,
                                             int base_k, int axis, int f_idx,
                                             const RkStageParams &sp, Real f_dens_flux, int bf,
                                             bool force_plm = false) noexcept {
  if (bf < 0) {
    return Real(0.0);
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
  const int iprim = f_idx + gd.start[axis] - 1;
  Real val = reconstruct_passive_interface_frac(gd, base_cell, s_axis, axis, iprim, sp, f_dens_flux,
                                                bf, force_plm);
  const bool apply_seam_cap = (sp.use_species_fofc != 0) && (sp.fallback == 0) &&
                              (f_idx == 0 || f_idx == gd.active[axis]) &&
                              enzo::is_finite_bits(gd.dt) && (gd.dt > Real(0.0)) &&
                              enzo::is_finite_bits(f_dens_flux) &&
                              (enzo::abs(f_dens_flux) > Real(0.0));
  if (apply_seam_cap) {
    const Real cap_mult =
        compute_seam_passive_cap_mult(gd, base_cell, s_axis, axis, iprim, sp, f_dens_flux);
    const Real x0 =
        load_upwind_species_frac(gd, base_cell, s_axis, axis, iprim, sp, f_dens_flux, bf);
    if (enzo::is_finite_bits(x0) && x0 > Real(0.0)) {
      val = enzo::min(val, cap_mult * x0);
    }
  }
  return val * f_dens_flux;
}

/* Evaluates species/colour interface fluxes at face index f_idx given mass flux f_dens_flux.
   Stores Flux3D[f] for f in [eq.neq, eq.ntotal-1] in flux_dst with stride flux_stride. */
inline void eval_interface_species_flux(const RkGridDesc &gd, int base_i, int base_j, int base_k,
                                        int axis, int f_idx, const RkStageParams &sp,
                                        Real f_dens_flux, Real *flux_dst, std::size_t flux_stride,
                                        bool force_plm = false) noexcept {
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
  const int iprim = f_idx + gd.start[axis] - 1;
  const bool apply_seam_cap = (sp.use_species_fofc != 0) && (sp.fallback == 0) &&
                              (f_idx == 0 || f_idx == gd.active[axis]) &&
                              enzo::is_finite_bits(gd.dt) && (gd.dt > Real(0.0)) &&
                              enzo::is_finite_bits(f_dens_flux) &&
                              (enzo::abs(f_dens_flux) > Real(0.0));
  const Real cap_mult = apply_seam_cap ? compute_seam_passive_cap_mult(gd, base_cell, s_axis, axis,
                                                                       iprim, sp, f_dens_flux)
                                       : Real(0.0);

  /* Renormalize species mass fractions to unity when sum > 0; colours stay un-renormalized. */
  if (eq.nspecies > 0) {
    // Clamp mass fractions to [small_x, 1] and renormalize species densities to D_new.
    Real sum = Real(0.0);
    for (int s = 0; s < eq.nspecies; ++s) {
      const int f = eq.neq + s;
      const Real val = reconstruct_passive_interface_frac(gd, base_cell, s_axis, axis, iprim, sp,
                                                          f_dens_flux, gd.bf_map[f], force_plm);
      flux_dst[static_cast<std::size_t>(f) * flux_stride] = val;
      sum += val;
    }
    if (sum > Real(0.0)) {
      const Real inv_sum = Real(1.0) / sum;
      for (int s = 0; s < eq.nspecies; ++s) {
        const int f = eq.neq + s;
        flux_dst[static_cast<std::size_t>(f) * flux_stride] *= inv_sum;
      }
      // Clamp upwind-limited species mass-fraction jumps across grid seams.
      if (apply_seam_cap) {
        Real x0_sum = Real(0.0);
        for (int s = 0; s < eq.nspecies; ++s) {
          const Real x0_raw = load_upwind_species_frac(gd, base_cell, s_axis, axis, iprim, sp,
                                                       f_dens_flux, gd.bf_map[eq.neq + s]);
          if (enzo::is_finite_bits(x0_raw) && x0_raw > Real(0.0)) {
            x0_sum += x0_raw;
          }
        }
        if (x0_sum > Real(0.0)) {
          const Real inv_x0_sum = Real(1.0) / x0_sum;
          Real theta = Real(1.0);
          for (int s = 0; s < eq.nspecies; ++s) {
            const int f = eq.neq + s;
            const Real x0_raw = load_upwind_species_frac(gd, base_cell, s_axis, axis, iprim, sp,
                                                         f_dens_flux, gd.bf_map[f]);
            const Real x0 = (enzo::is_finite_bits(x0_raw) && x0_raw > Real(0.0))
                                ? (x0_raw * inv_x0_sum)
                                : Real(0.0);
            const Real x_cap = cap_mult * x0;
            const Real v = flux_dst[static_cast<std::size_t>(f) * flux_stride];
            if (v > x_cap && v > x0) {
              theta = enzo::min(theta, (x_cap - x0) / (v - x0));
            }
          }
          // Rescale overshooting species mass fractions toward the upwind baseline x0.
          if (theta < Real(1.0)) {
            // Pull limited species fractions back toward upwind baseline x0.
            theta = enzo::max(Real(0.0), theta);
            for (int s = 0; s < eq.nspecies; ++s) {
              const int f = eq.neq + s;
              const Real x0_raw = load_upwind_species_frac(gd, base_cell, s_axis, axis, iprim, sp,
                                                           f_dens_flux, gd.bf_map[f]);
              const Real x0 = (enzo::is_finite_bits(x0_raw) && x0_raw > Real(0.0))
                                  ? (x0_raw * inv_x0_sum)
                                  : Real(0.0);
              const Real v = flux_dst[static_cast<std::size_t>(f) * flux_stride];
              flux_dst[static_cast<std::size_t>(f) * flux_stride] =
                  enzo::max(Real(0.0), x0 + theta * (v - x0));
            }
          }
        }
      }
    }
    for (int s = 0; s < eq.nspecies; ++s) {
      const int f = eq.neq + s;
      flux_dst[static_cast<std::size_t>(f) * flux_stride] *= f_dens_flux;
    }
  }

  for (int c_i = 0; c_i < eq.ncolor; ++c_i) {
    const int f = eq.neq + eq.nspecies + c_i;
    const int bf = gd.bf_map[f];
    Real val = reconstruct_passive_interface_frac(gd, base_cell, s_axis, axis, iprim, sp,
                                                  f_dens_flux, bf, force_plm);
    if (apply_seam_cap) {
      const Real x0 =
          load_upwind_species_frac(gd, base_cell, s_axis, axis, iprim, sp, f_dens_flux, bf);
      if (enzo::is_finite_bits(x0) && x0 > Real(0.0)) {
        val = enzo::min(val, cap_mult * x0);
      }
    }
    flux_dst[static_cast<std::size_t>(f) * flux_stride] = val * f_dens_flux;
  }
}

/* Colella & Woodward (1984) Sec. 4.1 multidimensional Lapidus artificial viscosity coefficient
   nu = 0.1 * max(0, -div(v) * dx_axis) at face f_idx along axis (between cells c_l and c_l + 1). */
inline Real compute_cw84_lapidus_diffc(const RkGridDesc &gd, const RkStageParams &sp, int axis,
                                       int base_i, int base_j, int base_k, int f_idx,
                                       std::size_t &ig_l_out, std::size_t &ig_r_out) noexcept {
  const auto &eq = sp.eq;
  const int d0 = gd.dims[0];
  const int d1 = gd.dims[1];
  const std::size_t strides[3] = {std::size_t(1), static_cast<std::size_t>(d0),
                                  static_cast<std::size_t>(d0) * static_cast<std::size_t>(d1)};
  const std::size_t base_cell = (static_cast<std::size_t>(base_k) * static_cast<std::size_t>(d1) +
                                 static_cast<std::size_t>(base_j)) *
                                    static_cast<std::size_t>(d0) +
                                static_cast<std::size_t>(base_i);
  const int c_l = f_idx + gd.start[axis] - 1;
  ig_l_out = base_cell + static_cast<std::size_t>(c_l) * strides[axis];
  ig_r_out = ig_l_out + strides[axis];

  const Real *slab = gd.baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const int v_eq[3] = {eq.ivx, eq.ivy, eq.ivz};
  const int f_vn = gd.bf_map[v_eq[axis]];
  Real diff = load_bf(slab, fs, f_vn, ig_l_out) - load_bf(slab, fs, f_vn, ig_r_out);

  /* Add transverse velocity-difference terms weighted by 0.25*dx_axis/dx_ta for multi-D. */
  const int coords[3] = {base_i, base_j, base_k};
  for (int step = 1; step <= 2; ++step) {
    const int ta = (axis + step) % 3;
    if (ta >= gd.rank || gd.dims[ta] <= 1) {
      continue;
    }
    const int tc = coords[ta];
    const int f_vt = gd.bf_map[v_eq[ta]];
    if (f_vt >= 0 && tc > 0 && tc < gd.dims[ta] - 1) {
      const std::size_t st = strides[ta];
      const Real vt_diff =
          (load_bf(slab, fs, f_vt, ig_l_out - st) - load_bf(slab, fs, f_vt, ig_l_out + st)) +
          (load_bf(slab, fs, f_vt, ig_r_out - st) - load_bf(slab, fs, f_vt, ig_r_out + st));
      const Real ratio = static_cast<Real>(gd.cell_width[axis] / gd.cell_width[ta]);
      diff += Real(0.25) * ratio * vt_diff;
    }
  }
  return (diff > Real(0.0)) ? (Real(0.1) * diff) : Real(0.0);
}

/* Adds conservative CW84 Lapidus diffusive flux diffc * (U_L - U_R) to a strided face flux slot. */
ENZO_NOINLINE inline void apply_cw84_lapidus_flux_strided(const RkGridDesc &gd,
                                                          const RkStageParams &sp, int axis,
                                                          int base_i, int base_j, int base_k,
                                                          int f_idx, Real *flux_dst,
                                                          std::size_t flux_stride) noexcept {
  std::size_t ig_l = 0, ig_r = 0;
  const Real diffc =
      compute_cw84_lapidus_diffc(gd, sp, axis, base_i, base_j, base_k, f_idx, ig_l, ig_r);
  if (!(diffc > Real(0.0))) {
    return;
  }
  const auto &eq = sp.eq;
  const Real *slab = gd.baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const Real rl = load_bf(slab, fs, gd.bf_map[eq.iden], ig_l);
  const Real rr = load_bf(slab, fs, gd.bf_map[eq.iden], ig_r);
  flux_dst[static_cast<std::size_t>(eq.iD) * flux_stride] += diffc * (rl - rr);

  const int f_v1 = gd.bf_map[eq.ivx];
  const int f_v2 = gd.bf_map[eq.ivy];
  const int f_v3 = gd.bf_map[eq.ivz];
  const int f_te = gd.bf_map[eq.ietot];
  /* Accumulate diffusive momentum, energy, dual-energy, and passive fluxes in SoA layout. */
  flux_dst[static_cast<std::size_t>(eq.iS1) * flux_stride] +=
      diffc * (rl * load_bf(slab, fs, f_v1, ig_l) - rr * load_bf(slab, fs, f_v1, ig_r));
  if (f_v2 >= 0) {
    flux_dst[static_cast<std::size_t>(eq.iS2) * flux_stride] +=
        diffc * (rl * load_bf(slab, fs, f_v2, ig_l) - rr * load_bf(slab, fs, f_v2, ig_r));
  }
  if (f_v3 >= 0) {
    flux_dst[static_cast<std::size_t>(eq.iS3) * flux_stride] +=
        diffc * (rl * load_bf(slab, fs, f_v3, ig_l) - rr * load_bf(slab, fs, f_v3, ig_r));
  }
  flux_dst[static_cast<std::size_t>(eq.iEtot) * flux_stride] +=
      diffc * (rl * load_bf(slab, fs, f_te, ig_l) - rr * load_bf(slab, fs, f_te, ig_r));
  if (eq.dual_energy && gd.bf_map[eq.ieint] >= 0) {
    const int f_ge = gd.bf_map[eq.ieint];
    flux_dst[static_cast<std::size_t>(eq.iEint) * flux_stride] +=
        diffc * (rl * load_bf(slab, fs, f_ge, ig_l) - rr * load_bf(slab, fs, f_ge, ig_r));
  }
  for (int f = eq.neq; f < eq.ntotal; ++f) {
    const int bf = gd.bf_map[f];
    if (bf >= 0) {
      flux_dst[static_cast<std::size_t>(f) * flux_stride] +=
          diffc * (load_bf(slab, fs, bf, ig_l) - load_bf(slab, fs, bf, ig_r));
    }
  }
}

/* ---------- Source Terms (Per Active Cell) ---------- */
inline bool has_any_rk_source_terms(const RkStageParams &sp) noexcept {
  const auto &eq = sp.eq;
  return (eq.dual_energy != 0) || (eq.is_mhd && eq.cr_model != 0) ||
         (!eq.is_mhd && sp.coordinate == 1) || (eq.is_mhd && sp.coordinate == 2) ||
         (eq.is_mhd && sp.has_gas_drag != 0) || (sp.has_gravity_src != 0) ||
         (eq.is_mhd && sp.comoving != 0) || (sp.has_driving != 0) || (sp.has_shearing != 0);
}

/* Purpose:
     Accumulates non-hyperbolic cell-centered source increments `dt * S` into `dU_all` at
     `du_offset + cell_active_idx` (field stride `active_size`) in code units before
     `update_prim_cell`.

   Governing Physics & Discretizations:
     Covers dual-energy `-p * div(v) * dt` (4th-order `deriv_4th_centered` for WENO5/PPM5/MP5 with
     transverse Laplacian, else 2nd-order centered), cosmic-ray advection/PdV/Alfven streaming
     heating, curvilinear curvature terms (spherical HD_RK vs cylindrical MHD_RK), gas drag,
     gravity, comoving MHD expansion (`-0.5*(da/dt)/a`), turbulent driving (with `0.5*dt*a^2`
     work correction), and shearing-box Coriolis/tidal shear. Spherical HD_RK omits `/a` and
     the `min_coeff` floor to match legacy `Grid_SourceTerms.C`.

   Algorithm Steps:
     Step 1: Load cell primitives/metrics and apply dual-energy PdV work `-p * div(v) * dt`.
     Step 2: Apply cosmic-ray advection, PdV exchange, and Alfven streaming heating (MHD_RK).
     Step 3: Apply spherical (HD_RK) or cylindrical (MHD_RK) geometric momentum sources.
     Step 4: Apply gas drag, gravity, comoving B expansion, driving, and shearing-box terms.

   Residency & Invariants:
     Pure-value, zero-allocation GPU-safe kernel. Writes are disjoint per active cell while
     neighbor reads access immutable `baryon_slab` / `accel_slab` buffers. */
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

  /* Step 1: Load field indices, local primitive state, and grid metrics (code/comoving). */
  // Convert conserved stage increment dU to primitive/specific dq via quotient rule.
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

  /* Dual-energy PdV work: Cartesian / MHD_RK uses 4th-order or 2nd-order centered div(v). */
  if (eq.dual_energy) {
    if (sp.coordinate == 0 || eq.is_mhd) {
      const bool use_4th_div = (sp.use_transverse_lap != 0) &&
                               (sp.recon == WENO5 || sp.recon == PPM5 || sp.recon == MP5) &&
                               (sp.fallback == 0) && (sp.nghost >= 2);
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
        /* 2nd-order centered div(v) fallback for low-order / fallback / nghost < 2 stages. */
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

  /* Step 2: Cosmic-ray advection, PdV, and streaming heating (MHD_RK only). */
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
    /* Couple CR advection/PdV and streaming heating |v_A . grad(Ecr)| scaled by factor. */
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

  /* Step 3: Spherical (HD_RK) / Cylindrical (MHD_RK) geometric momentum sources. */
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

  /* Step 4: Gas drag (MHD_RK only). */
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
    if (sp.conservative_grav_energy != 0 && gd.pot_slab != nullptr) {
      // Self-gravity work is accumulated conservatively across cell faces; apply only the
      // non-self-gravity residual (g_tot - g_pot) . v when external accelerations are active.
      if (sp.has_non_self_gravity_accel != 0) {
        const int pd0 = gd.pot_dims[0];
        const int pd1 = gd.pot_dims[1];
        const std::size_t splane = static_cast<std::size_t>(pd0) * static_cast<std::size_t>(pd1);
        const int pi = i + gd.pot_offset[0];
        const int pj = (gd.rank > 1) ? (j + gd.pot_offset[1]) : 0;
        const int pk = (gd.rank > 2) ? (k + gd.pot_offset[2]) : 0;
        const std::size_t sidx = static_cast<std::size_t>(pk) * splane +
                                 static_cast<std::size_t>(pj) * static_cast<std::size_t>(pd0) +
                                 static_cast<std::size_t>(pi);
        auto pot_grad = [&](std::size_t stride, Real cell_sz) noexcept -> Real {
          return enzo::accel::compute_potential_gradient_axis(gd.pot_slab, sidx, stride, cell_sz,
                                                              sp.grav_diff_type);
        };
        const Real g_pot_x = pot_grad(std::size_t(1), gd.pot_cell_size[0]);
        const Real g_pot_y = (gd.rank > 1)
                                 ? pot_grad(static_cast<std::size_t>(pd0), gd.pot_cell_size[1])
                                 : Real(0.0);
        const Real g_pot_z = (gd.rank > 2) ? pot_grad(splane, gd.pot_cell_size[2]) : Real(0.0);
        dU_base[static_cast<std::size_t>(eq.iEtot) * du_stride] +=
            dt * rho * ((gx - g_pot_x) * vx + (gy - g_pot_y) * vy + (gz - g_pot_z) * vz);
      }
    } else {
      dU_base[static_cast<std::size_t>(eq.iEtot) * du_stride] +=
          dt * rho * (gx * vx + gy * vy + gz * vz);
    }
  }

  /* Comoving magnetic expansion (MHD_RK only; CT uses sqrt(a) scaling on staggered B). */
  if (eq.is_mhd && !eq.is_mhd_ct && sp.comoving) {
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

/* ---------- Dense-Output Endpoint Slope Accumulation (AMRHighOrderTimeInterp) ---------- */
// Accumulates dt_c * dq_f / dt from the post-source, post-FOFC conserved increment `dU_all`
// into parent endpoint slope slabs (`dense_s0_slab`, `dense_s1_slab`) in the exact same field
// representation as `BaryonField` (primitive specific v, E, eint; volumetric rho, B, Phi, CR,
// species/colors). Must execute BEFORE CT re-centering and `update_prim_cell` overwrite `slab`.
inline void accumulate_dense_output_cell(const RkGridDesc &gd, std::size_t igrid,
                                         std::size_t cell_active_idx, const RkStageParams &sp,
                                         const Real *dU_all) noexcept {
  if (sp.record_dense_output == 0 || gd.dense_s0_slab == nullptr || gd.dense_s1_slab == nullptr ||
      gd.dense_stride == 0) {
    return;
  }
  const Real d0 = sp.dense_d0;
  const Real d1 = sp.dense_d1;
  if (d0 == Real(0.0) && d1 == Real(0.0)) {
    return;
  }
  const auto &eq = sp.eq;
  const Real *slab = gd.baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const std::size_t ds = gd.dense_stride;
  const std::size_t du_stride = static_cast<std::size_t>(gd.active_size);
  const Real *du_base = dU_all + gd.du_offset + cell_active_idx;
  const bool init_stage = (sp.stage == 0);

  auto accum_slot = [&](int bf, Real dq) noexcept {
    if (bf < 0) {
      return;
    }
    const std::size_t idx = static_cast<std::size_t>(bf) * ds + igrid;
    if (init_stage) {
      gd.dense_s0_slab[idx] = d0 * dq;
      gd.dense_s1_slab[idx] = d1 * dq;
    } else {
      if (d0 != Real(0.0)) {
        gd.dense_s0_slab[idx] += d0 * dq;
      }
      if (d1 != Real(0.0)) {
        gd.dense_s1_slab[idx] += d1 * dq;
      }
    }
  };

  // Convert conserved stage increment dU to primitive/specific dq via quotient rule.
  const int f_d = gd.bf_map[eq.iden];
  const int f_v1 = gd.bf_map[eq.ivx];
  const int f_v2 = gd.bf_map[eq.ivy];
  const int f_v3 = gd.bf_map[eq.ivz];
  const int f_te = gd.bf_map[eq.ietot];
  const int f_ge = eq.dual_energy ? gd.bf_map[eq.ieint] : -1;

  const Real rho = slab[static_cast<std::size_t>(f_d) * fs + igrid];
  const Real inv_rho = (rho > Real(0.0)) ? (Real(1.0) / rho) : Real(0.0);
  const Real vx = slab[static_cast<std::size_t>(f_v1) * fs + igrid];
  const Real vy = (f_v2 >= 0) ? slab[static_cast<std::size_t>(f_v2) * fs + igrid] : Real(0.0);
  const Real vz = (f_v3 >= 0) ? slab[static_cast<std::size_t>(f_v3) * fs + igrid] : Real(0.0);
  const Real etot = slab[static_cast<std::size_t>(f_te) * fs + igrid];
  const Real eint = eq.dual_energy ? slab[static_cast<std::size_t>(f_ge) * fs + igrid] : Real(0.0);

  const Real du_d = du_base[static_cast<std::size_t>(eq.iD) * du_stride];
  const Real du_s1 = du_base[static_cast<std::size_t>(eq.iS1) * du_stride];
  const Real du_s2 = du_base[static_cast<std::size_t>(eq.iS2) * du_stride];
  const Real du_s3 = du_base[static_cast<std::size_t>(eq.iS3) * du_stride];
  const Real du_et = du_base[static_cast<std::size_t>(eq.iEtot) * du_stride];

  accum_slot(f_d, du_d);
  accum_slot(f_v1, (du_s1 - vx * du_d) * inv_rho);
  if (f_v2 >= 0) {
    accum_slot(f_v2, (du_s2 - vy * du_d) * inv_rho);
  }
  if (f_v3 >= 0) {
    accum_slot(f_v3, (du_s3 - vz * du_d) * inv_rho);
  }
  accum_slot(f_te, (du_et - etot * du_d) * inv_rho);
  if (eq.dual_energy && f_ge >= 0) {
    const Real du_ge = du_base[static_cast<std::size_t>(eq.iEint) * du_stride];
    accum_slot(f_ge, (du_ge - eint * du_d) * inv_rho);
  }
  // Accumulate volumetric MHD, Dedner Phi, cosmic-ray, and passive species/color slopes.
  if (eq.is_mhd) {
    accum_slot(gd.bf_map[eq.iBx], du_base[static_cast<std::size_t>(eq.iBx) * du_stride]);
    accum_slot(gd.bf_map[eq.iBy], du_base[static_cast<std::size_t>(eq.iBy) * du_stride]);
    accum_slot(gd.bf_map[eq.iBz], du_base[static_cast<std::size_t>(eq.iBz) * du_stride]);
    if (!eq.is_mhd_ct && eq.iPhi >= 0) {
      accum_slot(gd.bf_map[eq.iPhi], du_base[static_cast<std::size_t>(eq.iPhi) * du_stride]);
    }
    if (eq.cr_model && eq.iCR >= 0) {
      accum_slot(gd.bf_map[eq.iCR], du_base[static_cast<std::size_t>(eq.iCR) * du_stride]);
    }
  }
  for (int f = eq.neq; f < eq.ntotal; ++f) {
    accum_slot(gd.bf_map[f], du_base[static_cast<std::size_t>(f) * du_stride]);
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
  Real *acc_base = (gd.u_acc_slab != nullptr) ? (gd.u_acc_slab + cell_active_idx) : nullptr;
  const bool use_acc = (sp.use_acc_as_base != 0 && acc_base != nullptr);
  const bool do_acc_init = (sp.acc_init_u != Real(0.0) && acc_base != nullptr);
  const bool do_acc_add =
      ((sp.acc_add_u != Real(0.0) || sp.acc_add_du != Real(0.0)) && acc_base != nullptr);
  const bool do_acc_set_new = (sp.acc_set_new != Real(0.0) && acc_base != nullptr);

  // Convert conserved stage increment dU to primitive/specific dq via quotient rule.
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

  const Real rho_a = (sp.use_adaptive_boris != 0 && gd.boris_rho_a_slab != nullptr)
                         ? gd.boris_rho_a_slab[igrid]
                         : Real(0.0);
  const Real rho_old_eff = rho_old + rho_a;
  const Real rho_cur_eff = rho + rho_a;
  const Real v2_old = vx_old * vx_old + vy_old * vy_old + vz_old * vz_old;
  const Real v2_cur = vx * vx + vy * vy + vz * vz;

  const Real S1_cur = rho_cur_eff * vx;
  const Real S2_cur = rho_cur_eff * vy;
  const Real S3_cur = rho_cur_eff * vz;
  const Real Tau_cur = rho * etot + Real(0.5) * rho_a * v2_cur;
  const Real Eint_cur = eq.dual_energy ? (rho * eint) : Real(0.0);

  /* Shu-Osher / Spiteri-Ruuth SSP-RK convex combination; bail out on non-positive or NaN D_new. */
  const Real c1 = sp.c1;
  const Real omc1 = sp.u_cur_coef;
  const Real c2 = sp.c2;

  const Real du_D = du_base[static_cast<std::size_t>(eq.iD) * du_stride];
  const Real du_S1 = du_base[static_cast<std::size_t>(eq.iS1) * du_stride];
  const Real du_S2 = du_base[static_cast<std::size_t>(eq.iS2) * du_stride];
  const Real du_S3 = du_base[static_cast<std::size_t>(eq.iS3) * du_stride];
  const Real du_Tau = du_base[static_cast<std::size_t>(eq.iEtot) * du_stride];
  const Real du_Eint =
      eq.dual_energy ? du_base[static_cast<std::size_t>(eq.iEint) * du_stride] : Real(0.0);

  const Real D_base = use_acc ? acc_base[static_cast<std::size_t>(eq.iD) * du_stride] : rho_old;
  const Real S1_base =
      use_acc ? acc_base[static_cast<std::size_t>(eq.iS1) * du_stride] : (rho_old_eff * vx_old);
  const Real S2_base =
      use_acc ? acc_base[static_cast<std::size_t>(eq.iS2) * du_stride] : (rho_old_eff * vy_old);
  const Real S3_base =
      use_acc ? acc_base[static_cast<std::size_t>(eq.iS3) * du_stride] : (rho_old_eff * vz_old);
  const Real Tau_base = use_acc ? acc_base[static_cast<std::size_t>(eq.iEtot) * du_stride]
                                : (rho_old * etot_old + Real(0.5) * rho_a * v2_old);
  const Real Eint_base = eq.dual_energy
                             ? (use_acc ? acc_base[static_cast<std::size_t>(eq.iEint) * du_stride]
                                        : (rho_old * eint_old))
                             : Real(0.0);

  // Compute provisional post-stage conserved hydrodynamic state and validate finiteness.
  const Real D_new = c1 * D_base + omc1 * rho + c2 * du_D;
  if (!enzo::is_finite_bits(D_new) || !(D_new > Real(0.0))) {
    return 1;
  }

  const Real S1_new = c1 * S1_base + omc1 * S1_cur + c2 * du_S1;
  const Real S2_new = c1 * S2_base + omc1 * S2_cur + c2 * du_S2;
  const Real S3_new = c1 * S3_base + omc1 * S3_cur + c2 * du_S3;
  const Real Tau_new = c1 * Tau_base + omc1 * Tau_cur + c2 * du_Tau;
  const Real Eint_new =
      eq.dual_energy ? (c1 * Eint_base + omc1 * Eint_cur + c2 * du_Eint) : Real(0.0);

  if (!enzo::is_finite_bits(S1_new) || !enzo::is_finite_bits(S2_new) ||
      !enzo::is_finite_bits(S3_new) || !enzo::is_finite_bits(Tau_new) ||
      (eq.dual_energy && !enzo::is_finite_bits(Eint_new))) {
    return 1;
  }

  const Real D_new_eff = D_new + rho_a;
  const Real vx_new = S1_new / D_new_eff;
  const Real vy_new = S2_new / D_new_eff;
  const Real vz_new = S3_new / D_new_eff;
  const Real v2_new_boris = vx_new * vx_new + vy_new * vy_new + vz_new * vz_new;
  Real etot_new = (Tau_new - Real(0.5) * rho_a * v2_new_boris) / D_new;
  if (!enzo::is_finite_bits(vx_new) || !enzo::is_finite_bits(vy_new) ||
      !enzo::is_finite_bits(vz_new) || !enzo::is_finite_bits(etot_new)) {
    return 1;
  }

  auto update_acc_slot = [&](int slot, Real u_c, Real du_val, Real u_n) noexcept {
    if (do_acc_init) {
      acc_base[static_cast<std::size_t>(slot) * du_stride] = sp.acc_init_u * u_c;
    } else if (do_acc_add) {
      acc_base[static_cast<std::size_t>(slot) * du_stride] +=
          sp.acc_add_u * u_c + sp.acc_add_du * du_val;
    } else if (do_acc_set_new) {
      acc_base[static_cast<std::size_t>(slot) * du_stride] = sp.acc_set_new * u_n;
    }
  };

  /* Update MHD induction fields (MHD_RK) or read already-recentered CT B fields. */
  Real bx_new = Real(0.0), by_new = Real(0.0), bz_new = Real(0.0);
  Real b2_over_rho = Real(0.0);
  if (eq.is_mhd) {
    const int f_b1 = gd.bf_map[eq.iBx];
    const int f_b2 = gd.bf_map[eq.iBy];
    const int f_b3 = gd.bf_map[eq.iBz];
    if (eq.is_mhd_ct) {
      bx_new = slab[static_cast<std::size_t>(f_b1) * fs + igrid];
      by_new = slab[static_cast<std::size_t>(f_b2) * fs + igrid];
      bz_new = slab[static_cast<std::size_t>(f_b3) * fs + igrid];
      if (!enzo::is_finite_bits(bx_new) || !enzo::is_finite_bits(by_new) ||
          !enzo::is_finite_bits(bz_new)) {
        return 1;
      }
    } else {
      const int f_phi = gd.bf_map[eq.iPhi];
      const Real bx_c = slab[static_cast<std::size_t>(f_b1) * fs + igrid];
      const Real by_c = slab[static_cast<std::size_t>(f_b2) * fs + igrid];
      const Real bz_c = slab[static_cast<std::size_t>(f_b3) * fs + igrid];
      const Real phi_c = slab[static_cast<std::size_t>(f_phi) * fs + igrid];
      const Real du_bx = du_base[static_cast<std::size_t>(eq.iBx) * du_stride];
      const Real du_by = du_base[static_cast<std::size_t>(eq.iBy) * du_stride];
      const Real du_bz = du_base[static_cast<std::size_t>(eq.iBz) * du_stride];
      const Real du_phi = du_base[static_cast<std::size_t>(eq.iPhi) * du_stride];
      const Real bx_base = use_acc ? acc_base[static_cast<std::size_t>(eq.iBx) * du_stride]
                                   : old_slab[static_cast<std::size_t>(f_b1) * ofs + igrid];
      const Real by_base = use_acc ? acc_base[static_cast<std::size_t>(eq.iBy) * du_stride]
                                   : old_slab[static_cast<std::size_t>(f_b2) * ofs + igrid];
      const Real bz_base = use_acc ? acc_base[static_cast<std::size_t>(eq.iBz) * du_stride]
                                   : old_slab[static_cast<std::size_t>(f_b3) * ofs + igrid];
      const Real phi_base = use_acc ? acc_base[static_cast<std::size_t>(eq.iPhi) * du_stride]
                                    : old_slab[static_cast<std::size_t>(f_phi) * ofs + igrid];
      // Advance Dedner MHD_RK B1..B3 and Phi with SSP-RK / RK4 accumulator update.
      bx_new = c1 * bx_base + omc1 * bx_c + c2 * du_bx;
      by_new = c1 * by_base + omc1 * by_c + c2 * du_by;
      bz_new = c1 * bz_base + omc1 * bz_c + c2 * du_bz;
      const Real phi_new = c1 * phi_base + omc1 * phi_c + c2 * du_phi;
      if (!enzo::is_finite_bits(bx_new) || !enzo::is_finite_bits(by_new) ||
          !enzo::is_finite_bits(bz_new) || !enzo::is_finite_bits(phi_new)) {
        return 1;
      }
      const Real phi_damped = phi_new * gd.phi_damp;
      update_acc_slot(eq.iBx, bx_c, du_bx, bx_new);
      update_acc_slot(eq.iBy, by_c, du_by, by_new);
      update_acc_slot(eq.iBz, bz_c, du_bz, bz_new);
      update_acc_slot(eq.iPhi, phi_c, du_phi, phi_damped);
      slab[static_cast<std::size_t>(f_b1) * fs + igrid] = bx_new;
      slab[static_cast<std::size_t>(f_b2) * fs + igrid] = by_new;
      slab[static_cast<std::size_t>(f_b3) * fs + igrid] = bz_new;
      slab[static_cast<std::size_t>(f_phi) * fs + igrid] = phi_damped;
    }
    b2_over_rho = (bx_new * bx_new + by_new * by_new + bz_new * bz_new) / D_new;

    /* Floor cosmic-ray energy density on NaN or underflow below `cr_dens_floor`. */
    if (eq.cr_model) {
      const int f_cr = gd.bf_map[eq.iCR];
      const Real ecr_c = slab[static_cast<std::size_t>(f_cr) * fs + igrid];
      const Real du_cr = du_base[static_cast<std::size_t>(eq.iCR) * du_stride];
      const Real ecr_base = use_acc ? acc_base[static_cast<std::size_t>(eq.iCR) * du_stride]
                                    : old_slab[static_cast<std::size_t>(f_cr) * ofs + igrid];
      const Real ecr_new = c1 * ecr_base + omc1 * ecr_c + c2 * du_cr;
      const Real ecr_clamped = (!enzo::is_finite_bits(ecr_new) || ecr_new < sp.cr_dens_floor)
                                   ? sp.cr_dens_floor
                                   : ecr_new;
      update_acc_slot(eq.iCR, ecr_c, du_cr, ecr_clamped);
      slab[static_cast<std::size_t>(f_cr) * fs + igrid] = ecr_clamped;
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
      const Real v_c = slab[static_cast<std::size_t>(bf) * fs + igrid];
      const Real du_f = du_base[static_cast<std::size_t>(f) * du_stride];
      const Real v_base = use_acc ? acc_base[static_cast<std::size_t>(f) * du_stride]
                                  : old_slab[static_cast<std::size_t>(bf) * ofs + igrid];
      const Real val = c1 * v_base + omc1 * v_c + c2 * du_f;
      if (!enzo::is_finite_bits(val) || (sp.use_species_fofc != 0 && val < Real(0.0))) {
        return 1;
      }
      if (do_acc_init) {
        acc_base[static_cast<std::size_t>(f) * du_stride] = sp.acc_init_u * v_c;
      } else if (do_acc_add) {
        acc_base[static_cast<std::size_t>(f) * du_stride] +=
            sp.acc_add_u * v_c + sp.acc_add_du * du_f;
      }
      slab[static_cast<std::size_t>(bf) * fs + igrid] = val;
      D_sum += val;
    }
    // Clamp mass fractions to [small_x, 1] and renormalize species densities to D_new.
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
      const Real renorm_val = v * D_new;
      slab[static_cast<std::size_t>(bf) * fs + igrid] = renorm_val;
      if (do_acc_set_new) {
        acc_base[static_cast<std::size_t>(f) * du_stride] = sp.acc_set_new * renorm_val;
      }
    }
    /* Renormalized fields updated above; keep un-renormalized passive/colour fields updated
       conservatively below without multiplying density-valued colours by D_new. */
  }
  /* Conservatively update all non-renormalized passive/colour fields. */
  for (int f = eq.neq + eq.nspecies_renorm; f < eq.ntotal; ++f) {
    const int bf = gd.bf_map[f];
    if (bf < 0) {
      continue;
    }
    const Real v_c = slab[static_cast<std::size_t>(bf) * fs + igrid];
    const Real du_f = du_base[static_cast<std::size_t>(f) * du_stride];
    const Real v_base = use_acc ? acc_base[static_cast<std::size_t>(f) * du_stride]
                                : old_slab[static_cast<std::size_t>(bf) * ofs + igrid];
    const Real val = c1 * v_base + omc1 * v_c + c2 * du_f;
    if (!enzo::is_finite_bits(val) || (sp.use_species_fofc != 0 && val < Real(0.0))) {
      return 1;
    }
    update_acc_slot(f, v_c, du_f, val);
    slab[static_cast<std::size_t>(bf) * fs + igrid] = val;
  }

  const Real v2 = vx_new * vx_new + vy_new * vy_new + vz_new * vz_new;
  if (sp.eos_p.eos_type > 0) {
    Real p = Real(0.0), ei_b = Real(0.0), h = Real(0.0), cs = Real(0.0);
    Real dpdrho = Real(0.0), dpde = Real(0.0);
    enzo::eos::eval(p, D_new, ei_b, h, cs, dpdrho, dpde, enzo::eos::Mode::Barotropic, sp.eos_p);
    etot_new = ei_b + Real(0.5) * v2 + Real(0.5) * b2_over_rho;
  }

  /* Commit core baryon fields before dual-energy sync (barotropic EOS refreshed above). */
  slab[static_cast<std::size_t>(f_d) * fs + igrid] = D_new;
  slab[static_cast<std::size_t>(f_v1) * fs + igrid] = vx_new;
  if (f_v2 >= 0) {
    slab[static_cast<std::size_t>(f_v2) * fs + igrid] = vy_new;
  }
  if (f_v3 >= 0) {
    slab[static_cast<std::size_t>(f_v3) * fs + igrid] = vz_new;
  }
  slab[static_cast<std::size_t>(f_te) * fs + igrid] = etot_new;

  Real tau_final = D_new * etot_new + Real(0.5) * rho_a * v2;
  Real eint_final_cons = Eint_new;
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
    if (!enzo::is_finite_bits(eint_sync)) {
      return 1;
    }
    eint_sync = enzo::max(eint_sync, sp.emin);
    const Real etot_sync = eint_sync + Real(0.5) * v2 + Real(0.5) * b2_over_rho;
    if (!enzo::is_finite_bits(etot_sync)) {
      return 1;
    }
    /* Write synchronized energies; trigger MHD fallback (or revert HD) if eint_sync < 0. */
    slab[static_cast<std::size_t>(f_ge) * fs + igrid] = eint_sync;
    slab[static_cast<std::size_t>(f_te) * fs + igrid] = etot_sync;
    tau_final = D_new * etot_sync + Real(0.5) * rho_a * v2;
    eint_final_cons = D_new * eint_sync;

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
      tau_final = D_new * etot_old + Real(0.5) * rho_a * v2;
      eint_final_cons = D_new * eint_old;
    }
  }

  // Update core conserved accumulator slots after all positivity checks pass.
  update_acc_slot(eq.iD, rho, du_D, D_new);
  update_acc_slot(eq.iS1, S1_cur, du_S1, S1_new);
  update_acc_slot(eq.iS2, S2_cur, du_S2, S2_new);
  update_acc_slot(eq.iS3, S3_cur, du_S3, S3_new);
  update_acc_slot(eq.iEtot, Tau_cur, du_Tau, tau_final);
  if (eq.dual_energy) {
    update_acc_slot(eq.iEint, Eint_cur, du_Eint, eint_final_cons);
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

/* Computes kinematic viscosity `nu` in code units at cell `(i, j, igrid)`. Uses constant
   `np.viscosity_coeff` when `use_viscosity == 1`, or Shakura-Sunyaev `alpha*cs^2/Omega`
   centered at `(0.5, 0.5)` with inner radius clamp `rmin = 0.5*dx[0]`. */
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
  /* Load cell fields and evaluate EOS sound speed for Keplerian Omega denominator. */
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

/* Computes centered second derivatives `d2b{x,y,z}{0,1,2}` and squared current density
   `|curl B|^2` (`j2_buf`) in code units at active cell `n` for explicit Ohmic resistivity.
   Disjoint writes per cell `n`; inactive axes (rank < 3) are zeroed. */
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
  /* Populate y/z second derivatives and curl components (zeroed for inactive axes). */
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

/* Applies explicit Ohmic diffusion `dB = rdt * eta * lap(B)` at active cell `n` in code
   units. Adds exact discrete magnetic-energy change `d_mag` plus Joule heating
   `rdt * eta * |J|^2 / rho` to `TotalEnergy` (and Joule term to `GasEnergy` if dual-energy). */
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

/* Evaluates ambipolar drift field proxy `D = (A / rho^1.5) * [(J x B) x B]` and `|J x B|^2`
   (`jcb2`) in code units at expanded 1-cell-halo index `m`, written at slab offset `ig`.
   Precomputed read-only input for the curl update in `ambipolar_update_cell`. */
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

/* Advances `B` by explicit ambipolar curl `dB = rdt * (curl D)` in code units at active cell
   `n`. Updates `TotalEnergy` with exact discrete magnetic change `d_mag` plus ion-neutral
   heating `rdt * (A / rho^2.5) * |J x B|^2` (also added to `GasEnergy` under dual-energy). */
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

/* Computes axial (`0..2`) and mixed cross (`3..4`) second velocity derivatives stored with
   planar stride `n_act`, plus viscous dissipation function `phi_buf = 2*S_ij^2 - (2/3)*(div v)^2`
   at active cell `n` in code units. Disjoint writes per active cell; safe for GPU offload. */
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
  /* Populate y-axis axial derivatives and xy cross derivatives (slot 3); zero in 1D. */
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
  /* Populate z-axis axial and xz/yz cross derivatives (zero if < 3D), then phi_buf[n]. */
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

/* Advances velocity via explicit compressible Navier-Stokes diffusion
   `dv = rdt * nu * [lap(v) + (1/3)*grad(div v)]` in code units at active cell `n`. Adds
   exact discrete kinetic change `d_ke` and viscous heating `rdt * nu * phi_buf[n]` to
   `TotalEnergy` (and viscous term to `GasEnergy` under dual-energy). */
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
  /* Exact discrete kinetic-energy increment plus viscous dissipation heating. */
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
