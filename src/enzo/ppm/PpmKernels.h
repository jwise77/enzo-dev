/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU 3D PPM_DE HYDRODYNAMICS KERNELS
/
/  PURPOSE:
/    Pure-value, target-offloadable single-source C++ implementation of
/    Enzo's PPM_DirectEuler hydrodynamics solver:
/      - Initial pressure evaluation (centralized via EnzoEOSPrimitives.h)
/      - CW84 shock flattening & artificial diffusion (calcdiss.F)
/      - Piecewise parabolic reconstruction: primitive, characteristic TVD
/        (ConservativeReconstruction), positivity-preserving (Waagan U/W),
/        contact steepening, and Eulerian characteristic corrections
/      - TwoShock, HLL, and HLLC Riemann solvers with HLL fallback
/      - Conservative Eulerian update, gravity source, passive colour
/        advection, DualEnergyFormalism sync (pgas2d_dual), and AMR
/        SubgridFluxes recording.
/
/    All ENZO_BEGIN_DECLARE_TARGET functions pass POD structs by value
/    and return small POD structs by value (zero reference-escapes ->
/    ZERO_DEVICE_MALLOC_FREE and STACK: 0 on NVPTX/AMDGCN/SPIR-V).
/
************************************************************************/

#ifndef ENZO_PPM_KERNELS_H_
#define ENZO_PPM_KERNELS_H_

#include <cstddef>
#include <cstdint>

#include "EnzoEOS.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"

#include "ppm/PpmTypes.h"

namespace enzo::ppm {

struct PpmSweepParams {
  Real gamma = Real(5.0 / 3.0);
  Real dt = Real(0.0);
  Real eta1 = Real(1.0e-3);
  Real eta2 = Real(1.0e-1);
  Real small_rho = Real(0.0);
  Real tiny_val = Real(1.0e-20);
  Real min_pressure = Real(1.0e-20);
  Real color_floor_val = Real(1.0e-35);
  Real min_color_val = Real(1.0e-25);
  Real twoshock_tol = (sizeof(Real) == 4) ? Real(1.0e-6) : Real(1.0e-14);
  int rank = 3;
  int dual_energy = 0;
  int gravity_on = 0;
  int pressure_free = 0;
  int ppm_diffusion = 0;
  int ppm_flattening = 0;
  int ppm_steepening = 0;
  int cons_rec = 0;
  int pos_rec = 0;
  int riemann_solver = TwoShock;
  int riemann_fallback = 0;
  int reconstruction_method = PPM;
  int problem_type = 0;
  int self_gravity = 0;
};

struct PpmInterpCoeff {
  Real c1;
  Real c2;
  Real c3;
  Real c4;
  Real c5;
  Real c6;
  Real dx2i;
  Real dxdt2;
};

struct PpmParabolaLR {
  Real ql;
  Real qr;
};

struct PpmHydroParabolas {
  Real dl, dr;
  Real pl, pr;
  Real ul, ur;
  Real vl, vr;
  Real wl, wr;
  Real gel, ger;
};

struct PpmInterfaceHydro {
  Real dls, drs;
  Real pls, prs;
  Real uls, urs;
  Real vls, vrs;
  Real wls, wrs;
  Real gels, gers;
  Real col_scale_l;
  Real col_scale_r;
};

struct PpmRiemannOut {
  Real df;
  Real ef;
  Real uf;
  Real vf;
  Real wf;
  Real gef;
  Real u_adv;
  Real col_wl;
  Real col_wr;
};

struct PpmCellUpdateOut {
  Real d;
  Real e;
  Real u;
  Real v;
  Real w;
  Real ge;
  std::int32_t err;
};

struct PpmDualSyncOut {
  Real e;
  Real ge;
  Real p;
};

struct PpmSubgridFaceDesc {
  Real *d_flux_slab = nullptr;
  Real *h_flux_slab = nullptr;
  std::size_t dim_offset = 0;
  std::size_t face_size = 0;
  int nfields = 0;
  int fistart = 0;
  int fiend = 0;
  int fjstart = 0;
  int fjend = 0;
  int lface = 0;
  int rface = 0;
  int grid_idx = 0;
  int dim = 0;
};

struct PpmGridDesc {
  Real *baryon_slab = nullptr;
  const Real *accel_slab = nullptr;
  Real *mctp_mass_flux[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  std::size_t baryon_stride = 0;
  std::size_t accel_stride = 0;
  std::size_t cell_offset = 0;
  std::size_t total_cells = 0;
  std::size_t cw_offset[MAX_DIMENSION] = {0, 0, 0};
  int dims[MAX_DIMENSION] = {1, 1, 1};
  int start[MAX_DIMENSION] = {0, 0, 0};
  int end[MAX_DIMENSION] = {0, 0, 0};
  int active[MAX_DIMENSION] = {1, 1, 1};
  int rank = 3;
  int gravity_on = 0;
  int ncolors = 0;
  int color_offset = 0;
  int subgrid_offset[MAX_DIMENSION] = {0, 0, 0};
  int subgrid_count[MAX_DIMENSION] = {0, 0, 0};
  int uniform_dx[MAX_DIMENSION] = {0, 0, 0};
  enzo::eos::FieldIndexBundle fb{};
  enzo::eos::EOSParams eos_p{};
  Real dt = Real(0.0);
};

ENZO_BEGIN_DECLARE_TARGET

inline constexpr int kPpmRiemannTwoShock = 0;
inline constexpr int kPpmRiemannHLL = 1;
inline constexpr int kPpmRiemannHLLC = 2;

inline Real fortran_sign(Real mag, Real s) noexcept {
  return (s >= Real(0.0)) ? enzo::abs(mag) : -enzo::abs(mag);
}

// Builds PPM parabolic interpolation and CFL coefficients for a uniform cell
// spacing `dx` (code length) and timestep `dt` (code time).
// Pure-value device-offloadable helper; no host globals or allocations.
inline PpmInterpCoeff ppm_uniform_interp_coeff(Real dx, Real dt) noexcept {
  PpmInterpCoeff c{};
  c.c1 = Real(0.5);
  c.c2 = Real(0.5);
  c.c3 = Real(0.5);
  c.c4 = Real(0.5);
  c.c5 = Real(1.0) / Real(6.0);
  c.c6 = -Real(1.0) / Real(6.0);
  const Real inv_2dx = Real(0.5) / dx;
  c.dx2i = inv_2dx;
  c.dxdt2 = dt * inv_2dx;
  return c;
}

// Builds Colella & Woodward (1984) eqs. 1.7-1.9 parabolic interpolation
// coefficients on a non-uniform 4-cell stencil (`dx_m2..dx_p1`, code length)
// with timestep `dt` (code time). Pure-value device-offloadable helper.
inline PpmInterpCoeff ppm_compute_interp_coeff(Real dx_m2, Real dx_m1, Real dx_0, Real dx_p1,
                                               Real dt) noexcept {
  PpmInterpCoeff c{};
  const Real qa1 = dx_0 / (dx_m1 + dx_0 + dx_p1);
  c.c1 = qa1 * (Real(2.0) * dx_m1 + dx_0) / (dx_p1 + dx_0);
  c.c2 = qa1 * (Real(2.0) * dx_p1 + dx_0) / (dx_m1 + dx_0);

  const Real qa2 = dx_m2 + dx_m1 + dx_0 + dx_p1;
  Real qb = dx_m1 / (dx_m1 + dx_0);
  const Real qc = (dx_m2 + dx_m1) / (Real(2.0) * dx_m1 + dx_0);
  const Real qd = (dx_p1 + dx_0) / (Real(2.0) * dx_0 + dx_m1);
  qb = qb + Real(2.0) * dx_0 * qb / qa2 * (qc - qd);
  c.c3 = Real(1.0) - qb;
  c.c4 = qb;
  c.c5 = (dx_0 / qa2) * qd;
  c.c6 = -(dx_m1 / qa2) * qc;
  c.dx2i = Real(0.5) / dx_0;
  c.dxdt2 = Real(0.5) * dt / dx_0;
  return c;
}

// Evaluates thermal gas pressure (code units) at flat cell index `cell` in
// SoA baryon slab `bslab` with field stride `fstride`, delegating EOS logic to
// enzo::eos::compute_cell_pressure. Pure-value device-offloadable helper;
// caller guarantees `bslab` resides on the active execution space.
inline Real ppm_compute_pressure_cell(const Real *bslab, std::size_t fstride, std::size_t cell,
                                      const enzo::eos::FieldIndexBundle &fb,
                                      const enzo::eos::EOSParams &ep, int problem_type,
                                      int self_gravity) noexcept {
  // Gather density, energies, and active velocity/B/CR slots into registers so
  // the EOS helper stays scalarized with zero per-cell scratch allocations.
  const Real rho = bslab[static_cast<std::size_t>(fb.dens) * fstride + cell];
  const Real te =
      (fb.te >= 0) ? bslab[static_cast<std::size_t>(fb.te) * fstride + cell] : Real(0.0);
  const Real ge =
      (fb.ge >= 0) ? bslab[static_cast<std::size_t>(fb.ge) * fstride + cell] : Real(0.0);
  const Real vx =
      (fb.vel1 >= 0) ? bslab[static_cast<std::size_t>(fb.vel1) * fstride + cell] : Real(0.0);
  const Real vy = (ep.max_vel_index > 1 && fb.vel2 >= 0)
                      ? bslab[static_cast<std::size_t>(fb.vel2) * fstride + cell]
                      : Real(0.0);
  const Real vz = (ep.max_vel_index > 2 && fb.vel3 >= 0)
                      ? bslab[static_cast<std::size_t>(fb.vel3) * fstride + cell]
                      : Real(0.0);
  const Real bx = (ep.use_mhd != 0 && fb.b1 >= 0)
                      ? bslab[static_cast<std::size_t>(fb.b1) * fstride + cell]
                      : Real(0.0);
  const Real by = (ep.use_mhd != 0 && fb.b2 >= 0)
                      ? bslab[static_cast<std::size_t>(fb.b2) * fstride + cell]
                      : Real(0.0);
  const Real bz = (ep.use_mhd != 0 && fb.b3 >= 0)
                      ? bslab[static_cast<std::size_t>(fb.b3) * fstride + cell]
                      : Real(0.0);
  const Real cr = (ep.cr_model != 0 && ep.include_crs != 0 && fb.cr >= 0)
                      ? bslab[static_cast<std::size_t>(fb.cr) * fstride + cell]
                      : Real(0.0);

  // Accumulate non-H2 particle number density (0.25*He + H + e-) and H2
  // number density (0.5*(H2I+H2II)) in code-scaled mass-fraction units.
  Real num_dens = Real(0.0);
  Real n_h2 = Real(0.0);
  if (ep.multi_species > 1 && fb.de >= 0 && fb.hi >= 0 && fb.hii >= 0 && fb.hei >= 0 &&
      fb.heii >= 0 && fb.heiii >= 0 && fb.h2i >= 0 && fb.h2ii >= 0) {
    num_dens = Real(0.25) * (bslab[static_cast<std::size_t>(fb.hei) * fstride + cell] +
                             bslab[static_cast<std::size_t>(fb.heii) * fstride + cell] +
                             bslab[static_cast<std::size_t>(fb.heiii) * fstride + cell]) +
               bslab[static_cast<std::size_t>(fb.hi) * fstride + cell] +
               bslab[static_cast<std::size_t>(fb.hii) * fstride + cell] +
               bslab[static_cast<std::size_t>(fb.de) * fstride + cell];
    n_h2 = Real(0.5) * (bslab[static_cast<std::size_t>(fb.h2i) * fstride + cell] +
                        bslab[static_cast<std::size_t>(fb.h2ii) * fstride + cell]);
  }

  Real pres =
      enzo::eos::compute_cell_pressure(rho, te, ge, vx, vy, vz, bx, by, bz, cr, num_dens, n_h2, ep);

  // For collapsing-cloud test problems 60/61 with self-gravity, apply the
  // log10(rho)-linear polytropic gamma ramp anchored at rho=10^8, capped at 1.4.
  if ((problem_type == 60 || problem_type == 61) && self_gravity == 1) {
    const Real g1 =
        enzo::min(ep.gamma + (enzo::log10(rho) - Real(8.0)) * Real(0.3999) / Real(2.5), Real(1.4));
    pres *= (g1 - Real(1.0)) / (ep.gamma - Real(1.0));
  }
  return pres;
}

/* ---------- CW84 Flattening & Diffusion Helpers (calcdiss.F) ---------- */

struct PpmFlatTempOut {
  Real flattemp;
  Real sigma;
  Real kappa;
};

inline Real ppm_wflag(Real p_m1, Real p_p1, Real u_m1, Real u_p1) noexcept {
  const Real qb = enzo::abs(p_p1 - p_m1) / enzo::min(p_p1, p_m1);
  return (qb > Real(0.33) && u_m1 > u_p1) ? Real(1.0) : Real(0.0);
}

// Computes CW84 shock-flattening parameter `flattemp` plus `sigma`/`kappa`
// diagnostics for artificial diffusion (port of calcdiss.F). Inputs are
// 5-cell stencil density, pressure, total energy, and normal velocity in code
// units (`d_ism`/`d_isp`, `p_is`/`p_isp`, `u_ism`/`u_isp` are shifted shock
// upwind/downwind samples). Pure-value device-offloadable kernel.
inline PpmFlatTempOut ppm_calcdiss_flattemp_cell(Real d_m2, Real d_p2, Real d_ism, Real d_isp,
                                                 Real p_m2, Real p_m1, Real p_p1, Real p_p2,
                                                 Real p_is, Real p_isp, Real e_m2, Real e_m1,
                                                 Real e_p1, Real e_p2, Real u_m1, Real u_p1,
                                                 Real u_ism, Real u_isp, Real gamma, Real tiny_val,
                                                 int iflatten, int idiff) noexcept {
  // CW84 Appendix eq. A.1-A.2 dimensionless shock-detection thresholds.
  constexpr Real kEpsilon = Real(0.33);
  constexpr Real kKappa1 = Real(2.0);
  constexpr Real kKappa2 = Real(0.01);
  constexpr Real kOmega1 = Real(0.75);
  constexpr Real kOmega2 = Real(10.0);
  constexpr Real kSigma1 = Real(0.5);
  constexpr Real kSigma2 = Real(1.0);

  PpmFlatTempOut out{Real(0.0), Real(0.0), Real(0.0)};
  const Real wf = ppm_wflag(p_m1, p_p1, u_m1, u_p1);

  // Modes 1 and 2: standard CW84 pressure-ratio flattening; mode 2 also caps
  // flattening by the acoustic-impedance shock-steepness factor `kap`.
  if (iflatten == 1) {
    Real qa;
    if (enzo::abs(p_p2 - p_m2) / enzo::min(p_p2, p_m2) < kEpsilon) {
      qa = Real(1.0);
    } else {
      qa = (p_p1 - p_m1) / (p_p2 - p_m2);
    }
    Real ft = enzo::min(Real(1.0), (qa - kOmega1) * kOmega2 * wf);
    out.flattemp = enzo::max(Real(0.0), ft);
  } else if (iflatten == 2) {
    const Real om = enzo::max(Real(0.0), kOmega1 * (kOmega2 - (p_p1 - p_m1) / (p_p2 - p_m2)));
    const Real di_m2 = Real(1.0) / d_m2;
    const Real di_p2 = Real(1.0) / d_p2;
    const Real Z =
        enzo::sqrt((enzo::max(p_p2, p_m2) + Real(0.5) * (p_p2 + p_m2) * (gamma - Real(1.0))) /
                   enzo::max(di_p2, di_m2));
    const Real kt = (Z + enzo::sqrt(gamma * p_is * d_ism)) / Z;
    const Real kap = enzo::max(Real(0.0), (kt - kKappa1) / (kt + kKappa2));
    out.kappa = kap;
    out.flattemp = enzo::min(wf * om, kap);
  }

  // Mode 3 or idiff==2: Bryan/Enzo extended flattening using max(dp, de)
  // steepness `omega_tilde`, shock strength `sigma`, and shock-frame speed
  // contrast `ZE` against post-shock sound speed `cj2s`.
  if (iflatten == 3 || idiff == 2) {
    const Real dp1 = p_p1 - p_m1;
    const Real dp2 = p_p2 - p_m2;
    const Real de1 = e_p1 - e_m1;
    const Real de2 = e_p2 - e_m2;
    const Real dpp = (dp2 != Real(0.0)) ? (dp1 / dp2) : Real(0.0);
    const Real dee = (de2 != Real(0.0)) ? (de1 / de2) : Real(0.0);
    const Real omega_tilde = enzo::max(dpp, dee);
    Real s = -fortran_sign(Real(1.0), dp1);
    if (dp1 == Real(0.0)) {
      s = Real(0.0);
    }
    const Real sigma_tilde = wf * enzo::abs(dp2) / enzo::min(p_p2, p_m2);
    const Real sig = enzo::max(Real(0.0), (sigma_tilde - kSigma1) / (sigma_tilde + kSigma2));
    const Real om = enzo::max(Real(0.0), kOmega2 * (omega_tilde - kOmega1));
    const Real di_m2 = Real(1.0) / d_m2;
    const Real di_p2 = Real(1.0) / d_p2;
    const Real Z =
        enzo::sqrt((enzo::max(p_p2, p_m2) + Real(0.5) * (p_p2 + p_m2) * (gamma - Real(1.0))) /
                   enzo::max(di_p2, di_m2));
    const Real ZE = s * Z / d_ism + u_ism + tiny_val;
    const Real cj2s = enzo::sqrt(gamma * p_isp / d_isp);
    const Real kt = enzo::abs((ZE - u_isp + s * cj2s) / ZE);
    const Real kap = enzo::max(Real(0.0), (kt - kKappa1) / (kt + kKappa2));
    out.sigma = sig;
    out.kappa = kap;
    out.flattemp = enzo::min(kap, enzo::min(wf * om, wf * sig));
  }
  return out;
}

/* ---------- PPM Scalar Parabolic Reconstruction (intvarC.C) ---------- */

inline Real ppm_monotonized_slope(Real q_m1, Real q_0, Real q_p1, Real c1, Real c2) noexcept {
  const Real qplus = q_p1 - q_0;
  const Real qmnus = q_0 - q_m1;
  if (qplus * qmnus > Real(0.0)) {
    const Real dq0 = c1 * qplus + c2 * qmnus;
    const Real qvanl = Real(2.0) * qplus * qmnus / (qmnus + qplus);
    const Real temp1 = enzo::min(enzo::min(enzo::min(enzo::abs(dq0), Real(2.0) * enzo::abs(qmnus)),
                                           Real(2.0) * enzo::abs(qplus)),
                                 enzo::abs(qvanl));
    return temp1 * static_cast<Real>(enzo::sign(dq0));
  }
  return Real(0.0);
}

// Applies CW84 eq. 1.10 parabolic monotonization, shock flattening by
// `flat_val` in [0, 1], and Athena-style neighbor-interval clamping to the
// cell edge states `(ql, qr)` around cell average `q_0` (code units).
// Pure-value device-offloadable helper.
inline PpmParabolaLR ppm_mono_flat_check(Real q_m1, Real q_0, Real q_p1, Real ql, Real qr,
                                         int iflatten, Real flat_val) noexcept {
  const Real temp1 = (qr - q_0) * (q_0 - ql);
  const Real temp2 = qr - ql;
  const Real temp3 = Real(6.0) * (q_0 - Real(0.5) * (qr + ql));
  if (temp1 <= Real(0.0)) {
    ql = q_0;
    qr = q_0;
  }
  const Real temp22 = temp2 * temp2;
  const Real temp23 = temp2 * temp3;
  if (temp22 < temp23) {
    ql = Real(3.0) * q_0 - Real(2.0) * qr;
  }
  if (temp22 < -temp23) {
    qr = Real(3.0) * q_0 - Real(2.0) * ql;
  }
  if (iflatten != 0) {
    ql = q_0 * flat_val + ql * (Real(1.0) - flat_val);
    qr = q_0 * flat_val + qr * (Real(1.0) - flat_val);
  }
  /* CHECK_LR (ATHENA lr_states) */
  ql = enzo::max(enzo::min(q_0, q_m1), ql);
  ql = enzo::min(enzo::max(q_0, q_m1), ql);
  qr = enzo::max(enzo::min(q_0, q_p1), qr);
  qr = enzo::min(enzo::max(q_0, q_p1), qr);
  return PpmParabolaLR{ql, qr};
}

// Computes CW84 eqs. 1.14-1.17 contact-discontinuity steepening weight in
// [0, 1] from 5-cell density `d`, pressure `p`, and spacing `dx` stencils
// (code units). Triggers only where density changes curvature across a steep
// jump while relative pressure jump stays below `0.1 * gamma * |dd|/d_min`.
// Pure-value device-offloadable helper.
inline Real ppm_steepen_coeff(Real d_m2, Real d_m1, Real d_0, Real d_p1, Real d_p2, Real p_m1,
                              Real p_p1, Real dx_m2, Real dx_m1, Real dx_0, Real dx_p1, Real dx_p2,
                              Real gamma, Real tiny_val) noexcept {
  const Real qa_m1 = dx_m2 + dx_m1 + dx_0;
  Real d2d_m1 = (d_0 - d_m1) / (dx_0 + dx_m1);
  d2d_m1 = (d2d_m1 - (d_m1 - d_m2) / (dx_m1 + dx_m2)) / qa_m1;

  const Real qa_p1 = dx_0 + dx_p1 + dx_p2;
  Real d2d_p1 = (d_p2 - d_p1) / (dx_p2 + dx_p1);
  d2d_p1 = (d2d_p1 - (d_p1 - d_0) / (dx_p1 + dx_0)) / qa_p1;

  const Real dxb_m1 = Real(0.5) * (dx_m1 + dx_0);
  const Real dxb_0 = Real(0.5) * (dx_0 + dx_p1);
  const Real qc = enzo::abs(d_p1 - d_m1) - Real(0.01) * enzo::min(enzo::abs(d_p1), enzo::abs(d_m1));
  const Real dxb_m1_3 = dxb_m1 * dxb_m1 * dxb_m1;
  const Real dxb_0_3 = dxb_0 * dxb_0 * dxb_0;
  Real s1 =
      (d2d_m1 - d2d_p1) * (dxb_m1_3 + dxb_0_3) / ((dxb_0 + dxb_m1) * (d_p1 - d_m1 + tiny_val));
  if (d2d_p1 * d2d_m1 > Real(0.0)) {
    s1 = Real(0.0);
  }
  if (qc <= Real(0.0)) {
    s1 = Real(0.0);
  }
  const Real s2 = enzo::max(Real(0.0), enzo::min(Real(20.0) * (s1 - Real(0.05)), Real(1.0)));
  const Real qa = enzo::abs(d_p1 - d_m1) / enzo::min(d_p1, d_m1);
  const Real qb = enzo::abs(p_p1 - p_m1) / enzo::min(p_p1, p_m1);
  return (Real(0.1) * gamma * qa >= qb) ? s2 : Real(0.0);
}

// Reconstructs left/right cell-edge values for one scalar field using
// 5-cell CW84 parabolic interpolation with precomputed stencil coefficients
// `c1..c6`, optional contact steepening (`isteep`), and flattening/monotone
// limiting via ppm_mono_flat_check. Pure-value device-offloadable helper.
inline PpmParabolaLR ppm_reconstruct_scalar_cell(Real q_m2, Real q_m1, Real q_0, Real q_p1,
                                                 Real q_p2, Real c1_m1, Real c2_m1, Real c1_0,
                                                 Real c2_0, Real c1_p1, Real c2_p1, Real c3_0,
                                                 Real c4_0, Real c5_0, Real c6_0, Real c3_p1,
                                                 Real c4_p1, Real c5_p1, Real c6_p1, int isteep,
                                                 Real steep_val, int iflatten,
                                                 Real flat_val) noexcept {
  const Real dq_m1 = ppm_monotonized_slope(q_m2, q_m1, q_0, c1_m1, c2_m1);
  const Real dq_0 = ppm_monotonized_slope(q_m1, q_0, q_p1, c1_0, c2_0);
  const Real dq_p1 = ppm_monotonized_slope(q_0, q_p1, q_p2, c1_p1, c2_p1);

  Real ql = c3_0 * q_m1 + c4_0 * q_0 + c5_0 * dq_m1 + c6_0 * dq_0;
  Real qr = c3_p1 * q_0 + c4_p1 * q_p1 + c5_p1 * dq_0 + c6_p1 * dq_p1;

  if (isteep != 0) {
    ql = (Real(1.0) - steep_val) * ql + steep_val * (q_m1 + Real(0.5) * dq_m1);
    qr = (Real(1.0) - steep_val) * qr + steep_val * (q_p1 - Real(0.5) * dq_p1);
  }
  return ppm_mono_flat_check(q_m1, q_0, q_p1, ql, qr, iflatten, flat_val);
}

/* Characteristic TVD slope for 5 primitive variables at a single cell (intprim.F + calc_eigen.F). */
struct PpmPrimSlope5 {
  Real dd, du, dv, dw, dp;
};

// Applies TVD slope limiting to a single characteristic difference using
// one-sided (`qm`, `qp`), centered (`qc`), and van Leer harmonic (`qv`)
// slopes, returning zero across extrema. Pure-value device-offloadable helper.
inline Real ppm_mono_char(Real qm, Real qp, Real qc, Real qv) noexcept {
  if (qm * qp > Real(0.0)) {
    const Real t1 = enzo::min(enzo::abs(qm), enzo::abs(qp));
    const Real t2 = enzo::min(enzo::abs(qc), enzo::abs(qv));
    return enzo::min(Real(2.0) * t1, t2) * fortran_sign(Real(1.0), qc);
  }
  return Real(0.0);
}

// Computes TVD-limited slopes for all 5 primitive hydro variables by
// projecting differences onto the Eulerian characteristic basis (port of
// intprim.F + calc_eigen.F), limiting in characteristic space with optional
// Waagan (2009) U-reconstruction positivity bounds, and mapping back to
// primitive slopes `(dd, du, dv, dw, dp)` in code units. `c1, c2` are
// non-uniform stencil weights and `dxdt2 = 0.5 * dt / dx` (from interp coeff).
// Pure-value device-offloadable kernel; zero heap or scratch allocations.
inline PpmPrimSlope5 ppm_char_slope_cell(Real d_m1, Real d_0, Real d_p1, Real u_m1, Real u_0,
                                         Real u_p1, Real v_m1, Real v_0, Real v_p1, Real w_m1,
                                         Real w_0, Real w_p1, Real p_m1, Real p_0, Real p_p1,
                                         Real c1, Real c2, Real dxdt2, Real gamma, Real tiny_val,
                                         int ipresfree, int iposrec) noexcept {
  // One-sided, centered, and van Leer harmonic primitive differences.
  const Real dp_p = d_p1 - d_0;
  const Real dp_m = d_0 - d_m1;
  const Real dp_c = c1 * dp_p + c2 * dp_m;
  const Real dp_v =
      (dp_p * dp_m > Real(0.0)) ? (Real(2.0) * dp_p * dp_m / (dp_m + dp_p)) : Real(0.0);

  const Real up_p = u_p1 - u_0;
  const Real up_m = u_0 - u_m1;
  const Real up_c = c1 * up_p + c2 * up_m;
  const Real up_v =
      (up_p * up_m > Real(0.0)) ? (Real(2.0) * up_p * up_m / (up_m + up_p)) : Real(0.0);

  const Real vp_p = v_p1 - v_0;
  const Real vp_m = v_0 - v_m1;
  const Real vp_c = c1 * vp_p + c2 * vp_m;
  const Real vp_v =
      (vp_p * vp_m > Real(0.0)) ? (Real(2.0) * vp_p * vp_m / (vp_m + vp_p)) : Real(0.0);

  const Real wp_p = w_p1 - w_0;
  const Real wp_m = w_0 - w_m1;
  const Real wp_c = c1 * wp_p + c2 * wp_m;
  const Real wp_v =
      (wp_p * wp_m > Real(0.0)) ? (Real(2.0) * wp_p * wp_m / (wp_m + wp_p)) : Real(0.0);

  const Real pp_p = p_p1 - p_0;
  const Real pp_m = p_0 - p_m1;
  const Real pp_c = c1 * pp_p + c2 * pp_m;
  const Real pp_v =
      (pp_p * pp_m > Real(0.0)) ? (Real(2.0) * pp_p * pp_m / (pp_m + pp_p)) : Real(0.0);

  // Sound speed and left-eigenvector scaling factors (floor cs in dust mode).
  Real cs = enzo::sqrt(gamma * p_0 / d_0);
  if (ipresfree == 1) {
    cs = tiny_val;
  }
  const Real csi = Real(1.0) / cs;
  const Real csq = cs * cs;
  const Real csqi = Real(1.0) / csq;
  const Real l21 = -Real(0.5) * d_0 * csi;
  const Real l51 = Real(0.5) * csqi;

  /* Project primitive differences along left eigenvectors (calc_eigen.F) */
  Real dqc0 = ppm_mono_char(up_m * l21 + pp_m * l51, up_p * l21 + pp_p * l51,
                            up_c * l21 + pp_c * l51, up_v * l21 + pp_v * l51);
  Real dqc1 =
      ppm_mono_char(dp_m - pp_m * csqi, dp_p - pp_p * csqi, dp_c - pp_c * csqi, dp_v - pp_v * csqi);
  Real dqc2 = ppm_mono_char(vp_m, vp_p, vp_c, vp_v);
  Real dqc3 = ppm_mono_char(wp_m, wp_p, wp_c, wp_v);
  Real dqc4 = ppm_mono_char(-up_m * l21 + pp_m * l51, -up_p * l21 + pp_p * l51,
                            -up_c * l21 + pp_c * l51, -up_v * l21 + pp_v * l51);

  /* Waagan (2009) U-reconstruction positivity limiting (intprim.F:146-183) */
  if (iposrec == 1) {
    const Real lim_d = Real(0.5) * d_0;
    if (dqc0 > lim_d) {
      dqc0 = lim_d;
    }
    if (dqc1 > dxdt2) {
      dqc1 = dxdt2;
    }
    const Real du2 = dqc1 * dqc1 + dqc2 * dqc2 + dqc3 * dqc3;
    const Real rhoc = d_0 - dqc0;
    const Real pc = p_0 - dqc4;
    const Real dplim = Real(2.0) * enzo::abs(Real(0.125) * rhoc * du2 * (gamma - Real(1.0)) + pc);
    if (dqc4 > dplim) {
      dqc4 = dplim;
    }
  }

  /* Project monotonized slopes back to primitive variables (char2prim, rem) */
  const Real r12 = -cs / d_0;
  PpmPrimSlope5 out{};
  out.dd = dqc0 + dqc1 + dqc4;
  out.du = dqc0 * r12 - dqc4 * r12;
  out.dv = dqc2;
  out.dw = dqc3;
  out.dp = (dqc0 + dqc4) * csq;
  return out;
}

/* ---------- Characteristic Domain-of-Dependence & Wave Correction (inteuler.F) ---------- */

inline Real ppm_char_avg_left(Real q_cell, Real ql, Real qr, Real wave_c) noexcept {
  constexpr Real kFt = Real(4.0) / Real(3.0);
  const Real dq = qr - ql;
  const Real q6 = Real(6.0) * (q_cell - Real(0.5) * (ql + qr));
  return qr - wave_c * (dq - (Real(1.0) - kFt * wave_c) * q6);
}

inline Real ppm_char_avg_right(Real q_cell, Real ql, Real qr, Real wave_c) noexcept {
  constexpr Real kFt = Real(4.0) / Real(3.0);
  const Real dq = qr - ql;
  const Real q6 = Real(6.0) * (q_cell - Real(0.5) * (ql + qr));
  return ql - wave_c * (dq + (Real(1.0) + kFt * wave_c) * q6);
}

inline Real ppm_char_avg_right_pos(Real q_cell, Real ql, Real qr, Real char2) noexcept {
  constexpr Real kFt = Real(4.0) / Real(3.0);
  const Real dq = qr - ql;
  const Real q6 = Real(6.0) * (q_cell - Real(0.5) * (ql + qr));
  return ql + char2 * (dq + (Real(1.0) - kFt * char2) * q6);
}

// Linearizes `ppm_char_avg_{left,right_pos,right}(c, ql, qr, w) * col_s` into
// `(b_q, b_l, b_r)` so the colour loop evaluates `b_q*c + b_l*ql + b_r*qr`
// with loop-invariant weights hoisted outside the per-colour loop.
// Algebra: q6 = 6*c - 3*(ql + qr), so
//   left:      qr - w*(qr - ql - (1 - 4/3*w)*q6) = 6*c6*c + (w - 3*c6)*ql + (1 - w - 3*c6)*qr
//   right_pos: ql + w*(qr - ql + (1 - 4/3*w)*q6) = 6*c6*c + (1 - w - 3*c6)*ql + (w - 3*c6)*qr
//   right:     ql - w*(qr - ql + (1 + 4/3*w)*q6) = 6*c6*c + (1 + w - 3*c6)*ql + (-w - 3*c6)*qr
inline void ppm_upwind_char_weights(bool need_l, bool use_cs, Real w_arg, Real col_s, Real &b_q,
                                    Real &b_l, Real &b_r) noexcept {
  constexpr Real kFt = Real(4.0) / Real(3.0);
  Real a_q = Real(0.0);
  Real a_l = Real(0.0);
  Real a_r = Real(0.0);
  if (need_l) {
    const Real c6 = w_arg * (Real(1.0) - kFt * w_arg);
    a_q = Real(6.0) * c6;
    a_l = w_arg - Real(3.0) * c6;
    a_r = Real(1.0) - w_arg - Real(3.0) * c6;
  } else if (use_cs) {
    const Real c6 = w_arg * (Real(1.0) - kFt * w_arg);
    a_q = Real(6.0) * c6;
    a_l = Real(1.0) - w_arg - Real(3.0) * c6;
    a_r = w_arg - Real(3.0) * c6;
  } else {
    const Real c6 = -w_arg * (Real(1.0) + kFt * w_arg);
    a_q = Real(6.0) * c6;
    a_l = Real(1.0) + w_arg - Real(3.0) * c6;
    a_r = -w_arg - Real(3.0) * c6;
  }
  b_q = a_q * col_s;
  b_l = a_l * col_s;
  b_r = a_r * col_s;
}

// PURPOSE:
//   Constructs time-centered left and right primitive Riemann states at cell
//   interface i-1/2 from cell-averaged states, parabolic edge reconstructions
//   (`pm`, `pp`), and gravity accelerations (`gr_m`, `gr_p`) in code units
//   (port of inteuler.F + intpos.F).
//
// GOVERNING EQUATIONS:
//   Colella & Woodward (1984, JCP 54, 174) eqs. 3.5-3.7: averages the
//   reconstructed parabola over each characteristic domain of dependence
//   (u - cs, u, u + cs) and applies incoming Riemann-invariant wave
//   corrections beta_{+,-,0} with midpoint gravity coupling 0.25*dt*(g_m+g_p).
//
// ALGORITHM:
//   Step 1: Compute cell sound speeds and signed CFL travel fractions.
//   Step 2: Average primitive parabolas along u+/-cs and u characteristics.
//   Step 3: Apply Waagan W-reconstruction positivity bounds (intpos.F) when
//           cons_rec == 0 and pos_rec == 1.
//   Step 4: Evaluate u+/-cs averages for p and u and Lagrangian impedances.
//   Step 5: Accumulate incoming wave corrections beta_{p,m,0} with gravity.
//   Step 6: Form final interface states, colour density scaling factors,
//           dual-energy strong-shock fallback, and tiny_val/pressure-free caps.
//
// RESIDENCY & INVARIANTS:
//   Pure-value ENZO_BEGIN_DECLARE_TARGET kernel; returns POD by value with
//   zero scratch or heap allocation. `col_scale_{l,r}` preserves exact
//   inteuler.F passive-colour scaling across dual-energy fallback reversions.
inline PpmInterfaceHydro ppm_compute_interface_states(
    /* Cell i-1 */
    Real d_m, Real p_m, Real u_m, Real v_m, Real w_m, Real ge_m, Real gr_m, Real dx2i_m,
    const PpmHydroParabolas &pm,
    /* Cell i */
    Real d_p, Real p_p, Real u_p, Real v_p, Real w_p, Real ge_p, Real gr_p, Real dx2i_p,
    Real dxdt2_p, const PpmHydroParabolas &pp,
    /* Flags / index for intpos */
    int i_idx, int is_idx, const PpmSweepParams &sp) noexcept {
  // Step 1: Sound speeds (floored in pressure-free mode) and characteristic
  // Courant numbers scaled by dx2i = 0.5 / dx.
  Real cs_m = enzo::sqrt(sp.gamma * p_m / d_m);
  Real cs_p = enzo::sqrt(sp.gamma * p_p / d_p);
  if (sp.pressure_free == 1) {
    cs_m = sp.tiny_val;
    cs_p = sp.tiny_val;
  }

  const Real char1_m = enzo::max(Real(0.0), sp.dt * (u_m + cs_m)) * dx2i_m;
  const Real char2_p = enzo::max(Real(0.0), -sp.dt * (u_p - cs_p)) * dx2i_p;

  const Real cm_m = sp.dt * (u_m - cs_m) * dx2i_m;
  const Real c0_m = sp.dt * u_m * dx2i_m;
  const Real cp_m = sp.dt * (u_m + cs_m) * dx2i_m;

  const Real cm_p = sp.dt * (u_p - cs_p) * dx2i_p;
  const Real c0_p = sp.dt * u_p * dx2i_p;
  const Real cp_p = sp.dt * (u_p + cs_p) * dx2i_p;

  // Step 2: Baseline domain-of-dependence averages along fastest incoming
  // acoustic waves (char1_m, char2_p) and contact waves (c0_m, c0_p).
  Real dla = ppm_char_avg_left(d_m, pm.dl, pm.dr, char1_m);
  Real dra = ppm_char_avg_right_pos(d_p, pp.dl, pp.dr, char2_p);
  Real dl0 = ppm_char_avg_left(d_m, pm.dl, pm.dr, c0_m);
  Real dr0 = ppm_char_avg_right(d_p, pp.dl, pp.dr, c0_p);

  Real pla = ppm_char_avg_left(p_m, pm.pl, pm.pr, char1_m);
  Real pra = ppm_char_avg_right_pos(p_p, pp.pl, pp.pr, char2_p);
  Real pl0 = ppm_char_avg_left(p_m, pm.pl, pm.pr, c0_m);
  Real pr0 = ppm_char_avg_right(p_p, pp.pl, pp.pr, c0_p);

  Real ula = ppm_char_avg_left(u_m, pm.ul, pm.ur, char1_m);
  Real ura = ppm_char_avg_right_pos(u_p, pp.ul, pp.ur, char2_p);

  const Real vla = ppm_char_avg_left(v_m, pm.vl, pm.vr, char1_m);
  const Real vra = ppm_char_avg_right_pos(v_p, pp.vl, pp.vr, char2_p);
  const Real vl0 = ppm_char_avg_left(v_m, pm.vl, pm.vr, c0_m);
  const Real vr0 = ppm_char_avg_right(v_p, pp.vl, pp.vr, c0_p);

  const Real wla = ppm_char_avg_left(w_m, pm.wl, pm.wr, char1_m);
  const Real wra = ppm_char_avg_right_pos(w_p, pp.wl, pp.wr, char2_p);
  const Real wl0 = ppm_char_avg_left(w_m, pm.wl, pm.wr, c0_m);
  const Real wr0 = ppm_char_avg_right(w_p, pp.wl, pp.wr, c0_p);

  Real gela = Real(0.0), gera = Real(0.0), gel0 = Real(0.0), ger0 = Real(0.0);
  if (sp.dual_energy == 1) {
    gela = ppm_char_avg_left(ge_m, pm.gel, pm.ger, char1_m);
    gera = ppm_char_avg_right_pos(ge_p, pp.gel, pp.ger, char2_p);
    gel0 = ppm_char_avg_left(ge_m, pm.gel, pm.ger, c0_m);
    ger0 = ppm_char_avg_right(ge_p, pp.gel, pp.ger, c0_p);
  }

  // Step 3: intpos.F W-reconstruction positivity limiting (cons_rec == 0 && pos_rec == 1).
  if (sp.cons_rec == 0 && sp.pos_rec == 1) {
    const Real dd_p = pp.dr - pp.dl;
    if (dd_p > Real(0.5) * d_p) {
      const Real drho = Real(0.5) * d_p;
      dla = d_p - Real(0.5) * drho;
      dra = d_p + Real(0.5) * drho;
      dl0 = dla;
      dr0 = dra;
    }
    const Real g1i = Real(1.0) / (sp.gamma + Real(1.0));
    Real du_p = pp.ur - pp.ul;
    const Real u_lim = Real(2.0) * g1i * dxdt2_p;
    if (du_p > u_lim) {
      du_p = u_lim;
      ula = u_p - Real(0.5) * du_p;
      ura = u_p + Real(0.5) * du_p;
    }
    const Real dp_p = pp.pr - pp.pl;
    const Real p_lim = p_p * g1i;
    if (dp_p > p_lim) {
      const Real dp_l = p_lim;
      pla = p_p - Real(0.5) * dp_l;
      pra = p_p + Real(0.5) * dp_l;
      pl0 = pla;
      pr0 = pra;
    }
  }

  // Step 4: Characteristic domain-of-dependence averages for p and u (CW84 eq. 3.5).
  const Real plm = ppm_char_avg_left(p_m, pm.pl, pm.pr, cm_m);
  const Real prm = ppm_char_avg_right(p_p, pp.pl, pp.pr, cm_p);
  const Real plp = ppm_char_avg_left(p_m, pm.pl, pm.pr, cp_m);
  const Real prp = ppm_char_avg_right(p_p, pp.pl, pp.pr, cp_p);

  const Real ulm = ppm_char_avg_left(u_m, pm.ul, pm.ur, cm_m);
  const Real urm = ppm_char_avg_right(u_p, pp.ul, pp.ur, cm_p);
  const Real ulp = ppm_char_avg_left(u_m, pm.ul, pm.ur, cp_m);
  const Real urp = ppm_char_avg_right(u_p, pp.ul, pp.ur, cp_p);

  const Real cla = enzo::sqrt(enzo::max(sp.gamma * pla * dla, Real(0.0)));
  const Real clainv = Real(1.0) / cla;
  const Real cra = enzo::sqrt(enzo::max(sp.gamma * pra * dra, Real(0.0)));
  const Real crainv = Real(1.0) / cra;

  // Step 5: Left/right incoming wave corrections beta_{p,m,0} (CW84 eq. 3.7),
  // with midpoint gravity source and outgoing characteristics zeroed.
  Real betalp = (ula - ulp) + (pla - plp) * clainv;
  Real betalm = (ula - ulm) - (pla - plm) * clainv;
  Real betal0 = (pla - pl0) * clainv * clainv + Real(1.0) / dla - Real(1.0) / dl0;
  if (sp.gravity_on == 1) {
    const Real gterm = Real(0.25) * sp.dt * (gr_m + gr_p);
    betalp -= gterm;
    betalm -= gterm;
  }
  betalp = -betalp * (Real(0.5) * clainv);
  betalm = +betalm * (Real(0.5) * clainv);
  if (cp_m <= Real(0.0))
    betalp = Real(0.0);
  if (cm_m <= Real(0.0))
    betalm = Real(0.0);
  if (c0_m <= Real(0.0))
    betal0 = Real(0.0);

  // Right-side wave corrections mirror the left side for negative wave speeds.
  Real betarp = (ura - urp) + (pra - prp) * crainv;
  Real betarm = (ura - urm) - (pra - prm) * crainv;
  Real betar0 = (pra - pr0) * crainv * crainv + Real(1.0) / dra - Real(1.0) / dr0;
  if (sp.gravity_on == 1) {
    const Real gterm = Real(0.25) * sp.dt * (gr_m + gr_p);
    betarp -= gterm;
    betarm -= gterm;
  }
  betarp = -betarp * (Real(0.5) * crainv);
  betarm = +betarm * (Real(0.5) * crainv);
  if (cp_p >= Real(0.0))
    betarp = Real(0.0);
  if (cm_p >= Real(0.0))
    betarm = Real(0.0);
  if (c0_p >= Real(0.0))
    betar0 = Real(0.0);

  // Step 6: Assemble corrected Riemann states and upwind passive scalars by
  // local flow sign (contact-wave average when advecting into the interface).
  PpmInterfaceHydro out{};
  out.pls = pla + (betalp + betalm) * cla * cla;
  out.prs = pra + (betarp + betarm) * cra * cra;
  out.uls = ula + (betalp - betalm) * cla;
  out.urs = ura + (betarp - betarm) * cra;
  out.dls = Real(1.0) / (Real(1.0) / dla - (betal0 + betalp + betalm));
  out.drs = Real(1.0) / (Real(1.0) / dra - (betar0 + betarp + betarm));

  if (u_m <= Real(0.0)) {
    out.vls = vla;
    out.wls = wla;
    out.gels = gela;
  } else {
    out.vls = vl0;
    out.wls = wl0;
    out.gels = gel0;
  }
  if (u_p >= Real(0.0)) {
    out.vrs = vra;
    out.wrs = wra;
    out.gers = gera;
  } else {
    out.vrs = vr0;
    out.wrs = wr0;
    out.gers = ger0;
  }

  /* Track exact colour density scaling factor (matching inteuler.F lines 442-453 & 504-523) */
  out.col_scale_l = (u_m <= Real(0.0)) ? (out.dls / dla) : (out.dls / dl0);
  out.col_scale_r = (u_p >= Real(0.0)) ? (out.drs / dra) : (out.drs / dr0);

  if (sp.dual_energy == 1) {
    const Real max_cm = enzo::max(enzo::max(enzo::abs(cm_m), enzo::abs(c0_m)), enzo::abs(cp_m));
    if (sp.gamma * pla / dla < sp.eta2 * ula * ula || max_cm < Real(1.0e-3) ||
        out.dls / dla > Real(5.0)) {
      out.col_scale_l *= dla / out.dls;
      out.pls = pla;
      out.uls = ula;
      out.dls = dla;
    }
    const Real max_cp = enzo::max(enzo::max(enzo::abs(cm_p), enzo::abs(c0_p)), enzo::abs(cp_p));
    if (sp.gamma * pra / dra < sp.eta2 * ura * ura || max_cp < Real(1.0e-3) ||
        out.drs / dra > Real(5.0)) {
      out.col_scale_r *= dra / out.drs;
      out.prs = pra;
      out.urs = ura;
      out.drs = dra;
    }
  }

  out.pls = enzo::max(out.pls, sp.tiny_val);
  out.prs = enzo::max(out.prs, sp.tiny_val);
  out.dls = enzo::max(out.dls, sp.tiny_val);
  out.drs = enzo::max(out.drs, sp.tiny_val);

  if (sp.pressure_free == 1) {
    out.dls = dla;
    out.drs = dra;
  }
  return out;
}

// ---------- Riemann Solvers: TwoShock, HLL, HLLC ----------
// Solves the interface Riemann problem via the CW84 two-shock secant
// iteration (port of twoshock.F + flux_twoshock.F). Returns dt/dx-scaled
// conserved fluxes, advection velocity `u_adv`, and passive-colour upwind
// weights `col_wl`/`col_wr` (code units); adds Lapidus diffusion `diffc`
// when `ppm_diffusion != 0`. Pure-value device-offloadable kernel.
inline PpmRiemannOut ppm_riemann_twoshock(const PpmInterfaceHydro &st, Real d_m, Real d_p, Real e_m,
                                          Real e_p, Real u_m, Real u_p, Real v_m, Real v_p,
                                          Real w_m, Real w_p, Real ge_m, Real ge_p, Real diffc,
                                          Real dx_i, const PpmSweepParams &sp) noexcept {
  const Real qa = (sp.gamma + Real(1.0)) / (Real(2.0) * sp.gamma);
  const Real pmin = sp.min_pressure;

  Real st_pls = st.pls;
  Real st_prs = st.prs;
  Real pbar = pmin;
  Real ubar = Real(0.0);
  if (sp.pressure_free == 1) {
    pbar = pmin;
    ubar = Real(0.5) * (st.uls + st.urs);
    st_pls = pmin;
    st_prs = pmin;
  } else {
    // Acoustic initial guess for star-region pressure p* before up to 7
    // two-shock Newton-Raphson iterations converging to `twoshock_tol`.
    const Real cl = enzo::sqrt(sp.gamma * st_pls * st.dls);
    const Real cr = enzo::sqrt(sp.gamma * st_prs * st.drs);
    Real ps = (cr * st_pls + cl * st_prs + cr * cl * (st.uls - st.urs)) / (cr + cl);
    if (ps < pmin) {
      ps = pmin;
    }
    Real old_ps = ps;
    Real ubl = st.uls;
    Real ubr = st.urs;
    Real dpdul = -Real(1.0);
    Real dpdur = Real(1.0);
    for (int n = 2; n <= 8; ++n) {
      const Real zl = cl * enzo::sqrt(Real(1.0) + qa * (ps / st_pls - Real(1.0)));
      const Real zr = cr * enzo::sqrt(Real(1.0) + qa * (ps / st_prs - Real(1.0)));
      ubl = st.uls - (ps - st_pls) / zl;
      ubr = st.urs + (ps - st_prs) / zr;
      dpdul = (-Real(4.0) * zl * zl * zl / st.dls) /
              (Real(4.0) * zl * zl / st.dls - (sp.gamma + Real(1.0)) * (ps - st_pls));
      dpdur = (Real(4.0) * zr * zr * zr / st.drs) /
              (Real(4.0) * zr * zr / st.drs - (sp.gamma + Real(1.0)) * (ps - st_prs));
      ps = ps + (ubr - ubl) * dpdur * dpdul / (dpdur - dpdul);
      if (ps < pmin) {
        ps = pmin;
      }
      const Real delta_ps = ps - old_ps;
      old_ps = ps;
      if (enzo::abs(delta_ps / ps) < sp.twoshock_tol) {
        break;
      }
    }
    if (ps < pmin) {
      ps = enzo::min(st_pls, st_prs);
    }
    pbar = ps;
    ubar = ubl + (ubr - ubl) * dpdur / (dpdur - dpdul);
  }

  /* flux_twoshock.F */
  const Real sn = fortran_sign(Real(1.0), -ubar);
  const Real u0 = (sn < Real(0.0)) ? st.uls : st.urs;
  const Real p0 = (sn < Real(0.0)) ? st_pls : st_prs;
  const Real d0 = (sn < Real(0.0)) ? st.dls : st.drs;

  const Real c0 = enzo::sqrt(enzo::max(sp.gamma * p0 / d0, sp.tiny_val));
  const Real z0 =
      c0 * d0 * enzo::sqrt(enzo::max(Real(1.0) + qa * (pbar / p0 - Real(1.0)), sp.tiny_val));
  const Real dbar = Real(1.0) / (Real(1.0) / d0 - (pbar - p0) / enzo::max(z0 * z0, sp.tiny_val));
  const Real cbar = enzo::sqrt(enzo::max(sp.gamma * pbar / dbar, sp.tiny_val));

  Real l0, lbar;
  if (pbar < p0) {
    l0 = u0 * sn + c0;
    lbar = sn * ubar + cbar;
  } else {
    l0 = u0 * sn + z0 / d0;
    lbar = l0;
  }

  /* RAREFACTION2 (linear interpolation between end states) */
  Real frac = l0 - lbar;
  if (frac < sp.tiny_val) {
    frac = sp.tiny_val;
  }
  frac = (Real(0.0) - lbar) / frac;
  frac = enzo::min(enzo::max(frac, Real(0.0)), Real(1.0));
  Real pb = p0 * frac + pbar * (Real(1.0) - frac);
  Real db = d0 * frac + dbar * (Real(1.0) - frac);
  Real ub = u0 * frac + ubar * (Real(1.0) - frac);

  if (lbar >= Real(0.0)) {
    pb = pbar;
    db = dbar;
    ub = ubar;
  }
  if (l0 < Real(0.0)) {
    pb = p0;
    db = d0;
    ub = u0;
  }

  // Upwind transverse velocities and gas energy by interface speed ub, then
  // add optional CW84 artificial diffusion using cell-center jumps.
  const Real vb = (ub > Real(0.0)) ? st.vls : st.vrs;
  const Real wb = (ub > Real(0.0)) ? st.wls : st.wrs;
  const Real geb = (ub > Real(0.0)) ? st.gels : st.gers;

  const Real eb = pb / ((sp.gamma - Real(1.0)) * db) + Real(0.5) * (ub * ub + vb * vb + wb * wb);

  const Real upb = pb * ub;
  Real dub = ub * db;
  Real duub, duvb, duwb, dueb, dugeb = Real(0.0);
  if (sp.ppm_diffusion != 0) {
    duub = dub * ub + diffc * (d_m * u_m - d_p * u_p);
    duvb = dub * vb + diffc * (d_m * v_m - d_p * v_p);
    duwb = dub * wb + diffc * (d_m * w_m - d_p * w_p);
    dueb = dub * eb + diffc * (d_m * e_m - d_p * e_p);
    dub = dub + diffc * (d_m - d_p);
    if (sp.dual_energy == 1) {
      dugeb = dub * geb + diffc * (d_m * ge_m - d_p * ge_p);
    }
  } else {
    duub = dub * ub;
    duvb = dub * vb;
    duwb = dub * wb;
    dueb = dub * eb;
    if (sp.dual_energy == 1) {
      dugeb = dub * geb;
    }
  }

  // Scale fluxes by dt/dx and set one-sided passive-colour advection weights.
  const Real qc = sp.dt / dx_i;
  PpmRiemannOut out{};
  out.df = qc * dub;
  out.ef = qc * (dueb + upb);
  out.uf = qc * (duub + pb);
  out.vf = qc * duvb;
  out.wf = qc * duwb;
  out.gef = (sp.dual_energy == 1) ? (qc * dugeb) : Real(0.0);
  out.u_adv = ub;
  if (ub > Real(0.0)) {
    out.col_wl = qc * ub * (db / st.dls);
    out.col_wr = Real(0.0);
  } else {
    out.col_wl = Real(0.0);
    out.col_wr = qc * ub * (db / st.drs);
  }
  return out;
}

// HLL two-wave approximate Riemann solver (port of flux_hll.F) using
// Roe-averaged plus single-sided Einfeldt wave-speed bounds `(bm, bp)`.
// Returns dt/dx-scaled conserved fluxes, advection speed `u_adv` (dual-energy
// mode only), and passive-colour weights `col_wl`/`col_wr` (code units);
// optionally adds CW84 diffusion `diffc`. Pure-value device-offloadable kernel.
inline PpmRiemannOut ppm_riemann_hll(const PpmInterfaceHydro &st, Real d_m, Real d_p, Real e_m,
                                     Real e_p, Real u_m, Real u_p, Real v_m, Real v_p, Real w_m,
                                     Real w_p, Real ge_m, Real ge_p, Real diffc, Real dx_i,
                                     const PpmSweepParams &sp) noexcept {
  // Roe-averaged velocity and enthalpy yielding Einfeldt signal speeds.
  const Real g1 = sp.gamma - Real(1.0);
  const Real g1i = Real(1.0) / g1;

  const Real sqrtdl = enzo::sqrt(st.dls);
  const Real sqrtdr = enzo::sqrt(st.drs);
  const Real isdlpdr = Real(1.0) / (sqrtdl + sqrtdr);
  const Real vroe1 = (sqrtdl * st.uls + sqrtdr * st.urs) * isdlpdr;
  const Real vroe2 = (sqrtdl * st.vls + sqrtdr * st.vrs) * isdlpdr;
  const Real vroe3 = (sqrtdl * st.wls + sqrtdr * st.wrs) * isdlpdr;
  const Real v2 = vroe1 * vroe1 + vroe2 * vroe2 + vroe3 * vroe3;

  const Real el =
      g1i * st.pls + Real(0.5) * st.dls * (st.uls * st.uls + st.vls * st.vls + st.wls * st.wls);
  const Real er =
      g1i * st.prs + Real(0.5) * st.drs * (st.urs * st.urs + st.vrs * st.vrs + st.wrs * st.wrs);
  const Real hroe = ((el + st.pls) / sqrtdl + (er + st.prs) / sqrtdr) * isdlpdr;

  const Real cs = enzo::sqrt(g1 * enzo::max(hroe - Real(0.5) * v2, sp.tiny_val));
  const Real csl0 = enzo::sqrt(sp.gamma * st.pls / st.dls);
  const Real csr0 = enzo::sqrt(sp.gamma * st.prs / st.drs);
  const Real csl = enzo::min(st.uls - csl0, vroe1 - cs);
  const Real csr = enzo::max(st.urs + csr0, vroe1 + cs);

  // Clamp wave speeds to zero for upwind-consistent HLL weights sl + sr = 1.
  const Real bm = enzo::min(csl, Real(0.0));
  const Real bp = enzo::max(csr, Real(0.0));
  const Real bm0 = st.uls - bm;
  const Real bp0 = st.urs - bp;

  const Real q1 = (bp + bm) / (bp - bm);
  const Real sl = Real(0.5) * (Real(1.0) + q1);
  const Real sr = Real(0.5) * (Real(1.0) - q1);

  const Real dubl = st.dls * st.uls;
  const Real dubr = st.drs * st.urs;
  const Real dfl = st.dls * bm0;
  const Real dfr = st.drs * bp0;
  const Real ufl = dubl * bm0 + st.pls;
  const Real ufr = dubr * bp0 + st.prs;
  const Real vfl = st.dls * st.vls * bm0;
  const Real vfr = st.drs * st.vrs * bp0;
  const Real wfl = st.dls * st.wls * bm0;
  const Real wfr = st.drs * st.wrs * bp0;
  const Real efl = el * bm0 + st.pls * st.uls;
  const Real efr = er * bp0 + st.prs * st.urs;

  // Optional CW84 diffusion from cell-center differences, then dt/dx scaling.
  Real diffd = Real(0.0), diffuu = Real(0.0), diffuv = Real(0.0), diffuw = Real(0.0),
       diffue = Real(0.0), diffuge = Real(0.0);
  if (sp.ppm_diffusion != 0) {
    diffd = diffc * (d_m - d_p);
    diffuu = diffc * (d_m * u_m - d_p * u_p);
    diffuv = diffc * (d_m * v_m - d_p * v_p);
    diffuw = diffc * (d_m * w_m - d_p * w_p);
    diffue = diffc * (d_m * e_m - d_p * e_p);
    if (sp.dual_energy == 1) {
      diffuge = diffc * (d_m * ge_m - d_p * ge_p);
    }
  }

  const Real qc = sp.dt / dx_i;
  PpmRiemannOut out{};
  out.df = qc * (sl * dfl + sr * dfr + diffd);
  out.uf = qc * (sl * ufl + sr * ufr + diffuu);
  out.vf = qc * (sl * vfl + sr * vfr + diffuv);
  out.wf = qc * (sl * wfl + sr * wfr + diffuw);
  out.ef = qc * (sl * efl + sr * efr + diffue);
  if (sp.dual_energy == 1) {
    const Real gefl = bm0 * st.gels * st.dls;
    const Real gefr = bp0 * st.gers * st.drs;
    out.gef = qc * (sl * gefl + sr * gefr + diffuge);
    out.u_adv = sl * bm0 + sr * bp0;
  } else {
    out.gef = Real(0.0);
    out.u_adv = Real(0.0);
  }
  out.col_wl = qc * sl * bm0;
  out.col_wr = qc * sr * bp0;
  return out;
}

// HLLC three-wave Riemann solver (port of flux_hllc.F) restoring the contact
// wave `cw` and star pressure `cp` on top of Einfeldt wave bounds `(bm, bp)`.
// Returns dt/dx-scaled conserved fluxes, advection speed `u_adv` (dual-energy
// mode only), and passive-colour weights `col_wl`/`col_wr` (code units);
// optionally adds CW84 diffusion `diffc`. Pure-value device-offloadable kernel.
inline PpmRiemannOut ppm_riemann_hllc(const PpmInterfaceHydro &st, Real d_m, Real d_p, Real e_m,
                                      Real e_p, Real u_m, Real u_p, Real v_m, Real v_p, Real w_m,
                                      Real w_p, Real ge_m, Real ge_p, Real diffc, Real dx_i,
                                      const PpmSweepParams &sp) noexcept {
  // Roe-averaged state and Einfeldt bounding acoustic wave speeds.
  const Real g1 = sp.gamma - Real(1.0);
  const Real g1i = Real(1.0) / g1;

  const Real sqrtdl = enzo::sqrt(st.dls);
  const Real sqrtdr = enzo::sqrt(st.drs);
  const Real isdlpdr = Real(1.0) / (sqrtdl + sqrtdr);
  const Real vroe1 = (sqrtdl * st.uls + sqrtdr * st.urs) * isdlpdr;
  const Real vroe2 = (sqrtdl * st.vls + sqrtdr * st.vrs) * isdlpdr;
  const Real vroe3 = (sqrtdl * st.wls + sqrtdr * st.wrs) * isdlpdr;
  const Real v2 = vroe1 * vroe1 + vroe2 * vroe2 + vroe3 * vroe3;

  const Real el =
      g1i * st.pls + Real(0.5) * st.dls * (st.uls * st.uls + st.vls * st.vls + st.wls * st.wls);
  const Real er =
      g1i * st.prs + Real(0.5) * st.drs * (st.urs * st.urs + st.vrs * st.vrs + st.wrs * st.wrs);
  const Real hroe = ((el + st.pls) / sqrtdl + (er + st.prs) / sqrtdr) * isdlpdr;

  const Real cs = enzo::sqrt(g1 * enzo::max(hroe - Real(0.5) * v2, sp.tiny_val));
  const Real csl0 = enzo::sqrt(sp.gamma * st.pls / st.dls);
  const Real csr0 = enzo::sqrt(sp.gamma * st.prs / st.drs);
  const Real csl = enzo::min(st.uls - csl0, vroe1 - cs);
  const Real csr = enzo::max(st.urs + csr0, vroe1 + cs);

  const Real bm = enzo::min(csl, Real(0.0));
  const Real bp = enzo::max(csr, Real(0.0));

  // Contact wave speed `cw`, star-region pressure `cp`, and upwind state
  // weights `(sl, sr, sm)` using the compact Toro/Batten HLLC flux form.
  const Real tl = st.pls - (csl - st.uls) * st.dls * st.uls;
  const Real tr = st.prs - (csr - st.urs) * st.drs * st.urs;
  const Real dl = st.dls * (csl - st.uls);
  const Real dr = -st.drs * (csr - st.urs);
  const Real q1 = Real(1.0) / (dl + dr);
  const Real cw = (tr - tl) * q1;
  Real cp = (dl * tr + dr * tl) * q1;
  Real sl, sr, sm;
  if (cw >= Real(0.0)) {
    sl = cw / (cw - bm);
    sr = Real(0.0);
    sm = -bm / (cw - bm);
  } else {
    sl = Real(0.0);
    sr = -cw / (bp - cw);
    sm = bp / (bp - cw);
  }
  cp = enzo::max(cp, Real(0.0));

  // Left/right shifted fluxes and optional CW84 cell-center diffusion.
  const Real dubl = st.dls * st.uls;
  const Real dubr = st.drs * st.urs;
  const Real bm0 = st.uls - bm;
  const Real bp0 = st.urs - bp;
  const Real dfl = dubl - bm * st.dls;
  const Real dfr = dubr - bp * st.drs;
  const Real ufl = dubl * bm0 + st.pls;
  const Real ufr = dubr * bp0 + st.prs;
  const Real vfl = st.dls * st.vls * bm0;
  const Real vfr = st.drs * st.vrs * bp0;
  const Real wfl = st.dls * st.wls * bm0;
  const Real wfr = st.drs * st.wrs * bp0;
  const Real efl = el * bm0 + st.pls * st.uls;
  const Real efr = er * bp0 + st.prs * st.urs;

  Real diffd = Real(0.0), diffuu = Real(0.0), diffuv = Real(0.0), diffuw = Real(0.0),
       diffue = Real(0.0), diffuge = Real(0.0);
  if (sp.ppm_diffusion != 0) {
    diffd = diffc * (d_m - d_p);
    diffuu = diffc * (d_m * u_m - d_p * u_p);
    diffuv = diffc * (d_m * v_m - d_p * v_p);
    diffuw = diffc * (d_m * w_m - d_p * w_p);
    diffue = diffc * (d_m * e_m - d_p * e_p);
    if (sp.dual_energy == 1) {
      diffuge = diffc * (d_m * ge_m - d_p * ge_p);
    }
  }

  // Scale fluxes by dt/dx and add contact-wave pressure work (`sm * cp` in
  // normal momentum, `sm * cp * cw` in total energy).
  const Real qc = sp.dt / dx_i;
  PpmRiemannOut out{};
  out.df = qc * (sl * dfl + sr * dfr + diffd);
  out.uf = qc * (sl * ufl + sr * ufr + diffuu + sm * cp);
  out.vf = qc * (sl * vfl + sr * vfr + diffuv);
  out.wf = qc * (sl * wfl + sr * wfr + diffuw);
  out.ef = qc * (sl * efl + sr * efr + diffue + sm * cp * cw);
  if (sp.dual_energy == 1) {
    const Real gefl = bm0 * st.gels * st.dls;
    const Real gefr = bp0 * st.gers * st.drs;
    out.gef = qc * (sl * gefl + sr * gefr + diffuge);
    out.u_adv = sl * bm0 + sr * bp0;
  } else {
    out.gef = Real(0.0);
    out.u_adv = Real(0.0);
  }
  out.col_wl = qc * sl * bm0;
  out.col_wr = qc * sr * bp0;
  return out;
}

// Dispatches interface flux evaluation to TwoShock, HLL, or HLLC according to
// `sp.riemann_solver`, returning zero fluxes for unrecognized enum values.
// Pure-value device-offloadable wrapper.
inline PpmRiemannOut ppm_solve_riemann(const PpmInterfaceHydro &st, Real d_m, Real d_p, Real e_m,
                                       Real e_p, Real u_m, Real u_p, Real v_m, Real v_p, Real w_m,
                                       Real w_p, Real ge_m, Real ge_p, Real diffc, Real dx_i,
                                       const PpmSweepParams &sp) noexcept {
  if (sp.riemann_solver == kPpmRiemannTwoShock) {
    return ppm_riemann_twoshock(st, d_m, d_p, e_m, e_p, u_m, u_p, v_m, v_p, w_m, w_p, ge_m, ge_p,
                                diffc, dx_i, sp);
  }
  if (sp.riemann_solver == kPpmRiemannHLL) {
    return ppm_riemann_hll(st, d_m, d_p, e_m, e_p, u_m, u_p, v_m, v_p, w_m, w_p, ge_m, ge_p, diffc,
                           dx_i, sp);
  }
  if (sp.riemann_solver == kPpmRiemannHLLC) {
    return ppm_riemann_hllc(st, d_m, d_p, e_m, e_p, u_m, u_p, v_m, v_p, w_m, w_p, ge_m, ge_p, diffc,
                            dx_i, sp);
  }
  return PpmRiemannOut{Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0),
                       Real(0.0), Real(0.0), Real(0.0), Real(0.0)};
}

/* ---------- Conservative Update (euler.F) & Dual-Energy Sync (pgas2d_dual.F) ---------- */

// Evaluates updated Eulerian cell density using identical grouping across fallback predicates
// and conservative updates (prevents IEEE-754 (d + df_l) - df_r vs d + (df_l - df_r) drift).
inline constexpr Real ppm_updated_density(Real d_old, Real df_l, Real df_r) noexcept {
  return d_old + (df_l - df_r);
}

inline constexpr bool ppm_needs_riemann_fallback(Real d_old, Real e_old, Real df_l,
                                                 Real df_r) noexcept {
  return ppm_updated_density(d_old, df_l, df_r) <= Real(0.0) || e_old < Real(0.0);
}

// Applies the 1D conservative Eulerian cell update (matching euler.F) using the shared
// ppm_updated_density grouping and optional sp.small_rho floor prior to positivity checks.
// Returns err = 0 on success, 1 if dnu <= 0, 2 if updated gas energy ge < 0, or 3 if e_old < 0.
inline PpmCellUpdateOut ppm_euler_update_cell(Real d_old, Real e_old, Real u_old, Real v_old,
                                              Real w_old, Real ge_old, Real gr_val, Real dx_i,
                                              Real df_l, Real df_r, Real ef_l, Real ef_r, Real uf_l,
                                              Real uf_r, Real vf_l, Real vf_r, Real wf_l, Real wf_r,
                                              Real gef_l, Real gef_r, Real u_adv_l, Real u_adv_r,
                                              const PpmSweepParams &sp) noexcept {
  PpmCellUpdateOut out{};
  out.err = 0;
  Real dnu = ppm_updated_density(d_old, df_l, df_r);
  if (sp.small_rho > Real(0.0)) {
    dnu = enzo::max(dnu, sp.small_rho);
  }
  if (dnu <= Real(0.0)) {
    out.err = 1;
  } else if (e_old < Real(0.0)) {
    out.err = 3;
  }
  const Real dnuinv = Real(1.0) / dnu;
  Real u_new = (u_old * d_old + (uf_l - uf_r)) * dnuinv;
  const Real v_new = (v_old * d_old + (vf_l - vf_r)) * dnuinv;
  const Real w_new = (w_old * d_old + (wf_l - wf_r)) * dnuinv;
  Real e_new = enzo::max(Real(0.1) * e_old, (e_old * d_old + (ef_l - ef_r)) * dnuinv);

  Real ge_new = ge_old;
  if (sp.dual_energy == 1) {
    const Real pcent = enzo::max((sp.gamma - Real(1.0)) * ge_old * d_old, sp.tiny_val);
    const Real ges = (sp.dt / dx_i) * pcent * (u_adv_l - u_adv_r);
    ge_new = enzo::max((ge_old * d_old + (gef_l - gef_r) + ges) * dnuinv, Real(0.5) * ge_old);
    if (ge_new < Real(0.0)) {
      out.err = 2;
    }
  }

  if (sp.gravity_on == 1) {
    /* GRAVITY_METHOD1 (euler.F lines 253-265) */
    u_new = u_new + sp.dt * gr_val * Real(0.5) * (d_old * dnuinv + Real(1.0));
    e_new = e_new + sp.dt * gr_val * Real(0.5) * (u_new + u_old * d_old * dnuinv);
    e_new = enzo::max(e_new, sp.tiny_val);
  }

  out.d = dnu;
  out.e = e_new;
  out.u = u_new;
  out.v = v_new;
  out.w = w_new;
  out.ge = ge_new;
  return out;
}

// Synchronizes advected internal energy `ge_c` against total-minus-kinetic
// energy `ge1` using Bryan et al. (1995) thresholds `eta1` and `eta2` with
// neighbor total-energy densities `de_m1`/`de_p1` (port of pgas2d_dual.F).
// Floors specific internal energy at `min_pressure` and returns consistent
// `(e_out, ge_c, p_out)` in code units. Pure-value device-offloadable helper.
inline PpmDualSyncOut ppm_dual_energy_sync_cell(Real d_c, Real e_c, Real ge_c, Real u_c, Real v_c,
                                                Real w_c, Real de_m1, Real de_p1,
                                                const PpmSweepParams &sp) noexcept {
  const Real ke = Real(0.5) * (u_c * u_c + v_c * v_c + w_c * w_c);
  const Real ge1 = e_c - ke;
  const Real demax = enzo::max(d_c * e_c, enzo::max(de_m1, de_p1));
  if (ge1 * d_c / demax > sp.eta2) {
    ge_c = ge1;
  }
  Real ge2 = (ge1 / e_c > sp.eta1) ? ge1 : ge_c;
  ge2 = enzo::max(ge2, sp.min_pressure / ((sp.gamma - Real(1.0)) * d_c));
  const Real e_out = e_c - ge1 + ge2;
  const Real p_out = (sp.gamma - Real(1.0)) * d_c * ge2;
  return PpmDualSyncOut{e_out, ge_c, p_out};
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::ppm

#endif  // ENZO_PPM_KERNELS_H_
