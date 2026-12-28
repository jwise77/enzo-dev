/***********************************************************************
/
/  GRID CLASS (COMPUTE TIME STEP)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1: 2010 Tom Abel, added MHD part
/
/  PURPOSE:
/
/  RETURNS:
/    dt   - timestep
/
************************************************************************/

// Compute the timestep from all the constrains for this grid.
//
// Somebody fix the error handling in this routine! please.
//

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <cstring>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "BrickBatch.h"
#include "EnzoBatchExec.h"
#include "EnzoDeviceStaging.h"
#include "EnzoEOS.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "Hierarchy.h"
#include "ActiveParticle.h"
#include "RadiativeTransferParameters.h"
#include "EnzoCFLHost.h"
#include "EnzoScratchPool.h"
#include "particles/RankParticleKernels.h"
#include "phys_constants.h"
#include "rk/RkTypes.h"

/* function prototypes */

int CosmologyComputeExpansionTimestep(FLOAT time, Real *dtExpansion);

namespace {

// Vectorized max-abs reduction over a contiguous Real array (for gravity/rad-pressure
// acceleration and particle-velocity CFL bounds without per-cell sqrt/divide).
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
__attribute__((noinline, min_vector_width(512)))
#endif
Real max_abs_contiguous(int n, enzo::RestrictPtr<const Real> data) noexcept {
  Real max_v = Real(0.0);
  for (int i = 0; i < n; ++i) {
    const Real av = enzo::abs(data[i]);
    if (av > max_v) {
      max_v = av;
    }
  }
  return max_v;
}

// Fused active-row pressure + PPM 3D unsplit CFL max-rate reduction for
// DualEnergyFormalism ideal gas with MultiSpecies > 1 (H2 rovibrational gamma).
// Avoids allocating/computing pressure on ghost zones and keeps the common
// non-vibrational path 100% SIMD-vectorized.
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
__attribute__((noinline, min_vector_width(512)))
#endif
Coord cfl_ppm_dual_h2_row(int nx, enzo::RestrictPtr<const Real> dens,
                          enzo::RestrictPtr<const Real> ge, enzo::RestrictPtr<const Real> u,
                          enzo::RestrictPtr<const Real> v, enzo::RestrictPtr<const Real> w,
                          enzo::RestrictPtr<const Real> de, enzo::RestrictPtr<const Real> hi,
                          enzo::RestrictPtr<const Real> hii, enzo::RestrictPtr<const Real> he1,
                          enzo::RestrictPtr<const Real> he2, enzo::RestrictPtr<const Real> he3,
                          enzo::RestrictPtr<const Real> h2i, enzo::RestrictPtr<const Real> h2ii,
                          Real gamma_v, Real gm1, Real inv_gm1, Real tiny_v, Real temp_units,
                          Real vgx, Real vgy, Real vgz, Coord dx0, Coord dy0, Coord dz0,
                          Coord inv_dx, Coord inv_dy, Coord inv_dz, bool pow2_d,
                          int &any_nan) noexcept {
  // Pass 1: Vectorized rigid-rotor H2 evaluation (gh2_inv = 2.5), flagging warm H2 cells.
  Coord row_max = Coord(0.0);
  int any_vib = 0;
  int row_nan = 0;
  for (int i = 0; i < nx; ++i) {
    const Real d = dens[i];
    if (d != d) {
      row_nan = 1;
    }
    Real p = gm1 * d * ge[i];
    if (!(p >= tiny_v)) {
      p = tiny_v;
    }
    const Real nd_raw = Real(0.25) * (he1[i] + he2[i] + he3[i]) + hi[i] + hii[i] + de[i];
    const Real nd = (nd_raw == Real(0.0)) ? tiny_v : nd_raw;
    const Real nh2 = Real(0.5) * (h2i[i] + h2ii[i]);
    if (nh2 > Real(0.999e-3) * nd) {
      any_vib = 1;
    }
    const Real gamma1 = Real(1.0) + (nh2 + nd) / (nh2 * Real(2.5) + nd * inv_gm1);
    const Real p_eff = p * ((gamma1 - Real(1.0)) / gm1);
    const Real cs = enzo::max(enzo::sqrt(gamma_v * p_eff / d), tiny_v);
    const Coord ux = static_cast<Coord>(cs + enzo::abs(u[i] - vgx));
    const Coord vy = static_cast<Coord>(cs + enzo::abs(v[i] - vgy));
    const Coord wz = static_cast<Coord>(cs + enzo::abs(w[i] - vgz));
    const Coord rate =
        pow2_d ? (ux * inv_dx + vy * inv_dy + wz * inv_dz) : (ux / dx0 + vy / dy0 + wz / dz0);
    if (rate > row_max) {
      row_max = rate;
    }
  }
  // Pass 2: Re-evaluate row max with full H2 rovibrational gamma1 via EnzoEOS when needed.
  if (any_vib) {
    row_max = Coord(0.0);
    for (int i = 0; i < nx; ++i) {
      const Real d = dens[i];
      Real p = gm1 * d * ge[i];
      if (!(p >= tiny_v)) {
        p = tiny_v;
      }
      const Real nd_raw = Real(0.25) * (he1[i] + he2[i] + he3[i]) + hi[i] + hii[i] + de[i];
      const Real nd = (nd_raw == Real(0.0)) ? tiny_v : nd_raw;
      const Real nh2 = Real(0.5) * (h2i[i] + h2ii[i]);
      const Real gamma1_m1 = enzo::eos::compute_h2_gamma1_m1(p, nd, nh2, inv_gm1, temp_units);
      const Real p_eff = p * (gamma1_m1 / gm1);
      if (p_eff != p_eff) {
        row_nan = 1;
      }
      const Real cs = enzo::max(enzo::sqrt(gamma_v * p_eff / d), tiny_v);
      const Coord ux = static_cast<Coord>(cs + enzo::abs(u[i] - vgx));
      const Coord vy = static_cast<Coord>(cs + enzo::abs(v[i] - vgy));
      const Coord wz = static_cast<Coord>(cs + enzo::abs(w[i] - vgz));
      const Coord rate =
          pow2_d ? (ux * inv_dx + vy * inv_dy + wz * inv_dz) : (ux / dx0 + vy / dy0 + wz / dz0);
      if (rate > row_max) {
        row_max = rate;
      }
    }
  }
  if (row_nan) {
    any_nan = 1;
  }
  return row_max;
}

// Fused active-row pressure + PPM 3D unsplit CFL max-rate reduction for
// DualEnergyFormalism ideal gas with MultiSpecies <= 1.
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
__attribute__((noinline, min_vector_width(512)))
#endif
Coord cfl_ppm_dual_ideal_row(int nx, enzo::RestrictPtr<const Real> dens,
                             enzo::RestrictPtr<const Real> ge, enzo::RestrictPtr<const Real> u,
                             enzo::RestrictPtr<const Real> v, enzo::RestrictPtr<const Real> w,
                             Real gamma_v, Real gm1, Real tiny_v, Real vgx, Real vgy, Real vgz,
                             Coord dx0, Coord dy0, Coord dz0, Coord inv_dx, Coord inv_dy,
                             Coord inv_dz, bool pow2_d, int &any_nan) noexcept {
  Coord row_max = Coord(0.0);
  int row_nan = 0;
  if (pow2_d) {
    for (int i = 0; i < nx; ++i) {
      const Real d = dens[i];
      if (d != d) {
        row_nan = 1;
      }
      Real p = gm1 * d * ge[i];
      if (!(p >= tiny_v)) {
        p = tiny_v;
      }
      const Real cs = enzo::max(enzo::sqrt(gamma_v * p / d), tiny_v);
      const Coord rate = static_cast<Coord>(cs + enzo::abs(u[i] - vgx)) * inv_dx +
                         static_cast<Coord>(cs + enzo::abs(v[i] - vgy)) * inv_dy +
                         static_cast<Coord>(cs + enzo::abs(w[i] - vgz)) * inv_dz;
      if (rate > row_max) {
        row_max = rate;
      }
    }
  } else {
    for (int i = 0; i < nx; ++i) {
      const Real d = dens[i];
      if (d != d) {
        row_nan = 1;
      }
      Real p = gm1 * d * ge[i];
      if (!(p >= tiny_v)) {
        p = tiny_v;
      }
      const Real cs = enzo::max(enzo::sqrt(gamma_v * p / d), tiny_v);
      const Coord rate = static_cast<Coord>(cs + enzo::abs(u[i] - vgx)) / dx0 +
                         static_cast<Coord>(cs + enzo::abs(v[i] - vgy)) / dy0 +
                         static_cast<Coord>(cs + enzo::abs(w[i] - vgz)) / dz0;
      if (rate > row_max) {
        row_max = rate;
      }
    }
  }
  if (row_nan) {
    any_nan = 1;
  }
  return row_max;
}

// Gate predicate for the GPU single-grid and batched level CFL fast paths.
// Returns false when ProblemType 63 (one-zone free-fall), cooling, conduction,
// CR diffusion/streaming, FDM quantum pressure, minimum pressure support, or
// an unsupported HydroMethod requires host per-grid ComputeTimeStep.
bool can_use_fast_cfl_path() noexcept {
  if (ProblemType == 63 || UseCoolingTimestep == TRUE || IsotropicConduction ||
      AnisotropicConduction || (CRModel && (CRDiffusion || CRStreaming)) || QuantumPressure ||
      UseMinimumPressureSupport) {
    return false;
  }
  if (HydroMethod != PPM_DirectEuler && HydroMethod != Zeus_Hydro && HydroMethod != HD_RK &&
      HydroMethod != MHD_RK && HydroMethod != MHD_Li) {
    return false;
  }
  return true;
}

enzo::eos::EOSParams make_cfl_eos_params(int rank, Real TempUnits, Real VelUnits, Real DensUnits) {
  return enzo::eos::make_cell_eos_params_with_units(rank, static_cast<double>(DensUnits),
                                                    static_cast<double>(VelUnits), TempUnits);
}

// Device-callable cell CFL kernels shared by direct GPU and BrickBatch paths.
ENZO_BEGIN_DECLARE_TARGET

// Computes the hydrodynamic CFL timestep (code time) for one cell in
// PPM_DirectEuler, Zeus_Hydro, or HD_RK with no MHD, CR, or non-ideal EOS.
// Inputs: read-only SoA baryon slab bslab strided by fs, cell index,
// proper-scaling factor afloat, cell widths dx/dy/dz, grid velocity vg*,
// and precomputed EOS scalars. Device-callable, noexcept, scalar-only math.
inline Real eval_ideal_hydro_cfl_cell(const Real *bslab, std::size_t fs, std::size_t cell, int rank,
                                      Real dx, Real dy, Real dz, int dens_f, int ge_f, int v1_f,
                                      int v2_f, int v3_f, int te_f, int de_f, int hi_f, int hii_f,
                                      int hei_f, int heii_f, int heiii_f, int h2i_f, int h2ii_f,
                                      bool is_hd_rk, bool use_de, bool use_h2_gamma,
                                      bool have_h2_fields, Real temp_units_v, Real min_sup_v,
                                      int max_vi, Real gamma_v, Real gm1_v, Real gm1_rk,
                                      Real afloat, Real vgx, Real vgy, Real vgz, Real cfl,
                                      Real tiny_v, Real huge_v) noexcept {
  const Real rho = bslab[static_cast<std::size_t>(dens_f) * fs + cell];
  const Real vx = bslab[static_cast<std::size_t>(v1_f) * fs + cell];
  const Real vy =
      (max_vi > 1 && v2_f >= 0) ? bslab[static_cast<std::size_t>(v2_f) * fs + cell] : Real(0.0);
  const Real vz =
      (max_vi > 2 && v3_f >= 0) ? bslab[static_cast<std::size_t>(v3_f) * fs + cell] : Real(0.0);
  Real eint = Real(0.0);
  if (use_de && ge_f >= 0) {
    eint = bslab[static_cast<std::size_t>(ge_f) * fs + cell];
  } else {
    const Real te = (te_f >= 0) ? bslab[static_cast<std::size_t>(te_f) * fs + cell] : Real(0.0);
    Real v2 = vx * vx;
    if (max_vi > 1)
      v2 += vy * vy;
    if (max_vi > 2)
      v2 += vz * vz;
    eint = te - Real(0.5) * v2;
  }
  // HD_RK uses gm1_rk floor, proper spacings (dx*afloat), max-axis rate, and
  // no grid-velocity shift or minimum pressure support.
  if (is_hd_rk) {
    const Real pres = gm1_rk * rho * eint;
    const Real cs = enzo::sqrt(gamma_v * enzo::max(pres / rho, tiny_v));
    const Real rx = (cs + enzo::abs(vx)) / (dx * afloat);
    const Real ry = (rank > 1) ? (cs + enzo::abs(vy)) / (dy * afloat) : Real(0.0);
    const Real rz = (rank > 2) ? (cs + enzo::abs(vz)) / (dz * afloat) : Real(0.0);
    return cfl / enzo::max(enzo::max(rx, ry), enzo::max(rz, tiny_v));
  }
  // Ideal-gas pressure with NaN-safe tiny_v floor and optional Jeans support.
  Real pres = gm1_v * rho * eint;
  if (!(pres >= tiny_v))
    pres = tiny_v;
  if (min_sup_v > Real(0.0)) {
    const Real min_p = min_sup_v * gm1_v * rho * rho;
    if (pres < min_p)
      pres = min_p;
  }
  // H2 rovibrational effective gamma1 (number-density weights: He 0.25, H2 0.5).
  if (use_h2_gamma) {
    Real num_dens = Real(0.0);
    Real n_h2 = Real(0.0);
    if (have_h2_fields) {
      num_dens = bslab[static_cast<std::size_t>(hi_f) * fs + cell] +
                 bslab[static_cast<std::size_t>(hii_f) * fs + cell] +
                 bslab[static_cast<std::size_t>(de_f) * fs + cell] +
                 Real(0.25) * (bslab[static_cast<std::size_t>(hei_f) * fs + cell] +
                               bslab[static_cast<std::size_t>(heii_f) * fs + cell] +
                               bslab[static_cast<std::size_t>(heiii_f) * fs + cell]);
      n_h2 = Real(0.5) * (bslab[static_cast<std::size_t>(h2i_f) * fs + cell] +
                          bslab[static_cast<std::size_t>(h2ii_f) * fs + cell]);
    }
    const Real nd = (num_dens == Real(0.0)) ? tiny_v : num_dens;
    const Real temp = enzo::max(temp_units_v * pres / (nd + n_h2), Real(1.0));
    const Real gamma1 = enzo::eos::compute_h2_gamma_eff(temp, nd, n_h2, gamma_v);
    pres *= (gamma1 - Real(1.0)) / gm1_v;
  }
  // Godunov directional-sum CFL in the frame moving at grid velocity vg*.
  const Real cs = enzo::max(enzo::sqrt(gamma_v * pres / rho), tiny_v);
  Real dt_bar = huge_v;
  if (rank == 1) {
    dt_bar = dx * afloat / (cs + enzo::abs(vx - vgx));
  } else if (rank == 2) {
    dt_bar = afloat / ((cs + enzo::abs(vx - vgx)) / dx + (cs + enzo::abs(vy - vgy)) / dy);
  } else {
    dt_bar = afloat / ((cs + enzo::abs(vx - vgx)) / dx + (cs + enzo::abs(vy - vgy)) / dy +
                       (cs + enzo::abs(vz - vgz)) / dz);
  }
  return dt_bar * cfl;
}

// Returns the acceleration-limited timestep 0.5 * min_d sqrt(dx_d / (|a_d| + tiny_v))
// in code time for one cell of an SoA vector slab (stride elements per component).
// Shared by self-gravity and radiation-pressure acceleration caps on GPU and host.
inline Real eval_accel_cfl_half_dt(const Real *ax_base, std::size_t stride, std::size_t cell,
                                   int rank, Real dx, Real dy, Real dz, int f0, int f1, int f2,
                                   Real tiny_v) noexcept {
  Real dta =
      enzo::sqrt(dx / (enzo::abs(ax_base[static_cast<std::size_t>(f0) * stride + cell]) + tiny_v));
  if (rank > 1 && f1 >= 0) {
    const Real dty = enzo::sqrt(
        dy / (enzo::abs(ax_base[static_cast<std::size_t>(f1) * stride + cell]) + tiny_v));
    if (dty < dta)
      dta = dty;
  }
  if (rank > 2 && f2 >= 0) {
    const Real dtz = enzo::sqrt(
        dz / (enzo::abs(ax_base[static_cast<std::size_t>(f2) * stride + cell]) + tiny_v));
    if (dtz < dta)
      dta = dtz;
  }
  return Real(0.5) * dta;
}

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
struct CflGridDesc {
  const Real *baryon_slab;
  const Real *accel_slab;
  std::size_t field_stride;
  std::size_t accel_stride;
  Real dx, dy, dz;
  int dims0, dims1;
  int s0, s1, s2;
  int nx, ny, nz;
  int act_s0, act_e0;
  int act_s1, act_e1;
  int act_s2, act_e2;
  int total_cells;
  int rank;
  int has_baryon;
  int has_accel;

  constexpr bool in_active(int i, int j, int k) const noexcept {
    return i >= act_s0 && i <= act_e0 && j >= act_s1 && j <= act_e1 && k >= act_s2 && k <= act_e2;
  }
};
#endif

/*
 * compute_cell_cfl_dt
 *
 * General device-callable per-cell CFL timestep kernel (code time) reused by
 * the single-grid GPU fast path and the BrickBatch fallback across
 * PPM_DirectEuler, Zeus_Hydro, MHD_Li, HD_RK, and MHD_RK.
 *
 * Governing equations:
 *   - HD_RK / MHD_RK: dt = cfl_safety / max_d((c_wave,d + |v_d|) / (dx_d * a)),
 *     with gas pressure/sound speed from compute_rk_eos_mode2, optional CR
 *     term CRgamma * P_cr / rho, and fast magnetosonic speed for MHD_RK.
 *   - MHD_Li: matches legacy mhd_dt.F (Rank_Hack = 3, dy/dz = 1 when inactive,
 *     Godunov inverse sum 1 / (dtx + dty + dtz)) scaled by cfl_safety * a.
 *   - PPM_DirectEuler / Zeus_Hydro: directional sum (PPM) or axis minimum
 *     (Zeus) in the GridVelocity frame; Zeus adds quadratic viscosity limit
 *     dx_d * a / (4 * zeus_c2 * max(v_d - v_{d+1}, tiny_v)).
 *
 * Algorithm steps:
 *   Step 1: Gather primitive/conserved cell state from SoA slab bslab.
 *   Step 2: Handle HD_RK / MHD_RK max-axis characteristic wave rate.
 *   Step 3: Compute H2 species densities and pressure via compute_cell_pressure.
 *   Step 4: Evaluate MHD_Li legacy Godunov rate or PPM/Zeus directional CFL
 *           plus Zeus forward-difference artificial viscosity.
 *
 * Residency & invariants:
 *   - Declared inside ENZO_BEGIN_DECLARE_TARGET, noexcept, zero allocations.
 *   - Expects read-only SoA bslab with fstride elements per field; forward
 *     Zeus neighbor reads clamp at patch upper indices e0..e2.
 */
inline Real compute_cell_cfl_dt(const Real *bslab, int fstride, std::size_t cell, int d0, int d1,
                                int i, int j, int k, int e0, int e1, int e2, FLOAT dx, FLOAT dy,
                                FLOAT dz, Real afloat, Real vgx, Real vgy, Real vgz,
                                Real cfl_safety, Real zeus_c2, Real huge_v,
                                enzo::eos::FieldIndexBundle fb, enzo::eos::EOSParams ep,
                                bool is_rk_uct_mhd = false) noexcept {
  // Step 1: Load cell state from SoA bslab (inactive fields default to 0).
  const Real tiny_v = ep.tiny_val;
  const Real rho = bslab[static_cast<std::size_t>(fb.dens) * fstride + cell];
  const Real vx = bslab[static_cast<std::size_t>(fb.vel1) * fstride + cell];
  const Real vy = (ep.max_vel_index > 1 && fb.vel2 >= 0)
                      ? bslab[static_cast<std::size_t>(fb.vel2) * fstride + cell]
                      : Real(0.0);
  const Real vz = (ep.max_vel_index > 2 && fb.vel3 >= 0)
                      ? bslab[static_cast<std::size_t>(fb.vel3) * fstride + cell]
                      : Real(0.0);
  const Real te =
      (fb.te >= 0) ? bslab[static_cast<std::size_t>(fb.te) * fstride + cell] : Real(0.0);
  const Real ge = (ep.dual_energy != 0 && fb.ge >= 0)
                      ? bslab[static_cast<std::size_t>(fb.ge) * fstride + cell]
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
  const Real cr = (ep.cr_model != 0 && fb.cr >= 0)
                      ? bslab[static_cast<std::size_t>(fb.cr) * fstride + cell]
                      : Real(0.0);

  // Step 2: HD_RK / MHD_RK / RK-UCT MHD_Li max-axis rate using proper spacing (no vg* shift).
  if (ep.hydro_method == HD_RK || ep.hydro_method == MHD_RK || is_rk_uct_mhd) {
    const Real eint = enzo::eos::extract_gas_energy(te, ge, rho, vx, vy, vz, bx, by, bz, ep);
    const Real cs = enzo::eos::compute_rk_eos_mode2(rho, eint, ep).cs;
    const Real dxinv = static_cast<Real>(Real(1.0) / (static_cast<Real>(dx) * afloat));
    const Real dyinv =
        (ep.rank > 1) ? static_cast<Real>(Real(1.0) / (static_cast<Real>(dy) * afloat)) : Real(0.0);
    const Real dzinv =
        (ep.rank > 2) ? static_cast<Real>(Real(1.0) / (static_cast<Real>(dz) * afloat)) : Real(0.0);

    Real rate_x = Real(0.0), rate_y = Real(0.0), rate_z = Real(0.0);
    if (ep.hydro_method == HD_RK) {
      rate_x = (cs + enzo::abs(vx)) * dxinv;
      if (ep.rank > 1)
        rate_y = (cs + enzo::abs(vy)) * dyinv;
      if (ep.rank > 2)
        rate_z = (cs + enzo::abs(vz)) * dzinv;
    } else {
      // MHD_RK adds cosmic-ray pressure stiffness into the fast-mode speed.
      Real cs2 = cs * cs;
      if (ep.cr_model != 0) {
        const Real pcr = (ep.cr_gamma - Real(1.0)) * cr;
        cs2 += ep.cr_gamma * pcr / rho;
      }
      const Real b2 = bx * bx + by * by + bz * bz;
      rate_x = (enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2(bx, b2, rho, cs2)) + enzo::abs(vx)) *
               dxinv;
      if (ep.rank > 1)
        rate_y =
            (enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2(by, b2, rho, cs2)) + enzo::abs(vy)) *
            dyinv;
      if (ep.rank > 2)
        rate_z =
            (enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2(bz, b2, rho, cs2)) + enzo::abs(vz)) *
            dzinv;
    }
    const Real max_rate = enzo::max(enzo::max(rate_x, rate_y), enzo::max(rate_z, tiny_v));
    return cfl_safety / max_rate;
  }

  // Step 3: PPM_DirectEuler, Zeus_Hydro, or MHD_Li pressure (H2 weights: He 0.25, H2 0.5).
  Real num_dens = Real(0.0);
  Real n_h2 = Real(0.0);
  if (ep.multi_species > 1 && fb.de >= 0 && fb.hi >= 0 && fb.hii >= 0 && fb.hei >= 0 &&
      fb.heii >= 0 && fb.heiii >= 0 && fb.h2i >= 0 && fb.h2ii >= 0) {
    num_dens = bslab[static_cast<std::size_t>(fb.hi) * fstride + cell] +
               bslab[static_cast<std::size_t>(fb.hii) * fstride + cell] +
               bslab[static_cast<std::size_t>(fb.de) * fstride + cell] +
               Real(0.25) * (bslab[static_cast<std::size_t>(fb.hei) * fstride + cell] +
                             bslab[static_cast<std::size_t>(fb.heii) * fstride + cell] +
                             bslab[static_cast<std::size_t>(fb.heiii) * fstride + cell]);
    n_h2 = Real(0.5) * (bslab[static_cast<std::size_t>(fb.h2i) * fstride + cell] +
                        bslab[static_cast<std::size_t>(fb.h2ii) * fstride + cell]);
  }
  const Real pres =
      enzo::eos::compute_cell_pressure(rho, te, ge, vx, vy, vz, bx, by, bz, cr, num_dens, n_h2, ep);

  // Step 4: MHD_Li matches legacy mhd_dt.F bit-for-bit (Rank_Hack = 3, dy/dz
  // default to 1.0, dinv = 1/sqrt(rho), va^2 = (B*dinv)^2, Godunov sum).
  if (ep.hydro_method == MHD_Li) {
    const Real dinv = Real(1.0) / enzo::sqrt(rho);
    const Real bxa = (bx * dinv) * (bx * dinv);
    const Real bya = (by * dinv) * (by * dinv);
    const Real bza = (bz * dinv) * (bz * dinv);
    const Real cs2 = ep.gamma * pres / rho;
    const Real mx = cs2 + bxa + bya + bza;
    const Real dy_eff = (ep.rank > 1) ? static_cast<Real>(dy) : Real(1.0);
    const Real dz_eff = (ep.rank > 2) ? static_cast<Real>(dz) : Real(1.0);
    const Real cfx = enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2_from_va2(bxa, mx, cs2));
    const Real cfy = enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2_from_va2(bya, mx, cs2));
    const Real cfz = enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2_from_va2(bza, mx, cs2));
    const Real dtx = (cfx + enzo::abs(vx)) / static_cast<Real>(dx);
    const Real dty = (cfy + enzo::abs(vy)) / dy_eff;
    const Real dtz = (cfz + enzo::abs(vz)) / dz_eff;
    return (Real(1.0) / (dtx + dty + dtz)) * cfl_safety * afloat;
  }
  // Pressure-free mode collapses sound speed to tiny_v; PPM sums directional
  // rates whereas Zeus takes the minimum axis crossing time in the vg* frame.
  Real cs = enzo::max(enzo::sqrt(ep.gamma * pres / rho), tiny_v);
  if (ep.pressure_free == 1) {
    cs = tiny_v;
  }

  Real dt_bar = huge_v;
  if (ep.rank == 1) {
    dt_bar = static_cast<Real>(dx) * afloat / (cs + enzo::abs(vx - vgx));
  } else if (ep.rank == 2) {
    if (ep.hydro_method == PPM_DirectEuler) {
      dt_bar = afloat / ((cs + enzo::abs(vx - vgx)) / static_cast<Real>(dx) +
                         (cs + enzo::abs(vy - vgy)) / static_cast<Real>(dy));
    } else {
      dt_bar = enzo::min(static_cast<Real>(dx) * afloat / (cs + enzo::abs(vx - vgx)),
                         static_cast<Real>(dy) * afloat / (cs + enzo::abs(vy - vgy)));
    }
  } else {
    if (ep.hydro_method == PPM_DirectEuler) {
      dt_bar = afloat / ((cs + enzo::abs(vx - vgx)) / static_cast<Real>(dx) +
                         (cs + enzo::abs(vy - vgy)) / static_cast<Real>(dy) +
                         (cs + enzo::abs(vz - vgz)) / static_cast<Real>(dz));
    } else {
      dt_bar = enzo::min(enzo::min(static_cast<Real>(dx) * afloat / (cs + enzo::abs(vx - vgx)),
                                   static_cast<Real>(dy) * afloat / (cs + enzo::abs(vy - vgy))),
                         static_cast<Real>(dz) * afloat / (cs + enzo::abs(vz - vgz)));
    }
  }
  Real dt_cell = dt_bar * cfl_safety;

  // Zeus quadratic artificial viscosity limit using forward face-adjacent
  // velocity differences (clamped to self velocity past active end e0..e2).
  if (ep.hydro_method == Zeus_Hydro) {
    const Real vxp = (i <= e0) ? bslab[static_cast<std::size_t>(fb.vel1) * fstride + cell + 1] : vx;
    Real dt_visc =
        static_cast<Real>(dx) * afloat / (Real(4.0) * zeus_c2 * enzo::max(vx - vxp, tiny_v));
    if (ep.rank > 1 && fb.vel2 >= 0) {
      const Real vyp = (j <= e1) ? bslab[static_cast<std::size_t>(fb.vel2) * fstride + cell +
                                         static_cast<std::size_t>(d0)]
                                 : vy;
      const Real dvy =
          static_cast<Real>(dy) * afloat / (Real(4.0) * zeus_c2 * enzo::max(vy - vyp, tiny_v));
      if (dvy < dt_visc)
        dt_visc = dvy;
    }
    if (ep.rank > 2 && fb.vel3 >= 0) {
      const Real vzp = (k <= e2)
                           ? bslab[static_cast<std::size_t>(fb.vel3) * fstride + cell +
                                   static_cast<std::size_t>(d0) * static_cast<std::size_t>(d1)]
                           : vz;
      const Real dvz =
          static_cast<Real>(dz) * afloat / (Real(4.0) * zeus_c2 * enzo::max(vz - vzp, tiny_v));
      if (dvz < dt_visc)
        dt_visc = dvz;
    }
    if (dt_visc < dt_cell)
      dt_cell = dt_visc;
  }

  return dt_cell;
}
ENZO_END_DECLARE_TARGET

}  // namespace

/*
 * grid::ComputeTimeStep
 *
 * Computes the minimum stable timestep (code time) across all active physics
 * constraints on this grid, returning huge_number on non-owning MPI ranks.
 *
 * Governing equations:
 *   - Hydro/MHD CFL: PPM_DirectEuler, Zeus_Hydro, MHD_Li (legacy mhd_dt.F
 *     Godunov sum), HD_RK, and MHD_RK (including CR sound speed contribution);
 *     ProblemType 63 returns OneZoneFreefallTimestepFraction times the
 *     free-fall time sqrt(3*pi / (32 * G * rho * (1 - force_factor))).
 *   - Particles: ParticleCourantSafetyNumber * min_d (dx_d * a / max(|v_d|, tiny)).
 *   - Acceleration: 0.5 * min_d sqrt(dx_d / |a_d|) for self-gravity and
 *     radiative-transfer radiation pressure (note host self-gravity adds
 *     tiny_number outside the fraction, whereas device adds it in denominator).
 *   - Additional host constraints: comoving expansion, thermal conduction,
 *     CR diffusion/streaming (conduction and CR diffusion scaled by
 *     NumberOfGhostZones for subcycling), gas drag 0.5 / GasDragCoefficient,
 *     cooling time, FDM quantum pressure (hbar/m = 5.9157166856e27 cm^2/s for
 *     m = 1e-22 eV), safety velocity (km/s -> code), and FLD MaxRadiationDt.
 *
 * Algorithm steps:
 *   Step 1: Fast GPU device CFL path (when gpu_active() and
 *           can_use_fast_cfl_path()), otherwise sync required slabs to host.
 *   Step 2: Host baryon CFL for PPM/Zeus/MHD_Li (plus ProblemType 63
 *           free-fall shortcut and MHD_Li loop), or HD_RK/MHD_RK full-grid CFL.
 *   Step 3: Regular and active-particle Courant limits.
 *   Step 4: Comoving expansion timestep limit.
 *   Step 5: Self-gravity acceleration limit.
 *   Step 6: Thermal conduction subcycling limit.
 *   Step 7: Cosmic-ray diffusion and streaming limits.
 *   Step 8: Gas drag limit.
 *   Step 9: Cooling timestep limit.
 *   Step 10: Fuzzy dark matter (FDM) quantum-pressure kinetic/potential limits.
 *   Step 11: Reduce all scalar timestep constraints.
 *   Step 12: Radiation-pressure acceleration limit (TRANSFER builds).
 *   Step 13: Safety velocity limit (TRANSFER builds).
 *   Step 14: FLD radiation timestep cap (TRANSFER builds).
 *
 * Residency & invariants:
 *   - Read-only local grid query (no MPI collectives). The GPU fast path
 *     transfers zero bulk bytes D2H and reduces only scalar minima.
 *   - Temporary host buffers use RAII ScratchScope; OpenMP inner-thread loops
 *     are guarded against nested parallel regions.
 */
Real grid::ComputeTimeStep() {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return huge_number;

  this->DebugCheck("ComputeTimeStep");

  /* initialize */

  Real dt, dtTemp;
  Real dtBaryons = huge_number;
  Real dtViscous = huge_number;
  Real dtParticles = huge_number;
  Real dtExpansion = huge_number;
  Real dtAcceleration = huge_number;
  Real dtMHD = huge_number;
  Real dtConduction = huge_number;
  Real dtCR = huge_number;
  Real dtGasDrag = huge_number;
  Real dtCooling = huge_number;
  int dim, i, j, k, index;
  Real dtQuantum = huge_number;  //FDM

  const auto &lvl_cache = enzo::hydro::active_level_timestep_cache();
  const bool use_lvl_cache = (lvl_cache.valid && lvl_cache.time == Time);
  decltype(this->BuildUnitContext()) units{};
  if (use_lvl_cache) {
    units.DensityUnits = lvl_cache.density_units;
    units.LengthUnits = lvl_cache.length_units;
    units.TemperatureUnits = lvl_cache.temperature_units;
    units.TimeUnits = lvl_cache.time_units;
    units.VelocityUnits = lvl_cache.velocity_units;
    units.a = lvl_cache.a;
    units.dadt = lvl_cache.dadt;
  } else {
    units = this->BuildUnitContext();
  }
  const Real LengthUnits = units.LengthUnits;
  const Real TimeUnits = units.TimeUnits;
  const FLOAT a = units.a;
  Real afloat = units.afloat();

  /* Compute the field size. */

  const int size = this->GetGridSize();
  enzo::ScratchScope scratch;

  // Step 1: Fast device CFL path (0 B bulk D2H, scalar min reduction only).
  if (enzo::target::gpu_active() && can_use_fast_cfl_path()) {
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;
    const Real huge_v = static_cast<Real>(huge_number);
    const Real tiny_v = static_cast<Real>(tiny_number);

    if (NumberOfBaryonFields > 0) {
      this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const Real *d_bslab = this->GetDeviceBaryonSlab();
      const int fstride = this->GetBaryonFieldStride();
      enzo::eos::FieldIndexBundle fb{};
      int d_num = 0, ge_num = 0, v1_num = 0, v2_num = 0, v3_num = 0, te_num = 0;
      int b1_num = 0, b2_num = 0, b3_num = 0, phi_num = 0;
      this->IdentifyPhysicalQuantities(d_num, ge_num, v1_num, v2_num, v3_num, te_num, b1_num,
                                       b2_num, b3_num, phi_num);
      fb.dens = d_num;
      fb.ge = ge_num;
      fb.te = te_num;
      fb.vel1 = v1_num;
      fb.vel2 = v2_num;
      fb.vel3 = v3_num;
      fb.b1 = b1_num;
      fb.b2 = b2_num;
      fb.b3 = b3_num;
      // Populate optional CR and H2 species slots; second call fetches CRNum
      // without overwriting B-field indices already stored in fb.
      if (CRModel) {
        int cr_num = 0;
        this->IdentifyPhysicalQuantities(d_num, ge_num, v1_num, v2_num, v3_num, te_num, cr_num);
        fb.cr = cr_num;
      }
      if (MultiSpecies > 1) {
        int de = 0, hi = 0, hii = 0, hei = 0, heii = 0, heiii = 0;
        int hm = 0, h2i = 0, h2ii = 0, di = 0, dii = 0, hdi = 0;
        this->IdentifySpeciesFields(de, hi, hii, hei, heii, heiii, hm, h2i, h2ii, di, dii, hdi);
        fb.de = de;
        fb.hi = hi;
        fb.hii = hii;
        fb.hei = hei;
        fb.heii = heii;
        fb.heiii = heiii;
        fb.h2i = h2i;
        fb.h2ii = h2ii;
      }
      // HD_RK/MHD_RK sweep populated effective ghost cells to match host RK CFL;
      // PPM/Zeus/MHD_Li restrict to active cells GridStartIndex..GridEndIndex.
      const enzo::eos::EOSParams ep = make_cfl_eos_params(GridRank, units.TemperatureUnits,
                                                          units.VelocityUnits, units.DensityUnits);
      const int d0 = GridDimension[0];
      const int d1 = GridDimension[1];
      const int d2 = GridDimension[2];
      const bool gpu_rk_uct_mhd = enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method);
      const bool full_grid = (HydroMethod == HD_RK || HydroMethod == MHD_RK || gpu_rk_uct_mhd);
      const int eff_g = (EffectiveGhostZones > 0) ? EffectiveGhostZones : NumberOfGhostZones;
      const int s0 = full_grid ? std::max(0, GridStartIndex[0] - eff_g) : GridStartIndex[0];
      const int e0 = full_grid ? std::min(d0 - 1, GridEndIndex[0] + eff_g) : GridEndIndex[0];
      const int s1 = (GridRank > 1)
                         ? (full_grid ? std::max(0, GridStartIndex[1] - eff_g) : GridStartIndex[1])
                         : 0;
      const int e1 = (GridRank > 1)
                         ? (full_grid ? std::min(d1 - 1, GridEndIndex[1] + eff_g) : GridEndIndex[1])
                         : 0;
      const int s2 = (GridRank > 2)
                         ? (full_grid ? std::max(0, GridStartIndex[2] - eff_g) : GridStartIndex[2])
                         : 0;
      const int e2 = (GridRank > 2)
                         ? (full_grid ? std::min(d2 - 1, GridEndIndex[2] + eff_g) : GridEndIndex[2])
                         : 0;
      const int nx = e0 - s0 + 1;
      const int ny = e1 - s1 + 1;
      const int nz = e2 - s2 + 1;
      const int plane = nx * ny;
      const int total = plane * nz;
      const FLOAT dx = CellWidth[0][0];
      const FLOAT dy = (GridRank > 1) ? CellWidth[1][0] : FLOAT(1.0);
      const FLOAT dz = (GridRank > 2) ? CellWidth[2][0] : FLOAT(1.0);
      const Real vgx = GridVelocity[0];
      const Real vgy = (GridRank > 1) ? GridVelocity[1] : Real(0.0);
      const Real vgz = (GridRank > 2) ? GridVelocity[2] : Real(0.0);
      const Real cfl = enzo::rk::effective_rk_cfl(CourantSafetyNumber, full_grid, TimeStepping);
      const Real zc2 = ZEUSQuadraticArtificialViscosity;
      // Flatten 1D reduction index to (i_, j_, k_) directly on device slab.
      if (d_bslab != nullptr && total > 0) {
        dtBaryons = enzo::exec::parallel_reduce_min<Real>(total, huge_v, pol, [=](int idx) -> Real {
          const int kk = idx / plane;
          const int rem = idx - kk * plane;
          const int jj = rem / nx;
          const int ii = rem - jj * nx;
          const int i_ = s0 + ii;
          const int j_ = s1 + jj;
          const int k_ = s2 + kk;
          const std::size_t cell = (static_cast<std::size_t>(k_) * static_cast<std::size_t>(d1) +
                                    static_cast<std::size_t>(j_)) *
                                       static_cast<std::size_t>(d0) +
                                   static_cast<std::size_t>(i_);
          return compute_cell_cfl_dt(d_bslab, fstride, cell, d0, d1, i_, j_, k_, e0, e1, e2, dx, dy,
                                     dz, afloat, vgx, vgy, vgz, cfl, zc2, huge_v, fb, ep,
                                     gpu_rk_uct_mhd);
        });
      }
    }

    // Device particle Courant limit (proper spacing dx*a); ActiveParticles
    // remain on host and share ParticleCourantSafetyNumber below.
    if (NumberOfParticles > 0 || NumberOfActiveParticles > 0) {
      if (NumberOfParticles > 0) {
        this->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
        const Real *pv0 = this->GetDeviceParticleVelocity(0);
        const Real *pv1 = (GridRank > 1) ? this->GetDeviceParticleVelocity(1) : nullptr;
        const Real *pv2 = (GridRank > 2) ? this->GetDeviceParticleVelocity(2) : nullptr;
        const Real dc0 = static_cast<Real>(CellWidth[0][0] * a);
        const Real dc1 = (GridRank > 1) ? static_cast<Real>(CellWidth[1][0] * a) : Real(1.0);
        const Real dc2 = (GridRank > 2) ? static_cast<Real>(CellWidth[2][0] * a) : Real(1.0);
        const int rank = GridRank;
        if (pv0 != nullptr) {
          dtParticles = enzo::exec::parallel_reduce_min<Real>(
              NumberOfParticles, huge_v, pol, [=](int pidx) -> Real {
                Real dtp = dc0 / enzo::max(enzo::abs(pv0[pidx]), tiny_v);
                if (rank > 1 && pv1 != nullptr) {
                  const Real dty = dc1 / enzo::max(enzo::abs(pv1[pidx]), tiny_v);
                  if (dty < dtp)
                    dtp = dty;
                }
                if (rank > 2 && pv2 != nullptr) {
                  const Real dtz = dc2 / enzo::max(enzo::abs(pv2[pidx]), tiny_v);
                  if (dtz < dtp)
                    dtp = dtz;
                }
                return dtp;
              });
        }
      }
      // Host ActiveParticles velocity check before safety-factor scaling.
      for (dim = 0; dim < GridRank; dim++) {
        Real dCell = static_cast<Real>(CellWidth[dim][0] * a);
        for (i = 0; i < NumberOfActiveParticles; i++) {
          dtTemp = dCell / enzo::max(fabs(ActiveParticles[i]->ReturnVelocity()[dim]), tiny_number);
          dtParticles = enzo::min(dtParticles, dtTemp);
        }
      }
      if (dtParticles < huge_v)
        dtParticles *= ParticleCourantSafetyNumber;
    }

    // Expansion, device self-gravity acceleration, and gas-drag constraints.
    if (ComovingCoordinates) {
      if (CosmologyComputeExpansionTimestep(Time, &dtExpansion) == FAIL) {
        ENZO_FAIL("nudt: Error in ComputeExpansionTimestep.\n");
      }
    }

    if (SelfGravity && AccelerationField[0] != NULL) {
      this->RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
      const Real *d_acc = this->GetDeviceAccelSlab();
      const int astride = this->GetAccelFieldStride();
      const Real dx0 = static_cast<Real>(CellWidth[0][0]);
      const Real dx1 = (GridRank > 1) ? static_cast<Real>(CellWidth[1][0]) : Real(1.0);
      const Real dx2 = (GridRank > 2) ? static_cast<Real>(CellWidth[2][0]) : Real(1.0);
      const int a1_idx = (GridRank > 1 && AccelerationField[1] != NULL) ? 1 : -1;
      const int a2_idx = (GridRank > 2 && AccelerationField[2] != NULL) ? 2 : -1;
      const int rank = GridRank;
      if (d_acc != nullptr && astride > 0) {
        dtAcceleration =
            enzo::exec::parallel_reduce_min<Real>(size, huge_v, pol, [=](int idx) noexcept -> Real {
              return eval_accel_cfl_half_dt(d_acc, static_cast<std::size_t>(astride),
                                            static_cast<std::size_t>(idx), rank, dx0, dx1, dx2, 0,
                                            a1_idx, a2_idx, tiny_v);
            });
      }
    }

    if (UseGasDrag && GasDragCoefficient != 0.) {
      dtGasDrag = Real(0.5) / GasDragCoefficient;
    }

    dt = enzo::min(dtBaryons, dtParticles);
    dt = enzo::min(dt, dtAcceleration);
    dt = enzo::min(dt, dtExpansion);
    dt = enzo::min(dt, dtGasDrag);
#ifdef TRANSFER
    // Radiation-pressure acceleration limit on active cells (TRANSFER builds).
    if (RadiationPressure && RadiativeTransfer && NumberOfBaryonFields > 0) {
      int rp0 = -1, rp1 = -1, rp2 = -1;
      if (this->IdentifyRadiationPressureFields(rp0, rp1, rp2) == FAIL) {
        ENZO_FAIL("ComputeTimeStep: Error in IdentifyRadiationPressureFields.\n");
      }
      if (rp0 >= 0) {
        this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        const Real *d_bslab = this->GetDeviceBaryonSlab();
        const int fstride = this->GetBaryonFieldStride();
        const int d0 = GridDimension[0];
        const int d1 = (GridRank > 1) ? GridDimension[1] : 1;
        const int as0 = GridStartIndex[0];
        const int ae0 = GridEndIndex[0];
        const int as1 = (GridRank > 1) ? GridStartIndex[1] : 0;
        const int ae1 = (GridRank > 1) ? GridEndIndex[1] : 0;
        const int as2 = (GridRank > 2) ? GridStartIndex[2] : 0;
        const int ae2 = (GridRank > 2) ? GridEndIndex[2] : 0;
        const int anx = ae0 - as0 + 1;
        const int any = ae1 - as1 + 1;
        const int anz = ae2 - as2 + 1;
        const int aplane = anx * any;
        const int atotal = aplane * anz;
        const Real dx0 = static_cast<Real>(CellWidth[0][0]);
        const Real dx1 = (GridRank > 1) ? static_cast<Real>(CellWidth[1][0]) : Real(1.0);
        const Real dx2 = (GridRank > 2) ? static_cast<Real>(CellWidth[2][0]) : Real(1.0);
        const int rank = GridRank;
        // Launch active-cell reduction, then apply safety velocity (km/s -> code)
        // and FLD MaxRadiationDt cap.
        if (d_bslab != nullptr && fstride > 0 && atotal > 0) {
          const Real dtRadPressure = enzo::exec::parallel_reduce_min<Real>(
              atotal, huge_v, pol, [=](int idx) noexcept -> Real {
                const int kk = idx / aplane;
                const int rem = idx - kk * aplane;
                const int jj = rem / anx;
                const int ii = rem - jj * anx;
                const std::size_t cell =
                    (static_cast<std::size_t>(as2 + kk) * d1 + static_cast<std::size_t>(as1 + jj)) *
                        d0 +
                    static_cast<std::size_t>(as0 + ii);
                return eval_accel_cfl_half_dt(d_bslab, static_cast<std::size_t>(fstride), cell,
                                              rank, dx0, dx1, dx2, rp0, rp1, rp2, tiny_v);
              });
          dt = enzo::min(dt, dtRadPressure);
        }
      }
    }
    if (TimestepSafetyVelocity > 0) {
      const Real dtSafetyVelocity = static_cast<Real>(a * CellWidth[0][0]) /
                                    (TimestepSafetyVelocity * Real(1e5) / units.VelocityUnits);
      dt = enzo::min(dt, dtSafetyVelocity);
    }
    if (RadiativeTransferFLD)
      dt = enzo::min(dt, MaxRadiationDt);
#endif
    return dt;
  }

  // Fast path ineligible: pull only active read-only slabs back to host.
  if (enzo::target::gpu_active()) {
    std::uint32_t hmask = enzo::target::kNone;
    if (NumberOfBaryonFields > 0)
      hmask |= enzo::target::kBaryons;
    if (NumberOfParticles > 0)
      hmask |= enzo::target::kParticles;
    if (SelfGravity && AccelerationField[0] != NULL)
      hmask |= enzo::target::kAccel;
    if (QuantumPressure && SelfGravity && PotentialField != NULL)
      hmask |= enzo::target::kPotential;
    if (hmask != enzo::target::kNone) {
      this->RequireOnHost(hmask, enzo::target::AccessMode::kReadOnly);
    }
  }

  // Step 2: Host baryon CFL for PPM_DirectEuler, Zeus_Hydro, MHD_Li, and
  // NoHydro non-FDM tests (which rely on ProblemType 63 free-fall or sound-speed
  // CFL limits). Skip when QuantumPressure is active with NoHydro.

  const bool use_rk_uct_cfl = enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method);
  if (NumberOfBaryonFields > 0 && (HydroMethod != HD_RK) && (HydroMethod != MHD_RK) &&
      !use_rk_uct_cfl && !(QuantumPressure && HydroMethod == NoHydro)) {
    /* Find fields: density, total energy, velocity1-3. */

    int DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num, B1Num, B2Num, B3Num, PhiNum;
    this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num,
                                     B3Num, PhiNum);

    /* For one-zone free-fall test, just compute free-fall time. */
    if (ProblemType == 63) {
      Real *force_factor = scratch.alloc<Real>(static_cast<std::size_t>(size));
      if (this->ComputeOneZoneCollapseFactor(force_factor) == FAIL) {
        ENZO_FAIL("Error in ComputeOneZoneCollapseFactor.\n");
      }

      dt = huge_number;
      for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {      // nothing
        for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {    // metallicity
          for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {  // energy

            index = i + j * GridDimension[0] + k * GridDimension[0] * GridDimension[1];

            dt = enzo::min(
                dt,
                enzo::pow(((3 * pi) / (32 * GravitationalConstant * BaryonField[DensNum][index] *
                                       (1 - force_factor[index]))),
                          0.5));
          }
        }
      }

      dt *= TestProblemData.OneZoneFreefallTimestepFraction;
      return dt;
    }

    /* Fused active-only SIMD fast path for 3D PPM_DirectEuler + DualEnergyFormalism
       (skips pressure_field scratch allocation and ghost-zone EOS work). */
    const bool use_fused_ppm_cfl =
        (GridRank == 3 && HydroMethod == PPM_DirectEuler && DualEnergyFormalism != 0 &&
         EOSType == 0 && !enzo::eos::is_mhd_active() && !PressureFree && !CRModel &&
         !((ProblemType == 60 || ProblemType == 61) && SelfGravity == 1) &&
         GridStartIndex[0] <= GridEndIndex[0] && GridStartIndex[1] <= GridEndIndex[1] &&
         GridStartIndex[2] <= GridEndIndex[2] &&
         CellWidth[0][GridStartIndex[0]] == CellWidth[0][GridEndIndex[0]] &&
         CellWidth[1][GridStartIndex[1]] == CellWidth[1][GridEndIndex[1]] &&
         CellWidth[2][GridStartIndex[2]] == CellWidth[2][GridEndIndex[2]]);

    bool ran_fused_ppm_cfl = false;
    if (use_fused_ppm_cfl) {
      int DeNum = 0, HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0;
      int HMNum = 0, H2INum = 0, H2IINum = 0, DINum = 0, DIINum = 0, HDINum = 0;
      bool species_ok = true;
      if (MultiSpecies > 1) {
        if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                  H2IINum, DINum, DIINum, HDINum) == FAIL) {
          species_ok = false;
        }
      }
      // Hoist uniform-grid inverse cell widths and field base pointers before the OpenMP scan.
      if (species_ok) {
        ran_fused_ppm_cfl = true;
        this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        const int i0 = GridStartIndex[0];
        const int nx = GridEndIndex[0] - i0 + 1;
        const int j0 = GridStartIndex[1];
        const int j1 = GridEndIndex[1];
        const int k0 = GridStartIndex[2];
        const int k1 = GridEndIndex[2];
        const std::size_t stride_j = static_cast<std::size_t>(GridDimension[0]);
        const std::size_t plane = stride_j * static_cast<std::size_t>(GridDimension[1]);
        const Real gm1 = Gamma - Real(1.0);
        const Real inv_gm1 = Real(1.0) / gm1;
        const Real tiny_v = static_cast<Real>(tiny_number);
        const Coord dx0 = CellWidth[0][i0];
        const Coord dy0 = CellWidth[1][j0];
        const Coord dz0 = CellWidth[2][k0];
        int ex = 0, ey = 0, ez = 0;
        const bool pow2_d = (dx0 > Coord(0.0) && std::frexp(dx0, &ex) == Coord(0.5)) &&
                            (dy0 > Coord(0.0) && std::frexp(dy0, &ey) == Coord(0.5)) &&
                            (dz0 > Coord(0.0) && std::frexp(dz0, &ez) == Coord(0.5));
        const Coord inv_dx = Coord(1.0) / dx0;
        const Coord inv_dy = Coord(1.0) / dy0;
        const Coord inv_dz = Coord(1.0) / dz0;
        const Real vgx = GridVelocity[0];
        const Real vgy = GridVelocity[1];
        const Real vgz = GridVelocity[2];
        const Real temp_units = units.TemperatureUnits;
        const Real *dens_p = BaryonField[DensNum];
        const Real *ge_p = BaryonField[GENum];
        const Real *u_p = BaryonField[Vel1Num];
        const Real *v_p = BaryonField[Vel2Num];
        const Real *w_p = BaryonField[Vel3Num];
        const Real *de_p = (MultiSpecies > 1) ? BaryonField[DeNum] : nullptr;
        const Real *hi_p = (MultiSpecies > 1) ? BaryonField[HINum] : nullptr;
        const Real *hii_p = (MultiSpecies > 1) ? BaryonField[HIINum] : nullptr;
        const Real *he1_p = (MultiSpecies > 1) ? BaryonField[HeINum] : nullptr;
        const Real *he2_p = (MultiSpecies > 1) ? BaryonField[HeIINum] : nullptr;
        const Real *he3_p = (MultiSpecies > 1) ? BaryonField[HeIIINum] : nullptr;
        const Real *h2i_p = (MultiSpecies > 1) ? BaryonField[H2INum] : nullptr;
        const Real *h2ii_p = (MultiSpecies > 1) ? BaryonField[H2IINum] : nullptr;
        // Reduce maximum 3D unsplit crossing rate across active (kk, jj) rows in parallel.
        Coord max_rate = Coord(0.0);
        int any_nan = 0;
        [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
        [[maybe_unused]] const int active_cells = nx * (j1 - j0 + 1) * (k1 - k0 + 1);
#ifdef _OPENMP
#pragma omp parallel for if (!omp_in_parallel() && inner_nt > 1 && active_cells >= 8192) \
    num_threads(inner_nt) schedule(static) reduction(max : max_rate) reduction(| : any_nan)
#endif
        for (int kk = k0; kk <= k1; ++kk) {
          const std::size_t slice = static_cast<std::size_t>(kk) * plane;
          for (int jj = j0; jj <= j1; ++jj) {
            const std::size_t base =
                slice + static_cast<std::size_t>(jj) * stride_j + static_cast<std::size_t>(i0);
            const Coord rmax =
                (MultiSpecies > 1)
                    ? cfl_ppm_dual_h2_row(nx, dens_p + base, ge_p + base, u_p + base, v_p + base,
                                          w_p + base, de_p + base, hi_p + base, hii_p + base,
                                          he1_p + base, he2_p + base, he3_p + base, h2i_p + base,
                                          h2ii_p + base, Gamma, gm1, inv_gm1, tiny_v, temp_units,
                                          vgx, vgy, vgz, dx0, dy0, dz0, inv_dx, inv_dy, inv_dz,
                                          pow2_d, any_nan)
                    : cfl_ppm_dual_ideal_row(nx, dens_p + base, ge_p + base, u_p + base, v_p + base,
                                             w_p + base, Gamma, gm1, tiny_v, vgx, vgy, vgz, dx0,
                                             dy0, dz0, inv_dx, inv_dy, inv_dz, pow2_d, any_nan);
            if (rmax > max_rate) {
              max_rate = rmax;
            }
          }
        }
        if (any_nan) {
          // Cold diagnostic fallback matching calc_dt_host NaN printout.
          Real *pressure_field = scratch.alloc<Real>(static_cast<std::size_t>(size));
          this->ComputePressure(Time, pressure_field, 0, 1);
          enzo::hydro::calc_dt_host(
              GridRank, GridDimension[0], GridDimension[1], GridDimension[2], GridStartIndex[0],
              GridEndIndex[0], GridStartIndex[1], GridEndIndex[1], GridStartIndex[2],
              GridEndIndex[2], static_cast<int>(HydroMethod), ZEUSQuadraticArtificialViscosity,
              CellWidth[0], CellWidth[1], CellWidth[2], GridVelocity[0], GridVelocity[1],
              GridVelocity[2], Gamma, PressureFree, afloat, BaryonField[DensNum], pressure_field,
              BaryonField[Vel1Num], BaryonField[Vel2Num], BaryonField[Vel3Num], dtBaryons,
              dtViscous);
        } else if (max_rate > Coord(0.0)) {
          dtBaryons = static_cast<Real>(static_cast<Coord>(afloat) / max_rate);
        }
      }
    }

    if (!ran_fused_ppm_cfl) {
      /* Compute the pressure. */

      Real *pressure_field = scratch.alloc<Real>(static_cast<std::size_t>(size));
      this->ComputePressure(Time, pressure_field, 0,
                            1);  // Note: Force use of CRs to get sound speed correct

      /* Call C++ host helper to compute CFL and viscous timesteps. */

      if (HydroMethod != MHD_Li) {
        enzo::hydro::calc_dt_host(
            GridRank, GridDimension[0], GridDimension[1], GridDimension[2], GridStartIndex[0],
            GridEndIndex[0], GridStartIndex[1], GridEndIndex[1], GridStartIndex[2], GridEndIndex[2],
            static_cast<int>(HydroMethod), ZEUSQuadraticArtificialViscosity, CellWidth[0],
            CellWidth[1], CellWidth[2], GridVelocity[0], GridVelocity[1], GridVelocity[2], Gamma,
            PressureFree, afloat, BaryonField[DensNum], pressure_field, BaryonField[Vel1Num],
            BaryonField[Vel2Num], BaryonField[Vel3Num], dtBaryons, dtViscous);
      }

      // Step 2b: MHD_Li fast magnetosonic CFL matching legacy mhd_dt.F
      // (Rank_Hack = 3, dy/dz default to 1.0, Godunov inverse sum).
      if (HydroMethod == MHD_Li) {
        const Real dy_eff = (CellWidth[1] != NULL) ? static_cast<Real>(CellWidth[1][0]) : Real(1.0);
        const Real dz_eff = (CellWidth[2] != NULL) ? static_cast<Real>(CellWidth[2][0]) : Real(1.0);
        const Real dx_eff = static_cast<Real>(CellWidth[0][0]);
        Real dt_min_ct = huge_number;
        for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
          for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
            for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
              const int idx = i + GridDimension[0] * (j + GridDimension[1] * k);
              const Real rho = BaryonField[DensNum][idx];
              const Real bx = BaryonField[B1Num][idx];
              const Real by = BaryonField[B2Num][idx];
              const Real bz = BaryonField[B3Num][idx];
              const Real dinv = Real(1.0) / enzo::sqrt(rho);
              const Real bxa = (bx * dinv) * (bx * dinv);
              const Real bya = (by * dinv) * (by * dinv);
              const Real bza = (bz * dinv) * (bz * dinv);
              const Real cs2 = Gamma * pressure_field[idx] / rho;
              const Real mx = cs2 + bxa + bya + bza;
              const Real cfx =
                  enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2_from_va2(bxa, mx, cs2));
              const Real cfy =
                  enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2_from_va2(bya, mx, cs2));
              const Real cfz =
                  enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2_from_va2(bza, mx, cs2));
              const Real dtx = (cfx + enzo::abs(BaryonField[Vel1Num][idx])) / dx_eff;
              const Real dty = (cfy + enzo::abs(BaryonField[Vel2Num][idx])) / dy_eff;
              const Real dtz = (cfz + enzo::abs(BaryonField[Vel3Num][idx])) / dz_eff;
              const Real dt_cell = Real(1.0) / (dtx + dty + dtz);
              if (dt_cell != dt_cell) {
                ENZO_VFAIL("dt failure at ({}, {}, {}): d={}, p={}, B=({}, {}, {})\n", i, j, k, rho,
                           pressure_field[idx], bx, by, bz);
              }
              if (dt_cell < dt_min_ct) {
                dt_min_ct = dt_cell;
              }
            }
          }
        }
        dtMHD = dt_min_ct * CourantSafetyNumber * afloat;
      }  //if HydroMethod== MHD_Li
    }

    /* Multiply resulting dt by CourantSafetyNumber (for extra safety!). */

    dtBaryons *= CourantSafetyNumber;
  }

  // Step 2c: Host HD_RK / MHD_RK / RK-UCT MHD_Li CFL sweeps all cells including ghosts and
  // divides CourantSafetyNumber by the maximum wave rate (no vg* shift).
  if (NumberOfBaryonFields > 0 &&
      (HydroMethod == HD_RK || HydroMethod == MHD_RK || use_rk_uct_cfl)) {
    int DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
    int B1Num = -1, B2Num = -1, B3Num = -1, PhiNum = -1, CRNum = -1;
    if (HydroMethod == MHD_RK) {
      if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                           B2Num, B3Num, PhiNum) == FAIL) {
        ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
      }
      if (CRModel) {
        if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum,
                                             CRNum) == FAIL) {
          ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
        }
      }
    } else if (use_rk_uct_cfl) {
      if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                           B2Num, B3Num) == FAIL) {
        ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
      }
    } else {
      if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) ==
          FAIL) {
        ENZO_FAIL("ComputeTimeStep: IdentifyPhysicalQuantities error.\n");
      }
    }
    const enzo::eos::EOSParams ep = make_cfl_eos_params(GridRank, units.TemperatureUnits,
                                                        units.VelocityUnits, units.DensityUnits);
    const bool use_dual = (DualEnergyFormalism != 0);
    const bool is_mhd_rk = (HydroMethod == MHD_RK || use_rk_uct_cfl);
    // Proper inverse spacings (1 / dx / a); dt_temp accumulates max rate (1/t).
    const FLOAT dx = CellWidth[0][0];
    const FLOAT dy = (GridRank > 1) ? CellWidth[1][0] : FLOAT(1.0);
    const FLOAT dz = (GridRank > 2) ? CellWidth[2][0] : FLOAT(1.0);
    const FLOAT dxinv = FLOAT(1.0) / dx / a;
    const FLOAT dyinv = (GridRank > 1) ? FLOAT(1.0) / dy / a : FLOAT(0.0);
    const FLOAT dzinv = (GridRank > 2) ? FLOAT(1.0) / dz / a : FLOAT(0.0);
    Real dt_temp = Real(1.0e-20);
    const int d0 = GridDimension[0];
    const int d1 = GridDimension[1];
    const int d2 = GridDimension[2];
    const int eff_g = (EffectiveGhostZones > 0) ? EffectiveGhostZones : NumberOfGhostZones;
    const int s0 = std::max(0, GridStartIndex[0] - eff_g);
    const int e0 = std::min(d0 - 1, GridEndIndex[0] + eff_g);
    const int s1 = (GridRank > 1) ? std::max(0, GridStartIndex[1] - eff_g) : 0;
    const int e1 = (GridRank > 1) ? std::min(d1 - 1, GridEndIndex[1] + eff_g) : 0;
    const int s2 = (GridRank > 2) ? std::max(0, GridStartIndex[2] - eff_g) : 0;
    const int e2 = (GridRank > 2) ? std::min(d2 - 1, GridEndIndex[2] + eff_g) : 0;
    const bool has_vy = (MaxVelocityIndex > 1 && Vel2Num > 0);
    const bool has_vz = (MaxVelocityIndex > 2 && Vel3Num > 0);
    // Avoid nested OpenMP and skip thread launch overhead below 8192 cells.
#ifdef _OPENMP
    const int n_eff = (e0 - s0 + 1) * (e1 - s1 + 1) * (e2 - s2 + 1);
    const int cfl_inner_nt = enzo_omp::inner_threads();
#pragma omp parallel for if (!omp_in_parallel() && cfl_inner_nt > 1 && n_eff >= 8192) \
    num_threads(cfl_inner_nt) collapse(2) reduction(max : dt_temp) schedule(static)
#endif
    for (int kk = s2; kk <= e2; ++kk) {
      for (int jj = s1; jj <= e1; ++jj) {
        const std::size_t row_off = (static_cast<std::size_t>(kk) * static_cast<std::size_t>(d1) +
                                     static_cast<std::size_t>(jj)) *
                                    static_cast<std::size_t>(d0);
        for (int ii = s0; ii <= e0; ++ii) {
          const std::size_t n = row_off + static_cast<std::size_t>(ii);
          const Real rho = BaryonField[DensNum][n];
          const Real vx = BaryonField[Vel1Num][n];
          const Real vy = has_vy ? BaryonField[Vel2Num][n] : Real(0.0);
          const Real vz = has_vz ? BaryonField[Vel3Num][n] : Real(0.0);
          const Real bx = is_mhd_rk ? BaryonField[B1Num][n] : Real(0.0);
          const Real by = is_mhd_rk ? BaryonField[B2Num][n] : Real(0.0);
          const Real bz = is_mhd_rk ? BaryonField[B3Num][n] : Real(0.0);
          const Real ge = use_dual ? BaryonField[GENum][n] : Real(0.0);
          const Real eint = enzo::eos::extract_gas_energy(BaryonField[TENum][n], ge, rho, vx, vy,
                                                          vz, bx, by, bz, ep);
          const Real cs = enzo::eos::compute_rk_eos_mode2(rho, eint, ep).cs;
          Real rate_x = Real(0.0), rate_y = Real(0.0), rate_z = Real(0.0);
          // MHD_RK includes CR pressure stiffness in the fast magnetosonic speed.
          if (is_mhd_rk) {
            Real cs2 = cs * cs;
            if (CRModel) {
              const Real pcr = (CRgamma - Real(1.0)) * BaryonField[CRNum][n];
              cs2 += CRgamma * pcr / rho;
            }
            const Real b2 = bx * bx + by * by + bz * bz;
            rate_x = (enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2(bx, b2, rho, cs2)) +
                      enzo::abs(vx)) *
                     dxinv;
            if (GridRank > 1)
              rate_y = (enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2(by, b2, rho, cs2)) +
                        enzo::abs(vy)) *
                       dyinv;
            if (GridRank > 2)
              rate_z = (enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2(bz, b2, rho, cs2)) +
                        enzo::abs(vz)) *
                       dzinv;
          } else {
            rate_x = (cs + enzo::abs(vx)) * dxinv;
            if (GridRank > 1)
              rate_y = (cs + enzo::abs(vy)) * dyinv;
            if (GridRank > 2)
              rate_z = (cs + enzo::abs(vz)) * dzinv;
          }
          const Real dt_ltemp = enzo::max(enzo::max(rate_x, rate_y), rate_z);
          if (dt_ltemp > dt_temp) {
            dt_temp = dt_ltemp;
          }
        }
      }
    }
    const Real eff_cfl = enzo::rk::effective_rk_cfl(CourantSafetyNumber, true, TimeStepping);
    if (is_mhd_rk) {
      dtMHD = eff_cfl / dt_temp;
    } else {
      dtBaryons = eff_cfl / dt_temp;
    }
  }

  // Step 3: Particle Courant limit (regular and active particles).

  if (NumberOfParticles > 0 || NumberOfActiveParticles > 0) {
    /* Compute dt constraint from particle velocities. */
    [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();

    for (dim = 0; dim < GridRank; dim++) {
      Real dCell = CellWidth[dim][0] * a;
      const Real *pvel = ParticleVelocity[dim];
      Real max_vel = tiny_number;
      if (NumberOfParticles > 0) {
        if (inner_nt > 1 && NumberOfParticles >= 16384 && !enzo_omp::in_parallel()) {
#ifdef _OPENMP
#pragma omp parallel for num_threads(inner_nt) schedule(static) reduction(max : max_vel)
#endif
          for (int pidx = 0; pidx < NumberOfParticles; pidx++) {
            const Real av = enzo::abs(pvel[pidx]);
            if (av > max_vel)
              max_vel = av;
          }
        } else {
          const Real mv = max_abs_contiguous(NumberOfParticles, pvel);
          if (mv > max_vel)
            max_vel = mv;
        }
        dtTemp = dCell / max_vel;
        dtParticles = enzo::min(dtParticles, dtTemp);
      }
      for (i = 0; i < NumberOfActiveParticles; i++) {
        dtTemp = dCell / enzo::max(fabs(ActiveParticles[i]->ReturnVelocity()[dim]), tiny_number);
        dtParticles = enzo::min(dtParticles, dtTemp);
      }
    }

    /* Multiply resulting dt by ParticleCourantSafetyNumber. */

    dtParticles *= ParticleCourantSafetyNumber;
  }

  // Step 4: Comoving expansion timestep limit.

  if (ComovingCoordinates) {
    if (use_lvl_cache && lvl_cache.has_dt_expansion) {
      dtExpansion = lvl_cache.dt_expansion;
    } else if (CosmologyComputeExpansionTimestep(Time, &dtExpansion) == FAIL) {
      enzo::print(stderr, "nudt: Error in ComputeExpansionTimestep.\n");
      exit(FAIL);
    }
  }

  // Step 5: Self-gravity acceleration limit (0.5 * sqrt(dx / |a| + tiny_number);
  // note tiny_number sits outside the ratio here, unlike eval_accel_cfl_half_dt).
  // Strictly decreasing in |a|, so a single SIMD max-abs reduction per axis + one
  // scalar sqrt is bit-exact and avoids 3 * size double divisions and sqrts.

  if (SelfGravity) {
    for (dim = 0; dim < GridRank; dim++) {
      const Real *acc = AccelerationField[dim];
      if (acc != NULL) {
        const Real max_a = max_abs_contiguous(size, acc);
        if (max_a > Real(0.0)) {
          dtTemp = static_cast<Real>(
              std::sqrt(static_cast<double>(CellWidth[dim][0]) / static_cast<double>(max_a) +
                        static_cast<double>(tiny_number)));
          dtAcceleration = enzo::min(dtAcceleration, dtTemp);
        }
      }
    }
    if (dtAcceleration != huge_number)
      dtAcceleration *= 0.5;
  }

  // Step 6: Thermal conduction limit (scaled by NumberOfGhostZones for subcycling).

  if (IsotropicConduction || AnisotropicConduction) {
    if (this->ComputeConductionTimeStep(dtConduction) == FAIL)
      ENZO_FAIL("Error in ComputeConductionTimeStep.\n");

    dtConduction *= Real(NumberOfGhostZones);  // for subcycling
  }

  // Step 7: Cosmic-ray diffusion (ghost-zone subcycling) and streaming limits.

  if (CRModel) {
    if (CRDiffusion) {
      if (this->ComputeCRDiffusionTimeStep(dtCR) == FAIL) {
        enzo::print(stderr, "Error in ComputeCRDiffusionTimeStep.\n");
        return FAIL;
      }
    }
    if (CRStreaming) {
      if (this->ComputeCRStreamingTimeStep(dtCR) == FAIL) {
        enzo::print(stderr, "Error in ComputeCRStreamingTimeStep.\n");
        return FAIL;
      }
    }
    dtCR *= CRCourantSafetyNumber;
    if (CRDiffusion == 1)
      dtCR *= Real(NumberOfGhostZones);  // for subcycling
  }

  // Step 8: Gas drag limit (0.5 / GasDragCoefficient).
  if (UseGasDrag && GasDragCoefficient != 0.) {
    dtGasDrag = 0.5 / GasDragCoefficient;
  }

  // Step 9: Cooling timestep limit (uses strict < GridEndIndex and NOGHOST indexing).

  if (UseCoolingTimestep == TRUE) {
    Real *cooling_time = scratch.alloc<Real>(static_cast<std::size_t>(size));
    if (this->ComputeCoolingTime(cooling_time, TRUE) == FAIL) {
      ENZO_FAIL("Error in grid->ComputeCoolingTime.\n");
    }

    for (k = GridStartIndex[2]; k < GridEndIndex[2]; k++) {
      for (j = GridStartIndex[1]; j < GridEndIndex[1]; j++) {
        index = GRIDINDEX_NOGHOST(GridStartIndex[0], j, k);
        for (i = GridStartIndex[0]; i < GridEndIndex[0]; i++, index++) {
          dtCooling = enzo::min(dtCooling, cooling_time[index]);
        }
      }
    }
    dtCooling *= CoolingTimestepSafetyFactor;
  }

  // Step 10: FDM quantum-pressure kinetic (dx^2 / (2*hmcoef)) and potential limits.
  // 5.9157166856e27 cm^2/s is hbar/m for m = 1e-22 eV; FDMMass is in 1e-22 eV.

  if (QuantumPressure) {
    double hmcoef = 5.9157166856e27 * TimeUnits / enzo::pow(LengthUnits / afloat, 2) /
                    FDMMass;  // 5.916e27 is hbar/m with m=1e-22eV, FDMMass is in unit of 1e-22eV.

    FLOAT dx = CellWidth[0][0] * afloat;

    if (GridRank > 1)
      dx = enzo::min(dx, CellWidth[1][0] * afloat);

    if (GridRank > 2)
      dx = enzo::min(dx, CellWidth[2][0] * afloat);

    dtQuantum = enzo::pow(dx, 2) / hmcoef / 2.;

    dtQuantum *= CourantSafetyNumber;

    if (SelfGravity && (PotentialField != NULL)) {
      int gsize = GravitatingMassFieldDimension[0] * GravitatingMassFieldDimension[1] *
                  GravitatingMassFieldDimension[2];

      for (int i = 0; i < gsize; ++i) {
        dtQuantum = enzo::min(dtQuantum, fabs(hmcoef * 1. / (PotentialField[i])));
      }
    }
  }

  // Step 11: Combine scalar timestep constraints from Steps 2 through 10.

  dt = enzo::min(dtBaryons, dtParticles);
  dt = enzo::min(dt, dtMHD);
  dt = enzo::min(dt, dtViscous);
  dt = enzo::min(dt, dtAcceleration);
  dt = enzo::min(dt, dtExpansion);
  dt = enzo::min(dt, dtConduction);
  dt = enzo::min(dt, dtCR);
  dt = enzo::min(dt, dtGasDrag);
  dt = enzo::min(dt, dtCooling);
  dt = enzo::min(dt, dtQuantum);  //FDM

#ifdef TRANSFER

  // Step 12: Radiation-pressure acceleration limit across active cells.

  Real dtRadPressure = huge_number;

  if (RadiationPressure && RadiativeTransfer) {
    int RPresNum1, RPresNum2, RPresNum3;
    if (IdentifyRadiationPressureFields(RPresNum1, RPresNum2, RPresNum3) == FAIL) {
      ENZO_FAIL("Error in IdentifyRadiationPressureFields.");
    }

    const int i0 = GridStartIndex[0];
    const int nx = GridEndIndex[0] - i0 + 1;
    if (nx > 0 && GridStartIndex[1] <= GridEndIndex[1] && GridStartIndex[2] <= GridEndIndex[2]) {
      for (dim = 0; dim < GridRank; dim++) {
        const Real *rp = BaryonField[RPresNum1 + dim];
        Real max_rp = Real(0.0);
        for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
          for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
            const Real *row = rp + (k * GridDimension[1] + j) * GridDimension[0] + i0;
            const Real rmax = max_abs_contiguous(nx, row);
            if (rmax > max_rp) {
              max_rp = rmax;
            }
          }
        }
        dtTemp = static_cast<Real>(
            std::sqrt(static_cast<double>(CellWidth[dim][0]) /
                      (static_cast<double>(max_rp) + static_cast<double>(tiny_number))));
        dtRadPressure = enzo::min(dtRadPressure, dtTemp);
      }
    }

    if (dtRadPressure < huge_number)
      dtRadPressure *= 0.5;

    dt = enzo::min(dt, dtRadPressure);

  } /* ENDIF RadiationPressure */

  // Step 13: Safety velocity cap (TimestepSafetyVelocity converted from km/s).

  Real dtSafetyVelocity = huge_number;
  if (TimestepSafetyVelocity > 0)
    dtSafetyVelocity = a * CellWidth[0][0] /
                       (TimestepSafetyVelocity * 1e5 / units.VelocityUnits);  // parameter in km/s

  dt = enzo::min(dt, dtSafetyVelocity);

  // Step 14: FLD radiative transfer timestep cap.
  if (RadiativeTransferFLD)
    dt = enzo::min(dt, MaxRadiationDt);

#endif /* TRANSFER */

  /* Debugging info. */

  if (debug1) {
    enzo::print("ComputeTimeStep = {:e} (", dt);
    if (HydroMethod != MHD_RK && HydroMethod != MHD_Li && NumberOfBaryonFields > 0)
      enzo::print("Bar = {:e} ", dtBaryons);
    if (HydroMethod == MHD_RK || HydroMethod == MHD_Li)
      enzo::print("dtMHD = {:e} ", dtMHD);
    if (CRModel)
      enzo::print("dtCR = {:e} ", dtCR);
    if (HydroMethod == Zeus_Hydro)
      enzo::print("Vis = {:e} ", dtViscous);
    if (ComovingCoordinates)
      enzo::print("Exp = {:e} ", dtExpansion);
    if (dtAcceleration != huge_number)
      enzo::print("Acc = {:e} ", dtAcceleration);
    if (NumberOfParticles)
      enzo::print("Part = {:e} ", dtParticles);
    if (UseCoolingTimestep)
      enzo::print("Cool = {:e} ", dtCooling);
    if (IsotropicConduction || AnisotropicConduction)
      enzo::print("Cond = {:e} ", (dtConduction));
    if (UseGasDrag)
      enzo::print("Drag = {:e} ", (dtGasDrag));
    if (QuantumPressure)
      enzo::print("Quantum = {:e} ", (dtQuantum));  //FDM
#ifdef TRANSFER
    if (dtRadPressure != huge_number)
      enzo::print("RadPres = {:e} ", dtRadPressure);
#endif
    enzo::print(")\n");
  }

  return dt;
}

/*
 * grid::ComputeTimeStepBatched
 *
 * Computes the level-wide minimum stable timestep (code time) across all
 * local grids in Grids[0..NumberOfGrids-1] owned by MyProcessorNumber.
 *
 * Governing equations:
 *   Matches ComputeTimeStep for the fast-path physics set: ideal/non-ideal
 *   hydro and MHD CFL (PPM_DirectEuler, Zeus_Hydro, MHD_Li, HD_RK, MHD_RK),
 *   self-gravity and active-cell radiation-pressure acceleration limits,
 *   particle Courant, comoving expansion, gas drag, safety velocity, and FLD
 *   MaxRadiationDt.
 *
 * Algorithm steps:
 *   Step 1: Fall back to per-grid ComputeTimeStep when can_use_fast_cfl_path()
 *           is false (OpenMP across grids only when GPU offload is inactive).
 *   Step 2: Locate first_local grid, compute units/expansion/EOS params, and
 *           determine whether ideal_hydro_fast applies.
 *   Step 3: On GPU with uniform FieldType across all local grids, launch
 *           direct tiled reduction reduce_min_tiled_items<256> over CflGridDesc
 *           with zero BrickBatch staging.
 *   Step 4: Otherwise build a {32, 4, 4} BrickBatch and reduce cells via
 *           eval_ideal_hydro_cfl_cell or general compute_cell_cfl_dt.
 *   Step 5: Reduce particle Courant (preferring rank-aggregated kernel, else
 *           staged GPU PartCflSlot reduction or host loop), ActiveParticles,
 *           safety velocity, and FLD caps.
 *   Step 6: Apply comoving expansion and gas-drag scalar level limits.
 *
 * Residency & invariants:
 *   - Read-only local reduction (no MPI collectives). Reuses thread_local
 *     h_descs across calls to avoid per-step descriptor allocation.
 *   - Units, ref_time, and CourantSafetyNumber come from first_local while
 *     GridVelocity is read from the receiver object; FieldType uniformity is
 *     verified by memcmp before entering Step 3.
 */
Real grid::ComputeTimeStepBatched(HierarchyEntry *Grids[], int NumberOfGrids,
                                  [[maybe_unused]] int level) {
  Real dtMin = static_cast<Real>(huge_number);
  if (Grids == NULL || NumberOfGrids <= 0) {
    return dtMin;
  }

  // Step 1: Unsupported physics fall back to per-grid ComputeTimeStep; keep
  // host OpenMP disabled when GPU offload is active to avoid contention.
  if (!can_use_fast_cfl_path()) {
    [[maybe_unused]] const bool use_gpu = enzo::target::gpu_active();
#ifdef _OPENMP
#pragma omp parallel for if (NumberOfGrids > 1 && !use_gpu) schedule(dynamic, 1) \
    reduction(min : dtMin)
#endif
    for (int g = 0; g < NumberOfGrids; ++g) {
      if (Grids[g] == NULL || Grids[g]->GridData == NULL)
        continue;
      const Real dtg = Grids[g]->GridData->ComputeTimeStep();
      if (dtg < dtMin)
        dtMin = dtg;
    }
    return dtMin;
  }

  // Step 2: Select first local grid for ref_time, units, and expansion factor.
  grid *first_local = NULL;
  for (int g = 0; g < NumberOfGrids; ++g) {
    if (Grids[g] != NULL && Grids[g]->GridData != NULL &&
        Grids[g]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      first_local = Grids[g]->GridData;
      break;
    }
  }
  if (first_local == NULL) {
    return dtMin;
  }

  Real TemperatureUnits = 1.0, DensityUnits = 1.0, LengthUnits = 1.0, VelocityUnits = 1.0,
       TimeUnits = 1.0;
  const FLOAT ref_time = first_local->ReturnTime();
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               ref_time) == FAIL) {
    ENZO_FAIL("ComputeTimeStepBatched: Error in GetUnits.");
  }

  FLOAT a = 1.0, dadt = 0.0;
  if (ComovingCoordinates) {
    CosmologyComputeExpansionFactor(ref_time, &a, &dadt);
  }
  const Real afloat = static_cast<Real>(a);

  const bool full_grid = (HydroMethod == HD_RK || HydroMethod == MHD_RK ||
                          enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method));
  const std::uint32_t read_mask =
      enzo::target::kBaryons | (SelfGravity ? enzo::target::kAccel : enzo::target::kNone);

  // Build shared EOS/CFL scalars; GridVelocity comes from receiver while
  // CourantSafetyNumber comes from first_local. ideal_hydro_fast excludes
  // non-ideal eos_type, MHD, MHD-CT, CR, pressure-free, and Zeus_Hydro.
  const enzo::eos::EOSParams ep = make_cfl_eos_params(first_local->GetGridRank(), TemperatureUnits,
                                                      VelocityUnits, DensityUnits);
  const Real huge_v = static_cast<Real>(huge_number);
  const Real tiny_v = ep.tiny_val;
  const Real cfl =
      enzo::rk::effective_rk_cfl(first_local->CourantSafetyNumber, full_grid, TimeStepping);
  const Real zc2 = ZEUSQuadraticArtificialViscosity;
  const bool check_accel = (SelfGravity != 0);
  bool check_rpres = false;
  int rp0 = -1, rp1 = -1, rp2 = -1;
#ifdef TRANSFER
  if (RadiationPressure && RadiativeTransfer) {
    if (first_local->IdentifyRadiationPressureFields(rp0, rp1, rp2) == FAIL) {
      ENZO_FAIL("ComputeTimeStepBatched: Error in IdentifyRadiationPressureFields.");
    }
    check_rpres = (rp0 >= 0);
  }
#endif
  const Real vgx = GridVelocity[0];
  const Real vgy = (first_local->GetGridRank() > 1) ? GridVelocity[1] : Real(0.0);
  const Real vgz = (first_local->GetGridRank() > 2) ? GridVelocity[2] : Real(0.0);

  enzo::exec::ExecPolicy pol;
  pol.allow_gpu = true;

  const bool ideal_hydro_fast = (ep.equation_of_state == 0 && ep.eos_type == 0 && ep.use_mhd == 0 &&
                                 ep.use_mhd_ct == 0 && ep.cr_model == 0 && ep.pressure_free == 0 &&
                                 (ep.hydro_method == PPM_DirectEuler || ep.hydro_method == HD_RK));

  // Step 3: Direct GPU tiled CFL reduction when all local grids share FieldType.
  bool ran_direct_gpu_cfl = false;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active() && ideal_hydro_fast) {
    const int ref_nbf = first_local->NumberOfBaryonFields;
    int DensNum = -1, GENum = -1, Vel1Num = -1, Vel2Num = -1, Vel3Num = -1, TENum = -1;
    int B1Num = -1, B2Num = -1, B3Num = -1, PhiNum = -1, CRNum = -1;
    int DeNum = -1, HINum = -1, HIINum = -1, HeINum = -1, HeIINum = -1, HeIIINum = -1;
    int HMNum = -1, H2INum = -1, H2IINum = -1, DINum = -1, DIINum = -1, HDINum = -1;
    bool uniform_fields = (ref_nbf > 0);
    if (uniform_fields) {
      if (first_local->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum,
                                                  B1Num, B2Num, B3Num, PhiNum, CRNum) == FAIL) {
        uniform_fields = false;
      }
      if (uniform_fields && ep.multi_species > 1) {
        if (first_local->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum,
                                               HMNum, H2INum, H2IINum, DINum, DIINum,
                                               HDINum) == FAIL) {
          uniform_fields = false;
        }
      }
    }

    // 32-slot associative LRU persistent VRAM epoch cache for level CFL grid descriptors:
    // skips FieldType memcmp, descriptor assembly, tile offsets, and StagingPack H2D on hits.
    if (uniform_fields) {
      const bool is_hd_rk = (ep.hydro_method == HD_RK);
      const bool use_de = (ep.dual_energy != 0);
      const bool use_h2_gamma = (!is_hd_rk && ep.multi_species > 1 &&
                                 enzo::abs(ep.gamma - Real(1.0)) > Real(10.0) * enzo::real_epsilon);
      const bool have_h2_fields = (DeNum >= 0 && HINum >= 0 && HIINum >= 0 && HeINum >= 0 &&
                                   HeIINum >= 0 && HeIIINum >= 0 && H2INum >= 0 && H2IINum >= 0);
      const Real temp_units_v = ep.temp_units;
      const Real min_sup_v = ep.min_support_coeff;
      const int max_vi = ep.max_vel_index;
      const Real gamma_v = ep.gamma;
      const Real gm1_v = gamma_v - Real(1.0);
      const Real gm1_rk = enzo::max(gm1_v, tiny_v);

      auto eval_cfl_cell = [=](const CflGridDesc &gd, std::int32_t /*item*/,
                               std::int32_t lin) noexcept -> Real {
        const int nxy = gd.nx * gd.ny;
        const int lk = lin / nxy;
        const int rem = lin - lk * nxy;
        const int lj = rem / gd.nx;
        const int li = rem - lj * gd.nx;
        const std::size_t cell =
            (static_cast<std::size_t>(gd.s2 + lk) * static_cast<std::size_t>(gd.dims1) +
             static_cast<std::size_t>(gd.s1 + lj)) *
                static_cast<std::size_t>(gd.dims0) +
            static_cast<std::size_t>(gd.s0 + li);
        Real local_dt = huge_v;
        if (gd.has_baryon && DensNum >= 0) {
          const Real dtc = eval_ideal_hydro_cfl_cell(
              gd.baryon_slab, gd.field_stride, cell, gd.rank, gd.dx, gd.dy, gd.dz, DensNum, GENum,
              Vel1Num, Vel2Num, Vel3Num, TENum, DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum,
              H2INum, H2IINum, is_hd_rk, use_de, use_h2_gamma, have_h2_fields, temp_units_v,
              min_sup_v, max_vi, gamma_v, gm1_v, gm1_rk, afloat, vgx, vgy, vgz, cfl, tiny_v,
              huge_v);
          if (dtc < local_dt)
            local_dt = dtc;
        }
        if (gd.has_accel) {
          const Real dta_half = eval_accel_cfl_half_dt(
              gd.accel_slab, gd.accel_stride, cell, gd.rank, gd.dx, gd.dy, gd.dz, 0, 1, 2, tiny_v);
          if (dta_half < local_dt)
            local_dt = dta_half;
        }
        if (check_rpres && gd.has_baryon && gd.in_active(gd.s0 + li, gd.s1 + lj, gd.s2 + lk)) {
          const Real dtr_half =
              eval_accel_cfl_half_dt(gd.baryon_slab, gd.field_stride, cell, gd.rank, gd.dx, gd.dy,
                                     gd.dz, rp0, rp1, rp2, tiny_v);
          if (dtr_half < local_dt)
            local_dt = dtr_half;
        }
        return local_dt;
      };
      auto count_cfl_cells = [](const CflGridDesc &gd) noexcept -> std::int32_t {
        return gd.total_cells;
      };

      struct CflLevelCache {
        bool valid = false;
        int dev = -1;
        int level = -1;
        int num_grids = 0;
        int ref_nbf = 0;
        bool full_grid = false;
        bool check_accel = false;
        std::uint64_t cache_gen = 0;
        const grid *first_local = nullptr;
        std::uint64_t first_local_id = 0;
        std::uint64_t last_use = 0;
        void *d_slab = nullptr;
        std::size_t slab_bytes = 0;
        const CflGridDesc *d_descs = nullptr;
        const std::int32_t *d_toffs = nullptr;
        std::size_t n_descs = 0;
        std::int32_t total_tiles = 0;
        int ref_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
        std::vector<grid *> grids;
        std::vector<std::uint64_t> grid_ids;
        std::vector<int> dims;
        std::vector<FLOAT> cell_widths;
        std::vector<std::size_t> baryon_strides;
        std::vector<const Real *> d_bars;
        std::vector<const Real *> d_accs;
        std::vector<int> eff_ghosts;
      };
      constexpr int kCflCacheSlots = 32;
      static CflLevelCache s_cfl_cache[kCflCacheSlots];
      static std::uint64_t s_cfl_lru = 0;
      static bool s_cfl_evictor_registered = false;
      if (!s_cfl_evictor_registered) {
        s_cfl_evictor_registered = true;
        enzo::device_pool::register_vram_cache_evictor([]() noexcept {
          for (int si = 0; si < kCflCacheSlots; ++si) {
            CflLevelCache &c = s_cfl_cache[si];
            if (c.d_slab != nullptr) {
              enzo::device_pool::free_device_slab(c.d_slab, c.slab_bytes);
              c.d_slab = nullptr;
              c.slab_bytes = 0;
            }
            c.valid = false;
          }
        });
        enzo::device_pool::register_vram_cache_level_evictor([](int min_level) noexcept {
          for (int si = 0; si < kCflCacheSlots; ++si) {
            CflLevelCache &c = s_cfl_cache[si];
            if (c.level >= min_level || c.level < 0) {
              if (c.d_slab != nullptr) {
                enzo::device_pool::free_device_slab(c.d_slab, c.slab_bytes);
                c.d_slab = nullptr;
                c.slab_bytes = 0;
              }
              c.valid = false;
            }
          }
        });
      }

      const int dev = enzo::target::target_device();
      const std::uint64_t cur_cache_gen = enzo::device_pool::level_epoch_cache_generation(level);
      const int active_slots = enzo::device_pool::vram_cache_max_slots(kCflCacheSlots);
      const std::uint64_t first_local_id = first_local->GetGridInstanceID();
      int cache_slot = -1;
      std::uint64_t oldest = ~std::uint64_t(0);
      int evict = 0;
      for (int si = 0; si < active_slots; ++si) {
        const CflLevelCache &cand = s_cfl_cache[si];
        if (!cand.valid || cand.cache_gen != cur_cache_gen) {
          evict = si;
          oldest = 0;
        } else if (cand.last_use < oldest) {
          oldest = cand.last_use;
          evict = si;
        }
        if (cand.valid && cand.dev == dev && cand.cache_gen == cur_cache_gen &&
            cand.level == level && cand.num_grids == NumberOfGrids && cand.ref_nbf == ref_nbf &&
            cand.full_grid == full_grid && cand.check_accel == check_accel &&
            cand.first_local == first_local && cand.first_local_id == first_local_id) {
          cache_slot = si;
          break;
        }
      }
      if (cache_slot < 0) {
        cache_slot = evict;
      }

      CflLevelCache &c = s_cfl_cache[cache_slot];
      if (c.valid && c.dev == dev && c.cache_gen == cur_cache_gen && c.level == level &&
          c.num_grids == NumberOfGrids && c.ref_nbf == ref_nbf && c.full_grid == full_grid &&
          c.check_accel == check_accel && c.first_local == first_local &&
          c.first_local_id == first_local_id) {
        bool hit = (ref_nbf <= MAX_NUMBER_OF_BARYON_FIELDS);
        for (int g = 0; g < NumberOfGrids && hit; ++g) {
          grid *gd = (Grids[g] != NULL) ? Grids[g]->GridData : NULL;
          const std::size_t gu = static_cast<std::size_t>(g);
          if (gd != c.grids[gu]) {
            hit = false;
            break;
          }
          if (gd == NULL) {
            continue;
          }
          if (gd->GetGridInstanceID() != c.grid_ids[gu]) {
            hit = false;
            break;
          }
          if (gd->ReturnProcessorNumber() != MyProcessorNumber) {
            continue;
          }
          if (gd->GridDimension[0] != c.dims[gu * 3u + 0u] ||
              gd->GridDimension[1] != c.dims[gu * 3u + 1u] ||
              gd->GridDimension[2] != c.dims[gu * 3u + 2u] ||
              gd->GetCellWidthSafe(0) != c.cell_widths[gu * 3u + 0u] ||
              gd->GetCellWidthSafe(1) != c.cell_widths[gu * 3u + 1u] ||
              gd->GetCellWidthSafe(2) != c.cell_widths[gu * 3u + 2u]) {
            hit = false;
            break;
          }
          if (full_grid) {
            const int gd_eff_g =
                (gd->EffectiveGhostZones > 0) ? gd->EffectiveGhostZones : NumberOfGhostZones;
            if (gd_eff_g != c.eff_ghosts[gu]) {
              hit = false;
              break;
            }
          }
          if (c.d_bars[gu] != nullptr) {
            if (gd->NumberOfBaryonFields != ref_nbf ||
                std::memcmp(gd->FieldType, c.ref_ft,
                            static_cast<std::size_t>(ref_nbf) * sizeof(int)) != 0 ||
                static_cast<std::size_t>(gd->GetBaryonFieldStride()) != c.baryon_strides[gu] ||
                gd->GetDeviceBaryonSlab() != c.d_bars[gu] ||
                !gd->GetDeviceState().is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
              hit = false;
              break;
            }
          } else if (gd->NumberOfBaryonFields > 0) {
            hit = false;
            break;
          }
          if (c.d_accs[gu] != nullptr) {
            if (gd->GetDeviceAccelSlab() != c.d_accs[gu] ||
                !gd->GetDeviceState().is_device_valid(enzo::target::FieldGroupIndex::kAccel)) {
              hit = false;
              break;
            }
          } else if (check_accel && gd->AccelerationField[0] != nullptr) {
            hit = false;
            break;
          }
        }
        if (hit) {
          c.last_use = ++s_cfl_lru;
          ran_direct_gpu_cfl = true;
          if (c.n_descs > 0 && c.total_tiles > 0) {
            const Real dt_mesh = enzo::batch::reduce_min_tiled_device<256>(
                c.d_descs, c.d_toffs, c.n_descs, c.total_tiles, count_cfl_cells, huge_v,
                eval_cfl_cell);
            if (dt_mesh < dtMin) {
              dtMin = dt_mesh;
            }
          }
        }
      }

      if (!ran_direct_gpu_cfl) {
        thread_local std::vector<CflGridDesc> h_descs;
        h_descs.clear();
        h_descs.reserve(static_cast<std::size_t>(NumberOfGrids));

        bool fields_ok = true;
        for (int g = 0; g < NumberOfGrids; ++g) {
          if (Grids[g] == NULL || Grids[g]->GridData == NULL)
            continue;
          grid *gd = Grids[g]->GridData;
          if (gd->ReturnProcessorNumber() != MyProcessorNumber)
            continue;
          const bool has_bar = (gd->NumberOfBaryonFields > 0);
          if (has_bar && (gd->NumberOfBaryonFields != ref_nbf ||
                          std::memcmp(gd->FieldType, first_local->FieldType,
                                      static_cast<std::size_t>(ref_nbf) * sizeof(int)) != 0)) {
            fields_ok = false;
            break;
          }
          const int r = gd->GridRank;
          const int act_s0 = gd->GridStartIndex[0];
          const int act_e0 = gd->GridEndIndex[0];
          const int act_s1 = (r > 1) ? gd->GridStartIndex[1] : 0;
          const int act_e1 = (r > 1) ? gd->GridEndIndex[1] : 0;
          const int act_s2 = (r > 2) ? gd->GridStartIndex[2] : 0;
          const int act_e2 = (r > 2) ? gd->GridEndIndex[2] : 0;
          // HD_RK/MHD_RK/RK-UCT sweep populated effective ghosts; PPM_DirectEuler restricts to
          // active cells.
          const int gd_eff_g =
              (gd->EffectiveGhostZones > 0) ? gd->EffectiveGhostZones : NumberOfGhostZones;
          const int s0 = full_grid ? std::max(0, act_s0 - gd_eff_g) : act_s0;
          const int e0 = full_grid ? std::min(gd->GridDimension[0] - 1, act_e0 + gd_eff_g) : act_e0;
          const int s1 = (r > 1) ? (full_grid ? std::max(0, act_s1 - gd_eff_g) : act_s1) : 0;
          const int e1 =
              (r > 1) ? (full_grid ? std::min(gd->GridDimension[1] - 1, act_e1 + gd_eff_g) : act_e1)
                      : 0;
          const int s2 = (r > 2) ? (full_grid ? std::max(0, act_s2 - gd_eff_g) : act_s2) : 0;
          const int e2 =
              (r > 2) ? (full_grid ? std::min(gd->GridDimension[2] - 1, act_e2 + gd_eff_g) : act_e2)
                      : 0;
          const int nx = e0 - s0 + 1;
          const int ny = e1 - s1 + 1;
          const int nz = e2 - s2 + 1;
          const int ntot = nx * ny * nz;
          if (ntot <= 0)
            continue;

          if (has_bar) {
            gd->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
          }
          const bool has_acc = check_accel && (gd->AccelerationField[0] != nullptr);
          if (has_acc) {
            gd->RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
          }

          CflGridDesc d{};
          d.baryon_slab = has_bar ? gd->GetDeviceBaryonSlab() : nullptr;
          d.accel_slab = has_acc ? gd->GetDeviceAccelSlab() : nullptr;
          d.field_stride = has_bar ? static_cast<std::size_t>(gd->GetBaryonFieldStride()) : 0u;
          d.accel_stride = has_acc ? static_cast<std::size_t>(gd->GetAccelFieldStride()) : 0u;
          d.dx = static_cast<Real>(gd->CellWidth[0][0]);
          d.dy = (r > 1) ? static_cast<Real>(gd->CellWidth[1][0]) : Real(1.0);
          d.dz = (r > 2) ? static_cast<Real>(gd->CellWidth[2][0]) : Real(1.0);
          d.dims0 = gd->GridDimension[0];
          d.dims1 = (r > 1) ? gd->GridDimension[1] : 1;
          d.s0 = s0;
          d.s1 = s1;
          d.s2 = s2;
          d.nx = nx;
          d.ny = ny;
          d.nz = nz;
          d.act_s0 = act_s0;
          d.act_e0 = act_e0;
          d.act_s1 = act_s1;
          d.act_e1 = act_e1;
          d.act_s2 = act_s2;
          d.act_e2 = act_e2;
          d.total_cells = ntot;
          d.rank = r;
          d.has_baryon = (has_bar && d.baryon_slab != nullptr && d.field_stride > 0) ? 1 : 0;
          d.has_accel = (has_acc && d.accel_slab != nullptr && d.accel_stride > 0) ? 1 : 0;
          h_descs.push_back(d);
        }

        if (fields_ok) {
          ran_direct_gpu_cfl = true;
          if (!h_descs.empty()) {
            const std::vector<std::int32_t> h_toffs = enzo::batch::build_tile_offsets(
                h_descs.size(),
                [&](std::size_t i) -> std::int64_t { return h_descs[i].total_cells; }, 256);
            const std::int32_t total_tiles = h_toffs.back();
            if (total_tiles > 0) {
              enzo::staging::StagingPack spack;
              const auto s_descs = spack.reserve(h_descs);
              const auto s_toffs = spack.reserve(h_toffs);
              spack.allocate();
              spack.copy_in(s_descs, h_descs);
              spack.copy_in(s_toffs, h_toffs);
              const std::size_t sbytes = spack.total_bytes();
              const std::size_t cfl_budget =
                  enzo::device_pool::vram_cache_budget_bytes(0.02, std::size_t(64) * 1024u * 1024u);
              if (cfl_budget > 0u && sbytes <= cfl_budget &&
                  ref_nbf <= MAX_NUMBER_OF_BARYON_FIELDS) {
                if (c.d_slab != nullptr) {
                  enzo::device_pool::free_device_slab(c.d_slab, c.slab_bytes);
                }
                void *d_raw = enzo::device_pool::alloc_device_slab(sbytes);
                if (enzo::target::unified_memory_compiled()) {
                  std::memcpy(d_raw, spack.host_base(), sbytes);
                } else {
                  enzo::device_pool::memcpy_h2d(d_raw, spack.host_base(), sbytes, level,
                                                enzo::target::FieldGroupIndex::kCount);
                }
                auto *db = static_cast<char *>(d_raw);
                c.valid = true;
                c.dev = dev;
                c.level = level;
                c.num_grids = NumberOfGrids;
                c.ref_nbf = ref_nbf;
                c.full_grid = full_grid;
                c.check_accel = check_accel;
                c.cache_gen = cur_cache_gen;
                c.first_local = first_local;
                c.first_local_id = first_local_id;
                c.last_use = ++s_cfl_lru;
                c.d_slab = d_raw;
                c.slab_bytes = sbytes;
                c.d_descs = reinterpret_cast<const CflGridDesc *>(db + s_descs.offset);
                c.d_toffs = reinterpret_cast<const std::int32_t *>(db + s_toffs.offset);
                c.n_descs = h_descs.size();
                c.total_tiles = total_tiles;
                if (ref_nbf > 0) {
                  std::memcpy(c.ref_ft, first_local->FieldType,
                              static_cast<std::size_t>(ref_nbf) * sizeof(int));
                }
                c.grids.resize(static_cast<std::size_t>(NumberOfGrids));
                c.grid_ids.assign(static_cast<std::size_t>(NumberOfGrids), 0u);
                c.dims.assign(static_cast<std::size_t>(NumberOfGrids) * 3u, 0);
                c.cell_widths.assign(static_cast<std::size_t>(NumberOfGrids) * 3u, FLOAT(0.0));
                c.baryon_strides.assign(static_cast<std::size_t>(NumberOfGrids), 0u);
                c.d_bars.assign(static_cast<std::size_t>(NumberOfGrids), nullptr);
                c.d_accs.assign(static_cast<std::size_t>(NumberOfGrids), nullptr);
                c.eff_ghosts.assign(static_cast<std::size_t>(NumberOfGrids), 0);
                for (int g = 0; g < NumberOfGrids; ++g) {
                  grid *gd = (Grids[g] != NULL) ? Grids[g]->GridData : NULL;
                  const std::size_t gu = static_cast<std::size_t>(g);
                  c.grids[gu] = gd;
                  if (gd != NULL) {
                    c.grid_ids[gu] = gd->GetGridInstanceID();
                  }
                  if (gd != NULL && gd->ReturnProcessorNumber() == MyProcessorNumber) {
                    for (int d = 0; d < 3; ++d) {
                      c.dims[gu * 3u + static_cast<std::size_t>(d)] = gd->GridDimension[d];
                      c.cell_widths[gu * 3u + static_cast<std::size_t>(d)] =
                          gd->GetCellWidthSafe(d);
                    }
                    c.eff_ghosts[gu] = (gd->EffectiveGhostZones > 0) ? gd->EffectiveGhostZones
                                                                     : NumberOfGhostZones;
                    if (gd->NumberOfBaryonFields > 0) {
                      c.baryon_strides[gu] = static_cast<std::size_t>(gd->GetBaryonFieldStride());
                      c.d_bars[gu] = gd->GetDeviceBaryonSlab();
                    }
                    if (check_accel && gd->AccelerationField[0] != nullptr) {
                      c.d_accs[gu] = gd->GetDeviceAccelSlab();
                    }
                  }
                }
                const Real dt_mesh = enzo::batch::reduce_min_tiled_device<256>(
                    c.d_descs, c.d_toffs, c.n_descs, c.total_tiles, count_cfl_cells, huge_v,
                    eval_cfl_cell);
                if (dt_mesh < dtMin) {
                  dtMin = dt_mesh;
                }
              } else {
                spack.upload(level, enzo::target::FieldGroupIndex::kCount);
                const Real dt_mesh = enzo::batch::reduce_min_tiled_device<256>(
                    spack.device_ptr(s_descs), spack.device_ptr(s_toffs), h_descs.size(),
                    total_tiles, count_cfl_cells, huge_v, eval_cfl_cell);
                if (dt_mesh < dtMin) {
                  dtMin = dt_mesh;
                }
              }
            }
          }
        }
      }
    }
  }
#endif

  // Step 4: BrickBatch fallback ({32, 4, 4} read-only tiles) for CPU runs,
  // non-uniform FieldType grids, or MHD / CR / Zeus / non-ideal EOS solvers.
  enzo::amr::BrickBatch batch;
  if (!ran_direct_gpu_cfl) {
    batch.build_from_hierarchy(Grids, NumberOfGrids, read_mask, enzo::target::kNone,
                               enzo::target::AccessMode::kReadOnly, {32, 4, 4}, true, full_grid);
  }

  if (!ran_direct_gpu_cfl && batch.num_bricks() > 0) {
    Real dt_mesh = huge_v;
    // Ideal-hydro BrickBatch path avoids general EOS/MHD/Zeus branches.
    if (ideal_hydro_fast) {
      const bool is_hd_rk = (ep.hydro_method == HD_RK);
      const bool use_de = (ep.dual_energy != 0);
      const bool use_h2_gamma = (!is_hd_rk && ep.multi_species > 1 &&
                                 enzo::abs(ep.gamma - Real(1.0)) > Real(10.0) * enzo::real_epsilon);
      const Real temp_units_v = ep.temp_units;
      const Real min_sup_v = ep.min_support_coeff;
      const int max_vi = ep.max_vel_index;
      const Real gamma_v = ep.gamma;
      const Real gm1_v = gamma_v - Real(1.0);
      const Real gm1_rk = enzo::max(gm1_v, tiny_v);
      // Execute per-cell reduction across staged patch descriptors.
      dt_mesh = batch.reduce_cells_min<Real>(
          huge_v, pol, [=](const enzo::amr::PatchDescriptor &pd, int i, int j, int k) -> Real {
            Real local_dt = huge_v;
            const int d0 = pd.dims[0];
            const int d1 = pd.dims[1];
            const Real dx = static_cast<Real>(pd.cell_width[0]);
            const Real dy = static_cast<Real>(pd.cell_width[1]);
            const Real dz = static_cast<Real>(pd.cell_width[2]);
            const std::size_t cell = (static_cast<std::size_t>(k) * static_cast<std::size_t>(d1) +
                                      static_cast<std::size_t>(j)) *
                                         static_cast<std::size_t>(d0) +
                                     static_cast<std::size_t>(i);
            if (pd.num_fields > 0 && pd.baryon_slab != nullptr && pd.field_stride > 0 &&
                pd.fields.dens >= 0) {
              const bool have_h2 =
                  (pd.fields.de >= 0 && pd.fields.hi >= 0 && pd.fields.hii >= 0 &&
                   pd.fields.hei >= 0 && pd.fields.heii >= 0 && pd.fields.heiii >= 0 &&
                   pd.fields.h2i >= 0 && pd.fields.h2ii >= 0);
              const Real dtc = eval_ideal_hydro_cfl_cell(
                  pd.baryon_slab, static_cast<std::size_t>(pd.field_stride), cell, pd.rank, dx, dy,
                  dz, pd.fields.dens, pd.fields.ge, pd.fields.vel1, pd.fields.vel2, pd.fields.vel3,
                  pd.fields.te, pd.fields.de, pd.fields.hi, pd.fields.hii, pd.fields.hei,
                  pd.fields.heii, pd.fields.heiii, pd.fields.h2i, pd.fields.h2ii, is_hd_rk, use_de,
                  use_h2_gamma, have_h2, temp_units_v, min_sup_v, max_vi, gamma_v, gm1_v, gm1_rk,
                  afloat, vgx, vgy, vgz, cfl, tiny_v, huge_v);
              if (dtc < local_dt)
                local_dt = dtc;
            }
            // Gravity accel covers patch cells; rad pressure checks active core only.
            if (check_accel && pd.accel_slab != nullptr && pd.accel_stride > 0) {
              const Real dta_half =
                  eval_accel_cfl_half_dt(pd.accel_slab, static_cast<std::size_t>(pd.accel_stride),
                                         cell, pd.rank, dx, dy, dz, 0, 1, 2, tiny_v);
              if (dta_half < local_dt)
                local_dt = dta_half;
            }
            if (check_rpres && pd.num_fields > 0 && pd.baryon_slab != nullptr &&
                pd.field_stride > 0 && i >= pd.start[0] && i <= pd.end[0] && j >= pd.start[1] &&
                j <= pd.end[1] && k >= pd.start[2] && k <= pd.end[2]) {
              const Real dtr_half =
                  eval_accel_cfl_half_dt(pd.baryon_slab, static_cast<std::size_t>(pd.field_stride),
                                         cell, pd.rank, dx, dy, dz, rp0, rp1, rp2, tiny_v);
              if (dtr_half < local_dt)
                local_dt = dtr_half;
            }
            return local_dt;
          });
    } else {
      // General BrickBatch path for MHD_RK, MHD_Li, Zeus_Hydro, CR, and non-ideal EOS.
      const bool batch_rk_uct_mhd = enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method);
      dt_mesh = batch.reduce_cells_min<Real>(
          huge_v, pol, [=](const enzo::amr::PatchDescriptor &pd, int i, int j, int k) -> Real {
            Real local_dt = huge_v;
            const int d0 = pd.dims[0];
            const int d1 = pd.dims[1];
            const int e0 = pd.end[0];
            const int e1 = pd.end[1];
            const int e2 = pd.end[2];
            const FLOAT dx = pd.cell_width[0];
            const FLOAT dy = pd.cell_width[1];
            const FLOAT dz = pd.cell_width[2];
            const std::size_t cell = (static_cast<std::size_t>(k) * static_cast<std::size_t>(d1) +
                                      static_cast<std::size_t>(j)) *
                                         static_cast<std::size_t>(d0) +
                                     static_cast<std::size_t>(i);
            if (pd.num_fields > 0 && pd.baryon_slab != nullptr && pd.field_stride > 0 &&
                pd.fields.dens >= 0) {
              const Real dtc = compute_cell_cfl_dt(
                  pd.baryon_slab, pd.field_stride, cell, d0, d1, i, j, k, e0, e1, e2, dx, dy, dz,
                  afloat, vgx, vgy, vgz, cfl, zc2, huge_v, pd.fields, ep, batch_rk_uct_mhd);
              if (dtc < local_dt)
                local_dt = dtc;
            }
            // Gravity accel covers patch cells; rad pressure checks active core only.
            const Real dx_r = static_cast<Real>(dx);
            const Real dy_r = static_cast<Real>(dy);
            const Real dz_r = static_cast<Real>(dz);
            if (check_accel && pd.accel_slab != nullptr && pd.accel_stride > 0) {
              const Real dta_half =
                  eval_accel_cfl_half_dt(pd.accel_slab, static_cast<std::size_t>(pd.accel_stride),
                                         cell, pd.rank, dx_r, dy_r, dz_r, 0, 1, 2, tiny_v);
              if (dta_half < local_dt)
                local_dt = dta_half;
            }
            if (check_rpres && pd.num_fields > 0 && pd.baryon_slab != nullptr &&
                pd.field_stride > 0 && i >= pd.start[0] && i <= pd.end[0] && j >= pd.start[1] &&
                j <= pd.end[1] && k >= pd.start[2] && k <= pd.end[2]) {
              const Real dtr_half =
                  eval_accel_cfl_half_dt(pd.baryon_slab, static_cast<std::size_t>(pd.field_stride),
                                         cell, pd.rank, dx_r, dy_r, dz_r, rp0, rp1, rp2, tiny_v);
              if (dtr_half < local_dt)
                local_dt = dtr_half;
            }
            return local_dt;
          });
    }
    if (dt_mesh < dtMin) {
      dtMin = dt_mesh;
    }
  }

  // Step 5: Particle Courant limits; try rank-aggregated kernel first, else
  // batch GPU particle slots or reduce per grid on host.
  Real rank_dtp = huge_v;
  const bool rank_cfl_done = enzo::particles::ComputeRankParticleCflTimestepLevel(
      Grids, NumberOfGrids, level, a, rank_dtp);
  if (rank_cfl_done && rank_dtp < dtMin) {
    dtMin = rank_dtp;
  }

  const bool use_gpu = enzo::target::gpu_active();
  struct PartCflSlot {
    const Real *pv0 = nullptr;
    const Real *pv1 = nullptr;
    const Real *pv2 = nullptr;
    Real dc0 = Real(1.0);
    Real dc1 = Real(1.0);
    Real dc2 = Real(1.0);
    int npart = 0;
    int rank = 1;
  };
  std::vector<PartCflSlot> gpu_part_slots;
  if (use_gpu && !rank_cfl_done) {
    gpu_part_slots.reserve(static_cast<std::size_t>(NumberOfGrids));
  }

  for (int g = 0; g < NumberOfGrids; ++g) {
    if (Grids[g] == NULL || Grids[g]->GridData == NULL)
      continue;
    grid *gd = Grids[g]->GridData;
    if (gd->ReturnProcessorNumber() != MyProcessorNumber)
      continue;
    // On GPU, defer regular particles into gpu_part_slots for one staged launch.
    if ((!rank_cfl_done && gd->NumberOfParticles > 0) || gd->NumberOfActiveParticles > 0) {
      Real dtp = huge_v;
      const int rank = gd->GridRank;
      if (!rank_cfl_done && gd->NumberOfParticles > 0) {
        const Real dc0 = static_cast<Real>(gd->CellWidth[0][0] * a);
        const Real dc1 = (rank > 1) ? static_cast<Real>(gd->CellWidth[1][0] * a) : Real(1.0);
        const Real dc2 = (rank > 2) ? static_cast<Real>(gd->CellWidth[2][0] * a) : Real(1.0);
        if (use_gpu) {
          gd->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
          PartCflSlot s;
          s.pv0 = gd->GetDeviceParticleVelocity(0);
          s.pv1 = (rank > 1) ? gd->GetDeviceParticleVelocity(1) : nullptr;
          s.pv2 = (rank > 2) ? gd->GetDeviceParticleVelocity(2) : nullptr;
          s.dc0 = dc0;
          s.dc1 = dc1;
          s.dc2 = dc2;
          s.npart = gd->NumberOfParticles;
          s.rank = rank;
          if (s.pv0 != nullptr) {
            gpu_part_slots.push_back(s);
          }
        } else {
          // Host particle velocity Courant reduction (proper cell width dx*a).
          const Real *pv0 = gd->ParticleVelocity[0];
          const Real *pv1 = (rank > 1) ? gd->ParticleVelocity[1] : nullptr;
          const Real *pv2 = (rank > 2) ? gd->ParticleVelocity[2] : nullptr;
          if (pv0 != nullptr) {
            dtp = enzo::exec::parallel_reduce_min<Real>(
                gd->NumberOfParticles, huge_v, pol, [=](int pidx) -> Real {
                  Real v = dc0 / enzo::max(enzo::abs(pv0[pidx]), tiny_v);
                  if (rank > 1 && pv1 != nullptr) {
                    const Real vy = dc1 / enzo::max(enzo::abs(pv1[pidx]), tiny_v);
                    if (vy < v)
                      v = vy;
                  }
                  if (rank > 2 && pv2 != nullptr) {
                    const Real vz = dc2 / enzo::max(enzo::abs(pv2[pidx]), tiny_v);
                    if (vz < v)
                      v = vz;
                  }
                  return v;
                });
          }
        }
      }
      // Host ActiveParticles velocity check, safety velocity, and FLD caps.
      for (int dim = 0; dim < rank; ++dim) {
        const Real dCell = static_cast<Real>(gd->CellWidth[dim][0] * a);
        for (int i = 0; i < gd->NumberOfActiveParticles; ++i) {
          const Real dt_ap =
              dCell / enzo::max(fabs(gd->ActiveParticles[i]->ReturnVelocity()[dim]), tiny_number);
          if (dt_ap < dtp)
            dtp = dt_ap;
        }
      }
      if (dtp < huge_v) {
        dtp *= ParticleCourantSafetyNumber;
        if (dtp < dtMin)
          dtMin = dtp;
      }
    }
#ifdef TRANSFER
    if (TimestepSafetyVelocity > 0) {
      const Real dtSafetyVelocity = static_cast<Real>(a * gd->CellWidth[0][0]) /
                                    (TimestepSafetyVelocity * Real(1e5) / VelocityUnits);
      if (dtSafetyVelocity < dtMin)
        dtMin = dtSafetyVelocity;
    }
    if (RadiativeTransferFLD && gd->MaxRadiationDt < dtMin) {
      dtMin = gd->MaxRadiationDt;
    }
#endif
  }

  // Upload deferred PartCflSlot descriptors once via StagingPack.
  if (!gpu_part_slots.empty()) {
    const int nslots_i = static_cast<int>(gpu_part_slots.size());
    int max_np = 0;
    for (int s = 0; s < nslots_i; ++s) {
      if (gpu_part_slots[static_cast<std::size_t>(s)].npart > max_np)
        max_np = gpu_part_slots[static_cast<std::size_t>(s)].npart;
    }
    if (max_np > 0) {
      enzo::staging::StagingPack slot_pack;
      const auto s_slots = slot_pack.reserve<PartCflSlot>(gpu_part_slots);
      slot_pack.allocate();
      slot_pack.copy_in(s_slots, gpu_part_slots);
      slot_pack.upload(0, enzo::target::FieldGroupIndex::kCount);
      const PartCflSlot *d_slots = slot_pack.device_ptr(s_slots);
      // Rectangular launch over nslots_i * max_np; padded lanes return huge_v.
      Real dtp_gpu = enzo::exec::parallel_reduce_min<Real>(
          nslots_i * max_np, huge_v, pol, [=](int idx) -> Real {
            const int s = idx / max_np;
            const int pidx = idx - s * max_np;
            const PartCflSlot sl = d_slots[s];
            if (pidx >= sl.npart)
              return huge_v;
            Real v = sl.dc0 / enzo::max(enzo::abs(sl.pv0[pidx]), tiny_v);
            if (sl.rank > 1 && sl.pv1 != nullptr) {
              const Real vy = sl.dc1 / enzo::max(enzo::abs(sl.pv1[pidx]), tiny_v);
              if (vy < v)
                v = vy;
            }
            if (sl.rank > 2 && sl.pv2 != nullptr) {
              const Real vz = sl.dc2 / enzo::max(enzo::abs(sl.pv2[pidx]), tiny_v);
              if (vz < v)
                v = vz;
            }
            return v;
          });
      if (dtp_gpu < huge_v) {
        dtp_gpu *= ParticleCourantSafetyNumber;
        if (dtp_gpu < dtMin)
          dtMin = dtp_gpu;
      }
    }
  }

  // Step 6: Comoving expansion and gas-drag scalar level limits.
  if (ComovingCoordinates) {
    Real dtExpansion = huge_v;
    if (CosmologyComputeExpansionTimestep(ref_time, &dtExpansion) == FAIL) {
      ENZO_FAIL("ComputeTimeStepBatched: Error in ComputeExpansionTimestep.\n");
    }
    if (dtExpansion < dtMin)
      dtMin = dtExpansion;
  }
  if (UseGasDrag && GasDragCoefficient != 0.) {
    const Real dtGasDrag = Real(0.5) / GasDragCoefficient;
    if (dtGasDrag < dtMin)
      dtMin = dtGasDrag;
  }

  return dtMin;
}
