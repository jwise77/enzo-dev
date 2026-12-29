/***********************************************************************
/
/  GRID CLASS (ADD THE COMOVING EXPANSION TERMS TO VELOCITY AND ENERGY)
/
/  written by: Greg Bryan
/  date:       April, 1995
/  modified1:
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/

#include <stdio.h>
#include <cstring>
#include <vector>
#include "performance.h"
#include "EnzoBatchExec.h"
#include "EnzoDeviceStaging.h"
#include "EnzoEOS.h"
#include "EnzoExec.h"
#include "EnzoLevelPipeline.h"
#include "EnzoTarget.h"
#include "graph/PdfDeviceKernels.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/SbcGraphRuntime.h"
#endif
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "Hierarchy.h"

#define USE_FORTRAN
#include "EnzoScratchPool.h"

/* function prototypes */

extern "C" void FORTRAN_NAME(expand_terms)(int *rank, int *isize, int *idual, Real *coef,
                                           int *imethod, Real *gamma, Real *p, Real *d, Real *e,
                                           Real *ge, Real *u, Real *v, Real *w, Real *dold,
                                           Real *eold, Real *geold, Real *uold, Real *vold,
                                           Real *wold, int *icr, Real *ecr, Real *ecrold);

namespace {

struct ComovingGridDesc {
  Real *d_b;
  const Real *d_ob;
  Real *d_s0;
  Real *d_s1;
  std::size_t fs;
  std::size_t ofs;
  std::size_t ds_str;
  int ncells;
  Real coef;
  Real coef0;
  Real coef1;
  Real efac;
  Real vfac;
  Real crfac;
  int rank;
  int dens, te, ge, v1, v2, v3, cr;
  int b1, b2, b3;
  int de, hi, hii, hei, heii, heiii, h2i, h2ii;
};

// OpenMP target-offloadable host/device kernels for per-cell comoving expansion updates.
ENZO_BEGIN_DECLARE_TARGET

// Evaluates time-centered SoA field c_new * q(t^{n+1}) + c_old * q(t^n) in code units
// at cell idx across field strides fs/ofs; returns c_new * v_new when d_ob is null.
inline Real comoving_midpoint_field(const Real *d_b, const Real *d_ob, std::size_t fs,
                                    std::size_t ofs, std::size_t idx, int field, Real c_new,
                                    Real c_old) noexcept {
  const Real v_new = d_b[static_cast<std::size_t>(field) * fs + idx];
  return c_new * v_new + ((d_ob != nullptr)
                              ? c_old * d_ob[static_cast<std::size_t>(field) * ofs + idx]
                              : Real(0.0));
}

// Evaluates EOS pressure in code units from linear combination c_new * d_b + c_old * d_ob.
inline Real eval_comoving_cell_pressure(const ComovingGridDesc &gd, std::size_t idx,
                                        const enzo::eos::EOSParams &ep, int idual_l, int icr_l,
                                        Real c_new, Real c_old) noexcept {
  const Real *d_b = gd.d_b;
  const Real *d_ob = gd.d_ob;
  const std::size_t fs = gd.fs;
  const std::size_t ofs = gd.ofs;
  const Real rho_m = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.dens, c_new, c_old);
  const Real te_m = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.te, c_new, c_old);
  const Real ge_m = (idual_l == 1)
                        ? comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.ge, c_new, c_old)
                        : Real(0.0);
  const Real vx_m = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.v1, c_new, c_old);
  const Real vy_m = (gd.rank > 1)
                        ? comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.v2, c_new, c_old)
                        : Real(0.0);
  const Real vz_m = (gd.rank > 2)
                        ? comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.v3, c_new, c_old)
                        : Real(0.0);
  const Real cr_m = (icr_l > 0)
                        ? comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.cr, c_new, c_old)
                        : Real(0.0);
  Real nd = Real(0.0);
  Real nh2 = Real(0.0);
  // Accumulate MultiSpecies > 1 baryon/electron and H2 number densities for variable gamma.
  if (ep.multi_species > 1 && gd.de >= 0 && gd.hi >= 0 && gd.hii >= 0 && gd.hei >= 0 &&
      gd.heii >= 0 && gd.heiii >= 0 && gd.h2i >= 0 && gd.h2ii >= 0) {
    const Real hei = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.hei, c_new, c_old);
    const Real heii = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.heii, c_new, c_old);
    const Real heiii = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.heiii, c_new, c_old);
    const Real hi = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.hi, c_new, c_old);
    const Real hii = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.hii, c_new, c_old);
    const Real de = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.de, c_new, c_old);
    const Real h2i = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.h2i, c_new, c_old);
    const Real h2ii = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.h2ii, c_new, c_old);
    nd = Real(0.25) * (hei + heii + heiii) + hi + hii + de;
    nh2 = Real(0.5) * (h2i + h2ii);
  }
  const bool use_mhd_e =
      (ep.use_mhd != 0 || ep.hydro_method == static_cast<int>(MHD_RK) || ep.use_mhd_ct != 0);
  const Real bx_m = (use_mhd_e && gd.b1 >= 0)
                        ? comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.b1, c_new, c_old)
                        : Real(0.0);
  const Real by_m = (use_mhd_e && gd.b2 >= 0)
                        ? comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.b2, c_new, c_old)
                        : Real(0.0);
  const Real bz_m = (use_mhd_e && gd.b3 >= 0)
                        ? comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.b3, c_new, c_old)
                        : Real(0.0);
  enzo::eos::EOSParams ep_g = ep;
  ep_g.rank = gd.rank;
  if (ep_g.use_mhd == 0 && ep_g.hydro_method != static_cast<int>(MHD_RK) &&
      ep_g.hydro_method != static_cast<int>(HD_RK) && ep_g.use_mhd_ct == 0) {
    ep_g.max_vel_index = (gd.rank > 1) ? gd.rank : 1;
  }
  return enzo::eos::compute_cell_pressure(rho_m, te_m, ge_m, vx_m, vy_m, vz_m, bx_m, by_m, bz_m,
                                          cr_m, nd, nh2, ep_g);
}

// Applies semi-implicit comoving Hubble expansion updates (matching expand_terms METHOD3) to
// cell idx in code units using coef = dt * adot / a and Pade factors efac, vfac, crfac.
// Adds non-adiabatic (gamma != 5/3) or Zeus_Hydro pressure work when need_p is true and
// floors updated total energy at 0.5 * e_cur. Pure scalar kernel (maxLOCAL = 0 friendly).
inline void apply_comoving_expansion_update(Real *e_arr, Real *ge_arr, Real *cr_arr, Real *u_arr,
                                            Real *v_arr, Real *w_arr, std::size_t idx, Real d_now,
                                            Real d_old, Real p_mid, Real coef, Real efac, Real vfac,
                                            Real crfac, Real gterm, bool need_p, int idual_l,
                                            int imethod_l, int icr_l) noexcept {
  if (idual_l == 1) {
    ge_arr[idx] *= efac;
  }
  if (icr_l > 0) {
    cr_arr[idx] *= crfac;
  }
  if (imethod_l == static_cast<int>(Zeus_Hydro)) {
    if (icr_l > 0) {
      e_arr[idx] *= efac;
    } else {
      const Real e_cur = e_arr[idx];
      e_arr[idx] = enzo::max(e_cur - coef * Real(6.0) * p_mid / (d_now + d_old), Real(0.5) * e_cur);
    }
  } else {
    Real e_cur = e_arr[idx] * efac;
    if (need_p) {
      e_cur = enzo::max(e_cur - coef * gterm * p_mid / d_now, Real(0.5) * e_cur);
    }
    e_arr[idx] = e_cur;
  }
  u_arr[idx] *= vfac;
  if (v_arr != nullptr) {
    v_arr[idx] *= vfac;
  }
  if (w_arr != nullptr) {
    w_arr[idx] *= vfac;
  }
}

// Evaluates midpoint EOS pressure p_mid (when need_p holds) from current and old SoA baryon
// slabs in ComovingGridDesc gd and applies the comoving expansion update to cell idx.
// Mutates d_b in place in code units and reads d_ob read-only; safe for GPU offload.
inline void apply_comoving_expansion_cell(const ComovingGridDesc &gd, std::size_t idx,
                                          const enzo::eos::EOSParams &ep, Real gterm, bool need_p,
                                          int idual_l, int imethod_l, int icr_l) noexcept {
  // Resolve SoA field base pointers for density, energies, velocities, and optional GE/CR.
  Real *d_b = gd.d_b;
  const Real *d_ob = gd.d_ob;
  const std::size_t fs = gd.fs;
  const std::size_t ofs = gd.ofs;

  Real *d_arr = d_b + static_cast<std::size_t>(gd.dens) * fs;
  Real *e_arr = d_b + static_cast<std::size_t>(gd.te) * fs;
  Real *u_arr = d_b + static_cast<std::size_t>(gd.v1) * fs;
  Real *v_arr = (gd.rank > 1) ? (d_b + static_cast<std::size_t>(gd.v2) * fs) : nullptr;
  Real *w_arr = (gd.rank > 2) ? (d_b + static_cast<std::size_t>(gd.v3) * fs) : nullptr;
  Real *ge_arr = (idual_l == 1) ? (d_b + static_cast<std::size_t>(gd.ge) * fs) : nullptr;
  Real *cr_arr = (icr_l > 0) ? (d_b + static_cast<std::size_t>(gd.cr) * fs) : nullptr;

  const Real d_now = d_arr[idx];
  const Real d_old =
      (d_ob != nullptr) ? d_ob[static_cast<std::size_t>(gd.dens) * ofs + idx] : d_now;
  const bool update_dense = (gd.d_s0 != nullptr && gd.d_s1 != nullptr && gd.ds_str > 0 &&
                             d_ob != nullptr && imethod_l != static_cast<int>(Zeus_Hydro));
  Real p_mid = Real(0.0);
  Real p_old = Real(0.0);
  if (need_p) {
    // Form time-centered primitives (0.5/0.5 weights if old slab exists, else 1.0/0.0).
    const Real c_new = (d_ob != nullptr) ? Real(0.5) : Real(1.0);
    const Real c_old = (d_ob != nullptr) ? Real(0.5) : Real(0.0);
    p_mid = eval_comoving_cell_pressure(gd, idx, ep, idual_l, icr_l, c_new, c_old);
    if (update_dense) {
      p_old = eval_comoving_cell_pressure(gd, idx, ep, idual_l, icr_l, Real(0.0), Real(1.0));
    }
  }

  apply_comoving_expansion_update(e_arr, ge_arr, cr_arr, u_arr, v_arr, w_arr, idx, d_now, d_old,
                                  p_mid, gd.coef, gd.efac, gd.vfac, gd.crfac, gterm, need_p,
                                  idual_l, imethod_l, icr_l);

  // Add endpoint continuous Hubble-drag time derivatives to RK dense-output slopes (S0, S1).
  if (update_dense) {
    const std::size_t ds = gd.ds_str;
    const Real c0 = gd.coef0;
    const Real c1 = gd.coef1;
    const Real p_new =
        need_p ? eval_comoving_cell_pressure(gd, idx, ep, idual_l, icr_l, Real(1.0), Real(0.0))
               : Real(0.0);
    const Real e_old = d_ob[static_cast<std::size_t>(gd.te) * ofs + idx];
    const Real e_new = e_arr[idx];
    const Real pwork0 = (need_p && d_old > Real(0.0)) ? (c0 * gterm * p_old / d_old) : Real(0.0);
    const Real pwork1 = (need_p && d_now > Real(0.0)) ? (c1 * gterm * p_new / d_now) : Real(0.0);
    gd.d_s0[static_cast<std::size_t>(gd.te) * ds + idx] += -Real(2.0) * c0 * e_old - pwork0;
    gd.d_s1[static_cast<std::size_t>(gd.te) * ds + idx] += -Real(2.0) * c1 * e_new - pwork1;
    if (idual_l == 1 && gd.ge >= 0) {
      gd.d_s0[static_cast<std::size_t>(gd.ge) * ds + idx] +=
          -Real(2.0) * c0 * d_ob[static_cast<std::size_t>(gd.ge) * ofs + idx];
      gd.d_s1[static_cast<std::size_t>(gd.ge) * ds + idx] += -Real(2.0) * c1 * ge_arr[idx];
    }
    if (icr_l > 0 && gd.cr >= 0) {
      gd.d_s0[static_cast<std::size_t>(gd.cr) * ds + idx] +=
          -c0 * d_ob[static_cast<std::size_t>(gd.cr) * ofs + idx];
      gd.d_s1[static_cast<std::size_t>(gd.cr) * ds + idx] += -c1 * cr_arr[idx];
    }
    gd.d_s0[static_cast<std::size_t>(gd.v1) * ds + idx] +=
        -c0 * d_ob[static_cast<std::size_t>(gd.v1) * ofs + idx];
    gd.d_s1[static_cast<std::size_t>(gd.v1) * ds + idx] += -c1 * u_arr[idx];
    if (gd.rank > 1 && gd.v2 >= 0) {
      gd.d_s0[static_cast<std::size_t>(gd.v2) * ds + idx] +=
          -c0 * d_ob[static_cast<std::size_t>(gd.v2) * ofs + idx];
      gd.d_s1[static_cast<std::size_t>(gd.v2) * ds + idx] += -c1 * v_arr[idx];
    }
    if (gd.rank > 2 && gd.v3 >= 0) {
      gd.d_s0[static_cast<std::size_t>(gd.v3) * ds + idx] +=
          -c0 * d_ob[static_cast<std::size_t>(gd.v3) * ofs + idx];
      gd.d_s1[static_cast<std::size_t>(gd.v3) * ds + idx] += -c1 * w_arr[idx];
    }
  }
}

// End OpenMP target-offloadable comoving expansion kernels.
ENZO_END_DECLARE_TARGET

}  // namespace

// Advances baryon fields on this grid for cosmological Hubble expansion during EvolveLevel.
//
// Evaluates coef = dtFixed * (adot / a) at the midpoint 0.5 * (Time + OldTime) and applies
// semi-implicit METHOD3 Pade scaling in code units: (1 - 0.5*coef)/(1 + 0.5*coef) for
// velocities, (1 - coef)/(1 + coef) for specific internal/total energy (plus pressure work
// -coef * (3 - 2/(gamma - 1)) * p_mid / d_now when gamma != 5/3, or -coef * 6 * p_mid /
// (d_now + d_old) for Zeus_Hydro without CR), and (2 - coef)/(2 + coef) for CR energy.
//
// Algorithm Steps:
//   Step 1: Build midpoint PhysicsContext at 0.5 * (Time + OldTime) for adot/a and indices.
//   Step 2: On active GPU targets with EOSType == 0, stage SoA slabs on device and dispatch
//           apply_comoving_expansion_cell via parallel_for_1d.
//   Step 3: Otherwise stage slabs on host, compute midpoint pressure via ComputePressure,
//           and run Fortran expand_terms (USE_FORTRAN) or C++ apply_comoving_expansion_update.
//
// Residency & Invariants: Mutates BaryonField (kBaryons) in place on device or host with
// OldBaryonField read-only (staged RW on host fallback); floors total energy at 0.5 * e_cur.
int grid::ComovingExpansionTerms() {
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  LCAPERF_START("ComovingExpansionTerms");
  this->DebugCheck("ComovingExpansionTerms");

  if (NumberOfBaryonFields > 0) {
    // Step 1: Build midpoint physics context at 0.5 * (Time + OldTime) for adot/a.
    enzo::ctx::PhysicsContextOptions opts;
    opts.include_hydro = true;
    opts.include_mhd = true;
    opts.require_phi_for_mhd_rk = true;
    opts.include_cr = true;
    opts.include_units = true;
    opts.unit_time_policy = enzo::ctx::TimeEvalPolicy::AtCustomTime;
    opts.expansion_time_policy = enzo::ctx::TimeEvalPolicy::AtCustomTime;
    opts.custom_time = 0.5 * (Time + OldTime);
    const auto ctx = this->BuildPhysicsContext(opts);

    Real Coefficient = dtFixed * ctx.units.dadt / ctx.units.a;
    int size = ctx.size;
    const int DensNum = ctx.hydro.Dens;
    const int GENum = ctx.hydro.GE;
    const int Vel1Num = ctx.hydro.Vel1;
    const int Vel2Num = ctx.hydro.Vel2;
    const int Vel3Num = ctx.hydro.Vel3;
    const int TENum = ctx.hydro.TE;
    const int CRNum = ctx.hydro.CR;

    // Step 2: GPU offload path (EOSType == 0): stage SoA slabs and launch 1D device kernel.
    if (enzo::target::gpu_active() && EOSType == 0) {
      const bool has_old = (OldBaryonField[0] != NULL && OldBaryonSlab_ != NULL);
      this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      if (has_old) {
        this->RequireOnDevice(enzo::target::kOldBaryons, enzo::target::AccessMode::kReadOnly);
      }

      // Resolve MultiSpecies > 1 field indices and TempUnits for variable-gamma H2 EOS.
      int DeNum = -1, HINum = -1, HIINum = -1, HeINum = -1, HeIINum = -1, HeIIINum = -1;
      int HMNum = -1, H2INum = -1, H2IINum = -1, DINum = -1, DIINum = -1, HDINum = -1;
      Real TempUnits = 1;
      if (MultiSpecies > 1) {
        if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                  H2IINum, DINum, DIINum, HDINum) == FAIL) {
          ENZO_FAIL("Error in IdentifySpeciesFields.");
        }
        Real DU = 1, LU = 1, TU = 1, TimeU = 1, VU = 1;
        if (GetUnits(&DU, &LU, &TU, &TimeU, &VU, Time) == FAIL) {
          ENZO_FAIL("Error in GetUnits.");
        }
        TempUnits = TU;
      }

      const enzo::eos::EOSParams ep =
          enzo::eos::make_cell_eos_params(GridRank, TempUnits, Real(0.0), -1, Time);
      const bool use_mhd_cells = enzo::eos::is_mhd_active();

      // Populate device SoA slab descriptor and precomputed METHOD3 Pade expansion factors.
      const bool has_dense =
          has_old && (HydroMethod != Zeus_Hydro) && this->HasValidDenseOutputSlopes();
      ComovingGridDesc gd{};
      gd.d_b = this->GetDeviceBaryonSlab();
      gd.d_ob = has_old ? this->GetDeviceOldBaryonSlab() : nullptr;
      gd.fs = static_cast<std::size_t>(this->GetBaryonFieldStride());
      gd.ofs = has_old ? static_cast<std::size_t>(this->GetOldBaryonFieldStride()) : 0;
      if (has_dense) {
        this->EnsureDenseOutputSlopesOnDevice();
        FLOAT a0 = FLOAT(1.0), dadt0 = FLOAT(0.0), a1 = FLOAT(1.0), dadt1 = FLOAT(0.0);
        if (CosmologyComputeExpansionFactor(OldTime, &a0, &dadt0) == FAIL ||
            CosmologyComputeExpansionFactor(Time, &a1, &dadt1) == FAIL) {
          ENZO_FAIL("Error in CosmologyComputeExpansionFactor (dense output slopes).");
        }
        gd.d_s0 = this->GetDeviceDenseOutputSlope0();
        gd.d_s1 = this->GetDeviceDenseOutputSlope1();
        gd.ds_str = static_cast<std::size_t>(this->GetDenseOutputSlopeStride());
        gd.coef0 = static_cast<Real>(dtFixed * dadt0 / a0);
        gd.coef1 = static_cast<Real>(dtFixed * dadt1 / a1);
      }
      gd.coef = Coefficient;
      gd.efac = (Real(1.0) - Coefficient) / (Real(1.0) + Coefficient);
      gd.vfac = (Real(1.0) - Real(0.5) * Coefficient) / (Real(1.0) + Real(0.5) * Coefficient);
      gd.crfac = (Real(2.0) - Coefficient) / (Real(2.0) + Coefficient);
      gd.rank = GridRank;
      gd.dens = DensNum;
      gd.te = TENum;
      gd.ge = GENum;
      gd.v1 = Vel1Num;
      gd.v2 = Vel2Num;
      gd.v3 = Vel3Num;
      gd.cr = CRNum;
      gd.b1 = use_mhd_cells ? ctx.mhd.B1 : -1;
      gd.b2 = use_mhd_cells ? ctx.mhd.B2 : -1;
      gd.b3 = use_mhd_cells ? ctx.mhd.B3 : -1;
      gd.de = DeNum;
      gd.hi = HINum;
      gd.hii = HIINum;
      gd.hei = HeINum;
      gd.heii = HeIINum;
      gd.heiii = HeIIINum;
      gd.h2i = H2INum;
      gd.h2ii = H2IINum;

      // Compute non-5/3 gamma pressure-work prefactor gterm and dispatch 1D GPU kernel.
      const Real gm1 = Gamma - Real(1.0);
      const bool gamma_gt_one = enzo::abs(gm1) > Real(10.0) * enzo::real_epsilon;
      const Real gterm =
          (HydroMethod != Zeus_Hydro && gamma_gt_one) ? (Real(3.0) - Real(2.0) / gm1) : Real(0.0);
      const bool need_p =
          (HydroMethod == Zeus_Hydro && CRModel == 0) ||
          (HydroMethod != Zeus_Hydro && gamma_gt_one && enzo::abs(gterm) > Real(0.0));
      const int idual_l = DualEnergyFormalism;
      const int imethod_l = static_cast<int>(HydroMethod);
      const int icr_l = CRModel;

      enzo::exec::ExecPolicy pol{};
      pol.allow_gpu = true;
      enzo::exec::parallel_for_1d(size, pol, [=](int i_cell) noexcept {
        apply_comoving_expansion_cell(gd, static_cast<std::size_t>(i_cell), ep, gterm, need_p,
                                      idual_l, imethod_l, icr_l);
      });
      if (has_dense) {
        this->MarkDenseOutputSlopesDeviceModified();
      }

      LCAPERF_STOP("ComovingExpansionTerms");
      return SUCCESS;
    }

    // Step 3: Host fallback: stage baryons on host and compute midpoint pressure.
    this->RequireOnHost(enzo::target::kBaryons | enzo::target::kOldBaryons,
                        enzo::target::AccessMode::kReadWrite);

    enzo::ScratchScope scratch;
    Real *Pressure = scratch.alloc<Real>(static_cast<std::size_t>(size));

    FLOAT PressureTime = Time;
    if (OldBaryonField[0] != NULL)
      PressureTime = 0.5 * (Time + OldTime);

#ifdef USE_FORTRAN

    // Compute time-centered pressure and apply Fortran expand_terms METHOD3 update.
    this->ComputePressure(PressureTime, Pressure);

    FORTRAN_NAME(expand_terms)(
        &GridRank, &size, &DualEnergyFormalism, &Coefficient, (int *)&HydroMethod, &Gamma, Pressure,
        BaryonField[DensNum], BaryonField[TENum], BaryonField[GENum], BaryonField[Vel1Num],
        BaryonField[Vel2Num], BaryonField[Vel3Num], OldBaryonField[DensNum], OldBaryonField[TENum],
        OldBaryonField[GENum], OldBaryonField[Vel1Num], OldBaryonField[Vel2Num],
        OldBaryonField[Vel3Num], &CRModel, BaryonField[CRNum], OldBaryonField[CRNum]);

#else /* USE_FORTRAN */

    // Compute time-centered pressure and apply C++ comoving update in ScratchScope.
    this->ComputePressure(PressureTime, Pressure);

    const Real coef = Coefficient;
    const Real efac = (Real(1.0) - coef) / (Real(1.0) + coef);
    const Real vfac = (Real(1.0) - Real(0.5) * coef) / (Real(1.0) + Real(0.5) * coef);
    const Real crfac = (Real(2.0) - coef) / (Real(2.0) + coef);
    const Real gm1 = Gamma - Real(1.0);
    const bool gamma_gt_one = enzo::abs(gm1) > Real(10.0) * enzo::real_epsilon;
    const Real gterm =
        (HydroMethod != Zeus_Hydro && gamma_gt_one) ? (Real(3.0) - Real(2.0) / gm1) : Real(0.0);
    const bool need_p = (HydroMethod == Zeus_Hydro && CRModel == 0) ||
                        (HydroMethod != Zeus_Hydro && gamma_gt_one && enzo::abs(gterm) > Real(0.0));
    const int idual_l = DualEnergyFormalism;
    const int imethod_l = static_cast<int>(HydroMethod);
    const int icr_l = CRModel;
    Real *d_arr = BaryonField[DensNum];
    const Real *d_old_arr = (OldBaryonField[0] != NULL) ? OldBaryonField[DensNum] : nullptr;
    Real *e_arr = BaryonField[TENum];
    Real *u_arr = BaryonField[Vel1Num];
    Real *v_arr = (GridRank > 1) ? BaryonField[Vel2Num] : nullptr;
    Real *w_arr = (GridRank > 2) ? BaryonField[Vel3Num] : nullptr;
    Real *ge_arr = (idual_l == 1) ? BaryonField[GENum] : nullptr;
    Real *cr_arr = (icr_l > 0) ? BaryonField[CRNum] : nullptr;

    for (int i_cell = 0; i_cell < size; ++i_cell) {
      const std::size_t idx = static_cast<std::size_t>(i_cell);
      const Real d_now = d_arr[idx];
      const Real d_old = (d_old_arr != nullptr) ? d_old_arr[idx] : d_now;
      apply_comoving_expansion_update(e_arr, ge_arr, cr_arr, u_arr, v_arr, w_arr, idx, d_now, d_old,
                                      Pressure[idx], coef, efac, vfac, crfac, gterm, need_p,
                                      idual_l, imethod_l, icr_l);
    }

#endif /* USE_FORTRAN */

    // Add continuous Hubble-drag endpoint rates to RK dense-output slopes (S0, S1) on host.
    if (OldBaryonField[0] != NULL && HydroMethod != Zeus_Hydro &&
        this->HasValidDenseOutputSlopes()) {
      this->EnsureDenseOutputSlopesOnHost();
      Real *s0 = this->GetDenseOutputSlope0Host();
      Real *s1 = this->GetDenseOutputSlope1Host();
      const std::size_t ds = static_cast<std::size_t>(this->GetDenseOutputSlopeStride());
      if (s0 != nullptr && s1 != nullptr && ds > 0) {
        FLOAT a0 = FLOAT(1.0), dadt0 = FLOAT(0.0), a1 = FLOAT(1.0), dadt1 = FLOAT(0.0);
        if (CosmologyComputeExpansionFactor(OldTime, &a0, &dadt0) == FAIL ||
            CosmologyComputeExpansionFactor(Time, &a1, &dadt1) == FAIL) {
          ENZO_FAIL("Error in CosmologyComputeExpansionFactor (host dense output slopes).");
        }
        const Real c0 = static_cast<Real>(dtFixed * dadt0 / a0);
        const Real c1 = static_cast<Real>(dtFixed * dadt1 / a1);
        const Real gm1 = Gamma - Real(1.0);
        const bool gamma_gt_one = enzo::abs(gm1) > Real(10.0) * enzo::real_epsilon;
        const Real gterm = gamma_gt_one ? (Real(3.0) - Real(2.0) / gm1) : Real(0.0);
        const bool need_p = gamma_gt_one && (enzo::abs(gterm) > Real(0.0));
        Real *p_old_arr = nullptr;
        Real *p_new_arr = nullptr;
        if (need_p) {
          p_old_arr = scratch.alloc<Real>(static_cast<std::size_t>(size));
          p_new_arr = scratch.alloc<Real>(static_cast<std::size_t>(size));
          this->ComputePressure(OldTime, p_old_arr);
          this->ComputePressure(Time, p_new_arr);
        }
        // Bind host baryon and dense-output slope field pointers before cell sweep.
        const Real *d_old_a = OldBaryonField[DensNum];
        const Real *d_new_a = BaryonField[DensNum];
        const Real *e_old_a = OldBaryonField[TENum];
        const Real *e_new_a = BaryonField[TENum];
        const Real *u_old_a = OldBaryonField[Vel1Num];
        const Real *u_new_a = BaryonField[Vel1Num];
        const Real *v_old_a = (GridRank > 1) ? OldBaryonField[Vel2Num] : nullptr;
        const Real *v_new_a = (GridRank > 1) ? BaryonField[Vel2Num] : nullptr;
        const Real *w_old_a = (GridRank > 2) ? OldBaryonField[Vel3Num] : nullptr;
        const Real *w_new_a = (GridRank > 2) ? BaryonField[Vel3Num] : nullptr;
        const Real *ge_old_a = (DualEnergyFormalism == 1) ? OldBaryonField[GENum] : nullptr;
        const Real *ge_new_a = (DualEnergyFormalism == 1) ? BaryonField[GENum] : nullptr;
        const Real *cr_old_a = (CRModel > 0 && CRNum >= 0) ? OldBaryonField[CRNum] : nullptr;
        const Real *cr_new_a = (CRModel > 0 && CRNum >= 0) ? BaryonField[CRNum] : nullptr;
        Real *s0_te = s0 + static_cast<std::size_t>(TENum) * ds;
        Real *s1_te = s1 + static_cast<std::size_t>(TENum) * ds;
        Real *s0_u = s0 + static_cast<std::size_t>(Vel1Num) * ds;
        Real *s1_u = s1 + static_cast<std::size_t>(Vel1Num) * ds;
        Real *s0_v = (GridRank > 1) ? (s0 + static_cast<std::size_t>(Vel2Num) * ds) : nullptr;
        Real *s1_v = (GridRank > 1) ? (s1 + static_cast<std::size_t>(Vel2Num) * ds) : nullptr;
        Real *s0_w = (GridRank > 2) ? (s0 + static_cast<std::size_t>(Vel3Num) * ds) : nullptr;
        Real *s1_w = (GridRank > 2) ? (s1 + static_cast<std::size_t>(Vel3Num) * ds) : nullptr;
        Real *s0_ge =
            (DualEnergyFormalism == 1) ? (s0 + static_cast<std::size_t>(GENum) * ds) : nullptr;
        Real *s1_ge =
            (DualEnergyFormalism == 1) ? (s1 + static_cast<std::size_t>(GENum) * ds) : nullptr;
        Real *s0_cr =
            (CRModel > 0 && CRNum >= 0) ? (s0 + static_cast<std::size_t>(CRNum) * ds) : nullptr;
        Real *s1_cr =
            (CRModel > 0 && CRNum >= 0) ? (s1 + static_cast<std::size_t>(CRNum) * ds) : nullptr;
        // Accumulate endpoint continuous Hubble-drag rates into (S0, S1).
        for (int i_cell = 0; i_cell < size; ++i_cell) {
          const Real pw0 = (need_p && d_old_a[i_cell] > Real(0.0))
                               ? (c0 * gterm * p_old_arr[i_cell] / d_old_a[i_cell])
                               : Real(0.0);
          const Real pw1 = (need_p && d_new_a[i_cell] > Real(0.0))
                               ? (c1 * gterm * p_new_arr[i_cell] / d_new_a[i_cell])
                               : Real(0.0);
          s0_te[i_cell] += -Real(2.0) * c0 * e_old_a[i_cell] - pw0;
          s1_te[i_cell] += -Real(2.0) * c1 * e_new_a[i_cell] - pw1;
          s0_u[i_cell] += -c0 * u_old_a[i_cell];
          s1_u[i_cell] += -c1 * u_new_a[i_cell];
          if (s0_v != nullptr) {
            s0_v[i_cell] += -c0 * v_old_a[i_cell];
            s1_v[i_cell] += -c1 * v_new_a[i_cell];
          }
          if (s0_w != nullptr) {
            s0_w[i_cell] += -c0 * w_old_a[i_cell];
            s1_w[i_cell] += -c1 * w_new_a[i_cell];
          }
          if (s0_ge != nullptr) {
            s0_ge[i_cell] += -Real(2.0) * c0 * ge_old_a[i_cell];
            s1_ge[i_cell] += -Real(2.0) * c1 * ge_new_a[i_cell];
          }
          if (s0_cr != nullptr) {
            s0_cr[i_cell] += -c0 * cr_old_a[i_cell];
            s1_cr[i_cell] += -c1 * cr_new_a[i_cell];
          }
        }
        this->MarkDenseOutputSlopesHostModified();
      }
    }
  }

  LCAPERF_STOP("ComovingExpansionTerms");
  return SUCCESS;
}

// Level-wide batched GPU driver for comoving expansion terms called from EnzoLevelPipeline.
//
// Evaluates per-grid midpoint coef = dtFixed * (dadt / a) at 0.5 * (Time + OldTime) and
// applies the same semi-implicit METHOD3 Pade scaling and gamma != 5/3 / Zeus_Hydro
// pressure work as grid::ComovingExpansionTerms across all local grids in one GPU launch.
//
// Algorithm Steps:
//   Step 1: Verify GPU offload eligibility (ComovingCoordinates, gpu_active, EOSType == 0)
//           and reset thread-local descriptor and 256-cell tile-offset buffers.
//   Step 2: Memoize field layouts via FieldLayoutMemo, cache (a, dadt) per midpoint time,
//           stage device slabs, and build ComovingGridDesc descriptors plus tile offsets.
//   Step 3: Upload descriptors and tile offsets in a single StagingPack and run the batched
//           256-cell kernel for_each_tile_offsets_batch<256>.
//
// Residency & Invariants: Returns false when OpenMP GPU offload is unavailable or
// EOSType != 0 so caller falls back to per-grid ComovingExpansionTerms; requires device
// kBaryons RW and kOldBaryons RO for all participating local grids.
bool enzo::level::LevelPipeline::ComovingExpansionTermsLevelDevice(
    [[maybe_unused]] HierarchyEntry *Grids[], [[maybe_unused]] int NumberOfGrids) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  // Step 1: Guard comoving GPU batch eligibility and reset thread-local descriptor vectors.
  if (!ComovingCoordinates || !enzo::target::gpu_active() || EOSType != 0 || NumberOfGrids <= 0) {
    return false;
  }

  thread_local std::vector<ComovingGridDesc> h_descs;
  thread_local std::vector<std::int32_t> h_toffs;
  h_descs.clear();
  h_toffs.clear();
  h_descs.reserve(static_cast<std::size_t>(NumberOfGrids));
  h_toffs.reserve(static_cast<std::size_t>(NumberOfGrids) + 1u);
  h_toffs.push_back(0);

  Real temp_units = Real(1.0);
  bool have_units = false;
  FLOAT last_tmid = FLOAT(-1.0);
  FLOAT last_a = FLOAT(1.0);
  FLOAT last_dadt = FLOAT(0.0);
  FLOAT last_t0 = FLOAT(-1.0), last_t1 = FLOAT(-1.0);
  FLOAT last_a0 = FLOAT(1.0), last_dadt0 = FLOAT(0.0);
  FLOAT last_a1 = FLOAT(1.0), last_dadt1 = FLOAT(0.0);
  bool have_end_a = false;
  std::vector<grid *> dense_grids;
  int max_rank = 1;

  // Cache per-field-layout indices across grids to avoid repeated FindField lookups.
  struct ComovingFieldMeta {
    int DensNum = -1, GENum = -1, Vel1Num = -1, Vel2Num = -1, Vel3Num = -1, TENum = -1;
    int B1Num = -1, B2Num = -1, B3Num = -1, PhiNum = -1, CRNum = -1;
    int DeNum = -1, HINum = -1, HIINum = -1, HeINum = -1, HeIINum = -1, HeIIINum = -1;
    int HMNum = -1, H2INum = -1, H2IINum = -1, DINum = -1, DIINum = -1, HDINum = -1;
  };
  enzo::ctx::FieldLayoutMemo<ComovingFieldMeta, MAX_NUMBER_OF_BARYON_FIELDS> field_memo;

  // Step 2: Gather local grid descriptors, cache (a, dadt), and append 256-cell tiles.
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    if (Grids[g1] == NULL || Grids[g1]->GridData == NULL) {
      continue;
    }
    grid *g = Grids[g1]->GridData;
    if (g->ProcessorNumber != MyProcessorNumber || g->NumberOfBaryonFields <= 0) {
      continue;
    }
    const FLOAT tmid = FLOAT(0.5) * (g->Time + g->OldTime);
    if (!have_units || tmid != last_tmid) {
      if (CosmologyComputeExpansionFactor(tmid, &last_a, &last_dadt) == FAIL) {
        ENZO_FAIL("Error in CosmologyComputeExpansionFactor.");
      }
      last_tmid = tmid;
      if (MultiSpecies > 1 && !have_units) {
        Real DU = 1, LU = 1, TU = 1, TimeU = 1, VU = 1;
        if (GetUnits(&DU, &LU, &TU, &TimeU, &VU, g->Time) == FAIL) {
          ENZO_FAIL("Error in GetUnits.");
        }
        temp_units = TU;
      }
      have_units = true;
    }

    const Real coef = static_cast<Real>(g->dtFixed * last_dadt / last_a);
    std::size_t sz = 1;
    for (int d = 0; d < g->GridRank; ++d) {
      sz *= static_cast<std::size_t>(g->GridDimension[d]);
    }
    if (sz == 0) {
      continue;
    }
    if (g->GridRank > max_rank) {
      max_rank = g->GridRank;
    }

    // Refresh memoized hydro, MHD, CR, and MultiSpecies field indices if layout changed.
    if (!field_memo.matches(g->NumberOfBaryonFields, g->FieldType)) {
      ComovingFieldMeta fm{};
      if (g->IdentifyPhysicalQuantities(fm.DensNum, fm.GENum, fm.Vel1Num, fm.Vel2Num, fm.Vel3Num,
                                        fm.TENum, fm.B1Num, fm.B2Num, fm.B3Num, fm.PhiNum,
                                        fm.CRNum) == FAIL) {
        ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
      }
      if (MultiSpecies > 1) {
        if (g->IdentifySpeciesFields(fm.DeNum, fm.HINum, fm.HIINum, fm.HeINum, fm.HeIINum,
                                     fm.HeIIINum, fm.HMNum, fm.H2INum, fm.H2IINum, fm.DINum,
                                     fm.DIINum, fm.HDINum) == FAIL) {
          ENZO_FAIL("Error in IdentifySpeciesFields.");
        }
      }
      field_memo.store(g->NumberOfBaryonFields, g->FieldType, fm);
    }
    const ComovingFieldMeta &fm = field_memo.meta;
    const int DensNum = fm.DensNum, GENum = fm.GENum, Vel1Num = fm.Vel1Num, Vel2Num = fm.Vel2Num,
              Vel3Num = fm.Vel3Num, TENum = fm.TENum, B1Num = fm.B1Num, B2Num = fm.B2Num,
              B3Num = fm.B3Num, CRNum = fm.CRNum;
    const int DeNum = fm.DeNum, HINum = fm.HINum, HIINum = fm.HIINum, HeINum = fm.HeINum,
              HeIINum = fm.HeIINum, HeIIINum = fm.HeIIINum, H2INum = fm.H2INum,
              H2IINum = fm.H2IINum;

    // Ensure device SoA slab residency and populate ComovingGridDesc Pade factors.
    const bool has_old = (g->OldBaryonField[0] != NULL && g->OldBaryonSlab_ != NULL);
    const bool has_dense = has_old && (HydroMethod != Zeus_Hydro) && g->HasValidDenseOutputSlopes();
    g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    if (has_old) {
      g->RequireOnDevice(enzo::target::kOldBaryons, enzo::target::AccessMode::kReadOnly);
    }

    const bool use_mhd_cells = enzo::eos::is_mhd_active();
    ComovingGridDesc gd{};
    gd.d_b = g->GetDeviceBaryonSlab();
    gd.d_ob = has_old ? g->GetDeviceOldBaryonSlab() : nullptr;
    gd.fs = static_cast<std::size_t>(g->GetBaryonFieldStride());
    gd.ofs = has_old ? static_cast<std::size_t>(g->GetOldBaryonFieldStride()) : 0;
    if (has_dense) {
      if (!have_end_a || g->OldTime != last_t0 || g->Time != last_t1) {
        if (CosmologyComputeExpansionFactor(g->OldTime, &last_a0, &last_dadt0) == FAIL ||
            CosmologyComputeExpansionFactor(g->Time, &last_a1, &last_dadt1) == FAIL) {
          ENZO_FAIL("Error in CosmologyComputeExpansionFactor (batched dense slopes).");
        }
        last_t0 = g->OldTime;
        last_t1 = g->Time;
        have_end_a = true;
      }
      g->EnsureDenseOutputSlopesOnDevice();
      gd.d_s0 = g->GetDeviceDenseOutputSlope0();
      gd.d_s1 = g->GetDeviceDenseOutputSlope1();
      gd.ds_str = static_cast<std::size_t>(g->GetDenseOutputSlopeStride());
      gd.coef0 = static_cast<Real>(g->dtFixed * last_dadt0 / last_a0);
      gd.coef1 = static_cast<Real>(g->dtFixed * last_dadt1 / last_a1);
      dense_grids.push_back(g);
    }
    gd.ncells = static_cast<int>(sz);
    gd.coef = coef;
    gd.efac = (Real(1.0) - coef) / (Real(1.0) + coef);
    gd.vfac = (Real(1.0) - Real(0.5) * coef) / (Real(1.0) + Real(0.5) * coef);
    gd.crfac = (Real(2.0) - coef) / (Real(2.0) + coef);
    // Bind active hydro, CR, optional MHD, and MultiSpecies field indices into descriptor.
    gd.rank = g->GridRank;
    gd.dens = DensNum;
    gd.te = TENum;
    gd.ge = GENum;
    gd.v1 = Vel1Num;
    gd.v2 = Vel2Num;
    gd.v3 = Vel3Num;
    gd.cr = CRNum;
    gd.b1 = use_mhd_cells ? B1Num : -1;
    gd.b2 = use_mhd_cells ? B2Num : -1;
    gd.b3 = use_mhd_cells ? B3Num : -1;
    gd.de = DeNum;
    gd.hi = HINum;
    gd.hii = HIINum;
    gd.hei = HeINum;
    gd.heii = HeIINum;
    gd.heiii = HeIIINum;
    gd.h2i = H2INum;
    gd.h2ii = H2IINum;
    h_descs.push_back(gd);
    enzo::batch::append_tile_offset(h_toffs, static_cast<std::int64_t>(sz), 256);
  }

  // Step 3: Upload StagingPack descriptors/tile offsets and execute batched GPU kernel.
  const std::size_t ng = h_descs.size();
  const std::int32_t total_tiles = h_toffs.back();
  if (ng == 0 || total_tiles <= 0) {
    return true;
  }

  const enzo::eos::EOSParams ep =
      enzo::eos::make_cell_eos_params(max_rank, temp_units, Real(0.0), -1, last_tmid);

  const Real gm1 = Gamma - Real(1.0);
  const bool gamma_gt_one = enzo::abs(gm1) > Real(10.0) * enzo::real_epsilon;
  const Real gterm =
      (HydroMethod != Zeus_Hydro && gamma_gt_one) ? (Real(3.0) - Real(2.0) / gm1) : Real(0.0);
  const bool need_p = (HydroMethod == Zeus_Hydro && CRModel == 0) ||
                      (HydroMethod != Zeus_Hydro && gamma_gt_one && enzo::abs(gterm) > Real(0.0));
  const int idual_l = DualEnergyFormalism;
  const int imethod_l = static_cast<int>(HydroMethod);
  const int icr_l = CRModel;

  // Stage host descriptors and 256-cell tile offsets onto device for batched dispatch.
#if defined(ENZO_GPU_GRAPHS)
  if (!need_p && HydroMethod != Zeus_Hydro && dense_grids.empty() &&
      enzo::graph::graphs_enabled()) {
    thread_local std::vector<enzo::pdf::ComovingFastGridDesc> h_fast;
    h_fast.clear();
    h_fast.reserve(ng);
    for (std::size_t gi = 0; gi < ng; ++gi) {
      const ComovingGridDesc &gd = h_descs[gi];
      h_fast.push_back(enzo::pdf::ComovingFastGridDesc{gd.d_b, gd.fs, gd.ncells, gd.efac, gd.vfac,
                                                       gd.crfac, gd.rank, gd.te, gd.ge, gd.v1,
                                                       gd.v2, gd.v3, gd.cr});
    }
    enzo::staging::StagingPack fpack;
    const auto sf_descs = fpack.reserve<enzo::pdf::ComovingFastGridDesc>(h_fast);
    const auto sf_toffs = fpack.reserve<std::int32_t>(h_toffs);
    fpack.allocate();
    fpack.copy_in(sf_descs, h_fast);
    fpack.copy_in(sf_toffs, h_toffs);
    fpack.upload(0, enzo::target::FieldGroupIndex::kCount);
    if (enzo::sbc::runtime::try_launch_comoving_fast_direct(
            fpack.device_ptr(sf_descs), fpack.device_ptr(sf_toffs), ng, total_tiles, idual_l,
            icr_l)) {
      return true;
    }
  }
#endif

  enzo::staging::StagingPack pack;
  const auto s_descs = pack.reserve<ComovingGridDesc>(h_descs);
  const auto s_toffs = pack.reserve<std::int32_t>(h_toffs);
  pack.allocate();
  pack.copy_in(s_descs, h_descs);
  pack.copy_in(s_toffs, h_toffs);
  pack.upload(0, enzo::target::FieldGroupIndex::kCount);

  const auto *d_descs = pack.device_ptr(s_descs);
  const auto *d_toffs = pack.device_ptr(s_toffs);

  enzo::batch::for_each_tile_offsets_batch<256>(
      d_toffs, ng, total_tiles, [=](std::int32_t seg, std::int32_t local_i32) {
        const ComovingGridDesc &gd = d_descs[seg];
        if (local_i32 >= gd.ncells) {
          return;
        }
        apply_comoving_expansion_cell(gd, static_cast<std::size_t>(local_i32), ep, gterm, need_p,
                                      idual_l, imethod_l, icr_l);
      });
  for (grid *dg : dense_grids) {
    dg->MarkDenseOutputSlopesDeviceModified();
  }
  return true;
#else
  return false;
#endif
}
