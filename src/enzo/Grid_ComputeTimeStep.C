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

/* function prototypes */

int CosmologyComputeExpansionTimestep(FLOAT time, Real *dtExpansion);

namespace {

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

ENZO_BEGIN_DECLARE_TARGET
inline Real compute_cell_cfl_dt(const Real *bslab, int fstride, std::size_t cell, int d0, int d1,
                                int i, int j, int k, int e0, int e1, int e2, FLOAT dx, FLOAT dy,
                                FLOAT dz, Real afloat, Real vgx, Real vgy, Real vgz,
                                Real cfl_safety, Real zeus_c2, Real huge_v,
                                enzo::eos::FieldIndexBundle fb, enzo::eos::EOSParams ep) noexcept {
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

  if (ep.hydro_method == HD_RK || ep.hydro_method == MHD_RK) {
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

  /* PPM_DirectEuler, Zeus_Hydro, or MHD_Li */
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

  if (ep.hydro_method == MHD_Li) {
    /* Match legacy mhd_dt.F bit-for-bit (Rank_Hack = 3, dy/dz default to 1.0,
       dinv = 1/sqrt(rho), va^2 = (B*dinv)^2, Godunov 1/(dtx+dty+dtz)). */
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

  const auto units = this->BuildUnitContext();
  const Real LengthUnits = units.LengthUnits;
  const Real TimeUnits = units.TimeUnits;
  const FLOAT a = units.a;
  Real afloat = units.afloat();

  /* Compute the field size. */

  const int size = this->GetGridSize();
  enzo::ScratchScope scratch;

  /* Fast single-source device CFL path (0 B bulk D2H, scalar min reduction only). */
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
      const enzo::eos::EOSParams ep = make_cfl_eos_params(GridRank, units.TemperatureUnits,
                                                          units.VelocityUnits, units.DensityUnits);
      const int d0 = GridDimension[0];
      const int d1 = GridDimension[1];
      const int d2 = GridDimension[2];
      const bool full_grid = (HydroMethod == HD_RK || HydroMethod == MHD_RK);
      const int s0 = full_grid ? 0 : GridStartIndex[0];
      const int s1 = full_grid ? 0 : GridStartIndex[1];
      const int s2 = full_grid ? 0 : GridStartIndex[2];
      const int e0 = full_grid ? (d0 - 1) : GridEndIndex[0];
      const int e1 = full_grid ? (d1 - 1) : GridEndIndex[1];
      const int e2 = full_grid ? (d2 - 1) : GridEndIndex[2];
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
      const Real cfl = CourantSafetyNumber;
      const Real zc2 = ZEUSQuadraticArtificialViscosity;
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
                                     dz, afloat, vgx, vgy, vgz, cfl, zc2, huge_v, fb, ep);
        });
      }
    }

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
      const bool has_a1 = (GridRank > 1 && AccelerationField[1] != NULL);
      const bool has_a2 = (GridRank > 2 && AccelerationField[2] != NULL);
      if (d_acc != nullptr && astride > 0) {
        dtAcceleration =
            enzo::exec::parallel_reduce_min<Real>(size, huge_v, pol, [=](int idx) -> Real {
              Real dta = enzo::sqrt(dx0 / (enzo::abs(d_acc[idx]) + tiny_v));
              if (has_a1) {
                const Real dty = enzo::sqrt(
                    dx1 / (enzo::abs(d_acc[static_cast<std::size_t>(astride) + idx]) + tiny_v));
                if (dty < dta)
                  dta = dty;
              }
              if (has_a2) {
                const Real dtz = enzo::sqrt(
                    dx2 / (enzo::abs(d_acc[static_cast<std::size_t>(2) * astride + idx]) + tiny_v));
                if (dtz < dta)
                  dta = dtz;
              }
              return dta;
            });
        if (dtAcceleration < huge_v)
          dtAcceleration *= Real(0.5);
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

  /* 1) Compute Courant condition for baryons. */

  if (NumberOfBaryonFields > 0 && (HydroMethod != HD_RK) && (HydroMethod != MHD_RK)) {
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

    /* Compute the pressure. */

    Real *pressure_field = scratch.alloc<Real>(static_cast<std::size_t>(size));
    this->ComputePressure(Time, pressure_field, 0,
                          1);  // Note: Force use of CRs to get sound speed correct

#ifdef UNUSED
    int Zero[3] = {0, 0, 0}, TempInt[3] = {0, 0, 0};
    for (dim = 0; dim < GridRank; dim++)
      TempInt[dim] = GridDimension[dim] - 1;
#endif /* UNUSED */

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

    if (HydroMethod == MHD_Li) {
      /* 1.5) Calculate minimum dt due to MHD: Maximum Fast MagnetoSonic Shock Speed.
         Matches legacy mhd_dt.F (Rank_Hack = 3, dy/dz default to 1.0, Godunov sum). */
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
            const Real cfx = enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2_from_va2(bxa, mx, cs2));
            const Real cfy = enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2_from_va2(bya, mx, cs2));
            const Real cfz = enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2_from_va2(bza, mx, cs2));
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

    /* Multiply resulting dt by CourantSafetyNumber (for extra safety!). */

    dtBaryons *= CourantSafetyNumber;
  }

  if (NumberOfBaryonFields > 0 && (HydroMethod == HD_RK || HydroMethod == MHD_RK)) {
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
    } else {
      if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) ==
          FAIL) {
        ENZO_FAIL("ComputeTimeStep: IdentifyPhysicalQuantities error.\n");
      }
    }
    const enzo::eos::EOSParams ep = make_cfl_eos_params(GridRank, units.TemperatureUnits,
                                                        units.VelocityUnits, units.DensityUnits);
    const bool use_dual = (DualEnergyFormalism != 0);
    const bool is_mhd_rk = (HydroMethod == MHD_RK);
    const FLOAT dx = CellWidth[0][0];
    const FLOAT dy = (GridRank > 1) ? CellWidth[1][0] : FLOAT(1.0);
    const FLOAT dz = (GridRank > 2) ? CellWidth[2][0] : FLOAT(1.0);
    const FLOAT dxinv = FLOAT(1.0) / dx / a;
    const FLOAT dyinv = (GridRank > 1) ? FLOAT(1.0) / dy / a : FLOAT(0.0);
    const FLOAT dzinv = (GridRank > 2) ? FLOAT(1.0) / dz / a : FLOAT(0.0);
    Real dt_temp = Real(1.0e-20);
    const int n_all = GridDimension[0] * GridDimension[1] * GridDimension[2];
    const bool has_vy = (MaxVelocityIndex > 1 && Vel2Num > 0);
    const bool has_vz = (MaxVelocityIndex > 2 && Vel3Num > 0);
#ifdef _OPENMP
    const int cfl_inner_nt = enzo_omp::inner_threads();
#pragma omp parallel for if (!omp_in_parallel() && cfl_inner_nt > 1 && n_all >= 8192) \
    num_threads(cfl_inner_nt) reduction(max : dt_temp) schedule(static)
#endif
    for (int n = 0; n < n_all; ++n) {
      const Real rho = BaryonField[DensNum][n];
      const Real vx = BaryonField[Vel1Num][n];
      const Real vy = has_vy ? BaryonField[Vel2Num][n] : Real(0.0);
      const Real vz = has_vz ? BaryonField[Vel3Num][n] : Real(0.0);
      const Real bx = is_mhd_rk ? BaryonField[B1Num][n] : Real(0.0);
      const Real by = is_mhd_rk ? BaryonField[B2Num][n] : Real(0.0);
      const Real bz = is_mhd_rk ? BaryonField[B3Num][n] : Real(0.0);
      const Real ge = use_dual ? BaryonField[GENum][n] : Real(0.0);
      const Real eint =
          enzo::eos::extract_gas_energy(BaryonField[TENum][n], ge, rho, vx, vy, vz, bx, by, bz, ep);
      const Real cs = enzo::eos::compute_rk_eos_mode2(rho, eint, ep).cs;
      Real rate_x = Real(0.0), rate_y = Real(0.0), rate_z = Real(0.0);
      if (is_mhd_rk) {
        Real cs2 = cs * cs;
        if (CRModel) {
          const Real pcr = (CRgamma - Real(1.0)) * BaryonField[CRNum][n];
          cs2 += CRgamma * pcr / rho;
        }
        const Real b2 = bx * bx + by * by + bz * bz;
        rate_x =
            (enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2(bx, b2, rho, cs2)) + enzo::abs(vx)) *
            dxinv;
        if (GridRank > 1)
          rate_y =
              (enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2(by, b2, rho, cs2)) + enzo::abs(vy)) *
              dyinv;
        if (GridRank > 2)
          rate_z =
              (enzo::sqrt(enzo::mhd::fast_magnetosonic_speed2(bz, b2, rho, cs2)) + enzo::abs(vz)) *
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
    if (is_mhd_rk) {
      dtMHD = CourantSafetyNumber / dt_temp;
    } else {
      dtBaryons = CourantSafetyNumber / dt_temp;
    }
  }

  /* 2) Calculate dt from particles. */

  if (NumberOfParticles > 0 || NumberOfActiveParticles > 0) {
    /* Compute dt constraint from particle velocities. */
    [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();

    for (dim = 0; dim < GridRank; dim++) {
      Real dCell = CellWidth[dim][0] * a;
      const Real *pvel = ParticleVelocity[dim];
      Real max_vel = tiny_number;
#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && NumberOfParticles >= 16384) num_threads(inner_nt) \
    schedule(static) reduction(max : max_vel)
#endif
      for (int pidx = 0; pidx < NumberOfParticles; pidx++) {
        Real av = fabs(pvel[pidx]);
        if (av > max_vel)
          max_vel = av;
      }
      if (NumberOfParticles > 0) {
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

  /* 3) Find dt from expansion. */

  if (ComovingCoordinates)
    if (CosmologyComputeExpansionTimestep(Time, &dtExpansion) == FAIL) {
      enzo::print(stderr, "nudt: Error in ComputeExpansionTimestep.\n");
      exit(FAIL);
    }

  /* 4) Calculate minimum dt due to acceleration field (if present). */

  if (SelfGravity) {
    for (dim = 0; dim < GridRank; dim++)
      if (AccelerationField[dim])
        for (i = 0; i < size; i++) {
          dtTemp = sqrt(CellWidth[dim][0] / fabs(AccelerationField[dim][i]) + tiny_number);
          dtAcceleration = enzo::min(dtAcceleration, dtTemp);
        }
    if (dtAcceleration != huge_number)
      dtAcceleration *= 0.5;
  }

  /* 5) Calculate minimum dt due to thermal conduction. */

  if (IsotropicConduction || AnisotropicConduction) {
    if (this->ComputeConductionTimeStep(dtConduction) == FAIL)
      ENZO_FAIL("Error in ComputeConductionTimeStep.\n");

    dtConduction *= Real(NumberOfGhostZones);  // for subcycling
  }

  /* 6) Calculate minimum dt due to CR diffusion */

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

  /* 7) GasDrag time step */
  if (UseGasDrag && GasDragCoefficient != 0.) {
    dtGasDrag = 0.5 / GasDragCoefficient;
  }

  /* Cooling time */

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

  /* FDM: Calculate minimum dt due to quantum pressure. */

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

  /* 8) calculate minimum timestep */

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

  /* 8) If using radiation pressure, calculate minimum dt */

  Real dtRadPressure = huge_number;

  if (RadiationPressure && RadiativeTransfer) {
    int RPresNum1, RPresNum2, RPresNum3;
    if (IdentifyRadiationPressureFields(RPresNum1, RPresNum2, RPresNum3) == FAIL) {
      ENZO_FAIL("Error in IdentifyRadiationPressureFields.");
    }

    for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
      for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
        index = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
        for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++)
          for (dim = 0; dim < GridRank; dim++) {
            dtTemp =
                sqrt(CellWidth[dim][0] / (fabs(BaryonField[RPresNum1 + dim][index]) + tiny_number));
            dtRadPressure = enzo::min(dtRadPressure, dtTemp);
          }
      }

    if (dtRadPressure < huge_number)
      dtRadPressure *= 0.5;

    dt = enzo::min(dt, dtRadPressure);

  } /* ENDIF RadiationPressure */

  /* 9) Safety Velocity to limit timesteps */

  Real dtSafetyVelocity = huge_number;
  if (TimestepSafetyVelocity > 0)
    dtSafetyVelocity = a * CellWidth[0][0] /
                       (TimestepSafetyVelocity * 1e5 / units.VelocityUnits);  // parameter in km/s

  dt = enzo::min(dt, dtSafetyVelocity);

  /* 10) FLD Radiative Transfer timestep limitation */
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

Real grid::ComputeTimeStepBatched(HierarchyEntry *Grids[], int NumberOfGrids,
                                  [[maybe_unused]] int level) {
  Real dtMin = static_cast<Real>(huge_number);
  if (Grids == NULL || NumberOfGrids <= 0) {
    return dtMin;
  }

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

  const bool full_grid = (HydroMethod == HD_RK || HydroMethod == MHD_RK);
  const std::uint32_t read_mask =
      enzo::target::kBaryons | (SelfGravity ? enzo::target::kAccel : enzo::target::kNone);

  const enzo::eos::EOSParams ep = make_cfl_eos_params(first_local->GetGridRank(), TemperatureUnits,
                                                      VelocityUnits, DensityUnits);
  const Real huge_v = static_cast<Real>(huge_number);
  const Real tiny_v = ep.tiny_val;
  const Real cfl = first_local->CourantSafetyNumber;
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

  const bool ideal_hydro_fast =
      (ep.equation_of_state == 0 && ep.eos_type == 0 && ep.use_mhd == 0 && ep.use_mhd_ct == 0 &&
       ep.cr_model == 0 && ep.pressure_free == 0 &&
       (ep.hydro_method == PPM_DirectEuler || ep.hydro_method == HD_RK));

  bool ran_direct_gpu_cfl = false;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active() && ideal_hydro_fast) {
    struct CflGridDesc {
      const Real *baryon_slab;
      const Real *accel_slab;
      std::size_t field_stride;
      std::size_t accel_stride;
      Real dx, dy, dz;
      int dims0, dims1;
      int s0, s1, s2;
      int nx, ny, nz;
      int total_cells;
      int rank;
      int has_baryon;
      int has_accel;
    };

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

    if (uniform_fields) {
      thread_local std::vector<CflGridDesc> h_descs;
      thread_local std::vector<std::int32_t> h_tile_offs;
      h_descs.clear();
      h_tile_offs.clear();
      h_descs.reserve(static_cast<std::size_t>(NumberOfGrids));
      h_tile_offs.reserve(static_cast<std::size_t>(NumberOfGrids) + 1u);
      h_tile_offs.push_back(0);

      bool fields_ok = true;
      for (int g = 0; g < NumberOfGrids; ++g) {
        if (Grids[g] == NULL || Grids[g]->GridData == NULL)
          continue;
        grid *gd = Grids[g]->GridData;
        if (gd->ReturnProcessorNumber() != MyProcessorNumber)
          continue;
        const bool has_bar = (gd->NumberOfBaryonFields > 0);
        if (has_bar &&
            (gd->NumberOfBaryonFields != ref_nbf ||
             std::memcmp(gd->FieldType, first_local->FieldType,
                         static_cast<std::size_t>(ref_nbf) * sizeof(int)) != 0)) {
          fields_ok = false;
          break;
        }
        const int r = gd->GridRank;
        const int s0 = full_grid ? 0 : gd->GridStartIndex[0];
        const int e0 = full_grid ? (gd->GridDimension[0] - 1) : gd->GridEndIndex[0];
        const int s1 = (r > 1) ? (full_grid ? 0 : gd->GridStartIndex[1]) : 0;
        const int e1 = (r > 1) ? (full_grid ? (gd->GridDimension[1] - 1) : gd->GridEndIndex[1]) : 0;
        const int s2 = (r > 2) ? (full_grid ? 0 : gd->GridStartIndex[2]) : 0;
        const int e2 = (r > 2) ? (full_grid ? (gd->GridDimension[2] - 1) : gd->GridEndIndex[2]) : 0;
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
        d.total_cells = ntot;
        d.rank = r;
        d.has_baryon = (has_bar && d.baryon_slab != nullptr && d.field_stride > 0) ? 1 : 0;
        d.has_accel = (has_acc && d.accel_slab != nullptr && d.accel_stride > 0) ? 1 : 0;
        h_descs.push_back(d);
        enzo::batch::append_tile_offset(h_tile_offs, ntot, 256);
      }

      if (fields_ok) {
        ran_direct_gpu_cfl = true;
        const std::int32_t total_tiles = h_tile_offs.back();
        const std::int32_t n_descs = static_cast<std::int32_t>(h_descs.size());
        if (n_descs > 0 && total_tiles > 0) {
          enzo::staging::StagingPack pack;
          const auto sl_d = pack.reserve<CflGridDesc>(h_descs);
          const auto sl_to = pack.reserve<std::int32_t>(h_tile_offs);
          pack.allocate();
          pack.copy_in(sl_d, h_descs);
          pack.copy_in(sl_to, h_tile_offs);
          pack.upload(level, enzo::target::FieldGroupIndex::kCount);

          const CflGridDesc *d_descs = pack.device_ptr(sl_d);
          const std::int32_t *d_toffs = pack.device_ptr(sl_to);

          const bool is_hd_rk = (ep.hydro_method == HD_RK);
          const bool use_de = (ep.dual_energy != 0);
          const bool use_h2_gamma =
              (!is_hd_rk && ep.multi_species > 1 &&
               enzo::abs(ep.gamma - Real(1.0)) > Real(10.0) * enzo::real_epsilon);
          const bool have_h2_fields =
              (DeNum >= 0 && HINum >= 0 && HIINum >= 0 && HeINum >= 0 && HeIINum >= 0 &&
               HeIIINum >= 0 && H2INum >= 0 && H2IINum >= 0);
          const Real temp_units_v = ep.temp_units;
          const Real min_sup_v = ep.min_support_coeff;
          const int max_vi = ep.max_vel_index;
          const Real gamma_v = ep.gamma;
          const Real gm1_v = gamma_v - Real(1.0);
          const Real gm1_rk = enzo::max(gm1_v, tiny_v);
          const std::size_t nthr =
              static_cast<std::size_t>(total_tiles) * static_cast<std::size_t>(256);
          const int dev = enzo::target::target_device();
          Real dt_mesh = huge_v;

#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_descs, d_toffs) reduction(min : dt_mesh) \
    firstprivate(nthr, n_descs, DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, DeNum, HINum, \
                 HIINum, HeINum, HeIINum, HeIIINum, H2INum, H2IINum, is_hd_rk, use_de, \
                 use_h2_gamma, have_h2_fields, temp_units_v, min_sup_v, max_vi, gamma_v, gm1_v, \
                 gm1_rk, afloat, vgx, vgy, vgz, cfl, tiny_v, huge_v, check_rpres, rp0, rp1, rp2, \
                 full_grid)
          for (std::size_t wi = 0; wi < nthr; ++wi) {
            const std::int32_t bid = static_cast<std::int32_t>(wi >> 8);
            const std::int32_t tid = static_cast<std::int32_t>(wi & std::size_t(255u));
            std::int32_t lo = 0;
            std::int32_t hi = n_descs;
            while (lo + 1 < hi) {
              const std::int32_t mid = lo + ((hi - lo) >> 1);
              if (d_toffs[mid] <= bid) {
                lo = mid;
              } else {
                hi = mid;
              }
            }
            const CflGridDesc &gd = d_descs[lo];
            const int lin = (bid - d_toffs[lo]) * 256 + tid;
            if (lin >= gd.total_cells) {
              continue;
            }
            const int nxy = gd.nx * gd.ny;
            const int lk = lin / nxy;
            const int rem = lin - lk * nxy;
            const int lj = rem / gd.nx;
            const int li = rem - lj * gd.nx;
            const int i = gd.s0 + li;
            const int j = gd.s1 + lj;
            const int k = gd.s2 + lk;
            const std::size_t cell =
                (static_cast<std::size_t>(k) * static_cast<std::size_t>(gd.dims1) +
                 static_cast<std::size_t>(j)) *
                    static_cast<std::size_t>(gd.dims0) +
                static_cast<std::size_t>(i);
            Real local_dt = huge_v;

            if (gd.has_baryon && DensNum >= 0) {
              const Real *bslab = gd.baryon_slab;
              const std::size_t fs = gd.field_stride;
              const Real rho = bslab[static_cast<std::size_t>(DensNum) * fs + cell];
              const Real vx = bslab[static_cast<std::size_t>(Vel1Num) * fs + cell];
              const Real vy = (max_vi > 1 && Vel2Num >= 0)
                                  ? bslab[static_cast<std::size_t>(Vel2Num) * fs + cell]
                                  : Real(0.0);
              const Real vz = (max_vi > 2 && Vel3Num >= 0)
                                  ? bslab[static_cast<std::size_t>(Vel3Num) * fs + cell]
                                  : Real(0.0);
              Real eint = Real(0.0);
              if (use_de && GENum >= 0) {
                eint = bslab[static_cast<std::size_t>(GENum) * fs + cell];
              } else {
                const Real te = (TENum >= 0)
                                    ? bslab[static_cast<std::size_t>(TENum) * fs + cell]
                                    : Real(0.0);
                Real v2 = vx * vx;
                if (max_vi > 1)
                  v2 += vy * vy;
                if (max_vi > 2)
                  v2 += vz * vz;
                eint = te - Real(0.5) * v2;
              }
              Real dtc = huge_v;
              if (is_hd_rk) {
                const Real pres = gm1_rk * rho * eint;
                const Real cs = enzo::sqrt(gamma_v * enzo::max(pres / rho, tiny_v));
                const Real rx = (cs + enzo::abs(vx)) / (gd.dx * afloat);
                const Real ry =
                    (gd.rank > 1) ? (cs + enzo::abs(vy)) / (gd.dy * afloat) : Real(0.0);
                const Real rz =
                    (gd.rank > 2) ? (cs + enzo::abs(vz)) / (gd.dz * afloat) : Real(0.0);
                const Real mr = enzo::max(enzo::max(rx, ry), enzo::max(rz, tiny_v));
                dtc = cfl / mr;
              } else {
                Real pres = gm1_v * rho * eint;
                if (!(pres >= tiny_v))
                  pres = tiny_v;
                if (min_sup_v > Real(0.0)) {
                  const Real min_p = min_sup_v * gm1_v * rho * rho;
                  if (pres < min_p)
                    pres = min_p;
                }
                if (use_h2_gamma) {
                  Real num_dens = Real(0.0);
                  Real n_h2 = Real(0.0);
                  if (have_h2_fields) {
                    num_dens = bslab[static_cast<std::size_t>(HINum) * fs + cell] +
                               bslab[static_cast<std::size_t>(HIINum) * fs + cell] +
                               bslab[static_cast<std::size_t>(DeNum) * fs + cell] +
                               Real(0.25) *
                                   (bslab[static_cast<std::size_t>(HeINum) * fs + cell] +
                                    bslab[static_cast<std::size_t>(HeIINum) * fs + cell] +
                                    bslab[static_cast<std::size_t>(HeIIINum) * fs + cell]);
                    n_h2 = Real(0.5) * (bslab[static_cast<std::size_t>(H2INum) * fs + cell] +
                                        bslab[static_cast<std::size_t>(H2IINum) * fs + cell]);
                  }
                  const Real nd = (num_dens == Real(0.0)) ? tiny_v : num_dens;
                  const Real temp = enzo::max(temp_units_v * pres / (nd + n_h2), Real(1.0));
                  const Real gamma1 = enzo::eos::compute_h2_gamma_eff(temp, nd, n_h2, gamma_v);
                  pres *= (gamma1 - Real(1.0)) / gm1_v;
                }
                const Real cs = enzo::max(enzo::sqrt(gamma_v * pres / rho), tiny_v);
                Real dt_bar = huge_v;
                if (gd.rank == 1) {
                  dt_bar = gd.dx * afloat / (cs + enzo::abs(vx - vgx));
                } else if (gd.rank == 2) {
                  dt_bar = afloat / ((cs + enzo::abs(vx - vgx)) / gd.dx +
                                     (cs + enzo::abs(vy - vgy)) / gd.dy);
                } else {
                  dt_bar = afloat / ((cs + enzo::abs(vx - vgx)) / gd.dx +
                                     (cs + enzo::abs(vy - vgy)) / gd.dy +
                                     (cs + enzo::abs(vz - vgz)) / gd.dz);
                }
                dtc = dt_bar * cfl;
              }
              if (dtc < local_dt)
                local_dt = dtc;
            }
            if (gd.has_accel) {
              Real dta = enzo::sqrt(gd.dx / (enzo::abs(gd.accel_slab[cell]) + tiny_v));
              if (gd.rank > 1) {
                const Real dty = enzo::sqrt(
                    gd.dy / (enzo::abs(gd.accel_slab[gd.accel_stride + cell]) + tiny_v));
                if (dty < dta)
                  dta = dty;
              }
              if (gd.rank > 2) {
                const Real dtz = enzo::sqrt(
                    gd.dz /
                    (enzo::abs(gd.accel_slab[static_cast<std::size_t>(2) * gd.accel_stride + cell]) +
                     tiny_v));
                if (dtz < dta)
                  dta = dtz;
              }
              const Real dta_half = Real(0.5) * dta;
              if (dta_half < local_dt)
                local_dt = dta_half;
            }
            if (check_rpres && gd.has_baryon && !full_grid) {
              const std::size_t fs = gd.field_stride;
              Real dtr = enzo::sqrt(
                  gd.dx /
                  (enzo::abs(gd.baryon_slab[static_cast<std::size_t>(rp0) * fs + cell]) + tiny_v));
              if (gd.rank > 1 && rp1 >= 0) {
                const Real dty = enzo::sqrt(
                    gd.dy / (enzo::abs(gd.baryon_slab[static_cast<std::size_t>(rp1) * fs + cell]) +
                             tiny_v));
                if (dty < dtr)
                  dtr = dty;
              }
              if (gd.rank > 2 && rp2 >= 0) {
                const Real dtz = enzo::sqrt(
                    gd.dz / (enzo::abs(gd.baryon_slab[static_cast<std::size_t>(rp2) * fs + cell]) +
                             tiny_v));
                if (dtz < dtr)
                  dtr = dtz;
              }
              const Real dtr_half = Real(0.5) * dtr;
              if (dtr_half < local_dt)
                local_dt = dtr_half;
            }
            if (local_dt < dt_mesh) {
              dt_mesh = local_dt;
            }
          }
          if (dt_mesh < dtMin) {
            dtMin = dt_mesh;
          }
        }
      }
    }
  }
#endif

  enzo::amr::BrickBatch batch;
  if (!ran_direct_gpu_cfl) {
    batch.build_from_hierarchy(Grids, NumberOfGrids, read_mask, enzo::target::kNone,
                               enzo::target::AccessMode::kReadOnly, {32, 4, 4}, true, full_grid);
  }

  if (!ran_direct_gpu_cfl && batch.num_bricks() > 0) {
    Real dt_mesh = huge_v;
    if (ideal_hydro_fast) {
      const bool is_hd_rk = (ep.hydro_method == HD_RK);
      const bool use_de = (ep.dual_energy != 0);
      const bool use_h2_gamma =
          (!is_hd_rk && ep.multi_species > 1 &&
           enzo::abs(ep.gamma - Real(1.0)) > Real(10.0) * enzo::real_epsilon);
      const Real temp_units_v = ep.temp_units;
      const Real min_sup_v = ep.min_support_coeff;
      const int max_vi = ep.max_vel_index;
      const Real gamma_v = ep.gamma;
      const Real gm1_v = gamma_v - Real(1.0);
      const Real gm1_rk = enzo::max(gm1_v, tiny_v);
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
              const Real *bslab = pd.baryon_slab;
              const std::size_t fs = static_cast<std::size_t>(pd.field_stride);
              const Real rho = bslab[static_cast<std::size_t>(pd.fields.dens) * fs + cell];
              const Real vx = bslab[static_cast<std::size_t>(pd.fields.vel1) * fs + cell];
              const Real vy = (max_vi > 1 && pd.fields.vel2 >= 0)
                                  ? bslab[static_cast<std::size_t>(pd.fields.vel2) * fs + cell]
                                  : Real(0.0);
              const Real vz = (max_vi > 2 && pd.fields.vel3 >= 0)
                                  ? bslab[static_cast<std::size_t>(pd.fields.vel3) * fs + cell]
                                  : Real(0.0);
              Real eint = Real(0.0);
              if (use_de && pd.fields.ge >= 0) {
                eint = bslab[static_cast<std::size_t>(pd.fields.ge) * fs + cell];
              } else {
                const Real te = (pd.fields.te >= 0)
                                    ? bslab[static_cast<std::size_t>(pd.fields.te) * fs + cell]
                                    : Real(0.0);
                Real v2 = vx * vx;
                if (max_vi > 1)
                  v2 += vy * vy;
                if (max_vi > 2)
                  v2 += vz * vz;
                eint = te - Real(0.5) * v2;
              }
              Real dtc = huge_v;
              if (is_hd_rk) {
                const Real pres = gm1_rk * rho * eint;
                const Real cs = enzo::sqrt(gamma_v * enzo::max(pres / rho, tiny_v));
                const Real rx = (cs + enzo::abs(vx)) / (dx * afloat);
                const Real ry = (pd.rank > 1) ? (cs + enzo::abs(vy)) / (dy * afloat) : Real(0.0);
                const Real rz = (pd.rank > 2) ? (cs + enzo::abs(vz)) / (dz * afloat) : Real(0.0);
                const Real mr = enzo::max(enzo::max(rx, ry), enzo::max(rz, tiny_v));
                dtc = cfl / mr;
              } else {
                Real pres = gm1_v * rho * eint;
                if (!(pres >= tiny_v))
                  pres = tiny_v;
                if (min_sup_v > Real(0.0)) {
                  const Real min_p = min_sup_v * gm1_v * rho * rho;
                  if (pres < min_p)
                    pres = min_p;
                }
                if (use_h2_gamma) {
                  Real num_dens = Real(0.0);
                  Real n_h2 = Real(0.0);
                  if (pd.fields.de >= 0 && pd.fields.hi >= 0 && pd.fields.hii >= 0 &&
                      pd.fields.hei >= 0 && pd.fields.heii >= 0 && pd.fields.heiii >= 0 &&
                      pd.fields.h2i >= 0 && pd.fields.h2ii >= 0) {
                    num_dens = bslab[static_cast<std::size_t>(pd.fields.hi) * fs + cell] +
                               bslab[static_cast<std::size_t>(pd.fields.hii) * fs + cell] +
                               bslab[static_cast<std::size_t>(pd.fields.de) * fs + cell] +
                               Real(0.25) *
                                   (bslab[static_cast<std::size_t>(pd.fields.hei) * fs + cell] +
                                    bslab[static_cast<std::size_t>(pd.fields.heii) * fs + cell] +
                                    bslab[static_cast<std::size_t>(pd.fields.heiii) * fs + cell]);
                    n_h2 = Real(0.5) *
                           (bslab[static_cast<std::size_t>(pd.fields.h2i) * fs + cell] +
                            bslab[static_cast<std::size_t>(pd.fields.h2ii) * fs + cell]);
                  }
                  const Real nd = (num_dens == Real(0.0)) ? tiny_v : num_dens;
                  const Real temp = enzo::max(temp_units_v * pres / (nd + n_h2), Real(1.0));
                  const Real gamma1 = enzo::eos::compute_h2_gamma_eff(temp, nd, n_h2, gamma_v);
                  pres *= (gamma1 - Real(1.0)) / gm1_v;
                }
                const Real cs = enzo::max(enzo::sqrt(gamma_v * pres / rho), tiny_v);
                Real dt_bar = huge_v;
                if (pd.rank == 1) {
                  dt_bar = dx * afloat / (cs + enzo::abs(vx - vgx));
                } else if (pd.rank == 2) {
                  dt_bar =
                      afloat / ((cs + enzo::abs(vx - vgx)) / dx + (cs + enzo::abs(vy - vgy)) / dy);
                } else {
                  dt_bar =
                      afloat / ((cs + enzo::abs(vx - vgx)) / dx + (cs + enzo::abs(vy - vgy)) / dy +
                                (cs + enzo::abs(vz - vgz)) / dz);
                }
                dtc = dt_bar * cfl;
              }
              if (dtc < local_dt)
                local_dt = dtc;
            }
            if (check_accel && pd.accel_slab != nullptr && pd.accel_stride > 0) {
              Real dta = enzo::sqrt(dx / (enzo::abs(pd.accel_slab[cell]) + tiny_v));
              if (pd.rank > 1) {
                const Real dty = enzo::sqrt(
                    dy /
                    (enzo::abs(pd.accel_slab[static_cast<std::size_t>(pd.accel_stride) + cell]) +
                     tiny_v));
                if (dty < dta)
                  dta = dty;
              }
              if (pd.rank > 2) {
                const Real dtz = enzo::sqrt(
                    dz / (enzo::abs(
                              pd.accel_slab[static_cast<std::size_t>(2) * pd.accel_stride + cell]) +
                          tiny_v));
                if (dtz < dta)
                  dta = dtz;
              }
              const Real dta_half = Real(0.5) * dta;
              if (dta_half < local_dt)
                local_dt = dta_half;
            }
            if (check_rpres && pd.num_fields > 0 && pd.baryon_slab != nullptr &&
                pd.field_stride > 0 && i >= pd.start[0] && i <= pd.end[0] && j >= pd.start[1] &&
                j <= pd.end[1] && k >= pd.start[2] && k <= pd.end[2]) {
              const std::size_t fs = static_cast<std::size_t>(pd.field_stride);
              Real dtr = enzo::sqrt(
                  dx /
                  (enzo::abs(pd.baryon_slab[static_cast<std::size_t>(rp0) * fs + cell]) + tiny_v));
              if (pd.rank > 1 && rp1 >= 0) {
                const Real dty = enzo::sqrt(
                    dy / (enzo::abs(pd.baryon_slab[static_cast<std::size_t>(rp1) * fs + cell]) +
                          tiny_v));
                if (dty < dtr)
                  dtr = dty;
              }
              if (pd.rank > 2 && rp2 >= 0) {
                const Real dtz = enzo::sqrt(
                    dz / (enzo::abs(pd.baryon_slab[static_cast<std::size_t>(rp2) * fs + cell]) +
                          tiny_v));
                if (dtz < dtr)
                  dtr = dtz;
              }
              const Real dtr_half = Real(0.5) * dtr;
              if (dtr_half < local_dt)
                local_dt = dtr_half;
            }
            return local_dt;
          });
    } else {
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
              const Real dtc = compute_cell_cfl_dt(pd.baryon_slab, pd.field_stride, cell, d0, d1, i,
                                                   j, k, e0, e1, e2, dx, dy, dz, afloat, vgx, vgy,
                                                   vgz, cfl, zc2, huge_v, pd.fields, ep);
              if (dtc < local_dt)
                local_dt = dtc;
            }
            if (check_accel && pd.accel_slab != nullptr && pd.accel_stride > 0) {
              Real dta =
                  enzo::sqrt(static_cast<Real>(dx) / (enzo::abs(pd.accel_slab[cell]) + tiny_v));
              if (pd.rank > 1) {
                const Real dty = enzo::sqrt(
                    static_cast<Real>(dy) /
                    (enzo::abs(pd.accel_slab[static_cast<std::size_t>(pd.accel_stride) + cell]) +
                     tiny_v));
                if (dty < dta)
                  dta = dty;
              }
              if (pd.rank > 2) {
                const Real dtz = enzo::sqrt(
                    static_cast<Real>(dz) /
                    (enzo::abs(
                         pd.accel_slab[static_cast<std::size_t>(2) * pd.accel_stride + cell]) +
                     tiny_v));
                if (dtz < dta)
                  dta = dtz;
              }
              const Real dta_half = Real(0.5) * dta;
              if (dta_half < local_dt)
                local_dt = dta_half;
            }
            if (check_rpres && pd.num_fields > 0 && pd.baryon_slab != nullptr &&
                pd.field_stride > 0 && i >= pd.start[0] && i <= pd.end[0] && j >= pd.start[1] &&
                j <= pd.end[1] && k >= pd.start[2] && k <= pd.end[2]) {
              const std::size_t fs = static_cast<std::size_t>(pd.field_stride);
              Real dtr = enzo::sqrt(
                  static_cast<Real>(dx) /
                  (enzo::abs(pd.baryon_slab[static_cast<std::size_t>(rp0) * fs + cell]) + tiny_v));
              if (pd.rank > 1 && rp1 >= 0) {
                const Real dty = enzo::sqrt(
                    static_cast<Real>(dy) /
                    (enzo::abs(pd.baryon_slab[static_cast<std::size_t>(rp1) * fs + cell]) +
                     tiny_v));
                if (dty < dtr)
                  dtr = dty;
              }
              if (pd.rank > 2 && rp2 >= 0) {
                const Real dtz = enzo::sqrt(
                    static_cast<Real>(dz) /
                    (enzo::abs(pd.baryon_slab[static_cast<std::size_t>(rp2) * fs + cell]) +
                     tiny_v));
                if (dtz < dtr)
                  dtr = dtz;
              }
              const Real dtr_half = Real(0.5) * dtr;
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

  /* Particles & scalar level constraints across local grids. */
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
