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
#include "EnzoDevicePool.h"
#include "EnzoEOSPrimitives.h"
#include "EnzoExec.h"
#include "EnzoGpuBatch.h"
#include "EnzoTarget.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"

#define USE_FORTRAN

/* function prototypes */

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);
extern "C" void FORTRAN_NAME(expand_terms)(Eint *rank, Eint *isize, Eint *idual, Real *coef,
                                           Eint *imethod, Real *gamma, Real *p, Real *d, Real *e,
                                           Real *ge, Real *u, Real *v, Real *w, Real *dold,
                                           Real *eold, Real *geold, Real *uold, Real *vold,
                                           Real *wold, Eint *icr, Real *ecr, Real *ecrold);
extern "C" void FORTRAN_NAME(expand_mhd_terms)(Eint *rank, Eint *isize, Eint *idual, Real *coef,
                                               Eint *imethod, Real *gamma, Real *p, Real *pdual,
                                               Real *d, Real *e, Real *ge, Real *u, Real *v,
                                               Real *w, Real *bx, Real *by, Real *bz, Real *dold,
                                               Real *eold, Real *geold, Real *uold, Real *vold,
                                               Real *wold, Real *bxold, Real *byold, Real *bzold);

Eint grid::ComovingExpansionTerms() {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  LCAPERF_START("ComovingExpansionTerms");
  this->DebugCheck("ComovingExpansionTerms");

  if (NumberOfBaryonFields > 0) {
    /* Compute adot/a at time = t-1/2dt (time-centered). */

    FLOAT a, dadt;
    if (CosmologyComputeExpansionFactor(0.5 * (Time + OldTime), &a, &dadt) == FAIL) {
      ENZO_FAIL("Error in CosmologyComputeExpansionFactor.");
    }
    Real Coefficient = dtFixed * dadt / a;

    /* Determine the size of the grids. */

    Eint dim, size = 1;
    for (dim = 0; dim < GridRank; dim++)
      size *= GridDimension[dim];

    /* Find the density, gas energy, velocities & total energy
       (where appropriate). */

    Eint DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num, B3Num, PhiNum, CRNum;
    if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                         B2Num, B3Num, PhiNum, CRNum) == FAIL) {
      ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
    }

    if (enzo::target::gpu_active() && EOSType == 0) {
      const bool has_old = (OldBaryonField[0] != NULL && OldBaryonSlab_ != NULL);
      this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      if (has_old) {
        this->RequireOnDevice(enzo::target::kOldBaryons, enzo::target::AccessMode::kReadOnly);
      }

      Eint DeNum = -1, HINum = -1, HIINum = -1, HeINum = -1, HeIINum = -1, HeIIINum = -1;
      Eint HMNum = -1, H2INum = -1, H2IINum = -1, DINum = -1, DIINum = -1, HDINum = -1;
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

      enzo::eos::EOSParams ep{};
      ep.rank = GridRank;
      ep.max_vel_index = (GridRank > 1) ? GridRank : 1;
      if (UseMHD || HydroMethod == MHD_RK || UseMHDCT) {
        ep.max_vel_index = 3;
      }
      ep.hydro_method = static_cast<Eint>(HydroMethod);
      ep.equation_of_state = EquationOfState;
      ep.eos_type = EOSType;
      ep.dual_energy = DualEnergyFormalism;
      ep.use_mhd = UseMHD;
      ep.use_mhd_ct = UseMHDCT;
      ep.pressure_free = PressureFree;
      ep.multi_species = MultiSpecies;
      ep.cr_model = CRModel;
      ep.include_crs = CRModel;
      ep.gamma = Gamma;
      ep.cr_gamma = CRgamma;
      ep.iso_cs = IsothermalSoundSpeed;
      ep.temp_units = TempUnits;
      ep.tiny_val = tiny_number;

      Real *d_b = this->GetDeviceBaryonSlab();
      const Real *d_ob = has_old ? this->GetDeviceOldBaryonSlab() : nullptr;
      const std::size_t fs = static_cast<std::size_t>(this->GetBaryonFieldStride());
      const std::size_t ofs =
          has_old ? static_cast<std::size_t>(this->GetOldBaryonFieldStride()) : 0;

      const Real coef = Coefficient;
      const Real efac = (Real(1.0) - coef) / (Real(1.0) + coef);
      const Real vfac = (Real(1.0) - Real(0.5) * coef) / (Real(1.0) + Real(0.5) * coef);
      const Real crfac = (Real(2.0) - coef) / (Real(2.0) + coef);
      const Real gterm = Real(3.0) - Real(2.0) / (Gamma - Real(1.0));
      const bool need_p = (HydroMethod == Zeus_Hydro && CRModel == 0) ||
                          (HydroMethod != Zeus_Hydro && enzo::abs(gterm) > Real(0.0));
      const Eint rank_l = GridRank;
      const Eint idual_l = DualEnergyFormalism;
      const Eint imethod_l = static_cast<Eint>(HydroMethod);
      const Eint icr_l = CRModel;

      enzo::exec::ExecPolicy pol{};
      pol.allow_gpu = true;
      enzo::exec::parallel_for_1d(size, pol, [=](Eint i_cell) noexcept {
        const std::size_t idx = static_cast<std::size_t>(i_cell);
        Real *d_arr = d_b + static_cast<std::size_t>(DensNum) * fs;
        Real *e_arr = d_b + static_cast<std::size_t>(TENum) * fs;
        Real *u_arr = d_b + static_cast<std::size_t>(Vel1Num) * fs;
        Real *v_arr = (rank_l > 1) ? (d_b + static_cast<std::size_t>(Vel2Num) * fs) : nullptr;
        Real *w_arr = (rank_l > 2) ? (d_b + static_cast<std::size_t>(Vel3Num) * fs) : nullptr;
        Real *ge_arr = (idual_l == 1) ? (d_b + static_cast<std::size_t>(GENum) * fs) : nullptr;
        Real *cr_arr = (icr_l > 0) ? (d_b + static_cast<std::size_t>(CRNum) * fs) : nullptr;

        const Real d_now = d_arr[idx];
        const Real d_old =
            (d_ob != nullptr) ? d_ob[static_cast<std::size_t>(DensNum) * ofs + idx] : d_now;
        Real p_mid = Real(0.0);
        if (need_p) {
          const Real c_new = (d_ob != nullptr) ? Real(0.5) : Real(1.0);
          const Real c_old = (d_ob != nullptr) ? Real(0.5) : Real(0.0);
          const Real rho_m = c_new * d_now + c_old * d_old;
          const Real te_m =
              c_new * e_arr[idx] + ((d_ob != nullptr)
                                        ? c_old * d_ob[static_cast<std::size_t>(TENum) * ofs + idx]
                                        : Real(0.0));
          const Real ge_m =
              (idual_l == 1)
                  ? (c_new * ge_arr[idx] +
                     ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(GENum) * ofs + idx]
                                        : Real(0.0)))
                  : Real(0.0);
          const Real vx_m =
              c_new * u_arr[idx] +
              ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(Vel1Num) * ofs + idx]
                                 : Real(0.0));
          const Real vy_m =
              (v_arr != nullptr)
                  ? (c_new * v_arr[idx] +
                     ((d_ob != nullptr)
                          ? c_old * d_ob[static_cast<std::size_t>(Vel2Num) * ofs + idx]
                          : Real(0.0)))
                  : Real(0.0);
          const Real vz_m =
              (w_arr != nullptr)
                  ? (c_new * w_arr[idx] +
                     ((d_ob != nullptr)
                          ? c_old * d_ob[static_cast<std::size_t>(Vel3Num) * ofs + idx]
                          : Real(0.0)))
                  : Real(0.0);
          const Real cr_m =
              (cr_arr != nullptr)
                  ? (c_new * cr_arr[idx] +
                     ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(CRNum) * ofs + idx]
                                        : Real(0.0)))
                  : Real(0.0);
          Real nd = Real(0.0);
          Real nh2 = Real(0.0);
          if (ep.multi_species > 1 && DeNum >= 0 && HINum >= 0 && HIINum >= 0 && HeINum >= 0 &&
              HeIINum >= 0 && HeIIINum >= 0 && H2INum >= 0 && H2IINum >= 0) {
            const Real hei =
                c_new * d_b[static_cast<std::size_t>(HeINum) * fs + idx] +
                ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(HeINum) * ofs + idx]
                                   : Real(0.0));
            const Real heii =
                c_new * d_b[static_cast<std::size_t>(HeIINum) * fs + idx] +
                ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(HeIINum) * ofs + idx]
                                   : Real(0.0));
            const Real heiii =
                c_new * d_b[static_cast<std::size_t>(HeIIINum) * fs + idx] +
                ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(HeIIINum) * ofs + idx]
                                   : Real(0.0));
            const Real hi =
                c_new * d_b[static_cast<std::size_t>(HINum) * fs + idx] +
                ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(HINum) * ofs + idx]
                                   : Real(0.0));
            const Real hii =
                c_new * d_b[static_cast<std::size_t>(HIINum) * fs + idx] +
                ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(HIINum) * ofs + idx]
                                   : Real(0.0));
            const Real de =
                c_new * d_b[static_cast<std::size_t>(DeNum) * fs + idx] +
                ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(DeNum) * ofs + idx]
                                   : Real(0.0));
            const Real h2i =
                c_new * d_b[static_cast<std::size_t>(H2INum) * fs + idx] +
                ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(H2INum) * ofs + idx]
                                   : Real(0.0));
            const Real h2ii =
                c_new * d_b[static_cast<std::size_t>(H2IINum) * fs + idx] +
                ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(H2IINum) * ofs + idx]
                                   : Real(0.0));
            nd = Real(0.25) * (hei + heii + heiii) + hi + hii + de;
            nh2 = Real(0.5) * (h2i + h2ii);
          }
          p_mid = enzo::eos::compute_cell_pressure(rho_m, te_m, ge_m, vx_m, vy_m, vz_m, Real(0.0),
                                                   Real(0.0), Real(0.0), cr_m, nd, nh2, ep);
        }

        if (idual_l == 1) {
          ge_arr[idx] *= efac;
        }
        if (icr_l > 0) {
          cr_arr[idx] *= crfac;
        }
        if (imethod_l == static_cast<Eint>(Zeus_Hydro)) {
          if (icr_l > 0) {
            e_arr[idx] *= efac;
          } else {
            const Real e_cur = e_arr[idx];
            e_arr[idx] =
                enzo::max(e_cur - coef * Real(6.0) * p_mid / (d_now + d_old), Real(0.5) * e_cur);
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
      });

      LCAPERF_STOP("ComovingExpansionTerms");
      return SUCCESS;
    }

    this->RequireOnHost(enzo::target::kBaryons | enzo::target::kOldBaryons,
                        enzo::target::AccessMode::kReadWrite);

    thread_local std::vector<Real> expand_pressure_buf;
    if (expand_pressure_buf.size() < static_cast<std::size_t>(size)) {
      expand_pressure_buf.resize(static_cast<std::size_t>(size));
    }
    Real *Pressure = expand_pressure_buf.data();

    /* If we can, compute the pressure at the mid-point. */

    FLOAT PressureTime = Time;
    if (OldBaryonField[0] != NULL)
      PressureTime = 0.5 * (Time + OldTime);

#ifdef USE_FORTRAN

    /* Compute the time-centered pressure for this grid. */

    this->ComputePressure(PressureTime, Pressure);

    /* Call fortran routine to do the real work. */
    /*
    if (HydroMethod == MHD_RK) 
      FORTRAN_NAME(expand_mhd_terms)(
				 &GridRank, &size, & DualEnergyFormalism, &Coefficient, 
				 (int*) &HydroMethod, &Gamma,
				 Pressure, PressureDual,
				 BaryonField[DensNum], BaryonField[TENum], 
				 BaryonField[GENum], BaryonField[Vel1Num], 
				 BaryonField[Vel2Num], BaryonField[Vel3Num],
				 BaryonField[B1Num], 
				 BaryonField[B2Num], BaryonField[B3Num],
				 OldBaryonField[DensNum], OldBaryonField[TENum], 
				 OldBaryonField[GENum], OldBaryonField[Vel1Num], 
				 OldBaryonField[Vel2Num], OldBaryonField[Vel3Num],
				 OldBaryonField[B1Num], 
				 OldBaryonField[B2Num], OldBaryonField[B3Num]);
    else 
    */
    FORTRAN_NAME(expand_terms)(
        &GridRank, &size, &DualEnergyFormalism, &Coefficient, (Eint *)&HydroMethod, &Gamma,
        Pressure, BaryonField[DensNum], BaryonField[TENum], BaryonField[GENum],
        BaryonField[Vel1Num], BaryonField[Vel2Num], BaryonField[Vel3Num], OldBaryonField[DensNum],
        OldBaryonField[TENum], OldBaryonField[GENum], OldBaryonField[Vel1Num],
        OldBaryonField[Vel2Num], OldBaryonField[Vel3Num], &CRModel, BaryonField[CRNum],
        OldBaryonField[CRNum]);

#else /* USE_FORTRAN */

    /* Compute the time-centered pressure for this grid. */

    this->ComputePressure(PressureTime, Pressure);

    for (i = 0; i < size; i++)

      /* Apply the expansion terms using time-centered quantities
       (BaryonFields are at t, OldBaryonFields at t-dt).  We apply
       the expansion term over the entire grid because we can and
       its faster. */

      if (CRModel) {
        double cr_coeff = (2.0 - Coefficient) / (2.0 + Coefficient);
        for (i = 0; i != size; ++i)
          BaryonField[CRNum][i] *= cr_coeff;
      }

    if (HydroMethod == Zeus_Hydro) {
      if (CRModel) {
        double gas_coeff = (1.0 - Coefficient) / (1.0 + Coefficient);
        for (i = 0; i < size; i++)
          BaryonField[TENum][i] *= gas_coeff;
      }  // end CR model if
      else {
        for (i = 0; i < size; i++) {
          BaryonField[TENum][i] -=
              enzo::min(Coefficient * 6.0 * Pressure[i] /
                            (BaryonField[DensNum][i] + OldBaryonField[DensNum][i]),
                        0.5 * BaryonField[TENum][i]);
        }  // end for
      }  // end CR if/else

    } else {
      for (i = 0; i < size; i++) {
        /* (A) Total energy (first add v^2 to sum in pressure field). */

#define ENERGY_METHOD3

#ifdef ENERGY_METHOD1
        Pressure[i] = 6.0 * Pressure[i] / (BaryonField[DensNum][i] + OldBaryonField[DensNum][i]);
        Pressure[i] += 0.25 * (BaryonField[Vel1Num][i] * BaryonField[Vel1Num][i] +
                               OldBaryonField[Vel1Num][i] * OldBaryonField[Vel1Num][i]);
        if (Vel2Num != 0)
          Pressure[i] += 0.25 * (BaryonField[Vel2Num][i] * BaryonField[Vel2Num][i] +
                                 OldBaryonField[Vel2Num][i] * OldBaryonField[Vel2Num][i]);
        if (Vel3Num != 0)
          Pressure[i] += 0.25 * (BaryonField[Vel3Num][i] * BaryonField[Vel3Num][i] +
                                 OldBaryonField[Vel3Num][i] * OldBaryonField[Vel3Num][i]);
        BaryonField[TENum][i] -= enzo::min(Coefficient * Pressure[i], 0.5 * BaryonField[TENum][i]);
#endif /* ENERGY_METHOD1 */

#ifdef ENERGY_METHOD2
        Pressure[i] = 3.0 * Pressure[i] / BaryonField[DensNum][i];
        Pressure[i] += BaryonField[Vel1Num][i] * BaryonField[Vel1Num][i];
        if (Vel2Num != 0)
          Pressure[i] += BaryonField[Vel2Num][i] * BaryonField[Vel2Num][i];
        if (Vel3Num != 0)
          Pressure[i] += BaryonField[Vel3Num][i] * BaryonField[Vel3Num][i];
        BaryonField[TENum][i] -= enzo::min(
            Coefficient * 3.0 * Pressure[i] / BaryonField[DensNum][i], 0.5 * BaryonField[GENum][i]);
#endif /* ENERGY_METHOD2 */

#ifdef ENERGY_METHOD3
        BaryonField[TENum][i] *= (1.0 - Coefficient) / (1.0 + Coefficient);
        // Extra term missing if gamma != 5/3
#endif /* ENERGY_METHOD3 */

      }  // end: loop over i

    }  // end: if (HydroMethod)

    /* If we're using the dual energy formalism, we must recompute the
       pressure from the gas energy (for consistency). */

    if (DualEnergyFormalism) {
      this->ComputePressure(PressureTime, Pressure);

      /* Replace pressure with the time-centered combination 3*p/d. */

      for (i = 0; i < size; i++) {

#ifdef ENERGY_METHOD1
        BaryonField[GENum][i] -=
            enzo::min(Coefficient * 6.0 * Pressure[i] /
                          (BaryonField[DensNum][i] + OldBaryonField[DensNum][i]),
                      0.5 * BaryonField[GENum][i]);
#endif /* ENERGY_METHOD1 */

#ifdef ENERGY_METHOD2
        BaryonField[GENum][i] -= enzo::min(
            Coefficient * 3.0 * Pressure[i] / BaryonField[DensNum][i], 0.5 * BaryonField[GENum][i]);
#endif /* ENERGY_METHOD2 */

#ifdef ENERGY_METHOD3
        BaryonField[GENum][i] *= (1.0 - Coefficient) / (1.0 + Coefficient);
        // Extra term missing if gamma != 5/3
#endif /* ENERGY_METHOD3 */
      }

    }  // end: if (DualEnergyFormalism)

    /* (B) velocity terms. */

#define VELOCITY_METHOD3

#ifdef VELOCITY_METHOD1

    /*    i) partial time-centering: */

    for (i = 0; i < size; i++) {
      BaryonField[Vel1Num][i] -=
          Coefficient * 0.5 * (BaryonField[Vel1Num][i] + OldBaryonField[Vel1Num][i]);
      if (Vel2Num != 0)
        BaryonField[Vel2Num][i] -=
            Coefficient * 0.5 * (BaryonField[Vel2Num][i] + OldBaryonField[Vel2Num][i]);
      if (Vel3Num != 0)
        BaryonField[Vel3Num][i] -=
            Coefficient * 0.5 * (BaryonField[Vel3Num][i] + OldBaryonField[Vel3Num][i]);
    }

#endif /* VELOCITY_METHOD1 */

#ifdef VELOCITY_METHOD2

    /*    ii) time-forward: */

    for (i = 0; i < size; i++) {
      BaryonField[Vel1Num][i] -= Coefficient * BaryonField[Vel1Num][i];
      if (Vel2Num != 0)
        BaryonField[Vel2Num][i] -= Coefficient * BaryonField[Vel2Num][i];
      if (Vel3Num != 0)
        BaryonField[Vel3Num][i] -= Coefficient * BaryonField[Vel3Num][i];
    }

#endif /* VELOCITY_METHOD2 */

#ifdef VELOCITY_METHOD3

    /*    iii) semi-implicit way: */

    for (i = 0; i < size; i++) {
      BaryonField[Vel1Num][i] *= (1.0 - 0.5 * Coefficient) / (1.0 + 0.5 * Coefficient);
      if (Vel2Num != 0)
        BaryonField[Vel2Num][i] *= (1.0 - 0.5 * Coefficient) / (1.0 + 0.5 * Coefficient);
      if (Vel3Num != 0)
        BaryonField[Vel3Num][i] *= (1.0 - 0.5 * Coefficient) / (1.0 + 0.5 * Coefficient);
    }

#endif /* VELOCITY_METHOD3 */

    //     if (HydroMethod == MHD_RK) {  THIS PART IS NOW DONE IN GRID_MHDSourceTerms

    //       /*************** NOT TESTED ******************************/
    //     /*    iii) semi-implicit way: */

    //       float Bcoeff = 0.25*Coefficient;
    //       for (i = 0; i < size; i++) {
    // 	BaryonField[B1Num][i] *= (1.0 - Bcoeff)/(1.0 + Bcoeff);
    // 	if (B2Num != 0)
    // 	  BaryonField[B2Num][i] *= (1.0 - Bcoeff)/(1.0 + Bcoeff);
    // 	if (B3Num != 0)
    // 	  BaryonField[B3Num][i] *= (1.0 - Bcoeff)/(1.0 + Bcoeff);
    //       }
    //     }

    //     // ADD PHI field expansion terms here!

#endif /* USE_FORTRAN */

    /* Pressure uses reusable thread_local buffer. */
  }

  LCAPERF_STOP("ComovingExpansionTerms");
  return SUCCESS;
}

bool EnzoGpuBatch::ComovingExpansionTermsLevelDevice(HierarchyEntry *Grids[], Eint NumberOfGrids) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (!ComovingCoordinates || !enzo::target::gpu_active() || EOSType != 0 || NumberOfGrids <= 0) {
    return false;
  }

  struct ComovingGridDesc {
    Real *d_b;
    const Real *d_ob;
    std::size_t cell_offset;
    std::size_t fs;
    std::size_t ofs;
    Real coef;
    Real efac;
    Real vfac;
    Real crfac;
    Eint rank;
    Eint dens, te, ge, v1, v2, v3, cr;
    Eint de, hi, hii, hei, heii, heiii, h2i, h2ii;
  };

  std::vector<ComovingGridDesc> h_descs;
  std::vector<std::size_t> h_offs;
  h_descs.reserve(static_cast<std::size_t>(NumberOfGrids));
  h_offs.reserve(static_cast<std::size_t>(NumberOfGrids) + 1);
  h_offs.push_back(0);

  std::size_t total_cells = 0;
  Real temp_units = Real(1.0);
  bool have_units = false;
  FLOAT last_tmid = FLOAT(-1.0);
  FLOAT last_a = FLOAT(1.0);
  FLOAT last_dadt = FLOAT(0.0);
  Eint max_rank = 1;

  for (Eint g1 = 0; g1 < NumberOfGrids; ++g1) {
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
    for (Eint d = 0; d < g->GridRank; ++d) {
      sz *= static_cast<std::size_t>(g->GridDimension[d]);
    }
    if (sz == 0) {
      continue;
    }
    if (g->GridRank > max_rank) {
      max_rank = g->GridRank;
    }

    Eint DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num, B3Num, PhiNum, CRNum;
    if (g->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                      B2Num, B3Num, PhiNum, CRNum) == FAIL) {
      ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
    }

    Eint DeNum = -1, HINum = -1, HIINum = -1, HeINum = -1, HeIINum = -1, HeIIINum = -1;
    Eint HMNum = -1, H2INum = -1, H2IINum = -1, DINum = -1, DIINum = -1, HDINum = -1;
    if (MultiSpecies > 1) {
      if (g->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                   H2IINum, DINum, DIINum, HDINum) == FAIL) {
        ENZO_FAIL("Error in IdentifySpeciesFields.");
      }
    }

    const bool has_old = (g->OldBaryonField[0] != NULL && g->OldBaryonSlab_ != NULL);
    g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    if (has_old) {
      g->RequireOnDevice(enzo::target::kOldBaryons, enzo::target::AccessMode::kReadOnly);
    }

    ComovingGridDesc gd{};
    gd.d_b = g->GetDeviceBaryonSlab();
    gd.d_ob = has_old ? g->GetDeviceOldBaryonSlab() : nullptr;
    gd.cell_offset = total_cells;
    gd.fs = static_cast<std::size_t>(g->GetBaryonFieldStride());
    gd.ofs = has_old ? static_cast<std::size_t>(g->GetOldBaryonFieldStride()) : 0;
    gd.coef = coef;
    gd.efac = (Real(1.0) - coef) / (Real(1.0) + coef);
    gd.vfac = (Real(1.0) - Real(0.5) * coef) / (Real(1.0) + Real(0.5) * coef);
    gd.crfac = (Real(2.0) - coef) / (Real(2.0) + coef);
    gd.rank = g->GridRank;
    gd.dens = DensNum;
    gd.te = TENum;
    gd.ge = GENum;
    gd.v1 = Vel1Num;
    gd.v2 = Vel2Num;
    gd.v3 = Vel3Num;
    gd.cr = CRNum;
    gd.de = DeNum;
    gd.hi = HINum;
    gd.hii = HIINum;
    gd.hei = HeINum;
    gd.heii = HeIINum;
    gd.heiii = HeIIINum;
    gd.h2i = H2INum;
    gd.h2ii = H2IINum;
    h_descs.push_back(gd);
    total_cells += sz;
    h_offs.push_back(total_cells);
  }

  const std::size_t ng = h_descs.size();
  if (ng == 0 || total_cells == 0) {
    return true;
  }

  enzo::eos::EOSParams ep{};
  ep.rank = max_rank;
  ep.max_vel_index = (max_rank > 1) ? max_rank : 1;
  if (UseMHD || HydroMethod == MHD_RK || UseMHDCT) {
    ep.max_vel_index = 3;
  }
  ep.hydro_method = static_cast<Eint>(HydroMethod);
  ep.equation_of_state = EquationOfState;
  ep.eos_type = EOSType;
  ep.dual_energy = DualEnergyFormalism;
  ep.use_mhd = UseMHD;
  ep.use_mhd_ct = UseMHDCT;
  ep.pressure_free = PressureFree;
  ep.multi_species = MultiSpecies;
  ep.cr_model = CRModel;
  ep.include_crs = CRModel;
  ep.gamma = Gamma;
  ep.cr_gamma = CRgamma;
  ep.iso_cs = IsothermalSoundSpeed;
  ep.temp_units = temp_units;
  ep.tiny_val = tiny_number;

  const Real gterm = Real(3.0) - Real(2.0) / (Gamma - Real(1.0));
  const bool need_p = (HydroMethod == Zeus_Hydro && CRModel == 0) ||
                      (HydroMethod != Zeus_Hydro && enzo::abs(gterm) > Real(0.0));
  const Eint idual_l = DualEnergyFormalism;
  const Eint imethod_l = static_cast<Eint>(HydroMethod);
  const Eint icr_l = CRModel;

  const std::size_t descs_bytes = ng * sizeof(ComovingGridDesc);
  const std::size_t offs_off = (descs_bytes + 15u) & ~std::size_t(15u);
  const std::size_t offs_bytes = (ng + 1) * sizeof(std::size_t);
  const std::size_t pack_bytes = offs_off + offs_bytes;
  enzo::device_pool::ScopedStagingBuffer stage(pack_bytes);
  std::memcpy(stage.host(), h_descs.data(), descs_bytes);
  std::memcpy(stage.host() + offs_off, h_offs.data(), offs_bytes);
  stage.upload(pack_bytes, 0, enzo::target::FieldGroupIndex::kCount);

  const auto *d_descs = reinterpret_cast<const ComovingGridDesc *>(stage.device());
  const auto *d_offs = reinterpret_cast<const std::size_t *>(stage.device() + offs_off);
  const int dev = enzo::target::target_device();

#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_descs, d_offs) device(dev) \
    firstprivate(ng, total_cells, ep, gterm, need_p, idual_l, imethod_l, icr_l)
  for (std::size_t w = 0; w < total_cells; ++w) {
    std::size_t lo = 0;
    std::size_t hi = ng;
    while (lo + 1 < hi) {
      const std::size_t mid = lo + ((hi - lo) >> 1);
      if (d_offs[mid] <= w) {
        lo = mid;
      } else {
        hi = mid;
      }
    }
    const ComovingGridDesc &gd = d_descs[lo];
    const std::size_t idx = w - gd.cell_offset;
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
    Real p_mid = Real(0.0);
    if (need_p) {
      const Real c_new = (d_ob != nullptr) ? Real(0.5) : Real(1.0);
      const Real c_old = (d_ob != nullptr) ? Real(0.5) : Real(0.0);
      const Real rho_m = c_new * d_now + c_old * d_old;
      const Real te_m =
          c_new * e_arr[idx] +
          ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(gd.te) * ofs + idx]
                             : Real(0.0));
      const Real ge_m =
          (idual_l == 1)
              ? (c_new * ge_arr[idx] +
                 ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(gd.ge) * ofs + idx]
                                    : Real(0.0)))
              : Real(0.0);
      const Real vx_m =
          c_new * u_arr[idx] +
          ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(gd.v1) * ofs + idx]
                             : Real(0.0));
      const Real vy_m =
          (v_arr != nullptr)
              ? (c_new * v_arr[idx] +
                 ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(gd.v2) * ofs + idx]
                                    : Real(0.0)))
              : Real(0.0);
      const Real vz_m =
          (w_arr != nullptr)
              ? (c_new * w_arr[idx] +
                 ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(gd.v3) * ofs + idx]
                                    : Real(0.0)))
              : Real(0.0);
      const Real cr_m =
          (cr_arr != nullptr)
              ? (c_new * cr_arr[idx] +
                 ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(gd.cr) * ofs + idx]
                                    : Real(0.0)))
              : Real(0.0);
      Real nd = Real(0.0);
      Real nh2 = Real(0.0);
      if (ep.multi_species > 1 && gd.de >= 0 && gd.hi >= 0 && gd.hii >= 0 && gd.hei >= 0 &&
          gd.heii >= 0 && gd.heiii >= 0 && gd.h2i >= 0 && gd.h2ii >= 0) {
        const Real hei =
            c_new * d_b[static_cast<std::size_t>(gd.hei) * fs + idx] +
            ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(gd.hei) * ofs + idx]
                               : Real(0.0));
        const Real heii =
            c_new * d_b[static_cast<std::size_t>(gd.heii) * fs + idx] +
            ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(gd.heii) * ofs + idx]
                               : Real(0.0));
        const Real heiii =
            c_new * d_b[static_cast<std::size_t>(gd.heiii) * fs + idx] +
            ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(gd.heiii) * ofs + idx]
                               : Real(0.0));
        const Real hi =
            c_new * d_b[static_cast<std::size_t>(gd.hi) * fs + idx] +
            ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(gd.hi) * ofs + idx]
                               : Real(0.0));
        const Real hii =
            c_new * d_b[static_cast<std::size_t>(gd.hii) * fs + idx] +
            ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(gd.hii) * ofs + idx]
                               : Real(0.0));
        const Real de =
            c_new * d_b[static_cast<std::size_t>(gd.de) * fs + idx] +
            ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(gd.de) * ofs + idx]
                               : Real(0.0));
        const Real h2i =
            c_new * d_b[static_cast<std::size_t>(gd.h2i) * fs + idx] +
            ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(gd.h2i) * ofs + idx]
                               : Real(0.0));
        const Real h2ii =
            c_new * d_b[static_cast<std::size_t>(gd.h2ii) * fs + idx] +
            ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(gd.h2ii) * ofs + idx]
                               : Real(0.0));
        nd = Real(0.25) * (hei + heii + heiii) + hi + hii + de;
        nh2 = Real(0.5) * (h2i + h2ii);
      }
      enzo::eos::EOSParams ep_g = ep;
      ep_g.rank = gd.rank;
      if (ep_g.use_mhd == 0 && ep_g.hydro_method != static_cast<Eint>(MHD_RK) &&
          ep_g.use_mhd_ct == 0) {
        ep_g.max_vel_index = (gd.rank > 1) ? gd.rank : 1;
      }
      p_mid = enzo::eos::compute_cell_pressure(rho_m, te_m, ge_m, vx_m, vy_m, vz_m, Real(0.0),
                                               Real(0.0), Real(0.0), cr_m, nd, nh2, ep_g);
    }

    if (idual_l == 1) {
      ge_arr[idx] *= gd.efac;
    }
    if (icr_l > 0) {
      cr_arr[idx] *= gd.crfac;
    }
    if (imethod_l == static_cast<Eint>(Zeus_Hydro)) {
      if (icr_l > 0) {
        e_arr[idx] *= gd.efac;
      } else {
        const Real e_cur = e_arr[idx];
        e_arr[idx] =
            enzo::max(e_cur - gd.coef * Real(6.0) * p_mid / (d_now + d_old), Real(0.5) * e_cur);
      }
    } else {
      Real e_cur = e_arr[idx] * gd.efac;
      if (need_p) {
        e_cur = enzo::max(e_cur - gd.coef * gterm * p_mid / d_now, Real(0.5) * e_cur);
      }
      e_arr[idx] = e_cur;
    }
    u_arr[idx] *= gd.vfac;
    if (v_arr != nullptr) {
      v_arr[idx] *= gd.vfac;
    }
    if (w_arr != nullptr) {
      w_arr[idx] *= gd.vfac;
    }
  }
  return true;
#else
  (void)Grids;
  (void)NumberOfGrids;
  return false;
#endif
}
