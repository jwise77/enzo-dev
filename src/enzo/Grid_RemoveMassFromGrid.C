/***********************************************************************
/
/  GRID CLASS 
/  Remove Mass from grid based on accretion rate calculated. 
/
/  written by: John Regan
/  date:       July 2016
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/
************************************************************************/

#include "preincludes.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "fortran.def"
#include "Grid.h"
#include "EnzoEOS.h"
#include "EnzoSubgridKernels.h"
#include "ActiveParticle.h"
#include "phys_constants.h"
#include "ActiveParticle_SmartStar.h"
#define TINY_NUMBER 1e-20
#define SMALL_NUMBER 1e-6
#define ACCRETION_LIMIT 0.5
#define N 8
#define ANGULAR_MOMENTUM_ACCRETION 0
#define DEBUG_AP 0
// Purpose: Removes gas mass from active cells inside AccretionRadius of a
// SmartStar ActiveParticleType using a normalized Gaussian weight, updates
// hydro/species/colour fields at fixed B, and computes the particle's
// momentum-conserving velocity kick DeltaV.
//
// Governing Equations & Units:
//   Inputs AccretionRadius, KernelRadius, and KernelNormalization use code
//   length/normalization units; AccretionRate and MaxAccretionRate are in
//   code mass / code time. Output *AccretedMass is accumulated in code
//   density units (maccreted / CellVolume) to match Enzo particle mass
//   storage; DeltaV[0..2] uses code velocity units.
//   Weight W = m_cell * exp(-r^2 / KernelRadius^2) * KernelNormalization.
//   Cell removal dm = dtFixed * AccretionRate * W is capped at
//   ACCRETION_LIMIT * m_cell (0.5) and floored so remaining density stays
//   >= DensityFloorFac * DensityFloor (1e-10 * DensityFloor). Specific
//   internal energy (eintnew / mnew) and species/colour mass fractions are
//   preserved while TotalEnergy (and GasEnergy under DualEnergyFormalism)
//   are reconstructed at fixed B. SmEint is currently zero, so apply_floor
//   only guards non-positive values; RK Hydro/MHD fail with ENZO_FAIL.
//
// Algorithm Steps:
//   Step 1: Fetch units, species/colour/hydro field indices, and particle
//           state; zero DeltaV and return early if KernelRadius <= 0.
//   Step 2: Scan active cells inside AccretionRadius, evaluate Gaussian
//           weights, and extract pre-accretion specific internal energy.
//   Step 3: Cap/floor maccreted, scale density, species, and colour fields
//           by mnew / mcell, reconstruct energy at fixed B, accumulate
//           mass-weighted velocity, and stop if MaxAccretionRate is hit.
//   Step 4: Compute mass-weighted gas velocity and momentum-conserving
//           DeltaV (plus optional DEBUG_AP conservation diagnostics).
//
// Residency & Invariants: Host-only (RequireOnHost kBaryons read-write).
// No MPI collectives; caller aggregates *AccretedMass and DeltaV across
// grids and ranks.
int grid::RemoveMassFromGrid(ActiveParticleType *ThisParticle, FLOAT AccretionRadius,
                             Real AccretionRate, Real *AccretedMass, Real *DeltaV,
                             FLOAT KernelRadius, FLOAT KernelNormalization, Real MaxAccretionRate) {
  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  int index = 0, numcells = 0;
  double rhocell = 0.0, mcell = 0.0;
  FLOAT radius2 = 0.0;
  Real DensityFloorFac = 1e-10, Weight = 0.0, SmallEFac = 10., SmEint = 0, vgas[3], eint, eintnew;
  double maccreted = 0, mnew = 0.0, cumulative_accreted_mass = 0.0;

  Real AveragedVelocity[3] = {0.0, 0.0, 0.0};
  double totalmass_before = 0.0;
  int offset[] = {1, GridDimension[0], GridDimension[0] * GridDimension[1]};
  // Step 1: Load units, species/colour/hydro indices, and particle state.
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  double MassUnits = 1, CellVolume = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }

  enzo::subgrid::SpeciesIndices sp;
  if (MultiSpecies) {
    if (this->IdentifySpeciesFields(sp.de, sp.hi, sp.hii, sp.hei, sp.heii, sp.heiii, sp.hm, sp.h2i,
                                    sp.h2ii, sp.di, sp.dii, sp.hdi) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.");
    }
  }
  int SNColourNum = -1, Metal2Num = -1, MBHColourNum = -1, Galaxy1ColourNum = -1,
      Galaxy2ColourNum = -1, MetalIaNum = -1, MetalIINum = -1;
  if (this->IdentifyColourFields(SNColourNum, Metal2Num, MetalIaNum, MetalIINum, MBHColourNum,
                                 Galaxy1ColourNum, Galaxy2ColourNum) == FAIL) {
    ENZO_FAIL("Error in grid->IdentifyColourFields.\n");
  }
  constexpr int kNumColour = 7;
  const int colour_fields[kNumColour] = {SNColourNum,     Metal2Num,    MetalIaNum,
                                         MetalIINum,      MBHColourNum, Galaxy1ColourNum,
                                         Galaxy2ColourNum};
  MassUnits = DensityUnits * enzo::pow(LengthUnits, 3);
  /* Calculate cell volume */
  for (int dim = 0; dim < GridRank; dim++) {
    CellVolume *= (double)CellWidth[dim][0];
  }
  FLOAT xparticle[3] = {ThisParticle->ReturnPosition()[0], ThisParticle->ReturnPosition()[1],
                        ThisParticle->ReturnPosition()[2]};
  Real vparticle[3] = {ThisParticle->ReturnVelocity()[0], ThisParticle->ReturnVelocity()[1],
                       ThisParticle->ReturnVelocity()[2]};
  double mparticle = ThisParticle->ReturnMass() * CellVolume;

  // Convert particle density-unit mass into code mass and identify EOS flags.
  int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
  int B1Num = 0, B2Num = 0, B3Num = 0;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }
  const bool is_mhd = enzo::eos::is_mhd_active();
  const bool is_zeus = enzo::eos::is_zeus_hydro();
  const bool use_dual = (DualEnergyFormalism != 0);
  const bool is_cell_centered = (HydroMethod == PPM_DirectEuler) || (HydroMethod == MHD_Li);
  DeltaV[0] = 0.0;
  DeltaV[1] = 0.0;
  DeltaV[2] = 0.0;
#if DEBUG_AP
  SSAngularMomentumBefore[0] =
      (mparticle) * (xparticle[1] * vparticle[2] - xparticle[2] * vparticle[1]);
  SSAngularMomentumBefore[1] =
      (mparticle) * (xparticle[2] * vparticle[0] - xparticle[0] * vparticle[2]);
  SSAngularMomentumBefore[2] =
      (mparticle) * (xparticle[0] * vparticle[1] - xparticle[1] * vparticle[0]);
  SSLinearMomentumBefore[0] = mparticle * vparticle[0];
  SSLinearMomentumBefore[1] = mparticle * vparticle[1];
  SSLinearMomentumBefore[2] = mparticle * vparticle[2];
#endif
  if (KernelRadius <= 0.0) {
    return SUCCESS;
  }
  // Step 2: Sweep active cells and apply the Gaussian accretion kernel.
  bool reached_max_accretion = false;
  for (int k = GridStartIndex[2]; k <= GridEndIndex[2] && !reached_max_accretion; k++) {
    for (int j = GridStartIndex[1]; j <= GridEndIndex[1] && !reached_max_accretion; j++) {
      index = GRIDINDEX_NOGHOST(GridStartIndex[0], j, k);
      for (int i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
        rhocell = BaryonField[DensNum][index];
        mcell = rhocell * CellVolume;
        if (mcell < TINY_NUMBER || rhocell <= DensityFloorFac * DensityFloor) {
          continue;
        }
        radius2 = enzo::pow((CellLeftEdge[0][i] + 0.5 * CellWidth[0][i]) - xparticle[0], 2) +
                  enzo::pow((CellLeftEdge[1][j] + 0.5 * CellWidth[1][j]) - xparticle[1], 2) +
                  enzo::pow((CellLeftEdge[2][k] + 0.5 * CellWidth[2][k]) - xparticle[2], 2);
        FLOAT radius = sqrt(radius2);
        if (!enzo::subgrid::ExtractCellCenteredGasVelocity(HydroMethod, BaryonField, Vel1Num,
                                                           Vel2Num, Vel3Num, index, offset, vgas))
          ENZO_FAIL("AccretingParticle does not support RK Hydro or RK MHD");
        Weight = static_cast<Real>(mcell * std::exp(-radius2 / (KernelRadius * KernelRadius)) *
                                   KernelNormalization);

        if ((AccretionRadius) < radius || Weight < SMALL_NUMBER) {
          // outside the accretion radius
          ;
        } else {  //Inside accretion radius

          const Real bx = is_mhd ? BaryonField[B1Num][index] : Real(0);
          const Real by = is_mhd ? BaryonField[B2Num][index] : Real(0);
          const Real bz = is_mhd ? BaryonField[B3Num][index] : Real(0);

          // TE and GE are stored per unit mass
          if (is_cell_centered || is_zeus) {
            const Real ge_field = use_dual ? BaryonField[GENum][index] : Real(0);
            const Real ge_spec_old = enzo::eos::extract_internal_energy(
                BaryonField[TENum][index], ge_field, static_cast<Real>(rhocell), vgas[0], vgas[1],
                vgas[2], bx, by, bz, use_dual, is_mhd, is_zeus);
            eint = static_cast<Real>(mcell) * ge_spec_old;
          } else
            ENZO_FAIL("AccretingParticle does not support RK Hydro or RK MHD");
#if ANGULAR_MOMENTUM_ACCRETION
          /* 
	   * Calculate the specific angular momentum of each point particle 
	   * in each cell. 
	   */
          int numpoints = 0;

          FLOAT CLEdge[3] = {CellLeftEdge[0][i], CellLeftEdge[1][j], CellLeftEdge[2][k]};
          if (radius < CellWidth[0][0]) { /* Host cell */
            numpoints = (Real)(N * N * N);
          } else {
            if (!this->CalculateSpecificQuantities(xparticle, CLEdge, vgas, mparticle, vparticle,
                                                   &numpoints)) {
              ENZO_FAIL("Failed to calculate specific energy/momentum\n");
            }
          }
          if (numpoints == 0)
            continue;
          Real reduceaccby = (Real)numpoints / (Real)(N * N * N);
#endif

          // Step 3: Compute capped/floored mass removal for this cell.
          maccreted = this->dtFixed * AccretionRate * Weight;
#if ANGULAR_MOMENTUM_ACCRETION
          if (reduceaccby != 1.0) {
            //printf("%s: !!!!!!!Reduce accreted mass by %e\n", __FUNCTION__, reduceaccby);
            maccreted *= reduceaccby;
          }
#endif
#if DEBUG_AP
          //maccreted = 0.1*mcell;
          //printf("Index %" ISYM ": mcell: %g\t maccreted: %g\t  maccreted/mcell = %g\n", index,
          // 		 mcell, maccreted, maccreted/mcell);
#endif

          if (maccreted > ACCRETION_LIMIT * mcell) {
            //#if DEBUG_AP
            // printf("Index %" ISYM ": accretion rate capped - old maccreted = %g new maccreted = %g\n",
            //	   index, maccreted, ACCRETION_LIMIT*mcell);
            //#endif
            maccreted = ACCRETION_LIMIT * mcell;
          }
          // Keep cell mass well above density floor
          if ((mcell - maccreted) / CellVolume > DensityFloorFac * DensityFloor) {
            mnew = mcell - maccreted;
          } else {
            mnew = DensityFloorFac * DensityFloor * CellVolume;

            maccreted = mcell - mnew;
#if DEBUG_AP
            enzo::print(
                "Keeping cell mass above density floor: mnew = {:e} mcell = {:e} maccreted = "
                "{:e}\n",
                mnew, mcell, maccreted);
#endif
          }

          mnew = mcell - maccreted;
          maccreted = mcell - mnew;
          const double density_change = mnew / mcell;

          // Calculate angular momentum of cell before
          //L = r x p

          numcells++;
          // Compute new total internal energy. By construction,
          // this keeps the specific internal energy constant after
          // accretion
          eintnew = eint * (1.0 - maccreted / mcell);

          // Update the densities
          BaryonField[DensNum][index] -= maccreted / CellVolume;

          // Keep species and colour fractions unchanged under mass removal
          if (MultiSpecies) {
            enzo::subgrid::ScaleMultiSpeciesAtCell(BaryonField, index, MultiSpecies, sp,
                                                   density_change);
          }
          for (int colour = 0; colour < kNumColour; colour++) {
            if (colour_fields[colour] >= 0) {
              BaryonField[colour_fields[colour]][index] =
                  static_cast<Real>(BaryonField[colour_fields[colour]][index] * density_change);
            }
          }

          // Check if mass is too small, correct if necessary before energy reconstruction
          if (BaryonField[DensNum][index] < DensityFloorFac * DensityFloor) {
            BaryonField[DensNum][index] = DensityFloorFac * DensityFloor;
            BaryonField[Vel1Num][index] = vgas[0];
            BaryonField[Vel2Num][index] = vgas[1];
            BaryonField[Vel3Num][index] = vgas[2];
          }

          // Reconstruct thermal and total energy at fixed B, co-updating GENum & TENum under floor
          const Real rho_new = BaryonField[DensNum][index];
          if (is_cell_centered) {
            const Real ge_spec =
                enzo::eos::apply_floor(static_cast<Real>(eintnew / mnew), SmallEFac * SmEint);
            Real *ge_ptr = use_dual ? &BaryonField[GENum][index] : nullptr;
            enzo::eos::update_mass_and_thermal_at_fixed_B(
                rho_new, BaryonField[Vel1Num][index], BaryonField[Vel2Num][index],
                BaryonField[Vel3Num][index], bx, by, bz, ge_spec, BaryonField[TENum][index], ge_ptr,
                use_dual, is_mhd, false);
          } else if (is_zeus) {
            // Total energy is gas energy for Zeus.
            BaryonField[TENum][index] =
                enzo::eos::apply_floor(BaryonField[TENum][index], SmallEFac * SmEint);
          } else
            ENZO_FAIL("AccretingParticle does not support RK Hydro or RK MHD");

          // Everything is OK we can update the particle
          // Mass first
          // This is actually a density since particle masses are stored
          // in density units.
          *AccretedMass += maccreted / CellVolume;
          cumulative_accreted_mass += maccreted;

          AveragedVelocity[0] += mcell * vgas[0];
          AveragedVelocity[1] += mcell * vgas[1];
          AveragedVelocity[2] += mcell * vgas[2];
          totalmass_before += mcell;
#if DEBUG_AP

          GasAngularMomentumBefore[0] += mcell * (ypos * vgas[2] - zpos * vgas[1]);
          GasAngularMomentumBefore[1] += mcell * (zpos * vgas[0] - xpos * vgas[2]);
          GasAngularMomentumBefore[2] += mcell * (xpos * vgas[1] - ypos * vgas[0]);
          GasAngularMomentumAfter[0] += mnew * (ypos * vgas[2] - zpos * vgas[1]);
          GasAngularMomentumAfter[1] += mnew * (zpos * vgas[0] - xpos * vgas[2]);
          GasAngularMomentumAfter[2] += mnew * (xpos * vgas[1] - ypos * vgas[0]);
#endif
          if (*AccretedMass * CellVolume > MaxAccretionRate * this->dtFixed) {
            enzo::print("{}: We have removed the maximum allowed mass from the grid", __FUNCTION__);
            enzo::print("{}: Accreted Mass = {:e} Msolar\t Max Allowed = {:e}\n", __FUNCTION__,
                        *AccretedMass * CellVolume * MassUnits / SolarMass,
                        MaxAccretionRate * this->dtFixed * MassUnits / SolarMass);
            reached_max_accretion = true;
            break;
          }
        }
      }
    }
  }

  if (numcells == 0) {  //Nothing to do
    DeltaV[0] = 0.0, DeltaV[1] = 0.0;
    DeltaV[2] = 0.0;
    *AccretedMass = 0.0;
    return SUCCESS;
  }
  // Step 4: Compute mass-weighted average gas velocity inside the sphere.
  for (int i = 0; i < 3; i++)
    AveragedVelocity[i] /= totalmass_before;

#if DEBUG_AP
  GasLinearMomentumBefore[0] = totalmass_before * AveragedVelocity[0];
  GasLinearMomentumBefore[1] = totalmass_before * AveragedVelocity[1];
  GasLinearMomentumBefore[2] = totalmass_before * AveragedVelocity[2];
  GasLinearMomentumAfter[0] = totalmass_after * AveragedVelocity[0];
  GasLinearMomentumAfter[1] = totalmass_after * AveragedVelocity[1];
  GasLinearMomentumAfter[2] = totalmass_after * AveragedVelocity[2];

  //GasAngularMomentumBefore[0] += totalmass_before*(ypos*AveragedVelocity[2] -
  //						   zpos*AveragedVelocity[1]);
  //GasAngularMomentumBefore[1] += totalmass_before*(zpos*AveragedVelocity[0] -
  //						   xpos*AveragedVelocity[2]);
  //GasAngularMomentumBefore[2] += totalmass_before*(xpos*AveragedVelocity[1] -
  //						   ypos*AveragedVelocity[0]);
  //GasAngularMomentumAfter[0]  += totalmass_after*(ypos*AveragedVelocity[2]  -
  //						  zpos*AveragedVelocity[1]);
  //GasAngularMomentumAfter[1]  += totalmass_after*(zpos*AveragedVelocity[0]
  //						  - xpos*AveragedVelocity[2]);
  //GasAngularMomentumAfter[2]  += totalmass_after*(xpos*AveragedVelocity[1]
  //						  - ypos*AveragedVelocity[0]);

  double DeltaGasAngularMomentum[3] = {
      fabs(GasAngularMomentumAfter[0] - GasAngularMomentumBefore[0]),
      fabs(GasAngularMomentumAfter[1] - GasAngularMomentumBefore[1]),
      fabs(GasAngularMomentumAfter[2] - GasAngularMomentumBefore[2])};
  double DeltaGasLinearMomentum[3] = {fabs(GasLinearMomentumAfter[0] - GasLinearMomentumBefore[0]),
                                      fabs(GasLinearMomentumAfter[1] - GasLinearMomentumBefore[1]),
                                      fabs(GasLinearMomentumAfter[2] - GasLinearMomentumBefore[2])};
#endif

  // Update particle velocity kick by linear momentum conservation.
  Real NewVelocity[3] = {0.0, 0.0, 0.0};

  NewVelocity[0] = (mparticle * vparticle[0] + cumulative_accreted_mass * AveragedVelocity[0]) /
                   (mparticle + cumulative_accreted_mass);
  NewVelocity[1] = (mparticle * vparticle[1] + cumulative_accreted_mass * AveragedVelocity[1]) /
                   (mparticle + cumulative_accreted_mass);
  NewVelocity[2] = (mparticle * vparticle[2] + cumulative_accreted_mass * AveragedVelocity[2]) /
                   (mparticle + cumulative_accreted_mass);
  for (int i = 0; i < 3; i++)
    DeltaV[i] = NewVelocity[i] - vparticle[i];

#if DEBUG_AP
  enzo::print(
      "cumulative_maaccreted = {:e}\t totalmass_before - totalmass_after = {:e}\t Delta = {:e}\n",
      cumulative_accreted_mass, totalmass_before - totalmass_after,
      fabs(cumulative_accreted_mass - (totalmass_before - totalmass_after)));
  enzo::print("{}: Old Vel = {:e} {:e} {:e}\n", __FUNCTION__, vparticle[0], vparticle[1],
              vparticle[2]);
  enzo::print("{}: DeltaV = {:e} {:e} {:e}\n", __FUNCTION__, DeltaV[0], DeltaV[1], DeltaV[2]);
  enzo::print("{}: New Vel = {:e} {:e} {:e}\n", __FUNCTION__, NewVelocity[0], NewVelocity[1],
              NewVelocity[2]);

  // Record post-accretion particle angular and linear momentum (DEBUG_AP).
  SSAngularMomentumAfter[0] = (mparticle + cumulative_accreted_mass) *
                              (xparticle[1] * NewVelocity[2] - xparticle[2] * NewVelocity[1]);
  SSAngularMomentumAfter[1] = (mparticle + cumulative_accreted_mass) *
                              (xparticle[2] * NewVelocity[0] - xparticle[0] * NewVelocity[2]);
  SSAngularMomentumAfter[2] = (mparticle + cumulative_accreted_mass) *
                              (xparticle[0] * NewVelocity[1] - xparticle[1] * NewVelocity[0]);

  SSLinearMomentumAfter[0] = (mparticle + cumulative_accreted_mass) * NewVelocity[0];
  SSLinearMomentumAfter[1] = (mparticle + cumulative_accreted_mass) * NewVelocity[1];
  SSLinearMomentumAfter[2] = (mparticle + cumulative_accreted_mass) * NewVelocity[2];

  for (int i = 0; i < 3; i++) {
    TotalLinearMomentumBefore[i] = SSLinearMomentumBefore[i] + GasLinearMomentumBefore[i];
    TotalLinearMomentumAfter[i] = SSLinearMomentumAfter[i] + GasLinearMomentumAfter[i];
    TotalAngularMomentumBefore[i] = SSAngularMomentumBefore[i] + GasAngularMomentumBefore[i];
    TotalAngularMomentumAfter[i] = SSAngularMomentumAfter[i] + GasAngularMomentumAfter[i];
  }
  // Compare combined gas + particle momentum deltas and relative errors.
  double DeltaTotalAngularMomentum[3] = {
      fabs(TotalAngularMomentumAfter[0] - TotalAngularMomentumBefore[0]),
      fabs(TotalAngularMomentumAfter[1] - TotalAngularMomentumBefore[1]),
      fabs(TotalAngularMomentumAfter[2] - TotalAngularMomentumBefore[2])};
  double DeltaTotalLinearMomentum[3] = {
      fabs(TotalLinearMomentumAfter[0] - TotalLinearMomentumBefore[0]),
      fabs(TotalLinearMomentumAfter[1] - TotalLinearMomentumBefore[1]),
      fabs(TotalLinearMomentumAfter[2] - TotalLinearMomentumBefore[2])};
  // Report non-zero linear/angular momentum residuals and relative errors.
  if (DeltaTotalLinearMomentum[0] > 0.0 || DeltaTotalLinearMomentum[1] > 0.0 ||
      DeltaTotalLinearMomentum[2] > 0.0) {
    enzo::print("{}: Delta Total Linear Momentum = {:e} {:e} {:e}, mag = {:e}\n", __FUNCTION__,
                DeltaTotalLinearMomentum[0], DeltaTotalLinearMomentum[1],
                DeltaTotalLinearMomentum[2],
                sqrt(DeltaTotalLinearMomentum[0] * DeltaTotalLinearMomentum[0] +
                     DeltaTotalLinearMomentum[1] * DeltaTotalLinearMomentum[1] +
                     DeltaTotalLinearMomentum[2] * DeltaTotalLinearMomentum[2]));
  }

  if (DeltaTotalAngularMomentum[0] > 0.0 || DeltaTotalAngularMomentum[1] > 0.0 ||
      DeltaTotalAngularMomentum[2] > 0.0) {
    enzo::print("{}: Delta Total Angular Momentum = {:e} {:e} {:e}, mag = {:e}\n", __FUNCTION__,
                DeltaTotalAngularMomentum[0], DeltaTotalAngularMomentum[1],
                DeltaTotalAngularMomentum[2],
                sqrt(DeltaTotalAngularMomentum[0] * DeltaTotalAngularMomentum[0] +
                     DeltaTotalAngularMomentum[1] * DeltaTotalAngularMomentum[1] +
                     DeltaTotalAngularMomentum[2] * DeltaTotalAngularMomentum[2]));
  }
  double RelativeError = fabs(DeltaTotalLinearMomentum[0] / TotalLinearMomentumBefore[0]);
  enzo::print("Relative Error in Linear Momentum Conservation = {:e}\n", RelativeError);
  RelativeError = fabs(DeltaTotalAngularMomentum[0] / TotalAngularMomentumBefore[0]);
  enzo::print("Relative Error in Angular Momentum Conservation = {:e}\n", RelativeError);
  enzo::print("NumCells = {}\n", numcells);

  enzo::print("Gas Angular Momentum Before = {:e}\n",
              sqrt(GasAngularMomentumBefore[0] * GasAngularMomentumBefore[0] +
                   GasAngularMomentumBefore[1] * GasAngularMomentumBefore[1] +
                   GasAngularMomentumBefore[2] * GasAngularMomentumBefore[2]));
  enzo::print("SS Angular Momentum After = {:e}\n",
              sqrt(SSAngularMomentumAfter[0] * SSAngularMomentumAfter[0] +
                   SSAngularMomentumAfter[1] * SSAngularMomentumAfter[1] +
                   SSAngularMomentumAfter[2] * SSAngularMomentumAfter[2]));
  enzo::print("Gas Angular Momentum After = {:e}\n",
              sqrt(GasAngularMomentumAfter[0] * GasAngularMomentumAfter[0] +
                   GasAngularMomentumAfter[1] * GasAngularMomentumAfter[1] +
                   GasAngularMomentumAfter[2] * GasAngularMomentumAfter[2]));

  //getchar();
#endif

  return SUCCESS;
}
#undef N
