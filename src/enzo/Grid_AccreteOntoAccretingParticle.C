/***********************************************************************
/
/  (Calculate the accretion rate and subtract accreted mass from the
/   grid.)
/
/  written by: Nathan Goldbaum
/  date:       April 2012
/
/  note:       Equation numbers refer to Krumholz McKee & Klein (2004)
************************************************************************/

#include "preincludes.h"

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "units.h"
#include "Fluxes.h"
#include "GridList.h"
#include "phys_constants.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoEOS.h"
#include "EnzoScratchPool.h"
#include "EnzoSubgridKernels.h"
#include "Hierarchy.h"
#include "ActiveParticle.h"

#define NO_DEBUG_AP

/*
 * Computes the Bondi-Hoyle accretion rate onto an active sink particle (`ThisParticle`) and
 * removes accreted mass and momentum from overlapping host grid cells within `AccretionRadius`.
 *
 * Physics: Follows Krumholz, McKee & Klein (2004, ApJ 611, 399) Eqns. 11-13. The Gaussian
 * kernel radius is clamped to `[dx/4, AccretionRadius/2]` around `BondiHoyleRadius`, and the
 * accretion rate (`*AccretionRate` in code density * volume / time) uses the Gaussian-weighted
 * gas density, central sound speed `cInfinity`, and relative speed `vInfinity`. Sink mass is
 * stored in code density units (`M_phys_code / CellVolume`).
 *
 * Step 1: Guard rank ownership, require host baryon residency, and test bounding-box overlap.
 * Step 2: Compute `cInfinity`, `vInfinity`, `BondiHoyleRadius`, `KernelRadius`, and
 *         Gaussian-weighted `AverageDensity` and `*AccretionRate`.
 * Step 3: Subtract capped mass and relative momentum per cell within `AccretionRadius`,
 *         preserving magnetic fields and enforcing density/thermal-energy floors.
 * Step 4: Conservatively update `ThisParticle` velocity and add `AccretedMass`.
 *
 * Residency/Conservation: Host-only (`RequireOnHost(kBaryons, kReadWrite)`), uses
 * `enzo::ScratchScope` for temporary temperature, preserves `B` at fixed magnetic energy, and
 * conserves total mass and momentum across the accreted cells and sink particle.
 */
int grid::AccreteOntoAccretingParticle(ActiveParticleType *ThisParticle, FLOAT AccretionRadius,
                                       Real *AccretionRate) {
  // Step 1: Return if this grid is remote or does not overlap the accretion cube.
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(
      enzo::target::kBaryons,
      enzo::target::AccessMode::
          kReadWrite); /* Check whether the cube that circumscribes the accretion zone intersects
   * with this grid */

  FLOAT xsink = ThisParticle->ReturnPosition()[0];
  FLOAT ysink = ThisParticle->ReturnPosition()[1];
  FLOAT zsink = ThisParticle->ReturnPosition()[2];

  if ((GridLeftEdge[0] > xsink + AccretionRadius) || (GridLeftEdge[1] > ysink + AccretionRadius) ||
      (GridLeftEdge[2] > zsink + AccretionRadius) || (GridRightEdge[0] < xsink - AccretionRadius) ||
      (GridRightEdge[1] < ysink - AccretionRadius) || (GridRightEdge[2] < zsink - AccretionRadius))
    return SUCCESS;

  /* Declare and initialize local variables */

  FLOAT KernelRadius, radius2;

  int i, j, k, index;
  int size = this->GetGridSize();
  Real CellVolume = enzo::subgrid::ComputeGridCellVolume(GridRank, CellWidth);
  Real DensityFloorFac = 10., SmallEFac = 10., SmEint = 0, AccretedMass = 0,
       AccretedMomentum[3] = {0, 0, 0}, vgas[3] = {0, 0, 0}, mcell, eint, Weight, maccreted,
       rhocell, pcell[3] = {0, 0, 0}, eintnew, AverageDensity = 0, GEUnits = 0;

  int offset[] = {1, GridDimension[0], GridDimension[0] * GridDimension[1]};

  int cindex = (GridEndIndex[0] - GridStartIndex[0]) / 2 + GridStartIndex[0];
  int cgindex = GRIDINDEX_NOGHOST(cindex, cindex, cindex);

  /* Get indices in BaryonField for density, internal energy, thermal energy,
   * velocity, magnetic fields */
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

  GEUnits = enzo::pow(GlobalLengthUnits, 2) / enzo::pow(GlobalTimeUnits, 2);

  SmEint = (1.5 * kboltz * TemperatureFloor / (Mu * mh)) / GEUnits;

  /* Find sink properties */

  Real msink = ThisParticle->ReturnMass() * CellVolume;

  Real vsink[3] = {ThisParticle->ReturnVelocity()[0], ThisParticle->ReturnVelocity()[1],
                   ThisParticle->ReturnVelocity()[2]};

  // Step 2: Compute gas temperature, Bondi-Hoyle radius, kernel radius, and accretion rate.
  enzo::ScratchScope scratch;
  Real *Temperature = scratch.alloc_zeroed<Real>(size);

  this->ComputeTemperatureField(Temperature);

  Real vInfinity = sqrt(pow(vsink[0] - BaryonField[Vel1Num][cgindex], 2) +
                        pow(vsink[1] - BaryonField[Vel2Num][cgindex], 2) +
                        pow(vsink[2] - BaryonField[Vel3Num][cgindex], 2));

  Real CellTemperature = Temperature[cgindex];
  if (JeansRefinementColdTemperature > 0)
    CellTemperature = JeansRefinementColdTemperature;

  Real cInfinity =
      sqrt(Gamma * kboltz * CellTemperature / (Mu * mh)) / GlobalLengthUnits * GlobalTimeUnits;

  FLOAT BondiHoyleRadius =
      enzo::subgrid::ComputeBondiHoyleRadius(GravitationalConstant, msink, vInfinity, cInfinity);

  // Krumholz, McKee & Klein (2004) Eqn 13: clamp kernel radius between dx/4 and r_acc/2.
  if (BondiHoyleRadius < CellWidth[0][0] / 4.0)
    KernelRadius = CellWidth[0][0] / 4.0;
  else if (BondiHoyleRadius < AccretionRadius / 2.0)
    KernelRadius = BondiHoyleRadius;
  else
    KernelRadius = AccretionRadius / 2.0;

  const FLOAT sink_pos[3] = {xsink, ysink, zsink};
  const enzo::subgrid::GaussianAccretionSphereStats sphere_stats =
      enzo::subgrid::AccumulateGaussianAccretionSphere(
          GridStartIndex, GridEndIndex, GridDimension, CellLeftEdge, CellWidth,
          BaryonField[DensNum], nullptr, sink_pos, AccretionRadius, KernelRadius, CellVolume);
  const Real SumOfWeights = static_cast<Real>(sphere_stats.weight_sum);
  if (SumOfWeights <= Real(0.0)) {
    *AccretionRate = Real(0.0);
    return SUCCESS;
  }
  AverageDensity = sphere_stats.weighted_density_sum / SumOfWeights;

  // Krumholz, McKee & Klein (2004) Eqns 11-12: Bondi-Hoyle rate from weighted density.
  *AccretionRate = enzo::subgrid::ComputeBondiHoyleAccretionRate(
      AverageDensity, CellWidth[0][0], BondiHoyleRadius, cInfinity, vInfinity);

  // Step 3: Subtract accreted mass and momentum from cells inside `AccretionRadius`.
  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      index = GRIDINDEX_NOGHOST(GridStartIndex[0], j, k);
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
        if (!enzo::subgrid::ExtractCellCenteredGasVelocity(HydroMethod, BaryonField, Vel1Num,
                                                           Vel2Num, Vel3Num, index, offset, vgas))
          ENZO_FAIL("AccretingParticle does not support RK Hydro or RK MHD");

        rhocell = BaryonField[DensNum][index];
        mcell = rhocell * CellVolume;

        radius2 = enzo::pow((CellLeftEdge[0][i] + 0.5 * CellWidth[0][i]) - xsink, 2) +
                  enzo::pow((CellLeftEdge[1][j] + 0.5 * CellWidth[1][j]) - ysink, 2) +
                  enzo::pow((CellLeftEdge[2][k] + 0.5 * CellWidth[2][k]) - zsink, 2);

        if ((AccretionRadius * AccretionRadius) >= radius2) {
          pcell[0] = mcell * (vgas[0] - vsink[0]);
          pcell[1] = mcell * (vgas[1] - vsink[1]);
          pcell[2] = mcell * (vgas[2] - vsink[2]);

          const Real bx = is_mhd ? BaryonField[B1Num][index] : Real(0);
          const Real by = is_mhd ? BaryonField[B2Num][index] : Real(0);
          const Real bz = is_mhd ? BaryonField[B3Num][index] : Real(0);

          // TE and GE are stored per unit mass
          if (is_cell_centered || is_zeus) {
            const Real ge_field = use_dual ? BaryonField[GENum][index] : Real(0);
            const Real ge_spec_old = enzo::eos::extract_internal_energy(
                BaryonField[TENum][index], ge_field, rhocell, vgas[0], vgas[1], vgas[2], bx, by, bz,
                use_dual, is_mhd, is_zeus);
            eint = mcell * ge_spec_old;
          } else
            ENZO_FAIL("AccretingParticle does not support RK Hydro or RK MHD");

          // Calculate mass we need to subtract from this cell
          Weight = exp(-radius2 / (KernelRadius * KernelRadius)) / SumOfWeights;
          maccreted = this->dtFixed * (*AccretionRate) * Weight;
          if (maccreted > 0.25 * mcell)
            maccreted = 0.25 * mcell;

          if ((maccreted != 0) &&
              (mcell - maccreted >= 2.0 * DensityFloorFac * DensityFloor * CellVolume)) {
            // Keep cell mass well above density floor
            Real mnew_cell = 0.0;
            if ((mcell - maccreted) / CellVolume > DensityFloorFac * DensityFloor) {
              mnew_cell = mcell - maccreted;
            } else {
              mnew_cell = DensityFloorFac * DensityFloor * CellVolume;
              maccreted = mcell - mnew_cell;
            }

            // Compute the amount of momentum accreted
            const Real paccrete_cell[3] = {pcell[0] * maccreted / mcell,
                                           pcell[1] * maccreted / mcell,
                                           pcell[2] * maccreted / mcell};

            // Compute new total internal energy, keeping specific internal energy constant
            eintnew = eint * (1.0 - maccreted / mcell);

            /* Compute the new momentum of the cell in the grid frame */
            const Real pnew_cell[3] = {mcell * vgas[0] - paccrete_cell[0],
                                       mcell * vgas[1] - paccrete_cell[1],
                                       mcell * vgas[2] - paccrete_cell[2]};

            // This is actually a density since particle masses are stored
            // in density units.
            AccretedMass += maccreted / CellVolume;
            AccretedMomentum[0] += paccrete_cell[0];
            AccretedMomentum[1] += paccrete_cell[1];
            AccretedMomentum[2] += paccrete_cell[2];

#ifdef DEBUG_AP
            if (index == cgindex)
              enzo::print("Sink Density: {}, Cell Density: {}, New Density:  {}\n",
                          enzo::full_prec(maccreted / CellVolume),
                          enzo::full_prec(BaryonField[DensNum][index]),
                          enzo::full_prec(BaryonField[DensNum][index] - maccreted / CellVolume));
#endif

            // Update the density
            BaryonField[DensNum][index] -= maccreted / CellVolume;

            // Update the grid velocities
            if (is_cell_centered) {
              BaryonField[Vel1Num][index] = pnew_cell[0] / mnew_cell;
              BaryonField[Vel2Num][index] = pnew_cell[1] / mnew_cell;
              BaryonField[Vel3Num][index] = pnew_cell[2] / mnew_cell;
            } else if (HydroMethod == Zeus_Hydro) {
              // do nothing for now.
            } else
              ENZO_FAIL("AccretingParticle does not support RK Hydro or RK MHD");

            // Check if mass is too small, correct if necessary before reconstructing energies
            if (BaryonField[DensNum][index] < DensityFloorFac * DensityFloor) {
              BaryonField[DensNum][index] = DensityFloorFac * DensityFloor;
              BaryonField[Vel1Num][index] = vgas[0];
              BaryonField[Vel2Num][index] = vgas[1];
              BaryonField[Vel3Num][index] = vgas[2];
            }

            // Reconstruct thermal & total energy at fixed B, co-updating GENum & TENum under floor
            const Real rho_new = BaryonField[DensNum][index];
            if (is_cell_centered) {
              const Real ge_spec = enzo::eos::apply_floor(eintnew / mnew_cell, SmallEFac * SmEint);
              Real *ge_ptr = use_dual ? &BaryonField[GENum][index] : nullptr;
              enzo::eos::update_mass_and_thermal_at_fixed_B(
                  rho_new, BaryonField[Vel1Num][index], BaryonField[Vel2Num][index],
                  BaryonField[Vel3Num][index], bx, by, bz, ge_spec, BaryonField[TENum][index],
                  ge_ptr, use_dual, is_mhd, false);
            } else if (is_zeus) {
              // Total energy is gas energy for Zeus.
              BaryonField[TENum][index] =
                  enzo::eos::apply_floor(BaryonField[TENum][index], SmallEFac * SmEint);
            } else
              ENZO_FAIL("AccretingParticle does not support RK Hydro or RK MHD");
          }
        }
      }
    }
  }

  // Step 4: Conservatively update sink particle velocity and accumulated mass.
  Real Mass = ThisParticle->Mass * CellVolume;
  Real *Vel = ThisParticle->vel;

  Real NewVelocity[3] = {
      (Mass * Vel[0] + AccretedMomentum[0]) / (Mass + AccretedMass * CellVolume),
      (Mass * Vel[1] + AccretedMomentum[1]) / (Mass + AccretedMass * CellVolume),
      (Mass * Vel[2] + AccretedMomentum[2]) / (Mass + AccretedMass * CellVolume)};

  ThisParticle->SetVelocity(NewVelocity);
  ThisParticle->AddMass(AccretedMass);

  return SUCCESS;
}

#undef DEBUG_AP
