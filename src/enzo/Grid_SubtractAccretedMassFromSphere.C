/***********************************************************************
/
/  GRID: SUBTRACT ACCRETED MASS FROM NEARBY CELLS
/
/  written by: Ji-hoon Kim
/  date:       January, 2010
/  modified1: 
/
/  PURPOSE: Subtract mass from gas grids after accreting onto MBH,
/           For BlackHole, a different approach is used at the moment;
/           see Star_SubtractAccretedMassFromCell.C
/ 
/           This file is based on the logic of Grid_AddFeedbackSphere.C
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoEOS.h"
#include "EnzoSubgridKernels.h"
#include "Star.h"
#include "Hierarchy.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"

Eint grid::SubtractAccretedMassFromSphere(Star *cstar, Eint level, Real radius, Real DensityUnits,
                                          Real LengthUnits, Real VelocityUnits,
                                          Real TemperatureUnits, Real TimeUnits, double Subtraction,
                                          Eint &CellsModified) {
  Eint dim, i, j, k, index;
  FLOAT delx, dely, delz, radius2, DomainWidth[MAX_DIMENSION];
  double increase;

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  if (MBHAccretion <= 0)
    return SUCCESS;

  for (dim = 0; dim < GridRank; dim++)
    DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];

  const bool periodic_axis[3] = {
      IsDomainPeriodicAxis(0),
      GridRank > 1 && IsDomainPeriodicAxis(1),
      GridRank > 2 && IsDomainPeriodicAxis(2),
  };

  /* Check if sphere overlaps with this grid (periodic-aware on periodic axes, including ghosts) */

  for (dim = 0; dim < GridRank; dim++) {
    bool overlap_dim = false;
    const FLOAT reach = radius + NumberOfGhostZones * CellWidth[dim][0];
    const Eint max_shift = periodic_axis[dim] ? 1 : 0;
    for (Eint shift = -max_shift; shift <= max_shift; shift++) {
      const FLOAT p = cstar->pos[dim] + shift * DomainWidth[dim];
      if (p - reach <= GridRightEdge[dim] && p + reach >= GridLeftEdge[dim]) {
        overlap_dim = true;
        break;
      }
    }
    if (!overlap_dim)
      return SUCCESS;
  }

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  /* Find fields: density, total energy, velocity1-3, and magnetic fields. */

  Eint DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
  Eint B1Num = -1, B2Num = -1, B3Num = -1;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }
  const bool is_zeus = enzo::eos::is_zeus_hydro();
  const bool is_mhd = enzo::eos::is_mhd_active() && B1Num >= 0 && B2Num >= 0 && B3Num >= 0;
  const bool use_dual = (GENum >= 0 && DualEnergyFormalism != 0);

  /* Find Multi-species fields. */

  enzo::subgrid::SpeciesIndices sp;
  if (MultiSpecies)
    if (this->IdentifySpeciesFields(sp.de, sp.hi, sp.hii, sp.hei, sp.heii, sp.heiii, sp.hm, sp.h2i,
                                    sp.h2ii, sp.di, sp.dii, sp.hdi) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.");
    }

  /* Find Metallicity or SNColour field and set flag. */

  Eint SNColourNum, MetalNum, MBHColourNum, Galaxy1ColourNum, Galaxy2ColourNum, MetalIaNum,
      MetalIINum;
  Eint MetallicityField = FALSE;

  if (this->IdentifyColourFields(SNColourNum, MetalNum, MetalIaNum, MetalIINum, MBHColourNum,
                                 Galaxy1ColourNum, Galaxy2ColourNum) == FAIL)
    ENZO_FAIL("Error in grid->IdentifyColourFields.\n");

  MetalNum = enzo::max(MetalNum, SNColourNum);
  MetallicityField = (MetalNum > 0) ? TRUE : FALSE;

  /***********************************************************************
                  MASS SUBTRACTION AFTER ACCRETION ONTO MBH
  ************************************************************************/

  // Correct if the volume with 27 cells is larger than the bubble volume
  // from which we subtract the mass
  Real BoxVolume = 27 * CellWidth[0][0] * CellWidth[0][0] * CellWidth[0][0];
  Real BubbleVolume = (4.0 * pi / 3.0) * radius * radius * radius;
  if (BoxVolume > BubbleVolume) {
    enzo::print(stdout, "grid::SAMFS: level({}) probably too coarse, rescaling Subtraction!\n",
                level);
    Subtraction *= BubbleVolume / BoxVolume;
  }

  for (k = 0; k < GridDimension[2]; k++) {
    delz = (GridRank > 2) ? std::fabs(CellLeftEdge[2][k] + 0.5 * CellWidth[2][k] - cstar->pos[2])
                          : FLOAT(0.0);
    if (periodic_axis[2])
      delz = enzo::min(delz, DomainWidth[2] - delz);

    for (j = 0; j < GridDimension[1]; j++) {
      dely = (GridRank > 1) ? std::fabs(CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - cstar->pos[1])
                            : FLOAT(0.0);
      if (periodic_axis[1])
        dely = enzo::min(dely, DomainWidth[1] - dely);

      index = (k * GridDimension[1] + j) * GridDimension[0];
      for (i = 0; i < GridDimension[0]; i++, index++) {
        delx = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - cstar->pos[0];
        delx = std::fabs(delx);
        if (periodic_axis[0])
          delx = enzo::min(delx, DomainWidth[0] - delx);

        radius2 = delx * delx + dely * dely + delz * delz;
        if (radius2 <= radius * radius) {
          increase = enzo::max(1 - Subtraction, 0.9);

#ifdef SUBTRACTION_UNIFORM
          // check CalculateSubtractionParameters.C if you want this
          increase = enzo::max(BaryonField[DensNum][index] + Subtraction,
                               0.90 * BaryonField[DensNum][index]) /
                     BaryonField[DensNum][index];
#endif

          const Real rho_old = BaryonField[DensNum][index];
          const Real vx_old = BaryonField[Vel1Num][index];
          const Real vy_old = (GridRank > 1) ? BaryonField[Vel2Num][index] : Real(0);
          const Real vz_old = (GridRank > 2) ? BaryonField[Vel3Num][index] : Real(0);
          const Real bx = is_mhd ? BaryonField[B1Num][index] : Real(0);
          const Real by = is_mhd ? BaryonField[B2Num][index] : Real(0);
          const Real bz = is_mhd ? BaryonField[B3Num][index] : Real(0);
          const Real ge_field = use_dual ? BaryonField[GENum][index] : Real(0);
          const Real ge_old = enzo::eos::extract_internal_energy(
              BaryonField[TENum][index], ge_field, rho_old, vx_old, vy_old, vz_old, bx, by, bz,
              use_dual, is_mhd, is_zeus);

          /* Update density and velocities; the grid lost mass, increasing the velocity. */
          const Real inc_r = static_cast<Real>(increase);
          const Real rho_new = rho_old * inc_r;
          const Real vx_new = vx_old / inc_r;
          const Real vy_new = (GridRank > 1) ? (vy_old / inc_r) : Real(0);
          const Real vz_new = (GridRank > 2) ? (vz_old / inc_r) : Real(0);
          BaryonField[DensNum][index] = rho_new;
          BaryonField[Vel1Num][index] = vx_new;
          if (GridRank > 1)
            BaryonField[Vel2Num][index] = vy_new;
          if (GridRank > 2)
            BaryonField[Vel3Num][index] = vz_new;

          Real *ge_ptr = use_dual ? &BaryonField[GENum][index] : nullptr;
          enzo::eos::update_mass_and_thermal_at_fixed_B(rho_new, vx_new, vy_new, vz_new, bx, by, bz,
                                                        ge_old, BaryonField[TENum][index], ge_ptr,
                                                        use_dual, is_mhd, is_zeus);

          /* Update species and colour fields */

          enzo::subgrid::ScaleMultiSpeciesAtCell(BaryonField, index, MultiSpecies, sp, increase);

          if (MetallicityField == TRUE)
            BaryonField[MetalNum][index] *= increase;

          if (MBHColourNum >= 0)
            BaryonField[MBHColourNum][index] *= increase;

          CellsModified++;

        }  // END if inside radius
      }  // END i-direction
    }  // END j-direction
  }  // END k-direction

  //  printf("grid::SAMFS: radius (pc) = %lf, increase = %lf, mass subtracted (SolarMass) = %lf\n",
  //	 radius * LengthUnits / pc, increase,
  //	 Subtraction * (4*pi/3.0 * pow(radius*LengthUnits, 3)) * DensityUnits / SolarMass);

  return SUCCESS;
}
