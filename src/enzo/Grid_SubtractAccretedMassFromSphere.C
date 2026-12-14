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
#include "Star.h"
#include "Hierarchy.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"

Eint FindField(Eint field, Eint farray[], Eint numfields);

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

  /* Check if sphere overlaps with this grid */

  for (dim = 0; dim < GridRank; dim++)
    if (cstar->pos[dim] - radius > GridRightEdge[dim] ||
        cstar->pos[dim] + radius < GridLeftEdge[dim])
      return SUCCESS;

  for (dim = 0; dim < GridRank; dim++)
    DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  /* Find fields: density, total energy, velocity1-3. */

  Eint DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }

  /* Find Multi-species fields. */

  Eint DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
      HDINum;
  if (MultiSpecies)
    if (this->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                    H2IINum, DINum, DIINum, HDINum) == FAIL) {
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
    delz = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k] - cstar->pos[2];
    delz = fabs(delz);
    delz = enzo::min(delz, DomainWidth[2] - delz);

    for (j = 0; j < GridDimension[1]; j++) {
      dely = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - cstar->pos[1];
      dely = fabs(dely);
      dely = enzo::min(dely, DomainWidth[1] - dely);

      index = (k * GridDimension[1] + j) * GridDimension[0];
      for (i = 0; i < GridDimension[0]; i++, index++) {
        delx = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - cstar->pos[0];
        delx = fabs(delx);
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

          /* Update density */
          BaryonField[DensNum][index] *= increase;
          // this "increase" method could be potentially problematic when the accretion rate is too low
          //	  printf("grid::SAMFS: increase = %lf\n", increase);

          /* Update velocities and TE; the grid lost some mass, increasing the velocity;
	     for DualEnergyFormalism = 0 you don't have to update any energy field */

          if (GENum >= 0 && DualEnergyFormalism)
            for (dim = 0; dim < GridRank; dim++)
              BaryonField[TENum][index] -=
                  0.5 * BaryonField[Vel1Num + dim][index] * BaryonField[Vel1Num + dim][index];

          BaryonField[Vel1Num][index] /= increase;
          BaryonField[Vel2Num][index] /= increase;
          BaryonField[Vel3Num][index] /= increase;

          if (GENum >= 0 && DualEnergyFormalism)
            for (dim = 0; dim < GridRank; dim++)
              BaryonField[TENum][index] +=
                  0.5 * BaryonField[Vel1Num + dim][index] * BaryonField[Vel1Num + dim][index];

          /* Update species and colour fields */

          if (MultiSpecies) {
            BaryonField[DeNum][index] *= increase;
            BaryonField[HINum][index] *= increase;
            BaryonField[HIINum][index] *= increase;
            BaryonField[HeINum][index] *= increase;
            BaryonField[HeIINum][index] *= increase;
            BaryonField[HeIIINum][index] *= increase;
          }
          if (MultiSpecies > 1) {
            BaryonField[HMNum][index] *= increase;
            BaryonField[H2INum][index] *= increase;
            BaryonField[H2IINum][index] *= increase;
          }
          if (MultiSpecies > 2) {
            BaryonField[DINum][index] *= increase;
            BaryonField[DIINum][index] *= increase;
            BaryonField[HDINum][index] *= increase;
          }

          if (MetallicityField == TRUE)
            BaryonField[MetalNum][index] *= increase;

          if (MBHColourNum > 0)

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
