/***********************************************************************
/
/  GRID CLASS (FLAG CELLS TO BE REFINE BY Shockwaves)
/
/  written by: Samuel W. Skillman
/  date:       August 2008
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/    number of flagged cells, or -1 on failure
/
************************************************************************/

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
#include "phys_constants.h"

Eint FindField(Eint field, Eint farray[], Eint numfields);

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);

Eint grid::FlagCellsToBeRefinedByShockwaves(Eint level) {
  /* declarations */

  Eint i, dim, NumberOfFlaggedCells = 0;

  /* Return if this grid is not on this processor. */
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  /* error check */
  if (FlaggingField == NULL) {
    enzo::print(stderr, "Flagging Field is undefined.\n");
    return -1;
  }

  /* Find fields: density, total energy, velocity1-3. */
  Eint DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
    enzo::print(stderr, "Error in IdentifyPhysicalQuantities.\n");
    return -1;
  }

  Eint MachNum;
  if ((MachNum = FindField(Mach, FieldType, NumberOfBaryonFields)) != -1) {
  } else {
    enzo::print(stderr, "FlagCellsToBeRefinedByShockwaves: no Mach field!\n");
    return -1;
  }

  if (FindShocksOnlyOnOutput == 1) {
    enzo::print(stderr,
                "FlagCellsToBeRefinedByShockwaves: Refusing to refine when shocks \nare only found "
                "during output. Please change FindShocksOnlyOnOutput\nto 0 or 2.\n");
    ENZO_FAIL("Error in FlagCellsToBeRefinedByShockwaves.");
  }

  /* Compute cell volume */

  for (dim = 0; dim < GridRank; dim++)
    ;

  /* compute size */
  Eint size = 1;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }

  Real *temperature = new Real[size];
  if (this->ComputeTemperatureField(temperature) == FAIL) {
    enzo::print(stderr, "Error in grid->ComputeTemperatureField.\n");
    return FAIL;
  }
  Real Csound;
  for (i = 0; i < size; i++) {
    Csound = sqrt(Gamma * kboltz * temperature[i] / (Mu * mh));
    if ((BaryonField[MachNum][i] * Csound >= ShockwaveRefinementMinVelocity) &&
        (level < ShockwaveRefinementMaxLevel) &&
        (BaryonField[MachNum][i] >= ShockwaveRefinementMinMach)) {
      FlaggingField[i]++;

      //     if( (BaryonField[MachNum][i] >= ShockwaveRefinementMinMach) &&
      // 	(level < ShockwaveRefinementMaxLevel)){
      //       FlaggingField[i]++;
    }
  }
  /* Count number of flagged Cells. */
  for (i = 0; i < size; i++) {
    FlaggingField[i] = (FlaggingField[i] >= 1) ? 1 : 0;
    NumberOfFlaggedCells += FlaggingField[i];
  }
  return NumberOfFlaggedCells;
}
