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
#include "EnzoScratchPool.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "phys_constants.h"

// Flags cells hosting supersonic shocks when level < ShockwaveRefinementMaxLevel,
// Mach >= ShockwaveRefinementMinMach, and Mach * Csound >= ShockwaveRefinementMinVelocity.
// Computes CGS sound speed (cm/s) from ComputeTemperatureField (K) and compares against
// ShockwaveRefinementMinVelocity (cm/s). Host-only using ScratchScope; fails if
// FindShocksOnlyOnOutput == 1 and returns normalized flagged cell count or -1 on error.
int grid::FlagCellsToBeRefinedByShockwaves(int level) {
  int i, dim, NumberOfFlaggedCells = 0;

  /* Return if this grid is not on this processor. */
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  if (FlaggingField == NULL) {
    enzo::print(stderr, "Flagging Field is undefined.\n");
    return -1;
  }

  /* Find fields: density, total energy, velocity1-3. */
  int DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
    enzo::print(stderr, "Error in IdentifyPhysicalQuantities.\n");
    return -1;
  }

  int MachNum;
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
  int size = 1;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }

  enzo::ScratchScope scratch;
  Real *temperature = scratch.alloc<Real>(static_cast<std::size_t>(size));
  if (this->ComputeTemperatureField(temperature) == FAIL) {
    enzo::print(stderr, "Error in grid->ComputeTemperatureField.\n");
    return -1;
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
