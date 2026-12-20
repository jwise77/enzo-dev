/***********************************************************************
/
/  GRID CLASS (FLAG CELLS TO BE REFINED WHERE COOLING TIME < DX/CSOUND)
/
/  written by: Greg Bryan
/  date:       February, 2000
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
#include "EnzoGridContext.h"
#include "EnzoScratchPool.h"

/* function prototypes */

Eint grid::FlagCellsToBeRefinedByCoolingTime() {
  /* declarations */

  Eint i, dim;

  /* Return if this grid is not on this processor. */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons,
                      enzo::target::AccessMode::kReadOnly); /* error check */

  if (FlaggingField == NULL) {
    enzo::print(stderr, "Flagging Field is undefined.\n");
    return -1;
  }

  // are we using a cooling time refinement region?  If not, keep on going!
  if (UseCoolingRefineRegion) {
    /* If we ARE using a cooling time refinement region, check to see if this grid overlaps
       with our CoolingRefineRegion by looping over dimensions.  For each dimension, check
       to see if the grid is at least partially within our CoolingRefineRegion.  If it is NOT
       inside that region, return SUCCESS. */
    for (dim = 0; dim < GridRank; dim++) {
      if (!((GridRightEdge[dim] > CoolingRefineRegionLeftEdge[dim]) &&
            (GridLeftEdge[dim] < CoolingRefineRegionRightEdge[dim])))
        return SUCCESS;
    }

  }  // if(UseCoolingRefineRegion)

  const auto ctx =
      this->BuildPhysicsContext(enzo::ctx::PhysicsContextOptions::Hydro(false, false, true));
  const FLOAT a = ctx.units.a;
  const Eint size = ctx.size;
  const Eint GENum = ctx.hydro.GE;
  const Eint TENum = ctx.hydro.TE;
  const Eint Vel1Num = ctx.hydro.Vel1;

  /* Compute the cooling time. */

  enzo::ScratchScope scratch;
  Real *cooling_time = scratch.alloc<Real>(static_cast<std::size_t>(size));
  if (this->ComputeCoolingTime(cooling_time) == FAIL) {
    enzo::print(stderr, "Error in grid->ComputeCoolingTime.\n");
    return -1;
  }

  /* Loop over grid, looking for cells for which tcool/tsound < 1
     where tsound = dx/csound. */

  Real Coef = Gamma * (Gamma - 1.0) / enzo::pow(a * CellWidth[0][0], 2);
  Real gas_energy;

  Eint FieldIndex = TENum;
  if (DualEnergyFormalism)
    FieldIndex = GENum;
  if (HydroMethod == Zeus_Hydro || DualEnergyFormalism) {
    for (i = 0; i < size; i++)
      if (cooling_time[i] * cooling_time[i] * BaryonField[FieldIndex][i] * Coef < 1.0)
        FlaggingField[i]++;
  } else {
    for (i = 0; i < size; i++) {
      gas_energy = BaryonField[TENum][i];
      for (dim = 0; dim < GridRank; dim++)
        gas_energy -= 0.5 * BaryonField[Vel1Num + dim][i] * BaryonField[Vel1Num + dim][i];
      if (cooling_time[i] * cooling_time[i] * gas_energy * Coef < 1.0)
        FlaggingField[i]++;
    }
  }

  /* clean up */

  /* Count number of flagged Cells. */

  Eint NumberOfFlaggedCells = 0;
  for (i = 0; i < size; i++)
    if (FlaggingField[i] > 0)

      NumberOfFlaggedCells++;

  return NumberOfFlaggedCells;
}
