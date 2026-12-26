/***********************************************************************
/
/  GRID CLASS (FLAG CELLS TO BE REFINED BY THE PRESENCE OF SHOCKS)
/
/  written by: Greg Bryan
/  date:       April, 1995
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

// Flags active hydro cells containing compressive shocks along each active axis
// (GridDimension[dim] > 1). A cell is flagged when the centered pressure jump
// |p(i+1) - p(i-1)| / min(p(i+1), p(i-1)) > MinimumPressureJumpForRefinement, velocity is
// converging (u(i-1) - u(i+1) > 0), and e_th / max(E_tot(i-1..i+1)) >
// MinimumEnergyRatioForRefinement (code units). Host-only via ScratchScope; returns count or -1.
int grid::FlagCellsToBeRefinedByShocks() {
  int i, j, k, index, dim;
  Real DelPressure, DelVelocity;
  Real EnergyThisCell, EnergyRatio, Energy1, Energy2, Energy3;

  /* Return if this grid is not on this processor. */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);

  if (FlaggingField == NULL) {
    enzo::print(stderr, "Flagging Field is undefined.\n");
    return -1;
  }

  const auto ctx =
      this->BuildPhysicsContext(enzo::ctx::PhysicsContextOptions::Hydro(false, false, false));
  const int size = ctx.size;
  const int DensNum = ctx.hydro.Dens;
  const int TENum = ctx.hydro.TE;
  const int Vel1Num = ctx.hydro.Vel1;

  /* Compute the pressure. */

  enzo::ScratchScope scratch;
  Real *Pressure = scratch.alloc<Real>(static_cast<std::size_t>(size));
  this->ComputePressure(Time, Pressure);

  /* loop over active dimensions */

  int Offset = 1;
  for (dim = 0; dim < GridRank; dim++)
    if (GridDimension[dim] > 1) {
      /* For shock: (p(j+1) - p(j-1))/min(p(j+1),p(j-1)) > parameter1,
	             u(j-1) - u(j+1)                     > 0,
		     e(j)/E(j)                           > parameter2 */

      for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
        for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++)
          for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
            index = i + j * GridDimension[0] + k * GridDimension[1] * GridDimension[0];

            DelPressure = fabs((Pressure[index + Offset] - Pressure[index - Offset]) /
                               enzo::min(Pressure[index + Offset], Pressure[index - Offset]));

            DelVelocity = BaryonField[Vel1Num + dim][index - Offset] -
                          BaryonField[Vel1Num + dim][index + Offset];

            EnergyThisCell = (Pressure[index]) / (Gamma - 1.0);

            Energy1 = BaryonField[TENum][index + Offset] * BaryonField[DensNum][index + Offset];
            Energy2 = BaryonField[TENum][index] * BaryonField[DensNum][index];
            Energy3 = BaryonField[TENum][index - Offset] * BaryonField[DensNum][index - Offset];

            EnergyRatio = EnergyThisCell / enzo::max(enzo::max(Energy1, Energy2), Energy3);

            //	      EnergyRatio =  Pressure[index]/
            //		            (BaryonField[DensNum][index]*(Gamma-1.0)*
            //			     BaryonField[TENum  ][index]);

            FlaggingField[index] +=
                (DelPressure > MinimumPressureJumpForRefinement && DelVelocity > 0 &&
                 EnergyRatio > MinimumEnergyRatioForRefinement)
                    ? 1
                    : 0;
          }

      Offset *= GridDimension[dim];

    }  // end loop over dimension

  /* clean up */

  /* Count number of flagged Cells. */

  int NumberOfFlaggedCells = 0;
  for (i = 0; i < size; i++)
    if (FlaggingField[i] > 0)

      NumberOfFlaggedCells++;

  return NumberOfFlaggedCells;
}
