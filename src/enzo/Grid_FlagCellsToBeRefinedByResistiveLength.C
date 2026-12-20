/***********************************************************************
/
/  GRID CLASS (FLAG CELLS TO BE REFINED BY SLOPE)
/
/  written by: Tom Abel & Fen Zhao
/  date:       July, 2008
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

Eint grid::FlagCellsToBeRefinedByResistiveLength() {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  }
  if (FlaggingField == NULL) {
    enzo::print(stderr, "Flagging Field is undefined.\n");
    return -1;
  }

  if (!UseMHD)
    return 0;

  const auto ctx =
      this->BuildPhysicsContext(enzo::ctx::PhysicsContextOptions::Hydro(true, false, false));
  const Eint size = ctx.size;

  Eint igrid;

  Real l_res, curlBx, curlBy, curlBz, absB2, curlB2;
  Eint xmo, xpo, ymo, ypo, zmo, zpo;

  Real *Bx = BaryonField[ctx.mhd.B1];
  Real *By = BaryonField[ctx.mhd.B2];
  Real *Bz = BaryonField[ctx.mhd.B3];

  for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
        igrid = (j + k * GridDimension[1]) * GridDimension[0] + i;
        xpo = (j + k * GridDimension[1]) * GridDimension[0] + (i + 1);
        xmo = (j + k * GridDimension[1]) * GridDimension[0] + (i - 1);
        ypo = (GridRank > 1) ? (j + 1 + k * GridDimension[1]) * GridDimension[0] + i : igrid;
        ymo = (GridRank > 1) ? (j - 1 + k * GridDimension[1]) * GridDimension[0] + i : igrid;
        zpo = (GridRank > 2) ? (j + (k + 1) * GridDimension[1]) * GridDimension[0] + i : igrid;
        zmo = (GridRank > 2) ? (j + (k - 1) * GridDimension[1]) * GridDimension[0] + i : igrid;

        curlBx = ((Bz[ypo] - Bz[ymo]) - (By[zpo] - By[zmo])) / 2.;
        curlBy = ((Bx[zpo] - Bx[zmo]) - (Bz[xpo] - Bz[xmo])) / 2.;
        curlBz = ((By[xpo] - By[xmo]) - (Bx[ypo] - Bx[ymo])) / 2.;

        absB2 = Bx[igrid] * Bx[igrid] + By[igrid] * By[igrid] + Bz[igrid] * Bz[igrid];
        curlB2 = curlBx * curlBx + curlBy * curlBy + curlBz * curlBz;

        l_res = sqrt(absB2) / enzo::max(sqrt(curlB2), tiny_number);

        if (RefineByResistiveLengthSafetyFactor > l_res) {
          FlaggingField[igrid]++;
        }
      }
    }
  }

  /* Count number of flagged Cells. */

  Eint NumberOfFlaggedCells = 0;
  for (Eint i = 0; i < size; i++) {
    FlaggingField[i] = (FlaggingField[i] >= 1) ? 1 : 0;
    NumberOfFlaggedCells += FlaggingField[i];
  }

  return NumberOfFlaggedCells;
}
