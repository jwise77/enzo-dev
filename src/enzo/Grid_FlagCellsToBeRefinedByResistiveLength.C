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
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"

// Flags active MHD cells where the dimensionless resistive length l_res = |B| / |curl B| (in
// cell-width units, using central differences of code B1..B3) falls below
// RefineByResistiveLengthSafetyFactor. Requires baryon fields on host when local and returns
// total flagged cells (0 for non-MHD runs, -1 if FlaggingField is undefined).
int grid::FlagCellsToBeRefinedByResistiveLength() {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  }
  if (FlaggingField == NULL) {
    enzo::print(stderr, "Flagging Field is undefined.\n");
    return -1;
  }

  if (!enzo::hydro::is_mhd(HydroMethod))
    return 0;

  // Build hydro+MHD context to locate cell-centered B1..B3 components in code units.
  const auto ctx =
      this->BuildPhysicsContext(enzo::ctx::PhysicsContextOptions::Hydro(true, false, false));
  const int size = ctx.size;

  int igrid;

  Real l_res, curlBx, curlBy, curlBz, absB2, curlB2;
  int xmo, xpo, ymo, ypo, zmo, zpo;

  Real *Bx = BaryonField[ctx.mhd.B1];
  Real *By = BaryonField[ctx.mhd.B2];
  Real *Bz = BaryonField[ctx.mhd.B3];

  for (int k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    for (int j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      for (int i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
        // Compute centered neighbor indices, clamping inactive dimensions when GridRank < 3.
        igrid = (j + k * GridDimension[1]) * GridDimension[0] + i;
        xpo = (j + k * GridDimension[1]) * GridDimension[0] + (i + 1);
        xmo = (j + k * GridDimension[1]) * GridDimension[0] + (i - 1);
        ypo = (GridRank > 1) ? (j + 1 + k * GridDimension[1]) * GridDimension[0] + i : igrid;
        ymo = (GridRank > 1) ? (j - 1 + k * GridDimension[1]) * GridDimension[0] + i : igrid;
        zpo = (GridRank > 2) ? (j + (k + 1) * GridDimension[1]) * GridDimension[0] + i : igrid;
        zmo = (GridRank > 2) ? (j + (k - 1) * GridDimension[1]) * GridDimension[0] + i : igrid;

        // Evaluate 2*dx * curl(B) and compare |B| / |curl(B)| (in cell widths) against safety.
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

  int NumberOfFlaggedCells = 0;
  for (int i = 0; i < size; i++) {
    FlaggingField[i] = (FlaggingField[i] >= 1) ? 1 : 0;
    NumberOfFlaggedCells += FlaggingField[i];
  }

  return NumberOfFlaggedCells;
}
