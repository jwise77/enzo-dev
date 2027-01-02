/***********************************************************************
/
/  PROTOSUBGRID CLASS (DIVIDE THIS GRID BY FINDING ZEROS IN THE SIGNATURE)
/
/  written by: Greg Bryan
/  date:       October, 1995
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include <stdio.h>
#include <array>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ProtoSubgrid.h"

// Splits Signature[dim] at zero-valued gaps (Berger-Rigoutsos hole search)
// and appends each contiguous nonzero run as {start, end} in parent-grid
// index coordinates (StartIndex..EndIndex) to GridEnds, setting
// NumberOfNewGrids. Requires Signature[dim] to be precomputed. Serial CPU-only.
int ProtoSubgrid::FindGridsByZeroSignature(int dim, int &NumberOfNewGrids,
                                           std::vector<std::array<int, 2>> &GridEnds) {
  /* Error check */

  if (dim >= GridRank) {
    ENZO_VFAIL("Passed dim({}) > GridRank({})\n", dim, GridRank)
  }

  if (Signature[dim] == NULL) {
    ENZO_VFAIL("Signature {} not yet computed.\n", dim)
  }

  /* Initialize */

  int i = 0;
  NumberOfNewGrids = 0;
  GridEnds.clear();

  /* Loop over signature. */

  while (i < GridDimension[dim]) {
    /* Look for the start of a new subgrid. */

    if (Signature[dim][i] != 0) {
      const int start = StartIndex[dim] + i;

      /* Now find the end of the subgrid. */

      while (i < GridDimension[dim] && Signature[dim][i] != 0)
        i++;
      GridEnds.push_back({start, StartIndex[dim] + i - 1});
      NumberOfNewGrids++;
    }

    /* Next zone in signature. */

    i++;
  }

  return SUCCESS;
}
