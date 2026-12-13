/***********************************************************************
/
/  GRID CLASS (MARK SUBGRID)
/
/  written by: Tom Abel
/  date:       August 2004
/  modified1:
/
/  PURPOSE:
/
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <algorithm>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

/* function prototypes */

Eint grid::SetSubgridMarkerFromSubgrid(grid *Subgrid) {
  /* Return if this grid is not on this processor. */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  /* declarations */

  Eint j, k, dim, index;
  Eint SubgridStart[MAX_DIMENSION], SubgridEnd[MAX_DIMENSION];

  /* if the field has not been allocated yet, do it here */

  long size = 1;

  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  // Subgrid == NULL is the flag to allocate and initialize.
  if (Subgrid == NULL) {
    if (SubgridMarker != NULL)
      delete[] SubgridMarker;
    SubgridMarker = new grid *[size];
    std::fill_n(SubgridMarker, size, static_cast<grid *>(NULL));
    return SUCCESS;
  }

  if (SubgridMarker == NULL) {
    //    if (debug) printf("allocating SubgridMarker field\n");
    SubgridMarker = new grid *[size];
    if (Subgrid == this) {
      // Set everything to this grid because any cells from subgrids,
      // siblings, or parents will overwrite these.
      std::fill_n(SubgridMarker, size, this);
      return SUCCESS;

    } else
      std::fill_n(SubgridMarker, size, static_cast<grid *>(NULL));
  }

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    SubgridStart[dim] = 0;
    SubgridEnd[dim] = 0;
  }

  /* Compute start and stop indices of the active region of the subgrid
     within this grid (and check to make sure subgrid is within this grid). */

  for (dim = 0; dim < GridRank; dim++) {
    SubgridStart[dim] =
        enzo::nint((Subgrid->GridLeftEdge[dim] - GridLeftEdge[dim]) / CellWidth[dim][0]) +
        GridStartIndex[dim];
    SubgridEnd[dim] =
        enzo::nint((Subgrid->GridRightEdge[dim] - GridLeftEdge[dim]) / CellWidth[dim][0]) +
        GridStartIndex[dim] - 1;

    SubgridStart[dim] = enzo::max(SubgridStart[dim], 0);
    SubgridEnd[dim] = enzo::min(SubgridEnd[dim], GridDimension[dim] - 1);
  }

  /* Now that there is overlap mark this grid with the subgrid pointer. */

  const Eint nx_sub = SubgridEnd[0] - SubgridStart[0] + 1;
  for (k = SubgridStart[2]; k <= SubgridEnd[2]; k++)
    for (j = SubgridStart[1]; j <= SubgridEnd[1]; j++) {
      index = (k * GridDimension[1] + j) * GridDimension[0] + SubgridStart[0];
      std::fill_n(SubgridMarker + index, nx_sub, Subgrid);
    }

  return SUCCESS;
}
