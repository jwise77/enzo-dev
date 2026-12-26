/***********************************************************************
/
/  GRID CLASS (FLAG CELLS TO BE AVOID REFINEMENT BY REGION)
/
/  written by: John Wise
/  date:       April, 2011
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

// Unflags cells (sets FlaggingField to 0) inside any static AvoidRefineRegion[region] box
// (code length units) active at the current AMR level (level >= AvoidRefineRegionLevel[region]),
// then normalizes remaining positive flags to 1 and returns the flagged cell count (or -1 if
// FlaggingField is null). Skips cell traversal when the grid overlaps no active region. Host-only.
int grid::FlagCellsToAvoidRefinementRegion(int level) {
  /* declarations */

  int i, j, k, index, dim, size, region, NumberOfFlaggedCells = 0;
  int NumberOfRegions = 0;
  FLOAT xpos, ypos, zpos;

  /* Return if this grid is not on this processor. */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  /* error check */

  if (FlaggingField == NULL) {
    enzo::print(stderr, "Flagging Field is undefined.\n");
    return -1;
  }

  for (region = 0; region < MAX_STATIC_REGIONS; region++)
    if (AvoidRefineRegionLevel[region] == INT_UNDEFINED)
      break;
    else
      NumberOfRegions++;

  bool any_overlap = false;
  for (region = 0; region < NumberOfRegions; region++) {
    if (level < AvoidRefineRegionLevel[region])
      continue;

    /* check to see if this grid overlaps with this AvoidRefineRegion. */
    bool region_outside = false;
    for (dim = 0; dim < GridRank; dim++) {
      region_outside |= (!((GridRightEdge[dim] > AvoidRefineRegionLeftEdge[region][dim]) &&
                           (GridLeftEdge[dim] < AvoidRefineRegionRightEdge[region][dim])));
    }

    if (!region_outside) {
      any_overlap = true;
      break;
    }
  }  // ENDFOR regions

  if (!any_overlap)
    return SUCCESS;

  /* now we know this grid is at least partially within the refinement region.  
     So we go though each cell, calculate its center, and if it is within the
     avoid refinement region, we unflag it. */

  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    zpos = (GridRank > 2) ? (CellLeftEdge[2][k] + 0.5 * CellWidth[2][k]) : FLOAT(0.0);
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      ypos = (GridRank > 1) ? (CellLeftEdge[1][j] + 0.5 * CellWidth[1][j]) : FLOAT(0.0);
      index = GRIDINDEX_NOGHOST(GridStartIndex[0], j, k);
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
        xpos = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];

        for (region = 0; region < NumberOfRegions; region++) {
          if (level < AvoidRefineRegionLevel[region])
            continue;
          bool in_region = (AvoidRefineRegionLeftEdge[region][0] <= xpos) &&
                           (xpos <= AvoidRefineRegionRightEdge[region][0]);
          if (GridRank > 1) {
            in_region = in_region && (AvoidRefineRegionLeftEdge[region][1] <= ypos) &&
                        (ypos <= AvoidRefineRegionRightEdge[region][1]);
          }
          if (GridRank > 2) {
            in_region = in_region && (AvoidRefineRegionLeftEdge[region][2] <= zpos) &&
                        (zpos <= AvoidRefineRegionRightEdge[region][2]);
          }
          if (in_region)
            FlaggingField[index] = 0;
        }

      }  // ENDFOR i
    }  // ENDFOR j
  }  // ENDFOR k

  /* Count number of flagged Cells. */
  size = this->GetGridSize();
  for (i = 0; i < size; i++) {
    FlaggingField[i] = (FlaggingField[i] >= 1) ? 1 : 0;
    NumberOfFlaggedCells += FlaggingField[i];
  }

  return NumberOfFlaggedCells;
}
