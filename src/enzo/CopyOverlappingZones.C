/***********************************************************************
/
/  COPY OVERLAPPING GRIDS FUNCTION
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"

Eint CopyOverlappingZones(grid *CurrentGrid, TopGridData *MetaData,
                          LevelHierarchyEntry *LevelArray[], Eint level) {
  /* Loop over all grids in list (except for self). */

  LevelHierarchyEntry *Temp = LevelArray[level];

  while (Temp != NULL) {
    if (CurrentGrid->CheckForOverlap(Temp->GridData, MetaData->LeftFaceBoundaryCondition,
                                     MetaData->RightFaceBoundaryCondition,
                                     &grid::CopyZonesFromGrid) == FAIL) {
      enzo::print(stderr, "Error in grid->CopyZonesFromGrid.\n");
    }
    Temp = Temp->NextGridThisLevel;
  }

  return SUCCESS;
}
