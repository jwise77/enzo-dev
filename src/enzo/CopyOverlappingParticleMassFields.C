/***********************************************************************
/
/  CHECK FOR PARTICLE MASS FIELDS OVERLAPPING THIS GRIDS GRAVITATING MASS FIELD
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

/*
 * Add overlapping GravitatingMassFieldParticles contributions from every grid on level
 * (including CurrentGrid itself) into CurrentGrid, accounting for periodic domain wraps via
 * MetaData->LeftFaceBoundaryCondition and MetaData->RightFaceBoundaryCondition.
 */
int CopyOverlappingParticleMassFields(grid *CurrentGrid, TopGridData *MetaData,
                                      LevelHierarchyEntry *LevelArray[], int level) {
  /* Loop over all grids in list (including self). */

  LevelHierarchyEntry *Temp = LevelArray[level];

  while (Temp != NULL) {
    if (CurrentGrid->CheckForOverlap(Temp->GridData, MetaData->LeftFaceBoundaryCondition,
                                     MetaData->RightFaceBoundaryCondition,
                                     &grid::AddOverlappingParticleMassField) == FAIL) {
      enzo::print(stderr, "Error in grid->AddOverlappingParticleMassFields.\n");
    }
    Temp = Temp->NextGridThisLevel;
  }

  return SUCCESS;
}
