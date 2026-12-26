#include <stdlib.h>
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
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"

// Rebinds grid radiation sources to the updated clustering tree across hierarchy levels 0
// through MAX_DEPTH_OF_HIERARCHY - 2. Returns SUCCESS immediately when LevelArray or
// OldSourceClusteringTree is NULL; otherwise delegates to grid::ReassignSuperSources() on each
// grid entry and aborts via ENZO_FAIL if any grid update fails.
int ReassignSuperSources(LevelHierarchyEntry *LevelArray[]) {
  if (LevelArray == NULL)
    return SUCCESS;

  if (OldSourceClusteringTree == NULL)
    return SUCCESS;

  int level;
  LevelHierarchyEntry *Temp;

  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY - 1; level++)
    for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel) {
      if (Temp->GridData->ReassignSuperSources() == FAIL) {
        ENZO_FAIL("Error in grid::ReassignSuperSources.\n");
      }
    }

  return SUCCESS;
}
