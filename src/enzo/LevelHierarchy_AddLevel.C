/***********************************************************************
/
/  LEVEL HIERARCHY STRUCTURE AND ROUTINES
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"

// Prepends `Grid` to the singly-linked `LevelArray[level]` list, sets
// `Grid->GridData`'s AMR level index to `level` (when non-null), and
// recursively inserts sibling entries (`NextGridThisLevel` at `level`) and
// child entries (`NextGridNextLevel` at `level + 1`). Caller owns list nodes.
void AddLevel(LevelHierarchyEntry *LevelArray[], HierarchyEntry *Grid, int level) {
  LevelHierarchyEntry *ThisLevel;

  /* create a new LevelHierarchyEntry for the HierarchyEntry Grid
     and insert it into the head of the linked list (LevelArray[level]). */

  ThisLevel = new LevelHierarchyEntry;
  ThisLevel->GridData = Grid->GridData;
  if (Grid->GridData != NULL) {
    Grid->GridData->SetLevel(level);
  }
  ThisLevel->NextGridThisLevel = LevelArray[level];
  ThisLevel->GridHierarchyEntry = Grid;
  LevelArray[level] = ThisLevel;

  /* recursively call this for the next grid on this level. */

  if (Grid->NextGridThisLevel != NULL)
    AddLevel(LevelArray, Grid->NextGridThisLevel, level);

  /* ... and then descend the tree. */

  if (Grid->NextGridNextLevel != NULL)
    AddLevel(LevelArray, Grid->NextGridNextLevel, level + 1);
}
