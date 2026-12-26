/***********************************************************************
/
/  COMPUTE THE COOLING TIME AND OUTPUT
/
/  written by: John Wise
/  date:       April, 2011
/  modified1:  
/
/  PURPOSE:
/
************************************************************************/
#include "preincludes.h"

#include <stdlib.h>
#include <string.h>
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
#ifdef TRANSFER
#include "ImplicitProblemABC.h"
#endif
#include "CosmologyParameters.h"
#include "DumpPathHelpers.h"

int RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level);

// Compute and write only the cooling time field for an existing snapshot dump
// specified by `ParameterFile`, using `LevelArray`, `TopGrid`, `MetaData`,
// `Exterior`, and (under TRANSFER) `ImplicitSolver`. Rebuilds level 0 when
// running in parallel without ParallelRootGridIO, sets OutputCoolingTime = -1
// so the flag does not persist into the written parameter file, and invokes
// collective Group_WriteAllData across all MPI ranks. Returns SUCCESS (aborts
// via ENZO_FAIL if ParameterFile cannot be parsed).
int OutputCoolingTimeOnly(char *ParameterFile, LevelHierarchyEntry *LevelArray[],
                          HierarchyEntry *TopGrid, TopGridData &MetaData, ExternalBoundary &Exterior
#ifdef TRANSFER
                          ,
                          ImplicitProblemABC *ImplicitSolver
#endif
) {

  /* Exit if OutputCoolingTime is already on. */

  if (OutputCoolingTime == TRUE) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("OutputCoolingTime is already on.  Change to 0 in {} to recompute.\n",
                  ParameterFile);
    return SUCCESS;
  }

  /* Determine the parameter name prefix and output number */

  int DumpNumber = 0;
  char DumpName[MAX_LINE_LENGTH];
  const char *DumpDir = NULL;
  if (!enzo::io::ParseExistingDumpParameterPath(ParameterFile, MetaData, DumpName, DumpNumber,
                                                DumpDir)) {
    ENZO_FAIL("Cannot determine output type.");
  }

  /* If we're not using parallel root grid I/O and we're parallel, we
     need to rebuild the hierarchy with the multiple root grids. */

  if (!ParallelRootGridIO && NumberOfProcessors > 1)
    RebuildHierarchy(&MetaData, LevelArray, 0);

  // Negative number to indicate that this won't propagate to the
  // parameter, and only compute the cooling time.
  OutputCoolingTime = -1;

  Group_WriteAllData(DumpName, DumpNumber, TopGrid, MetaData, &Exterior,
#ifdef TRANSFER
                     ImplicitSolver,
#endif
                     -1, FALSE, DumpDir);

  return SUCCESS;
}
