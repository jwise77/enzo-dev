/***********************************************************************
/
/  COMPUTE THE DUST TEMPERATURE AND OUTPUT
/
/  written by: John Wise
/  date:       October, 2011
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

// Recomputes and outputs dust temperatures from an existing restart dump without
// advancing the simulation. Parses DumpName/DumpNumber/DumpDir from ParameterFile,
// rebuilds the root hierarchy for serial-root parallel runs if needed, sets the
// transient OutputDustTemperature = -1 sentinel, and writes via Group_WriteAllData.
// Collective across all MPI ranks; exits early if OutputDustTemperature == TRUE.
int OutputDustTemperatureOnly(char *ParameterFile, LevelHierarchyEntry *LevelArray[],
                              HierarchyEntry *TopGrid, TopGridData &MetaData,
                              ExternalBoundary &Exterior
#ifdef TRANSFER
                              ,
                              ImplicitProblemABC *ImplicitSolver
#endif
) {

  /* Exit if OutputDustTemperature is already on. */

  if (OutputDustTemperature == TRUE) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("OutputDustTemperature is already on.  Change to 0 in {} to recompute.\n",
                  ParameterFile);
    return SUCCESS;
  }

  if (MetalCooling == FALSE)
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("Metal cooling is OFF.  Dust temperatures may be inaccurate.\n");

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
  OutputDustTemperature = -1;

  Group_WriteAllData(DumpName, DumpNumber, TopGrid, MetaData, &Exterior,
#ifdef TRANSFER
                     ImplicitSolver,
#endif
                     -1, FALSE, DumpDir);

  return SUCCESS;
}
