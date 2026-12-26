/***********************************************************************
/
/  COMPUTE THE SMOOTHED DM FIELD AND OUTPUT
/
/  written by: John Wise
/  date:       May, 2010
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

/* Standalone post-processing driver: parse ParameterFile for dump path/number,
   rebuild the root hierarchy in parallel when !ParallelRootGridIO, enable
   OutputSmoothedDarkMatter = -2 for this dump only if disabled, and invoke
   Group_WriteAllData to output the smoothed dark-matter density field. */
int OutputSmoothedDarkMatterOnly(char *ParameterFile, LevelHierarchyEntry *LevelArray[],
                                 HierarchyEntry *TopGrid, TopGridData &MetaData,
                                 ExternalBoundary &Exterior
#ifdef TRANSFER
                                 ,
                                 ImplicitProblemABC *ImplicitSolver
#endif
) {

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

  // Negative number means that it'll be reset to zero after
  // calculating the DM field so it doesn't propagate to later runs
  if (OutputSmoothedDarkMatter == FALSE)
    OutputSmoothedDarkMatter = -2;

  Group_WriteAllData(DumpName, DumpNumber, TopGrid, MetaData, &Exterior,
#ifdef TRANSFER
                     ImplicitSolver,
#endif
                     -1, FALSE, DumpDir);

  return SUCCESS;
}
