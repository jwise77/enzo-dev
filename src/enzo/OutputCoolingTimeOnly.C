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
#ifdef TRANSFER
int RadiativeTransferReadParameters(FILE *fptr);
#endif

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

  /* Initialize radiative transfer parameters, if needed */

#ifdef TRANSFER
  FILE *fptr;

  if ((fptr = fopen(ParameterFile, "r")) == NULL) {
    ENZO_VFAIL("Error opening ParameterFile {}\n", ParameterFile)
  }

  RadiativeTransferReadParameters(fptr);

  fclose(fptr);
#endif /* TRANSFER */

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
