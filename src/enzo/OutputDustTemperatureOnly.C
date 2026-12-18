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

Eint Group_WriteAllData(char *basename, Eint filenumber, HierarchyEntry *TopGrid,
                        TopGridData &MetaData, ExternalBoundary *Exterior,
#ifdef TRANSFER
                        ImplicitProblemABC *ImplicitSolver,
#endif
                        FLOAT WriteTime = -1, Eint CheckpointDump = FALSE);

Eint RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level);
#ifdef TRANSFER
Eint RadiativeTransferReadParameters(FILE *fptr);
#endif

Eint OutputDustTemperatureOnly(char *ParameterFile, LevelHierarchyEntry *LevelArray[],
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

  /* Determine the parameter name prefix */

  char *cptr;
  Eint DumpNumber;
  char DumpName[MAX_LINE_LENGTH];
  char NumberString[MAX_LINE_LENGTH];
  if ((cptr = strstr(ParameterFile, MetaData.DataDumpName))) {
    enzo::copy_str(DumpName, MetaData.DataDumpName);
  } else if ((cptr = strstr(ParameterFile, MetaData.RestartDumpName))) {
    enzo::copy_str(DumpName, MetaData.RestartDumpName);
  } else if ((cptr = strstr(ParameterFile, MetaData.RedshiftDumpName))) {
    enzo::copy_str(DumpName, MetaData.RedshiftDumpName);
  } else
    ENZO_FAIL("Cannot determine output type.");

  /* Extract output number */

  strncpy(NumberString, ParameterFile + 2, 4);
  NumberString[4] = '\0';
  DumpNumber = atoi(NumberString);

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
  OutputDustTemperature = -1;

  Group_WriteAllData(DumpName, DumpNumber, TopGrid, MetaData, &Exterior
#ifdef TRANSFER
                     ,
                     ImplicitSolver
#endif
  );

  return SUCCESS;
}
