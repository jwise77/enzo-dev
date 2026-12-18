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

Eint RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level);
Eint Group_WriteAllData(char *basename, Eint filenumber, HierarchyEntry *TopGrid,
                        TopGridData &MetaData, ExternalBoundary *Exterior,
#ifdef TRANSFER
                        ImplicitProblemABC *ImplicitSolver,
#endif
                        FLOAT WriteTime = -1, Eint RestartDump = FALSE);

Eint OutputSmoothedDarkMatterOnly(char *ParameterFile, LevelHierarchyEntry *LevelArray[],
                                  HierarchyEntry *TopGrid, TopGridData &MetaData,
                                  ExternalBoundary &Exterior
#ifdef TRANSFER
                                  ,
                                  ImplicitProblemABC *ImplicitSolver
#endif
) {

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

  // Negative number means that it'll be reset to zero after
  // calculating the DM field so it doesn't propagate to later runs
  if (OutputSmoothedDarkMatter == FALSE)
    OutputSmoothedDarkMatter = -2;

  Group_WriteAllData(DumpName, DumpNumber, TopGrid, MetaData, &Exterior
#ifdef TRANSFER
                     ,
                     ImplicitSolver
#endif
  );

  return SUCCESS;
}
