/***********************************************************************
/
/  COMPUTE THE POTENTIAL FIELD AND OUTPUT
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
#include "LevelHierarchy.h"
#include "FastSiblingLocator.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#ifdef TRANSFER
#include "ImplicitProblemABC.h"
#endif
#include "CosmologyParameters.h"

Eint GenerateGridArray(LevelHierarchyEntry *LevelArray[], Eint level, HierarchyEntry **Grids[]);

Eint Group_WriteAllData(char *basename, Eint filenumber, HierarchyEntry *TopGrid,
                        TopGridData &MetaData, ExternalBoundary *Exterior,
#ifdef TRANSFER
                        ImplicitProblemABC *ImplicitSolver,
#endif
                        FLOAT WriteTime = -1, Eint CheckpointDump = FALSE);

Eint RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level);
#ifdef FAST_SIB
Eint CreateSiblingList(HierarchyEntry **Grids, Eint NumberOfGrids, SiblingGridList *SiblingList,
                       Eint StaticLevelZero, TopGridData *MetaData, Eint level);
Eint PrepareDensityField(LevelHierarchyEntry *LevelArray[], Eint level, TopGridData *MetaData,
                         FLOAT When, SiblingGridList **SiblingGridListStorage);
#else   // !FAST_SIB
Eint PrepareDensityField(LevelHierarchyEntry *LevelArray[], Eint level, TopGridData *MetaData,
                         FLOAT When);
#endif  // end FAST_SIB

Eint OutputPotentialFieldOnly(char *ParameterFile, LevelHierarchyEntry *LevelArray[],
                              HierarchyEntry *TopGrid, TopGridData &MetaData,
                              ExternalBoundary &Exterior,
#ifdef TRANSFER
                              ImplicitProblemABC *ImplicitSolver,
#endif
                              Eint OutputDM) {

  Eint level;
  const Real When = 0.5;
  LevelHierarchyEntry *Temp;
  HierarchyEntry **Grids;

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

  enzo::append_str(MetaData.GlobalDir, MAX_LINE_LENGTH, "/GravPotential");

  WritePotential = TRUE;
  CopyGravPotential = TRUE;
  OutputParticleTypeGrouping = FALSE;

  /* Add the potential field pointer to BaryonField and field names */

  Eint TypesToAdd[] = {GravPotential};
  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
    for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel)
      Temp->GridData->AddFields(TypesToAdd, 1);

  Exterior.AddField(GravPotential);

  Eint n = LevelArray[0]->GridData->ReturnNumberOfBaryonFields();
  DataLabel[n - 1] = "PotentialField";

  /* If we're not using parallel root grid I/O and we're parallel, we
     need to rebuild the hierarchy with the multiple root grids. */

  if (!ParallelRootGridIO && NumberOfProcessors > 1)
    RebuildHierarchy(&MetaData, LevelArray, 0);

  /* Compute the potential field on all levels */
  SiblingGridList *SiblingGridListStorage[MAX_DEPTH_OF_HIERARCHY];
  for (Eint level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    SiblingGridListStorage[level] = NULL;
  }

  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    if (LevelArray[level] != NULL) {
#ifdef FAST_SIB
      Eint NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);
      SiblingGridList *SiblingList = new SiblingGridList[NumberOfGrids];
      CreateSiblingList(Grids, NumberOfGrids, SiblingList, FALSE, &MetaData, level);
      SiblingGridListStorage[level] = SiblingList;
      PrepareDensityField(LevelArray, level, &MetaData, When, SiblingGridListStorage);
      delete[] SiblingList;
      delete[] Grids;
#else
      PrepareDensityField(LevelArray, level, &MetaData, When);
#endif

      if (level > 0)
        for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel) {
          Temp->GridData->SolveForPotential(level);
        }  // ENDFOR grids

    }  // ENDIF grids on level
  }  // ENDFOR levels

  WritePotential = FALSE;
  CopyGravPotential = FALSE;

  if (OutputDM == TRUE)
    OutputSmoothedDarkMatter = -2;

  Group_WriteAllData(DumpName, DumpNumber, TopGrid, MetaData, &Exterior
#ifdef TRANSFER
                     ,
                     ImplicitSolver
#endif
  );

  return SUCCESS;
}
