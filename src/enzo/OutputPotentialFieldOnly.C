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
#include "LevelAdjacencyCache.h"
#include "FastSiblingLocator.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#ifdef TRANSFER
#include "ImplicitProblemABC.h"
#endif
#include "CosmologyParameters.h"
#include "DumpPathHelpers.h"

int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);

int RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level);
int CreateSiblingList(HierarchyEntry **Grids, int NumberOfGrids, SiblingGridList *SiblingList,
                      int StaticLevelZero, TopGridData *MetaData, int level);
int PrepareDensityField(LevelHierarchyEntry *LevelArray[], int level, TopGridData *MetaData,
                        FLOAT When, SiblingGridList **SiblingGridListStorage);

// Post-processing driver (`enzo -g`) that computes the gravitational potential
// on all AMR levels at time offset `When = 0.5` and writes an output dump to
// `<MetaData.GlobalDir>/GravPotential`. Appends `GravPotential`
// ("PotentialField") to every grid and `Exterior`, rebuilds the level-0
// hierarchy if `!ParallelRootGridIO && NumberOfProcessors > 1`, constructs
// and frees per-level `SiblingGridList` tables around `PrepareDensityField` /
// `SolveForPotential`, and calls `Group_WriteAllData` (setting
// `OutputSmoothedDarkMatter = -2` when `OutputDM == TRUE`). Mutates
// `MetaData.GlobalDir`, `DataLabel`, and global output flags temporarily.
int OutputPotentialFieldOnly(char *ParameterFile, LevelHierarchyEntry *LevelArray[],
                             HierarchyEntry *TopGrid, TopGridData &MetaData,
                             ExternalBoundary &Exterior,
#ifdef TRANSFER
                             ImplicitProblemABC *ImplicitSolver,
#endif
                             int OutputDM) {

  int level;
  const Real When = 0.5;
  LevelHierarchyEntry *Temp;
  HierarchyEntry **Grids;

  /* Determine the parameter name prefix and output number */

  int DumpNumber = 0;
  char DumpName[MAX_LINE_LENGTH];
  const char *DumpDir = NULL;
  if (!enzo::io::ParseExistingDumpParameterPath(ParameterFile, MetaData, DumpName, DumpNumber,
                                                DumpDir)) {
    ENZO_FAIL("Cannot determine output type.");
  }

  enzo::append_str(MetaData.GlobalDir, MAX_LINE_LENGTH, "/GravPotential");

  WritePotential = TRUE;
  CopyGravPotential = TRUE;
  OutputParticleTypeGrouping = FALSE;

  /* Add the potential field pointer to BaryonField and field names */

  int TypesToAdd[] = {GravPotential};
  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
    for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel)
      Temp->GridData->AddFields(TypesToAdd, 1);

  Exterior.AddField(GravPotential);

  int n = LevelArray[0]->GridData->ReturnNumberOfBaryonFields();
  DataLabel[n - 1] = "PotentialField";

  /* If we're not using parallel root grid I/O and we're parallel, we
     need to rebuild the hierarchy with the multiple root grids. */

  if (!ParallelRootGridIO && NumberOfProcessors > 1)
    RebuildHierarchy(&MetaData, LevelArray, 0);

  /* Compute the potential field on all levels */
  SiblingGridList *SiblingGridListStorage[MAX_DEPTH_OF_HIERARCHY];
  int GridsPerLevel[MAX_DEPTH_OF_HIERARCHY];
  for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++) {
    SiblingGridListStorage[lvl] = NULL;
    GridsPerLevel[lvl] = 0;
  }

  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    if (LevelArray[level] != NULL) {
      int NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);
      GridsPerLevel[level] = NumberOfGrids;
      SiblingGridList *SiblingList = new SiblingGridList[NumberOfGrids]();
      CreateSiblingList(Grids, NumberOfGrids, SiblingList, FALSE, &MetaData, level);
      SiblingGridListStorage[level] = SiblingList;
      PrepareDensityField(LevelArray, level, &MetaData, When, SiblingGridListStorage);
      delete[] Grids;

      if (level > 0)
        for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel) {
          Temp->GridData->SolveForPotential(level);
        }  // ENDFOR grids

    }  // ENDIF grids on level
  }  // ENDFOR levels

  for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++) {
    if (SiblingGridListStorage[lvl] != NULL) {
      if (!ConsumeBorrowedSiblingList(SiblingGridListStorage[lvl])) {
        for (int g = 0; g < GridsPerLevel[lvl]; g++) {
          delete[] SiblingGridListStorage[lvl][g].GridList;
        }
      }
      delete[] SiblingGridListStorage[lvl];
      SiblingGridListStorage[lvl] = NULL;
    }
  }

  WritePotential = FALSE;
  CopyGravPotential = FALSE;

  if (OutputDM == TRUE)
    OutputSmoothedDarkMatter = -2;

  Group_WriteAllData(DumpName, DumpNumber, TopGrid, MetaData, &Exterior,
#ifdef TRANSFER
                     ImplicitSolver,
#endif
                     -1, FALSE, DumpDir);

  return SUCCESS;
}
