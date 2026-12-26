/***********************************************************************
/
/  REDUCE FRAGMENTATION FUNCTION
/
/  written by: Greg Bryan
/  date:       February, 1999
/  modified1:
/
/  PURPOSE:
/    This routine deletes the hierarchy and rereads it, hopefully
/    reducing memory fragmentation in the process.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */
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
#include "LevelHierarchy.h"
#include "CosmologyParameters.h"
#include "CommunicationUtilities.h"

/* function prototypes */

int Group_ReadAllData(char *filename, HierarchyEntry *TopGrid, TopGridData &tgd,
                      ExternalBoundary *Exterior, Real *Initialdt, bool ReadParticlesOnly = false);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);
char LastFileNameWritten[MAX_LINE_LENGTH];
int CopyOverlappingZones(grid *CurrentGrid, TopGridData *MetaData,
                         LevelHierarchyEntry *LevelArray[], int level);
int RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);

/*  function */

// Frees all grids and hierarchy nodes in LevelArray (preserving &TopGrid), reloads the
// latest checkpoint LastFileNameWritten via Group_ReadAllData, re-applies level-0 external
// and 3-phase non-blocking CopyOverlappingZones boundaries, and rebuilds finer AMR levels
// via RebuildHierarchy to compact heap fragmentation. Collective across all MPI ranks.
int ReduceFragmentation(HierarchyEntry &TopGrid, TopGridData &MetaData, ExternalBoundary *Exterior,
                        LevelHierarchyEntry *LevelArray[]) {
  /* Declarations. */

  int level;
  LevelHierarchyEntry *Previous, *Temp;
  Real dummy;
  /* Delete hierarchy, level array data and grids themselves. */

  enzo::print(stderr, "Fragmentation reduction: deleting...");
  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    Temp = LevelArray[level];
    while (Temp != NULL) {
      /* Delete grid itself. */

      delete Temp->GridData;

      /* Delete hierarchy entry except the top one. */

      if (Temp->GridHierarchyEntry != &TopGrid)
        delete Temp->GridHierarchyEntry;

      Previous = Temp;
      Temp = Temp->NextGridThisLevel;

      /* Delete previous level hierarchy entry. */

      delete Previous;
    }
  }

  /* Reload data (unfortunately also reads in ExternalBoundary). */

  enzo::print(stderr, "reading {}...", LastFileNameWritten);
  CommunicationBarrier();
  if (Group_ReadAllData(LastFileNameWritten, &TopGrid, MetaData, Exterior, &dummy) == FAIL) {
    ENZO_VFAIL("Error reloading data: {}\n", LastFileNameWritten)
  }
  AddLevel(LevelArray, &TopGrid, 0);
  enzo::print(stderr, "done\n");

  /* Set top grid boundary conditions (3-phase non-blocking CopyOverlappingZones). */

  for (Temp = LevelArray[0]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
    if (Temp->GridData->SetExternalBoundaryValues(Exterior) == FAIL) {
      ENZO_FAIL("Error in grid->SetExternalBoundaryValues.\n");
    }
  }
  CommunicationDirection = COMMUNICATION_POST_RECEIVE;
  for (Temp = LevelArray[0]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
    if (CopyOverlappingZones(Temp->GridData, &MetaData, LevelArray, 0) == FAIL) {
      ENZO_FAIL("Error in CopyOverlappingZones (POST_RECEIVE).\n");
    }
  }
  CommunicationDirection = COMMUNICATION_SEND;
  for (Temp = LevelArray[0]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
    if (CopyOverlappingZones(Temp->GridData, &MetaData, LevelArray, 0) == FAIL) {
      ENZO_FAIL("Error in CopyOverlappingZones (SEND).\n");
    }
  }
  if (NumberOfProcessors > 1) {
    if (CommunicationReceiveHandler() == FAIL) {
      ENZO_FAIL("CommunicationReceiveHandler() error in ReduceFragmentation.\n");
    }
  }
  CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

  /* Rebuild the grids from level 0. */

  if (RebuildHierarchy(&MetaData, LevelArray, 0) == FAIL) {
    ENZO_FAIL("Error in RebuildHierarchy.\n");
  }

  return SUCCESS;
}
