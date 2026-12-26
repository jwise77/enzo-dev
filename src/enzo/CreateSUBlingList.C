
/*****************************************************************************
 *                                                                           *
 * Copyright 2005 David Collins, Rick Wagner                                 *
 * Copyright 2005 Laboratory for Computational Astrophysics                  *
 * Copyright 2005 Regents of the University of California                    *
 *                                                                           *
 * This software is released under the terms of the "Enzo Public License"    *
 * in the accompanying LICENSE file.                                         *
 *                                                                           *
 *****************************************************************************/
/***********************************************************************
/
/  CREATE SUBLINGLIST
/
/  written by: David Collins, Rick Wagner
/  date:       May, 2005
/  modified1:  February, 2010 by JHW (parallelized)
/
/
/  PURPOSE: Create a list, for each grid, of all grids on the next finer level
/           that share a face ONLY.
/           Note that this configuration does NOT recognize grids that are strict subgrids
/           AT ALL, so if you're running with fewer than 2 processors in each direction
/           AND periodic boundary conditions, there will be grids at the domain edge that may
/           cause conservation errors (since they'll both share a face AND be subgrids.)
/           In that case, the user will need to do some work to a.) get those grids included
/           in this list AND b.) avoid correcting that grid multiple times.  dcc.
/
/
************************************************************************/
#ifdef USE_MPI
#include "mpi.h"
#endif

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "FastSiblingLocator.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "CommunicationUtilities.h"
#include "mpi/EnzoMpiCollectives.h"

int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);

/*
 * CreateSUBlingList
 *
 * Purpose & pipeline role:
 *   Builds the per-grid SUBlingList on `level`, mapping each coarse grid to a
 *   linked list of all `level + 1` grids (owned by any MPI rank) that share an
 *   external face without being direct children. Used during flux correction to
 *   reconcile coarse-fine fluxes across neighboring subgrids.
 *
 * Face-sharing geometry & periodic boundary caveat:
 *   For each locally owned coarse grid, scans its `SiblingList` neighbors for a
 *   shared face and checks those neighbors' `NextGridNextLevel` children for a
 *   shared face with the coarse grid. Note: strict subgrids that also touch a
 *   periodic domain edge on < 2 processors per axis are not matched by sibling
 *   face checks and would require explicit handling to avoid conservation drift.
 *
 * Algorithm steps:
 *   Step 1: Build flat grid arrays on `level` and `level + 1` (early exit if
 *           `FluxCorrection == 0`).
 *   Step 2: Collect `(coarse_id, subling_id)` pairs for locally owned grids.
 *   Step 3: Gather counts and ID pairs across MPI ranks via `AsyncAllgather` and
 *           `MPI_Allgatherv`, overlapped with `SUBlingList` head initialization.
 *   Step 4: Populate `(*SUBlingList)[CoarseGrid]` linked lists from the global
 *           pairs and free temporary buffers.
 *
 * MPI & memory invariants:
 *   `SUBlingList` is replicated across all ranks; caller must free it with
 *   `DeleteSUBlingList`.
 */
int CreateSUBlingList(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level,
                      SiblingGridList SiblingList[], LevelHierarchyEntry ***SUBlingList) {
  int i, grid1, grid2, othergrid_id, count;
  int NumberOfGrids, NumberOfChildGrids, LocalNumberOfSUBlings, TotalNumberOfSUBlings = 0;
  LevelHierarchyEntry *NextEntry, *LastEntry;
  HierarchyEntry *NextGrid, *OtherGrid;
  HierarchyEntry **Grids, **ChildGrids;

  // Step 1: Build flat grid pointer arrays for level and level + 1.

  NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);
  NumberOfChildGrids = GenerateGridArray(LevelArray, level + 1, &ChildGrids);

  if (FluxCorrection == 0) {
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
      (*SUBlingList)[grid1] = NULL;
    return SUCCESS;
  }

  // Step 2: Collect (coarse_id, subling_id) pairs for locally owned coarse
  // grids into a growable packed buffer (2 ints per pair).

  const int SUBlingArrayIncr = 2 * NumberOfChildGrids;
  int SUBlingArraySize = SUBlingArrayIncr;
  int *SUBlingIDs = new int[SUBlingArraySize];

  int *GlobalSUBlingIDs = NULL;  // Complete list after MPI_Allgatherv
  int *NewList = NULL;           // Temporary list when reallocating

  count = 0;
  LocalNumberOfSUBlings = 0;
  for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
    if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      for (grid2 = 0; grid2 < SiblingList[grid1].NumberOfSiblings; grid2++) {
        // Not sure if the sibling list includes itself, so compare pointers
        if (Grids[grid1]->GridData != SiblingList[grid1].GridList[grid2]) {
          othergrid_id = SiblingList[grid1].GridList[grid2]->GetGridID();
          OtherGrid = Grids[othergrid_id];
          if (Grids[grid1]->GridData->CheckForSharedFace(
                  OtherGrid->GridData, MetaData->LeftFaceBoundaryCondition,
                  MetaData->RightFaceBoundaryCondition) == TRUE) {
            NextGrid = OtherGrid->NextGridNextLevel;
            while (NextGrid) {
              if (Grids[grid1]->GridData->CheckForSharedFace(
                      NextGrid->GridData, MetaData->LeftFaceBoundaryCondition,
                      MetaData->RightFaceBoundaryCondition) == TRUE) {
                LocalNumberOfSUBlings++;
                SUBlingIDs[count++] = grid1;
                SUBlingIDs[count++] = NextGrid->GridData->GetGridID();

                // If SUBlingIDs[] has become too large, allocate some
                // more memory
                if (count >= SUBlingArraySize) {
                  SUBlingArraySize += SUBlingArrayIncr;
                  NewList = new int[SUBlingArraySize];
                  memcpy(NewList, SUBlingIDs, count * sizeof(int));
                  delete[] SUBlingIDs;
                  SUBlingIDs = NewList;
                }  // ENDIF gridcount >= SUBlingArraySize

              }  // ENDIF SharedFace(grid/subgrid)
              NextGrid = NextGrid->NextGridThisLevel;
            }  // ENDWHILE NextGrid
          }  // ENDIF SharedFace(othergrid/grid)
        }  // ENDIF othergrid != grid
      }  // ENDFOR grid2
    }  // ENDIF MyProcessorNumber == ProcessorNumber
  }  // ENDFOR grid1

  // Step 3: Gather remote (coarse_id, subling_id) pairs across MPI ranks
  // (in serial, alias the local buffer directly).

  if (NumberOfProcessors == 1) {
    TotalNumberOfSUBlings = LocalNumberOfSUBlings;
    GlobalSUBlingIDs = SUBlingIDs;
  }

  // Parallel
  else {
#ifdef USE_MPI

    /* First gather the number of SUBlings on each processor to all
       processors. */

    int *SharedListCount = new int[NumberOfProcessors];
    int *MPI_SharedListCount = new int[NumberOfProcessors];
    int *MPI_SharedListDisplacements = new int[NumberOfProcessors];
    int SendCount;

    enzo::mpi::AsyncAllgather<int> count_gather;
    count_gather.start(&LocalNumberOfSUBlings, 1, SharedListCount, MPI_COMM_WORLD);

    /* Overlap head-pointer initialization with count gather. */
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
      (*SUBlingList)[grid1] = NULL;

    count_gather.wait();

    /* Create a global displacement array and get all SUBling IDs across
     processors.  Remember that we're passing 2 integers (coarse grid ID
     and SUBling ID) per entry. */

    TotalNumberOfSUBlings = 0;
    for (i = 0; i < NumberOfProcessors; i++) {
      MPI_SharedListDisplacements[i] = 2 * TotalNumberOfSUBlings;
      TotalNumberOfSUBlings += SharedListCount[i];
      MPI_SharedListCount[i] = 2 * SharedListCount[i];
    }

    GlobalSUBlingIDs = new int[2 * TotalNumberOfSUBlings];
    SendCount = 2 * LocalNumberOfSUBlings;

    MPI_Allgatherv(SUBlingIDs, SendCount, enzo::mpi_type<int>(), GlobalSUBlingIDs,
                   MPI_SharedListCount, MPI_SharedListDisplacements, enzo::mpi_type<int>(),
                   MPI_COMM_WORLD);

    /* Cleanup */

    delete[] SharedListCount;
    delete[] MPI_SharedListCount;
    delete[] MPI_SharedListDisplacements;

#endif /* USE_MPI */
  }  // ENDELSE (NumberOfProcessors == 1)

  // Step 4: Populate (*SUBlingList)[CoarseGrid] linked lists from the global
  // (coarse_id, subling_id) pairs.

  int CoarseGrid, SUBling;
  //*SUBlingList = new LevelHierarchyEntry*[NumberOfGrids];
  NextEntry = NULL;
  LastEntry = NULL;

  if (NumberOfProcessors == 1) {
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
      (*SUBlingList)[grid1] = NULL;
  }

  for (i = 0; i < TotalNumberOfSUBlings; i++) {
    CoarseGrid = GlobalSUBlingIDs[2 * i];
    SUBling = GlobalSUBlingIDs[2 * i + 1];

    // If a SUBling already exists, insert after the head node
    if ((*SUBlingList)[CoarseGrid] != NULL) {
      LastEntry = (*SUBlingList)[CoarseGrid]->NextGridThisLevel;
      (*SUBlingList)[CoarseGrid]->NextGridThisLevel = new LevelHierarchyEntry;
      NextEntry = (*SUBlingList)[CoarseGrid]->NextGridThisLevel;
    }

    // If no SUBling, create the head node
    else {
      LastEntry = NULL;
      (*SUBlingList)[CoarseGrid] = new LevelHierarchyEntry;
      NextEntry = (*SUBlingList)[CoarseGrid];
    }

    NextEntry->GridHierarchyEntry = ChildGrids[SUBling];
    NextEntry->GridData = ChildGrids[SUBling]->GridData;
    NextEntry->NextGridThisLevel = LastEntry;
  }  // ENDFOR grid1

  /* Cleanup */

  if (NumberOfProcessors > 1)
    delete[] GlobalSUBlingIDs;
  delete[] SUBlingIDs;
  delete[] Grids;
  delete[] ChildGrids;

  return SUCCESS;
}
