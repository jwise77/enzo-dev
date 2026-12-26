/***********************************************************************
/
/  SetSubgridMarker FUNCTION
/
/  written by: Tom Abel
/  date:       August 2004
/  modified1:  John Wise, April 2010 - sets ghost zones with sibling 
/              grids.  If no sibling, set it to the parent grid.
/
/  PURPOSE: Set the SubgridMarker field for all grids on finer 
/           levels than this one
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
#include "RadiativeTransferRayTables.h"
#include "FastSiblingLocator.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "communication.h"

int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);
int FastSiblingLocatorInitialize(ChainingMeshStructure *Mesh, int Rank, int TopGridDims[]);
int FastSiblingLocatorFinalize(ChainingMeshStructure *Mesh);

int SetSubgridMarker(TopGridData &MetaData, LevelHierarchyEntry *LevelArray[], int level,
                     int UpdateReplicatedGridsOnly);

namespace {
int g_subgrid_marker_dirty_level = MAX_DEPTH_OF_HIERARCHY;
}  // namespace

void MarkSubgridMarkerDirtyFromLevel(int level) noexcept {
  const int l = (level < 0) ? 0 : level;
  if (l < g_subgrid_marker_dirty_level) {
    g_subgrid_marker_dirty_level = l;
  }
  enzo_rt::InvalidateSubgridMarkerDeviceCacheFromLevel(l);
}

int EnsureSubgridMarkerValid(TopGridData &MetaData, LevelHierarchyEntry *LevelArray[]) {
  if (!RadiativeTransfer) {
    g_subgrid_marker_dirty_level = MAX_DEPTH_OF_HIERARCHY;
    return SUCCESS;
  }
  if (g_subgrid_marker_dirty_level >= MAX_DEPTH_OF_HIERARCHY) {
    return SUCCESS;
  }
  const int dirty_lvl = g_subgrid_marker_dirty_level;
  g_subgrid_marker_dirty_level = MAX_DEPTH_OF_HIERARCHY;
  return SetSubgridMarker(MetaData, LevelArray, dirty_lvl, FALSE);
}

int SetSubgridMarker(TopGridData &MetaData, LevelHierarchyEntry *LevelArray[], int level,
                     int UpdateReplicatedGridsOnly) {
  if (!RadiativeTransfer)
    return SUCCESS;

  if (!UpdateReplicatedGridsOnly && enzo::max(level, 0) <= g_subgrid_marker_dirty_level) {
    g_subgrid_marker_dirty_level = MAX_DEPTH_OF_HIERARCHY;
  }

  int i, grid1, grid2, StartLevel;
  HierarchyEntry *Subgrid;

  ChainingMeshStructure ChainingMesh;
  SiblingGridList SiblingList;
  HierarchyEntry **Grids[MAX_DEPTH_OF_HIERARCHY];
  int NumberOfGrids[MAX_DEPTH_OF_HIERARCHY];
  char *UpdateMask[MAX_DEPTH_OF_HIERARCHY];

  /* Generate grid arrays for lookups */

  for (i = 0; i < MAX_DEPTH_OF_HIERARCHY; i++) {
    UpdateMask[i] = NULL;
    if (LevelArray[i] != NULL)
      NumberOfGrids[i] = GenerateGridArray(LevelArray, i, &Grids[i]);
    else
      NumberOfGrids[i] = 0;
  }

  // Initialize SubgridMarker only on root grid
  if (level == 0 && NumberOfGrids[0] > 0) {
    const int n0 = NumberOfGrids[0];
#ifdef _OPENMP
#pragma omp parallel for if (n0 > 1) schedule(dynamic, 1)
#endif
    for (int g0 = 0; g0 < n0; g0++)
      Grids[0][g0]->GridData->SetSubgridMarkerFromSubgrid(NULL);
  }

  StartLevel = enzo::max(level, 0);

  /* Generate update masks.  Only update the replicated grids (in the
     RT load balancing) if the argument UpdateReplicatedGridsOnly is
     true. */

  int temp_proc, ori_proc;

  if (UpdateReplicatedGridsOnly) {
    for (i = StartLevel; i < MAX_DEPTH_OF_HIERARCHY - 1; i++) {
      if (NumberOfGrids[i] > 0) {
        UpdateMask[i] = new char[NumberOfGrids[i]];
        for (grid1 = 0; grid1 < NumberOfGrids[i]; grid1++) {
          temp_proc = Grids[i][grid1]->GridData->ReturnProcessorNumber();
          ori_proc = Grids[i][grid1]->GridData->ReturnOriginalProcessorNumber();
          UpdateMask[i][grid1] = (temp_proc != ori_proc) ? TRUE : FALSE;
        }  // ENDFOR grids
      }  // ENDIF grids>0
    }  // ENDFOR level
  } else {
    for (i = StartLevel; i < MAX_DEPTH_OF_HIERARCHY - 1; i++) {
      if (NumberOfGrids[i] > 0) {
        UpdateMask[i] = new char[NumberOfGrids[i]];
        for (grid1 = 0; grid1 < NumberOfGrids[i]; grid1++)
          UpdateMask[i][grid1] = TRUE;
      }  // ENDIF grids>0
    }  // ENDFOR level
  }  // ENDELSE

  for (i = StartLevel; i < MAX_DEPTH_OF_HIERARCHY - 1; i++) {
    const int nlev = NumberOfGrids[i];
    if (nlev == 0)
      continue;

    /* Initialize and fill out the fast sibling chaining mesh. */

    FastSiblingLocatorInitialize(&ChainingMesh, MetaData.TopGridRank, MetaData.TopGridDims);
    {
      std::vector<grid *> lev_ptrs(static_cast<std::size_t>(nlev));
      for (grid1 = 0; grid1 < nlev; grid1++)
        lev_ptrs[static_cast<std::size_t>(grid1)] = Grids[i][grid1]->GridData;
      FastSiblingLocatorAddGrids(&ChainingMesh, lev_ptrs.data(), nlev);
    }

    /* 1. First the grid marks itself */

#ifdef _OPENMP
    const int sm_chunk = (nlev >= 64) ? 16 : 1;
#pragma omp parallel for if (nlev > 1) schedule(dynamic, sm_chunk)
#endif
    for (grid1 = 0; grid1 < nlev; grid1++) {
      if (UpdateMask[i][grid1]) {
        Grids[i][grid1]->GridData->CheckForOverlap(
            Grids[i][grid1]->GridData, MetaData.LeftFaceBoundaryCondition,
            MetaData.RightFaceBoundaryCondition, &grid::SetSubgridMarkerFromSibling);
      }
    }

    /* 2. Mark the parent in the ghost zones.  MOVED: after the grid
       loop to include SubgridMarker in parent's ghost zones. */

    /******************************************************************
      Some of the ghost zones might be covered by grids other than
      siblings and parents in the situation when the parent and child
      boundaries match.  Thus the ghost zones will be some other
      coarse grid.  Instead of searching through the grids again, this
      information is in the ghost zones of the parent's SubgridMarker,
      which may be on a different processor.  Retrieve these values.
    *******************************************************************/

    if (i > 0) {
      bool any_remote_parent = false;
      if (NumberOfProcessors > 1) {
        for (grid1 = 0; grid1 < nlev; grid1++) {
          if (UpdateMask[i][grid1] &&
              Grids[i][grid1]->GridData->ReturnProcessorNumber() !=
                  Grids[i][grid1]->ParentGrid->GridData->ReturnProcessorNumber()) {
            any_remote_parent = true;
            break;
          }
        }
      }

      if (!any_remote_parent) {
        CommunicationDirection = COMMUNICATION_SEND;
#ifdef _OPENMP
#pragma omp parallel for if (nlev > 1) schedule(dynamic, sm_chunk)
#endif
        for (grid1 = 0; grid1 < nlev; grid1++) {
          if (UpdateMask[i][grid1] &&
              Grids[i][grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
            Grids[i][grid1]->GridData->SetSubgridMarkerFromParent(
                Grids[i][grid1]->ParentGrid->GridData, i);
          }
        }
      } else {
        /* First stage: Post receives */

        CommunicationDirection = COMMUNICATION_POST_RECEIVE;
        CommunicationReceiveIndex = 0;
        for (grid1 = 0; grid1 < nlev; grid1++) {
          if (UpdateMask[i][grid1])
            Grids[i][grid1]->GridData->SetSubgridMarkerFromParent(
                Grids[i][grid1]->ParentGrid->GridData, i);
        }

        /* Second stage: Send data (remote serially, local in parallel) */

        CommunicationDirection = COMMUNICATION_SEND;
        for (grid1 = 0; grid1 < nlev; grid1++) {
          if (UpdateMask[i][grid1]) {
            const int gp = Grids[i][grid1]->GridData->ReturnProcessorNumber();
            const int pp = Grids[i][grid1]->ParentGrid->GridData->ReturnProcessorNumber();
            if (gp != pp)
              Grids[i][grid1]->GridData->SetSubgridMarkerFromParent(
                  Grids[i][grid1]->ParentGrid->GridData, i);
          }
        }
#ifdef _OPENMP
#pragma omp parallel for if (nlev > 1) schedule(dynamic, 1)
#endif
        for (grid1 = 0; grid1 < nlev; grid1++) {
          if (UpdateMask[i][grid1]) {
            const int gp = Grids[i][grid1]->GridData->ReturnProcessorNumber();
            const int pp = Grids[i][grid1]->ParentGrid->GridData->ReturnProcessorNumber();
            if (gp == pp && gp == MyProcessorNumber)
              Grids[i][grid1]->GridData->SetSubgridMarkerFromParent(
                  Grids[i][grid1]->ParentGrid->GridData, i);
          }
        }

        /* Third stage: Receive and process data */

        CommunicationReceiveHandler();

        /* In parallel, we need to convert the packed integers (stored
	 in the ghost zones of SubgridMarker) received during
	 communication into grid pointers if the parent is on a
	 different processor */

#ifdef _OPENMP
#pragma omp parallel for if (nlev > 1) schedule(dynamic, sm_chunk)
#endif
        for (grid1 = 0; grid1 < nlev; grid1++) {
          if (UpdateMask[i][grid1] &&
              Grids[i][grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
            Grids[i][grid1]->GridData->SubgridMarkerPostParallelGZ(
                Grids[i][grid1]->ParentGrid->GridData, Grids, NumberOfGrids);
          }
        }
      }

    }  // ENDIF level > 0

    /* 3. Mark subgrids next */

#ifdef _OPENMP
#pragma omp parallel for if (nlev > 1) schedule(dynamic, sm_chunk) private(Subgrid)
#endif
    for (grid1 = 0; grid1 < nlev; grid1++) {
      if (UpdateMask[i][grid1]) {
        Subgrid = Grids[i][grid1]->NextGridNextLevel;
        while (Subgrid != NULL) {
          Grids[i][grid1]->GridData->SetSubgridMarkerFromSubgrid(Subgrid->GridData);
          Subgrid = Subgrid->NextGridThisLevel;
        }  // ENDWHILE Subgrid
      }  // ENDIF UpdateMask
    }

    /* 4. Mark ghost zones with any siblings for level>0 because we
       have to treat the domain boundaries differntly */

#ifdef _OPENMP
#pragma omp parallel for if (nlev > 1) schedule(dynamic, sm_chunk) private(grid2, SiblingList)
#endif
    for (grid1 = 0; grid1 < nlev; grid1++) {
      if (UpdateMask[i][grid1] &&
          Grids[i][grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        /* Get a list of possible siblings from the chaining mesh */

        Grids[i][grid1]->GridData->FastSiblingLocatorFindSiblings(
            &ChainingMesh, &SiblingList, MetaData.LeftFaceBoundaryCondition,
            MetaData.RightFaceBoundaryCondition);

        for (grid2 = 0; grid2 < SiblingList.NumberOfSiblings; grid2++)
          if (Grids[i][grid1]->GridData != SiblingList.GridList[grid2])
            Grids[i][grid1]->GridData->CheckForOverlap(
                SiblingList.GridList[grid2], MetaData.LeftFaceBoundaryCondition,
                MetaData.RightFaceBoundaryCondition, &grid::SetSubgridMarkerFromSibling);

        delete[] SiblingList.GridList;

      }  // ENDIF UpdateMask
    }

#define NO_DEBUG
#ifdef DEBUG
    for (LevelHierarchyEntry *Temp = LevelArray[i]; Temp; Temp = Temp->NextGridThisLevel) {
      Temp->GridData->CheckSubgridMarker();
    }
#endif

    FastSiblingLocatorFinalize(&ChainingMesh);

  }  // ENDFOR levels

  /* Cleanup */

  for (i = 0; i < MAX_DEPTH_OF_HIERARCHY; i++) {
    if (LevelArray[i] != NULL)
      delete[] Grids[i];
    if (UpdateMask[i] != NULL)
      delete[] UpdateMask[i];
  }

  enzo_rt::InvalidateSubgridMarkerDeviceCacheFromLevel(StartLevel);

  return SUCCESS;
}
