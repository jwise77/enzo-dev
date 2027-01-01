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
#include "EnzoLevelPipeline.h"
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
#include "LevelAdjacencyCache.h"
#include "communication.h"

int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);
int CreateSiblingList(HierarchyEntry **Grids, int NumberOfGrids, SiblingGridList *SiblingList,
                      int StaticLevelZero, TopGridData *MetaData, int level);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);
int FastSiblingLocatorInitialize(ChainingMeshStructure *Mesh, int Rank, int TopGridDims[]);
int FastSiblingLocatorFinalize(ChainingMeshStructure *Mesh);

int SetSubgridMarker(TopGridData &MetaData, LevelHierarchyEntry *LevelArray[], int level,
                     int UpdateReplicatedGridsOnly);

namespace {
int g_subgrid_marker_dirty_level = MAX_DEPTH_OF_HIERARCHY;

struct CoarseGridArrayEntry {
  std::vector<HierarchyEntry *> arr;
  LevelHierarchyEntry *head = nullptr;
  std::uint64_t sib_epoch = 0u;
  std::uint64_t head_inst = 0u;
};
CoarseGridArrayEntry g_coarse_grid_cache[MAX_DEPTH_OF_HIERARCHY];
}  // namespace

void MarkSubgridMarkerDirtyFromLevel(int level) noexcept {
  const int l = (level < 0) ? 0 : level;
  if (l < g_subgrid_marker_dirty_level) {
    g_subgrid_marker_dirty_level = l;
  }
  for (int cl = l; cl < MAX_DEPTH_OF_HIERARCHY; ++cl) {
    g_coarse_grid_cache[cl].head = nullptr;
    g_coarse_grid_cache[cl].sib_epoch = 0u;
    g_coarse_grid_cache[cl].head_inst = 0u;
  }
  enzo_rt::InvalidateSubgridMarkerDeviceCacheFromLevel(l);
}

/*
 * Rebuilds SubgridMarker from g_subgrid_marker_dirty_level downward if any
 * level was marked dirty since the last update (or clears the watermark when
 * RadiativeTransfer is disabled). Must be called collectively across MPI ranks
 * whenever a rebuild is triggered.
 */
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

/*
 * Purpose: Populates the SubgridMarker cell field across hierarchy levels
 *   >= max(level, 0) for radiative transfer ray tracing, recording on each cell
 *   the finest local, sibling, or parent grid pointer covering that cell.
 *
 * Discretization & Coupling: Uses a per-level FastSiblingLocator chaining mesh
 *   and four assignment passes (self, parent ghost fallback, finer child
 *   subgrids, and sibling ghost overlap via CheckForOverlap with domain
 *   LeftFaceBoundaryCondition/RightFaceBoundaryCondition). Coordinates and
 *   ghost zones use code length units.
 *
 * Algorithm Steps:
 *   Step 1: Build per-level grid pointer arrays (GenerateGridArray) and reset
 *     root-level SubgridMarker to self when starting from level 0.
 *   Step 2: Build per-level UpdateMask arrays (all grids, or only RT-replicated
 *     grids with ProcessorNumber != OriginalProcessorNumber when
 *     UpdateReplicatedGridsOnly is true).
 *   Step 3: For each active level, populate the chaining mesh and execute the
 *     four SubgridMarker assignment passes (self, parent GZs, subgrids,
 *     siblings).
 *   Step 4: Release temporary level arrays and invalidate the RT device
 *     SubgridMarker cache from StartLevel downward.
 *
 * MPI / OpenMP / Device Invariants: Collective across MPI ranks when any grid's
 *   parent resides on a remote rank (three-stage CommunicationReceiveHandler
 *   exchange followed by SubgridMarkerPostParallelGZ pointer resolution).
 *   Per-level grid loops are OpenMP-parallelized; clears the dirty-level
 *   watermark when updating all grids from <= dirty_level.
 */
int SetSubgridMarker(TopGridData &MetaData, LevelHierarchyEntry *LevelArray[], int level,
                     int UpdateReplicatedGridsOnly) {
  if (!RadiativeTransfer)
    return SUCCESS;

  if (!UpdateReplicatedGridsOnly && enzo::max(level, 0) <= g_subgrid_marker_dirty_level) {
    g_subgrid_marker_dirty_level = MAX_DEPTH_OF_HIERARCHY;
  }

  int i, grid1, grid2, StartLevel;
  HierarchyEntry *Subgrid;

  ChainingMeshStructure ChainingMesh{};
  SiblingGridList SiblingList{};
  HierarchyEntry **Grids[MAX_DEPTH_OF_HIERARCHY];
  int NumberOfGrids[MAX_DEPTH_OF_HIERARCHY];
  char *UpdateMask[MAX_DEPTH_OF_HIERARCHY];

  // Step 1: Build per-level grid lookup arrays and reset root-level markers.
  // On single-rank runs (NumberOfProcessors == 1), parent grids are always local so
  // SubgridMarkerPostParallelGZ never runs and coarser levels (< StartLevel) are never read.

  StartLevel = enzo::max(level, 0);
  bool coarse_grids_loaded = (StartLevel == 0);
  bool owned_grid_arr[MAX_DEPTH_OF_HIERARCHY];

  for (i = 0; i < MAX_DEPTH_OF_HIERARCHY; i++) {
    Grids[i] = NULL;
    UpdateMask[i] = NULL;
    owned_grid_arr[i] = false;
    if (i >= StartLevel && LevelArray[i] != NULL) {
      NumberOfGrids[i] = GenerateGridArray(LevelArray, i, &Grids[i]);
      owned_grid_arr[i] = (Grids[i] != NULL);
    } else {
      NumberOfGrids[i] = 0;
    }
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

  // Step 2: Build update masks (restrict to RT-replicated grids if requested).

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

    // Step 3: On incremental rebuilds from StartLevel > 0, grids on StartLevel itself
    // were NOT modified (only StartLevel+1..Lmax were rebuilt). If every owned StartLevel
    // grid across all ranks already holds a populated SubgridMarker, its parent and sibling
    // ghost zones are invariant: reset active cells to `this` and restamp child subgrids in
    // one fused OpenMP pass, skipping Pass 2 (MPI parent GZ) & Pass 4 (siblings).
    bool start_level_active_only =
        (i == StartLevel && StartLevel > 0 && nlev > 1 && !UpdateReplicatedGridsOnly);
    if (start_level_active_only) {
      int loc_ok = 1;
      for (grid1 = 0; grid1 < nlev; grid1++) {
        grid *const g = Grids[i][grid1]->GridData;
        if (g->ReturnProcessorNumber() == MyProcessorNumber && !g->HasSubgridMarker()) {
          loc_ok = 0;
          break;
        }
      }
#ifdef USE_MPI
      if (NumberOfProcessors > 1) {
        int glb_ok = loc_ok;
        MPI_Allreduce(&loc_ok, &glb_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        loc_ok = glb_ok;
      }
#endif
      start_level_active_only = (loc_ok != 0);
    }
    if (start_level_active_only) {
#ifdef _OPENMP
      const int sm_chunk = (nlev >= 64) ? 16 : 1;
#pragma omp parallel for if (nlev > 1) schedule(dynamic, sm_chunk) private(Subgrid)
#endif
      for (grid1 = 0; grid1 < nlev; grid1++) {
        grid *const g = Grids[i][grid1]->GridData;
        if (g->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        g->ResetActiveSubgridMarkerToSelf();
        Subgrid = Grids[i][grid1]->NextGridNextLevel;
        while (Subgrid != NULL) {
          g->SetSubgridMarkerFromSubgrid(Subgrid->GridData);
          Subgrid = Subgrid->NextGridThisLevel;
        }
      }
      continue;
    }

    // Run the four SubgridMarker passes; reuse CreateSiblingList's cached
    // CSR sibling table on full-level updates instead of building a throwaway ChainingMesh.
    const bool use_cached_siblings = (!UpdateReplicatedGridsOnly);

    // Fused 4-pass fast path (single-rank or any rank-symmetric multi-rank level with zero
    // cross-rank parent-child pairs, e.g. consolidated fine levels): every owned grid on
    // level `i` writes exclusively to its own SubgridMarker while reading only immutable
    // local level-(i-1) parent markers and child/sibling bounding boxes, keeping markers hot
    // in L1/L2 cache instead of streaming DRAM 4 separate times.
    bool all_parents_local = (NumberOfProcessors == 1);
    if (!all_parents_local && use_cached_siblings) {
      all_parents_local = true;
      if (i > 0) {
        for (grid1 = 0; grid1 < nlev; grid1++) {
          if (Grids[i][grid1]->GridData->ReturnProcessorNumber() !=
              Grids[i][grid1]->ParentGrid->GridData->ReturnProcessorNumber()) {
            all_parents_local = false;
            break;
          }
        }
      }
    }
    if (all_parents_local && use_cached_siblings) {
      bool any_local_on_lvl = (NumberOfProcessors == 1);
      if (!any_local_on_lvl) {
        for (grid1 = 0; grid1 < nlev; grid1++) {
          if (Grids[i][grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
            any_local_on_lvl = true;
            break;
          }
        }
      }
      if (!any_local_on_lvl) {
        continue;
      }
      std::vector<SiblingGridList> sib_arr(static_cast<std::size_t>(nlev));
      CreateSiblingList(Grids[i], nlev, sib_arr.data(), /*StaticLevelZero=*/0, &MetaData, i);
      if (i > 0) {
        CommunicationDirection = COMMUNICATION_SEND;
      }
#ifdef _OPENMP
      const int sm_chunk = (nlev >= 64) ? 16 : 1;
#pragma omp parallel for if (nlev > 1) schedule(dynamic, sm_chunk) private(Subgrid, grid2)
#endif
      for (grid1 = 0; grid1 < nlev; grid1++) {
        grid *const g = Grids[i][grid1]->GridData;
        if (g->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        // 1. Self (+ allocate without wasted ghost zero-fill on i > 0 when non-self-wrapping).
        if (i > 0 && !g->CanSelfWrapSubgridMarker()) {
          g->PrepareSubgridMarkerSelf(/*zero_ghosts=*/false);
        } else {
          g->CheckForOverlap(g, MetaData.LeftFaceBoundaryCondition,
                             MetaData.RightFaceBoundaryCondition,
                             &grid::SetSubgridMarkerFromSibling);
        }
        // 2. Parent ghost zones (reads finished level i-1 markers).
        if (i > 0) {
          g->SetSubgridMarkerFromParent(Grids[i][grid1]->ParentGrid->GridData, i);
        }
        // 3. Child subgrids (active region).
        Subgrid = Grids[i][grid1]->NextGridNextLevel;
        while (Subgrid != NULL) {
          g->SetSubgridMarkerFromSubgrid(Subgrid->GridData);
          Subgrid = Subgrid->NextGridThisLevel;
        }
        // 4. Sibling ghost zones.
        const SiblingGridList &sl = sib_arr[static_cast<std::size_t>(grid1)];
        for (grid2 = 0; grid2 < sl.NumberOfSiblings; grid2++) {
          if (g != sl.GridList[grid2]) {
            g->CheckForOverlap(sl.GridList[grid2], MetaData.LeftFaceBoundaryCondition,
                               MetaData.RightFaceBoundaryCondition,
                               &grid::SetSubgridMarkerFromSibling);
          }
        }
      }
      if (!ConsumeBorrowedSiblingList(sib_arr.data())) {
        for (grid1 = 0; grid1 < nlev; grid1++) {
          delete[] sib_arr[static_cast<std::size_t>(grid1)].GridList;
        }
      }
      continue;
    }

    if (!use_cached_siblings) {
      FastSiblingLocatorInitialize(&ChainingMesh, MetaData.TopGridRank, MetaData.TopGridDims);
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
        if (!coarse_grids_loaded) {
          for (int cl = 0; cl < StartLevel; ++cl) {
            LevelHierarchyEntry *const head = LevelArray[cl];
            if (head == NULL) {
              continue;
            }
            const std::uint64_t ep = GetLevelSiblingEpoch(cl);
            const std::uint64_t h_inst =
                (head->GridData != NULL) ? head->GridData->GetGridInstanceID() : 0u;
            CoarseGridArrayEntry &ce = g_coarse_grid_cache[cl];
            if (ep == 0u || ce.sib_epoch != ep || ce.head != head || ce.head_inst != h_inst ||
                ce.arr.empty()) {
              ce.arr.clear();
              for (LevelHierarchyEntry *tmp = head; tmp != NULL; tmp = tmp->NextGridThisLevel) {
                ce.arr.push_back(tmp->GridHierarchyEntry);
              }
              ce.head = head;
              ce.sib_epoch = ep;
              ce.head_inst = h_inst;
            }
            if (!ce.arr.empty()) {
              Grids[cl] = ce.arr.data();
              NumberOfGrids[cl] = static_cast<int>(ce.arr.size());
              owned_grid_arr[cl] = false;
            }
          }
          coarse_grids_loaded = true;
        }
        if (!enzo::level::LevelPipeline::ExchangeSubgridMarkerFromParentLevel(
                Grids, NumberOfGrids, UpdateMask[i], i)) {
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

        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (nlev > 1) schedule(dynamic, sm_chunk)
#endif
        for (grid1 = 0; grid1 < nlev; grid1++) {
          exc_guard.run([&]() -> int {
            if (UpdateMask[i][grid1] &&
                Grids[i][grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
              return Grids[i][grid1]->GridData->SubgridMarkerPostParallelGZ(
                  Grids[i][grid1]->ParentGrid->GridData, Grids, NumberOfGrids);
            }
            return SUCCESS;
          });
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          return FAIL;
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

    if (use_cached_siblings) {
      std::vector<SiblingGridList> sib_arr(static_cast<std::size_t>(nlev));
      CreateSiblingList(Grids[i], nlev, sib_arr.data(), /*StaticLevelZero=*/0, &MetaData, i);
#ifdef _OPENMP
#pragma omp parallel for if (nlev > 1) schedule(dynamic, sm_chunk) private(grid2)
#endif
      for (grid1 = 0; grid1 < nlev; grid1++) {
        if (UpdateMask[i][grid1] &&
            Grids[i][grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
          const SiblingGridList &sl = sib_arr[static_cast<std::size_t>(grid1)];
          for (grid2 = 0; grid2 < sl.NumberOfSiblings; grid2++)
            if (Grids[i][grid1]->GridData != sl.GridList[grid2])
              Grids[i][grid1]->GridData->CheckForOverlap(
                  sl.GridList[grid2], MetaData.LeftFaceBoundaryCondition,
                  MetaData.RightFaceBoundaryCondition, &grid::SetSubgridMarkerFromSibling);
        }
      }
      if (!ConsumeBorrowedSiblingList(sib_arr.data())) {
        for (grid1 = 0; grid1 < nlev; grid1++) {
          delete[] sib_arr[static_cast<std::size_t>(grid1)].GridList;
        }
      }
    } else {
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
      FastSiblingLocatorFinalize(&ChainingMesh);
    }

#define NO_DEBUG
#ifdef DEBUG
    for (LevelHierarchyEntry *Temp = LevelArray[i]; Temp; Temp = Temp->NextGridThisLevel) {
      Temp->GridData->CheckSubgridMarker();
    }
#endif

  }  // ENDFOR levels

  // Step 4: Free temporary arrays and invalidate device SubgridMarker cache.

  for (i = 0; i < MAX_DEPTH_OF_HIERARCHY; i++) {
    if (Grids[i] != NULL && owned_grid_arr[i])
      delete[] Grids[i];
    if (UpdateMask[i] != NULL)
      delete[] UpdateMask[i];
  }

  enzo_rt::InvalidateSubgridMarkerDeviceCacheFromLevel(StartLevel);

  return SUCCESS;
}
