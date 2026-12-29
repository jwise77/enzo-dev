/***********************************************************************
/
/  COPY ZONES (non-blocking) FROM OLD TO NEW GRIDS (REBUILD HIERARCHY)
/
/  written by: John Wise
/  date:       August, 2009
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include <stdio.h>
#include <string.h>
#include <time.h>
#include <vector>

#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "FastSiblingLocator.h"
#include "TopGridData.h"
#include "EnzoOpenMP.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "LevelAdjacencyCache.h"
#include "CommunicationUtilities.h"
#include "communication.h"

int CommunicationBufferPurge(void);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);

// Transfer baryon fields from OldGrids to rebuilt hierarchy grids during RebuildHierarchy.
//
// Uses ChainingMesh spatial sibling queries to copy all overlapping zone regions from old
// grids before deleting the old grid instances and their baryon arrays.
//
// Algorithm & Paths:
// - Step 1: Count old grids on the level and exit early if none exist.
// - Step 2: Choose the fast non-shearing, non-MHD-CT path or the legacy two-pass MPI path,
//   computing ChainingMesh siblings once in parallel via OpenMP on the fast path (Steps 2a-2f).
// - Step 3: Fall back to two-pass MPI CopyZonesFromGrid for shearing boundaries or MHD-CT.
// - Step 4: Finalize pending non-blocking MPI receives when not handled by cross-rank batching.
// - Step 5: Delete OldGrids wrappers and purge MPI staging buffers.
//
// Residency & Invariants:
// - FastSiblingLocatorFindSiblings and DeleteAllFields run in OpenMP across grids
//   (DeleteAllFields is serialized when GPU offload is active).
// - Cross-rank batched copy requires all overlapping grids to be 3D with identical baryon field
//   counts, verified globally via MPI_Allreduce(MPI_MIN).
int CopyZonesFromOldGrids(LevelHierarchyEntry *OldGrids, TopGridData *MetaData,
                          ChainingMeshStructure ChainingMesh) {
  int i, NumberOfGrids, gridcount;
  FLOAT ZeroVector[] = {0, 0, 0};
  LevelHierarchyEntry *Temp;
  SiblingGridList SiblingList;

  // Step 1: Count old grids on this level; return early if empty.
  NumberOfGrids = 0;
  for (Temp = OldGrids; Temp; Temp = Temp->NextGridThisLevel)
    NumberOfGrids++;

  if (NumberOfGrids == 0)
    return SUCCESS;

  // Step 2: Select fast vs. legacy path and initialize non-blocking MPI receive state.
  CommunicationReceiveIndex = 0;
  CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
  const bool fast_copy_path =
      (ShearingBoundaryDirection == -1 && !enzo::hydro::is_mhd_ct(HydroMethod));
  const bool use_gpu = enzo::target::gpu_active();
  bool used_batch_xrank_copy = false;

  if (fast_copy_path) {
    // Step 2a: Gather old-grid pointers and build sibling lists in parallel via ChainingMesh.
    std::vector<grid *> old_grids(NumberOfGrids);
    for (Temp = OldGrids, gridcount = 0; Temp && gridcount < NumberOfGrids;
         Temp = Temp->NextGridThisLevel, gridcount++) {
      old_grids[gridcount] = Temp->GridData;
    }
    std::vector<SiblingGridList> sib_lists(NumberOfGrids);
#ifdef _OPENMP
#pragma omp parallel for if (NumberOfGrids > 1) schedule(dynamic, 1)
#endif
    for (int og = 0; og < NumberOfGrids; og++) {
      old_grids[og]->FastSiblingLocatorFindSiblings(&ChainingMesh, &sib_lists[og],
                                                    MetaData->LeftFaceBoundaryCondition,
                                                    MetaData->RightFaceBoundaryCondition);
    }

    if (use_gpu || NumberOfProcessors > 1) {
      // Step 2b: Partition sibling overlaps into rank-local and cross-rank pairs.
      std::vector<grid::LocalCopyPair> local_pairs;
      std::vector<grid::LocalCopyPair> remote_pairs;
      bool all_batch_xrank_ok = true;
      for (int og = 0; og < NumberOfGrids; og++) {
        const int src_proc = old_grids[og]->ReturnProcessorNumber();
        for (i = 0; i < sib_lists[og].NumberOfSiblings; i++) {
          grid *dst = sib_lists[og].GridList[i];
          const int dst_proc = dst->ReturnProcessorNumber();
          if (dst->GetGridRank() != 3 || old_grids[og]->GetGridRank() != 3 ||
              dst->ReturnNumberOfBaryonFields() != old_grids[og]->ReturnNumberOfBaryonFields()) {
            all_batch_xrank_ok = false;
          }
          if (src_proc == dst_proc) {
            if (src_proc == MyProcessorNumber) {
              local_pairs.push_back({old_grids[og], dst});
            }
          } else if (src_proc == MyProcessorNumber || dst_proc == MyProcessorNumber) {
            remote_pairs.push_back({old_grids[og], dst});
          }
        }
      }
      // Require global agreement across all ranks before taking the cross-rank batch path.
#ifdef USE_MPI
      if (NumberOfProcessors > 1) {
        int loc_ok = all_batch_xrank_ok ? 1 : 0;
        int glob_ok = loc_ok;
        MPI_Allreduce(&loc_ok, &glob_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        all_batch_xrank_ok = (glob_ok != 0);
      }
#endif
      if (all_batch_xrank_ok) {
        // Step 2c: Execute unified local/remote batch copy and free local old-grid fields.
        used_batch_xrank_copy = true;
        if (grid::CopyZonesFromOldGridsBatch(
                local_pairs.data(), static_cast<int>(local_pairs.size()), remote_pairs.data(),
                static_cast<int>(remote_pairs.size())) == FAIL) {
          ENZO_FAIL("Error in grid::CopyZonesFromOldGridsBatch.\n");
        }
        for (int og = 0; og < NumberOfGrids; og++) {
          delete[] sib_lists[og].GridList;
        }
        enzo_omp::ParallelExceptionGuard del_exc;
#ifdef _OPENMP
#pragma omp parallel for if (NumberOfGrids >= 8 && !use_gpu) schedule(static)
#endif
        for (int og = 0; og < NumberOfGrids; og++) {
          del_exc.run([&]() -> int {
            if (old_grids[og]->ReturnProcessorNumber() == MyProcessorNumber) {
              old_grids[og]->DeleteAllFields();
#ifdef TRANSFER
              old_grids[og]->DeleteSubgridMarker();
#endif
            }
            return SUCCESS;
          });
        }
        del_exc.check_or_rethrow();
      }
    }

    if (!used_batch_xrank_copy) {
      // Step 2d: Post non-blocking MPI receives for remote pairs when batching is skipped.
      if (NumberOfProcessors > 1) {
        CommunicationDirection = COMMUNICATION_POST_RECEIVE;
        for (int og = 0; og < NumberOfGrids; og++) {
          const int src_proc = old_grids[og]->ReturnProcessorNumber();
          if (src_proc == MyProcessorNumber)
            continue;
          for (i = 0; i < sib_lists[og].NumberOfSiblings; i++) {
            grid *dst = sib_lists[og].GridList[i];
            if (dst->ReturnProcessorNumber() == MyProcessorNumber) {
              dst->CopyZonesFromGrid(old_grids[og], ZeroVector);
            }
          }
        }
      }

      // Step 2e: Issue remote sends, collect rank-local pairs, and run batched local copy.
      CommunicationDirection = COMMUNICATION_SEND;
      std::vector<grid::LocalCopyPair> local_pairs;
      local_pairs.reserve(static_cast<std::size_t>(NumberOfGrids) * 2);
      for (int og = 0; og < NumberOfGrids; og++) {
        const int src_proc = old_grids[og]->ReturnProcessorNumber();
        for (i = 0; i < sib_lists[og].NumberOfSiblings; i++) {
          grid *dst = sib_lists[og].GridList[i];
          const int dst_proc = dst->ReturnProcessorNumber();
          if (src_proc == MyProcessorNumber && dst_proc == MyProcessorNumber) {
            local_pairs.push_back({old_grids[og], dst});
          } else if (src_proc == MyProcessorNumber || dst_proc == MyProcessorNumber) {
            dst->CopyZonesFromGrid(old_grids[og], ZeroVector);
          }
        }
        delete[] sib_lists[og].GridList;
      }

      if (!local_pairs.empty()) {
        if (grid::CopyZonesFromOldGridsBatch(
                local_pairs.data(), static_cast<int>(local_pairs.size()), nullptr, 0) == FAIL) {
          ENZO_FAIL("Error in grid::CopyZonesFromOldGridsBatch.\n");
        }
      }

      // Step 2f: Release local old-grid fields (serialized when GPU offload is active
      // to avoid multi-thread pool mutex contention).
      enzo_omp::ParallelExceptionGuard del_exc;
#ifdef _OPENMP
#pragma omp parallel for if (NumberOfGrids >= 8 && !use_gpu) schedule(static)
#endif
      for (int og = 0; og < NumberOfGrids; og++) {
        del_exc.run([&]() -> int {
          if (old_grids[og]->ReturnProcessorNumber() == MyProcessorNumber)
            old_grids[og]->DeleteAllFields();
          return SUCCESS;
        });
      }
      del_exc.check_or_rethrow();
    }
  } else {
    // Step 3: Legacy fallback for shearing boundaries or MHD-CT via two-pass MPI copy.
    if (NumberOfProcessors > 1) {
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      for (Temp = OldGrids; Temp; Temp = Temp->NextGridThisLevel) {
        if (Temp->GridData->ReturnProcessorNumber() == MyProcessorNumber)
          continue;
        Temp->GridData->FastSiblingLocatorFindSiblings(&ChainingMesh, &SiblingList,
                                                       MetaData->LeftFaceBoundaryCondition,
                                                       MetaData->RightFaceBoundaryCondition);
        for (i = 0; i < SiblingList.NumberOfSiblings; i++) {
          if (SiblingList.GridList[i]->ReturnProcessorNumber() == MyProcessorNumber)
            SiblingList.GridList[i]->CopyZonesFromGrid(Temp->GridData, ZeroVector);
        }
        delete[] SiblingList.GridList;
      }
    }
    // Issue sends across all old-grid siblings and release local old-grid fields.
    CommunicationDirection = COMMUNICATION_SEND;
    for (Temp = OldGrids; Temp; Temp = Temp->NextGridThisLevel) {
      Temp->GridData->FastSiblingLocatorFindSiblings(&ChainingMesh, &SiblingList,
                                                     MetaData->LeftFaceBoundaryCondition,
                                                     MetaData->RightFaceBoundaryCondition);

      for (i = 0; i < SiblingList.NumberOfSiblings; i++)
        SiblingList.GridList[i]->CopyZonesFromGrid(Temp->GridData, ZeroVector);

      if (Temp->GridData->ReturnProcessorNumber() == MyProcessorNumber)
        Temp->GridData->DeleteAllFields();

      delete[] SiblingList.GridList;
    }
  }

  // Step 4: Finalize pending non-blocking MPI receives when not handled by cross-rank batching.
  if (NumberOfProcessors > 1 && !used_batch_xrank_copy) {
    if (CommunicationReceiveHandler() == FAIL)
      ENZO_FAIL("CommunicationReceiveHandler() failed!\n");
  }

  // Step 5: Delete old grid wrappers with coalesced per-level cache invalidation
  // (eliminating N redundant level-epoch invalidation sweeps across thousands of grids).
  {
    ScopedDeferredGridDestructorInvalidation defer_inv;
    for (Temp = OldGrids; Temp; Temp = Temp->NextGridThisLevel) {
      delete Temp->GridData;
      Temp->GridData = NULL;
    }
  }

#ifdef USE_MPI
  CommunicationBufferPurge();
#endif /* USE_MPI */

  return SUCCESS;
}
