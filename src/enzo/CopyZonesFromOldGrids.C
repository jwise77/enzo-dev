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
#include "EnzoDevicePool.h"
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
    // Step 2a: Gather old-grid pointers and discover zero-offset overlaps via ChainingMesh.
    std::vector<grid *> old_grids(NumberOfGrids);
    for (Temp = OldGrids, gridcount = 0; Temp && gridcount < NumberOfGrids;
         Temp = Temp->NextGridThisLevel, gridcount++) {
      old_grids[gridcount] = Temp->GridData;
    }

    // Rank-symmetric single-owner check: when every old grid AND every rebuilt grid in
    // ChainingMesh belongs to the same rank `sole_owner`, zero cross-rank copies exist
    // globally — non-owners skip CSR scanning and MPI_Allreduce entirely (jumping straight
    // to Step 5 wrapper deletion) while `sole_owner` skips MPI_Allreduce.
    int sole_owner = -1;
    if (NumberOfProcessors > 1 && NumberOfGrids > 0 && ChainingMesh.ChainOffsets != NULL &&
        ChainingMesh.Rank == 3) {
      const int p0 = old_grids[0]->ReturnProcessorNumber();
      bool all_same = (p0 >= 0 && p0 < NumberOfProcessors);
      for (int og = 1; og < NumberOfGrids && all_same; ++og) {
        if (old_grids[og]->ReturnProcessorNumber() != p0) {
          all_same = false;
        }
      }
      if (all_same) {
        const int total_chain = ChainingMesh.ChainOffsets[ChainingMesh.MeshSize];
        for (int ci = 0; ci < total_chain; ++ci) {
          if (ChainingMesh.ChainGrids[ci]->ReturnProcessorNumber() != p0) {
            all_same = false;
            break;
          }
        }
      }
      if (all_same) {
        for (int oi = 0; oi < ChainingMesh.OutsideCount; ++oi) {
          if (ChainingMesh.OutsideGrids[oi]->ReturnProcessorNumber() != p0) {
            all_same = false;
            break;
          }
        }
      }
      if (all_same) {
        sole_owner = p0;
      }
    }

    bool direct_csr_ok = false;
    if (sole_owner >= 0 && MyProcessorNumber != sole_owner) {
      direct_csr_ok = true;
      used_batch_xrank_copy = true;
    } else if ((use_gpu || NumberOfProcessors > 1) && ChainingMesh.ChainOffsets != NULL &&
               ChainingMesh.Rank == 3) {
      // Fast direct CSR chaining-mesh query with exact zero-offset AABB overlap filter:
      // eliminates per-grid new[]/delete[] SiblingGridList churn, 27-shift periodic checks,
      // and O(N^2) deduplication over non-overlapping candidates.
      const int m0 = ChainingMesh.Dimension[0];
      const int m1 = ChainingMesh.Dimension[1];
      const int m2 = ChainingMesh.Dimension[2];
      const int nt_max =
#ifdef _OPENMP
          (NumberOfGrids >= 16) ? std::max(1, enzo_omp::max_threads()) : 1;
#else
          1;
#endif
      std::vector<std::vector<grid::LocalCopyPair>> tl_local(static_cast<std::size_t>(nt_max));
      std::vector<std::vector<grid::LocalCopyPair>> tl_remote(static_cast<std::size_t>(nt_max));
      int all_ok_int = 1;
#ifdef _OPENMP
#pragma omp parallel num_threads(nt_max) reduction(& : all_ok_int)
#endif
      {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
        const int nt = omp_get_num_threads();
#else
        const int tid = 0;
        const int nt = 1;
#endif
        const int og_beg = (NumberOfGrids * tid) / nt;
        const int og_end = (NumberOfGrids * (tid + 1)) / nt;
        auto &loc_out = tl_local[static_cast<std::size_t>(tid)];
        auto &rem_out = tl_remote[static_cast<std::size_t>(tid)];
        loc_out.reserve(static_cast<std::size_t>((og_end - og_beg) * 2));
        std::vector<grid *> seen;
        seen.reserve(16);
        int local_ok = 1;

        for (int og = og_beg; og < og_end; ++og) {
          grid *src = old_grids[static_cast<std::size_t>(og)];
          if (src->GetGridRank() != 3) {
            local_ok = 0;
            continue;
          }
          if (src->ReturnGravitatingMassFieldCellSize() == FLOAT_UNDEFINED) {
            src->InitializeGravitatingMassField(RefineBy);
          }
          const int src_proc = src->ReturnProcessorNumber();
          const int src_nbf = src->ReturnNumberOfBaryonFields();
          const FLOAT s_le[3] = {src->GetGridLeftEdge(0), src->GetGridLeftEdge(1),
                                 src->GetGridLeftEdge(2)};
          const FLOAT s_re[3] = {src->GetGridRightEdge(0), src->GetGridRightEdge(1),
                                 src->GetGridRightEdge(2)};

          int istart[3] = {0, 0, 0};
          int iend[3] = {0, 0, 0};
          bool inside = true;
          bool outside = false;
          for (int dim = 0; dim < 3; ++dim) {
            FLOAT Left = src->ReturnGravitatingMassFieldLeftEdge(dim);
            FLOAT Right = Left + src->ReturnGravitatingMassFieldCellSize() *
                                     src->ReturnGravitatingMassFieldDimension(dim);
            if (Left < ChainingMesh.LeftEdge[dim] && ChainingMesh.BoundaryType[dim] != periodic) {
              Left = ChainingMesh.LeftEdge[dim];
              outside = true;
            }
            if (Right > ChainingMesh.RightEdge[dim] && ChainingMesh.BoundaryType[dim] != periodic) {
              Right = ChainingMesh.RightEdge[dim];
              outside = true;
            }
            if (Right < ChainingMesh.LeftEdge[dim] || Left > ChainingMesh.RightEdge[dim]) {
              inside = false;
              break;
            }
            Left = (Left - ChainingMesh.LeftEdge[dim]) / ChainingMesh.CellSize[dim] +
                   ChainingMesh.Dimension[dim];
            Right = (Right - ChainingMesh.LeftEdge[dim]) / ChainingMesh.CellSize[dim] +
                    ChainingMesh.Dimension[dim];
            istart[dim] = enzo::nint(Left);
            iend[dim] = enzo::nint(Right);
          }

          seen.clear();
          auto consider_cand = [&](grid *cand) {
            const int dst_proc = cand->ReturnProcessorNumber();
            if (src_proc != MyProcessorNumber && dst_proc != MyProcessorNumber) {
              return;
            }
            if (cand->GetGridRank() != 3 || cand->ReturnNumberOfBaryonFields() != src_nbf) {
              local_ok = 0;
              return;
            }
            // Exact zero-offset overlap pre-filter (with small 0.01*dx safety slack).
            for (int d = 0; d < 3; ++d) {
              const FLOAT cw = cand->GetCellWidthSafe(d);
              const FLOAT dl = cand->GetCellLeftEdgeOrigin(d);
              const FLOAT dr = dl + cw * cand->GetGridDimension(d);
              const FLOAT slack = FLOAT(0.01) * cw;
              if (dl >= s_re[d] + slack || dr <= s_le[d] - slack) {
                return;
              }
            }
            for (grid *prev : seen) {
              if (prev == cand) {
                return;
              }
            }
            seen.push_back(cand);
            if (src_proc == dst_proc) {
              loc_out.push_back({src, cand});
            } else {
              rem_out.push_back({src, cand});
            }
          };

          if (inside) {
            for (int kk = istart[2]; kk <= iend[2]; ++kk) {
              const int k1 = ((kk % m2) + m2) % m2;
              for (int jj = istart[1]; jj <= iend[1]; ++jj) {
                const int j1 = ((jj % m1) + m1) % m1;
                const int row = (k1 * m1 + j1) * m0;
                for (int ii = istart[0]; ii <= iend[0]; ++ii) {
                  const int i1 = ((ii % m0) + m0) % m0;
                  const int cell = row + i1;
                  const int c0 = ChainingMesh.ChainOffsets[cell];
                  const int c1 = ChainingMesh.ChainOffsets[cell + 1];
                  for (int ci = c0; ci < c1; ++ci) {
                    consider_cand(ChainingMesh.ChainGrids[ci]);
                  }
                }
              }
            }
          }
          if (outside) {
            for (int oi = 0; oi < ChainingMesh.OutsideCount; ++oi) {
              consider_cand(ChainingMesh.OutsideGrids[oi]);
            }
          }
        }
        all_ok_int = local_ok;
      }

      bool all_batch_xrank_ok = (all_ok_int != 0);
#ifdef USE_MPI
      if (NumberOfProcessors > 1 && sole_owner < 0) {
        int loc_ok = all_batch_xrank_ok ? 1 : 0;
        int glob_ok = loc_ok;
        MPI_Allreduce(&loc_ok, &glob_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        all_batch_xrank_ok = (glob_ok != 0);
      }
#endif
      if (all_batch_xrank_ok) {
        direct_csr_ok = true;
        used_batch_xrank_copy = true;
        std::size_t tot_loc = 0, tot_rem = 0;
        for (int t = 0; t < nt_max; ++t) {
          tot_loc += tl_local[static_cast<std::size_t>(t)].size();
          tot_rem += tl_remote[static_cast<std::size_t>(t)].size();
        }
        static thread_local std::vector<grid::LocalCopyPair> local_pairs;
        static thread_local std::vector<grid::LocalCopyPair> remote_pairs;
        local_pairs.clear();
        remote_pairs.clear();
        local_pairs.reserve(tot_loc);
        remote_pairs.reserve(tot_rem);
        for (int t = 0; t < nt_max; ++t) {
          const auto &vl = tl_local[static_cast<std::size_t>(t)];
          local_pairs.insert(local_pairs.end(), vl.begin(), vl.end());
          const auto &vr = tl_remote[static_cast<std::size_t>(t)];
          remote_pairs.insert(remote_pairs.end(), vr.begin(), vr.end());
        }
        if (grid::CopyZonesFromOldGridsBatch(
                local_pairs.data(), static_cast<int>(local_pairs.size()), remote_pairs.data(),
                static_cast<int>(remote_pairs.size())) == FAIL) {
          ENZO_FAIL("Error in grid::CopyZonesFromOldGridsBatch.\n");
        }
      }
    }

    if (!direct_csr_ok) {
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
        if (NumberOfProcessors > 1 && sole_owner < 0) {
          int loc_ok = all_batch_xrank_ok ? 1 : 0;
          int glob_ok = loc_ok;
          MPI_Allreduce(&loc_ok, &glob_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
          all_batch_xrank_ok = (glob_ok != 0);
        }
#endif
        if (all_batch_xrank_ok) {
          // Step 2c: Execute unified local/remote batch copy (Step 5 deletes old grids & slabs).
          used_batch_xrank_copy = true;
          if (grid::CopyZonesFromOldGridsBatch(
                  local_pairs.data(), static_cast<int>(local_pairs.size()), remote_pairs.data(),
                  static_cast<int>(remote_pairs.size())) == FAIL) {
            ENZO_FAIL("Error in grid::CopyZonesFromOldGridsBatch.\n");
          }
          for (int og = 0; og < NumberOfGrids; og++) {
            delete[] sib_lists[og].GridList;
          }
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

        // Step 2f: Release local old-grid fields before CommunicationReceiveHandler().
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

  // Step 5: Delete old grid wrappers in parallel with coalesced per-level cache invalidation
  // and per-thread batched HostPool/DevPool slab freeing (1 lock per thread per pool).
  {
    static thread_local std::vector<grid *> del_grids;
    del_grids.clear();
    for (Temp = OldGrids; Temp; Temp = Temp->NextGridThisLevel) {
      if (Temp->GridData != NULL) {
        del_grids.push_back(Temp->GridData);
        Temp->GridData = NULL;
      }
    }
    const int n_del = static_cast<int>(del_grids.size());
    grid **del_ptr = del_grids.data();
    [[maybe_unused]] const bool del_use_omp = (n_del >= 32 && enzo_omp::max_threads() > 1);
    ScopedDeferredGridDestructorInvalidation defer_inv;
#ifdef _OPENMP
#pragma omp parallel if (del_use_omp)
#endif
    {
      enzo::device_pool::ScopedBatchSlabFree batch_free;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
      for (int di = 0; di < n_del; ++di) {
        delete del_ptr[di];
      }
    }
  }

#ifdef USE_MPI
  CommunicationBufferPurge();
#endif /* USE_MPI */

  return SUCCESS;
}
