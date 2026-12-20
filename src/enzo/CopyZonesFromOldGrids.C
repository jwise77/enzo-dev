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
#include <algorithm>
#include <unordered_map>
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
#include "CommunicationUtilities.h"
#include "communication.h"

#define GRIDS_PER_LOOP 100000
#define CELLS_PER_LOOP 100000000

int CommunicationBufferPurge(void);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);

int CopyZonesFromOldGrids(LevelHierarchyEntry *OldGrids, TopGridData *MetaData,
                          ChainingMeshStructure ChainingMesh) {
  int i, dim, size, NumberOfGrids, gridcount, totalcount, Rank, ncells;
  int EndGrid, Dims[MAX_DIMENSION];
  FLOAT Left[MAX_DIMENSION], Right[MAX_DIMENSION];
  FLOAT ZeroVector[] = {0, 0, 0};
  LevelHierarchyEntry *Temp, *FirstGrid;
  SiblingGridList SiblingList;

  /* Count grids */

  NumberOfGrids = 0;
  for (Temp = OldGrids; Temp; Temp = Temp->NextGridThisLevel)
    NumberOfGrids++;

  /* Loop over batches of grids */

  totalcount = 0;
  FirstGrid = OldGrids;
  while (totalcount < NumberOfGrids && FirstGrid != NULL) {
    /* Find how many grids have CELLS_PER_LOOP */

    for (Temp = FirstGrid, ncells = 0, gridcount = 0;
         Temp && ncells < CELLS_PER_LOOP && gridcount < GRIDS_PER_LOOP;
         Temp = Temp->NextGridThisLevel, gridcount++) {
      Temp->GridData->ReturnGridInfo(&Rank, Dims, Left, Right);
      size = 1;
      for (dim = 0; dim < Rank; dim++)
        size *= Dims[dim];
      ncells += size;
    }

    EndGrid = gridcount;

    /* Post receives, looping over the old grids (only needed for multi-rank MPI).
       Compute sibling lists once in parallel when using the fast non-shearing path. */

    CommunicationReceiveIndex = 0;
    CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
    const bool fast_copy_path =
        (EndGrid >= 1 && ShearingBoundaryDirection == -1 && !enzo::hydro::is_mhd_ct(HydroMethod));
    const bool use_gpu = enzo::target::gpu_active();
    bool used_gpu_xrank_copy = false;

    if (fast_copy_path) {
      std::vector<grid *> old_grids(EndGrid);
      for (Temp = FirstGrid, gridcount = 0; Temp && gridcount < EndGrid;
           Temp = Temp->NextGridThisLevel, gridcount++) {
        old_grids[gridcount] = Temp->GridData;
      }
      std::vector<SiblingGridList> sib_lists(EndGrid);
#ifdef _OPENMP
#pragma omp parallel for if (EndGrid > 1) schedule(dynamic, 1)
#endif
      for (int og = 0; og < EndGrid; og++) {
        old_grids[og]->FastSiblingLocatorFindSiblings(&ChainingMesh, &sib_lists[og],
                                                      MetaData->LeftFaceBoundaryCondition,
                                                      MetaData->RightFaceBoundaryCondition);
      }

      if (use_gpu) {
        std::vector<grid::LocalCopyPair> local_pairs;
        std::vector<grid::LocalCopyPair> remote_pairs;
        bool all_gpu_xrank_ok = true;
        for (int og = 0; og < EndGrid; og++) {
          const int src_proc = old_grids[og]->ReturnProcessorNumber();
          for (i = 0; i < sib_lists[og].NumberOfSiblings; i++) {
            grid *dst = sib_lists[og].GridList[i];
            const int dst_proc = dst->ReturnProcessorNumber();
            if (src_proc == dst_proc) {
              if (src_proc == MyProcessorNumber) {
                local_pairs.push_back({old_grids[og], dst});
              }
            } else {
              if (dst->GetGridRank() != 3 || old_grids[og]->GetGridRank() != 3 ||
                  dst->ReturnNumberOfBaryonFields() !=
                      old_grids[og]->ReturnNumberOfBaryonFields()) {
                all_gpu_xrank_ok = false;
              }
              if (src_proc == MyProcessorNumber || dst_proc == MyProcessorNumber) {
                remote_pairs.push_back({old_grids[og], dst});
              }
            }
          }
        }
#ifdef USE_MPI
        if (NumberOfProcessors > 1) {
          int loc_ok = all_gpu_xrank_ok ? 1 : 0;
          int glob_ok = loc_ok;
          MPI_Allreduce(&loc_ok, &glob_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
          all_gpu_xrank_ok = (glob_ok != 0);
        }
#endif
        if (all_gpu_xrank_ok) {
          used_gpu_xrank_copy = true;
          grid::CopyZonesFromOldGridsXrankBatchDevice(
              local_pairs.data(), static_cast<int>(local_pairs.size()), remote_pairs.data(),
              static_cast<int>(remote_pairs.size()));
          for (int og = 0; og < EndGrid; og++) {
            delete[] sib_lists[og].GridList;
            if (old_grids[og]->ReturnProcessorNumber() == MyProcessorNumber)
              old_grids[og]->DeleteAllFields();
          }
        }
      }

      if (!used_gpu_xrank_copy) {
        if (NumberOfProcessors > 1) {
          CommunicationDirection = COMMUNICATION_POST_RECEIVE;
          for (int og = 0; og < EndGrid; og++) {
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

        CommunicationDirection = COMMUNICATION_SEND;
        std::unordered_map<grid *, std::vector<grid *>> local_by_dest;
        local_by_dest.reserve(EndGrid * 2);
        std::vector<grid *> dest_list;
        dest_list.reserve(EndGrid * 2);
        for (int og = 0; og < EndGrid; og++) {
          const int src_proc = old_grids[og]->ReturnProcessorNumber();
          for (i = 0; i < sib_lists[og].NumberOfSiblings; i++) {
            grid *dst = sib_lists[og].GridList[i];
            const int dst_proc = dst->ReturnProcessorNumber();
            if (src_proc == MyProcessorNumber && dst_proc == MyProcessorNumber) {
              auto &srcs = local_by_dest[dst];
              if (srcs.empty())
                dest_list.push_back(dst);
              srcs.push_back(old_grids[og]);
            } else if (src_proc == MyProcessorNumber || dst_proc == MyProcessorNumber) {
              dst->CopyZonesFromGrid(old_grids[og], ZeroVector);
            }
          }
          delete[] sib_lists[og].GridList;
        }

        struct CopyTask {
          grid *dst;
          const std::vector<grid *> *srcs;
          int f_start;
          int f_end;
          std::int64_t work;
        };
        if (use_gpu) {
          std::vector<grid::LocalCopyPair> gpu_pairs;
          gpu_pairs.reserve(dest_list.size() * 2);
          for (grid *dst : dest_list) {
            const auto &srcs = local_by_dest[dst];
            for (grid *src : srcs) {
              gpu_pairs.push_back({src, dst});
            }
          }
          if (!gpu_pairs.empty()) {
            grid::CopyZonesFromOldGridsBatchDevice(gpu_pairs.data(),
                                                   static_cast<int>(gpu_pairs.size()));
          }
        } else {
          std::vector<CopyTask> tasks;
          tasks.reserve(dest_list.size() * 4);
          for (grid *dst : dest_list) {
            const auto &srcs = local_by_dest[dst];
            const int nbf = dst->ReturnNumberOfBaryonFields();
            const int gsz = dst->GetGridSize();
            if (nbf <= 0)
              continue;
            if (gsz >= 16384 && nbf > 2) {
              const int chunk = (gsz >= 65536) ? 2 : 5;
              for (int fs = 0; fs < nbf; fs += chunk) {
                const int fe = enzo::min(fs + chunk, nbf);
                tasks.push_back(
                    {dst, &srcs, fs, fe,
                     static_cast<std::int64_t>(gsz) * static_cast<std::int64_t>(fe - fs)});
              }
            } else {
              tasks.push_back({dst, &srcs, 0, nbf,
                               static_cast<std::int64_t>(gsz) * static_cast<std::int64_t>(nbf)});
            }
          }
          const int ntasks = static_cast<int>(tasks.size());
          if (ntasks > 1) {
            std::sort(tasks.begin(), tasks.end(),
                      [](const CopyTask &a, const CopyTask &b) { return a.work > b.work; });
          }
          enzo_omp::ParallelExceptionGuard copy_exc;
#ifdef _OPENMP
#pragma omp parallel for if (ntasks > 1) schedule(dynamic, 1)
#endif
          for (int ti = 0; ti < ntasks; ti++) {
            copy_exc.run([&]() -> int {
              grid *dst = tasks[ti].dst;
              const auto &srcs = *(tasks[ti].srcs);
              const int fs = tasks[ti].f_start;
              const int fe = tasks[ti].f_end;
              FLOAT LocalZero[] = {0, 0, 0};
              for (grid *src : srcs) {
                if (dst->CopyZonesFromGridFields(src, LocalZero, fs, fe) == FAIL) {
                  return FAIL;
                }
              }
              return SUCCESS;
            });
          }
          if (copy_exc.check_or_rethrow() == FAIL) {
            ENZO_FAIL("Error in CopyZonesFromGridFields.\n");
          }
        }

        enzo_omp::ParallelExceptionGuard del_exc;
#ifdef _OPENMP
#pragma omp parallel for if (EndGrid > 1 && !use_gpu) schedule(dynamic, 1)
#endif
        for (int og = 0; og < EndGrid; og++) {
          del_exc.run([&]() -> int {
            if (old_grids[og]->ReturnProcessorNumber() == MyProcessorNumber)
              old_grids[og]->DeleteAllFields();
            return SUCCESS;
          });
        }
        del_exc.check_or_rethrow();
      }
    } else {
      if (NumberOfProcessors > 1) {
        CommunicationDirection = COMMUNICATION_POST_RECEIVE;
        for (Temp = FirstGrid, gridcount = 0; Temp && gridcount < EndGrid;
             Temp = Temp->NextGridThisLevel, gridcount++) {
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
      CommunicationDirection = COMMUNICATION_SEND;
      for (Temp = FirstGrid, gridcount = 0; Temp && gridcount < EndGrid;
           Temp = Temp->NextGridThisLevel, gridcount++) {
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

    /* Receive data */

    if (NumberOfProcessors > 1 && !used_gpu_xrank_copy) {
      if (CommunicationReceiveHandler() == FAIL)
        ENZO_FAIL("CommunicationReceiveHandler() failed!\n");
    }

    /* Delete old grids and increase total grid count and then advance
       FirstGrid pointer */

    for (Temp = FirstGrid, gridcount = 0; Temp && gridcount < EndGrid;
         Temp = Temp->NextGridThisLevel, gridcount++) {
      delete Temp->GridData;
      Temp->GridData = NULL;
      totalcount++;
    }

    FirstGrid = Temp;
#ifdef USE_MPI
    CommunicationBufferPurge();
#endif /* USE_MPI */
  }  // ENDWHILE grid batches

  return SUCCESS;
}
