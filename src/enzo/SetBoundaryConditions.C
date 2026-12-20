/***********************************************************************
/
/  SET BOUNDARY CONDITIONS (CALLED BY EVOLVE LEVEL)
/
/  written by: Greg Bryan
/  date:       June, 1999
/  modifiedN:  Robert Harkness
/  date:       February, 2008
/
/  PURPOSE:
/======================================================================= 
/  This routine sets all the boundary conditions for Grids by either
/   interpolating from their parents or copying from sibling grids. 
/
/   This is part of a collection of routines called by EvolveLevel.
/   These have been optimized for enhanced message passing
/   performance by performing two passes -- one which generates
/   sends and the second which receives them.
/
/  modified: Robert Harkness, December 2007
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif /* USE_MPI */

#include <stdio.h>
#include <algorithm>
#include <vector>
#include "ErrorExceptions.h"
#include "EnzoTiming.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "EnzoLevelPipeline.h"
#include "BrickBatch.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "FastSiblingLocator.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "communication.h"
#include "CommunicationUtilities.h"

/* function prototypes */

int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);

#define GRIDS_PER_LOOP 100000

static int SetBoundaryConditionsImpl(HierarchyEntry *Grids[], int NumberOfGrids,
                                     SiblingGridList SiblingList[], int level,
                                     TopGridData *MetaData, ExternalBoundary *Exterior,
                                     LevelHierarchyEntry *Level, bool use_fast_sib,
                                     enzo::amr::SiblingHaloSession *defer_sibling_session) {
  int loopEnd = (ShearingBoundaryDirection != -1) ? 2 : 1;

  int grid1, grid2, StartGrid, EndGrid, loop;

  LCAPERF_START("SetBoundaryConditions");
  TIMER_START("SetBoundaryConditions");

  for (loop = 0; loop < loopEnd; loop++) {
#ifdef FORCE_MSG_PROGRESS
    CommunicationBarrier();
#endif

    if (loop == 0) {
      enzo_omp::ScopedProfile prof_sbc(enzo_omp::PROF_EL_SBC_PARENT, level);
      TIME_MSG("Interpolating boundaries from parent");

      for (StartGrid = 0; StartGrid < NumberOfGrids; StartGrid += GRIDS_PER_LOOP) {
        if (traceMPI)
          enzo::print(tracePtr, "SBC loop\n");

        EndGrid = enzo::min(StartGrid + GRIDS_PER_LOOP, NumberOfGrids);

        /* -------------- FIRST PASS ----------------- */
        /* Here, we just generate the calls to generate the receive buffers,
	 without actually doing anything. */

        LCAPERF_START("SetBC_Parent");

        CommunicationDirection = COMMUNICATION_POST_RECEIVE;
        CommunicationReceiveIndex = 0;

        if (level == 0) {
          bool safe_parallel_ext = (ProblemType != 2 && ProblemType != 3 && ProblemType != 4 &&
                                    ProblemType != 9 && ProblemType != 31 && ProblemType != 201);
#ifdef OOC_BOUNDARY
          safe_parallel_ext = false;
#endif
          if (safe_parallel_ext && !enzo::level::LevelPipeline::DeviceOffloadActive()) {
            enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (EndGrid - StartGrid > 1) schedule(dynamic, 1)
#endif
            for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
              exc_guard.run([&]() -> int {
                return Grids[grid1]->GridData->SetExternalBoundaryValues(Exterior);
              });
            }
            if (exc_guard.check_or_rethrow() == FAIL) {
              return FAIL;
            }
          } else {
            for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
              CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
              Grids[grid1]->GridData->SetExternalBoundaryValues(Exterior);
            }
          }
        } else if (NumberOfProcessors > 1) {
          for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
            const int child_proc = Grids[grid1]->GridData->ReturnProcessorNumber();
            const int parent_proc = Grids[grid1]->ParentGrid->GridData->ReturnProcessorNumber();
            if (child_proc == MyProcessorNumber && parent_proc != MyProcessorNumber) {
              CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
              Grids[grid1]->GridData->InterpolateBoundaryFromParent(
                  Grids[grid1]->ParentGrid->GridData);
            }
          }
        }

        /* -------------- SECOND PASS ----------------- */
        /* Now we generate all the sends, and do all the computation
	   for grids which are on the same processor as well. */

        CommunicationDirection = COMMUNICATION_SEND;
        if (level > 0) {
          std::vector<int> local_parent_grids;
          local_parent_grids.reserve(EndGrid - StartGrid);
          double tot_w = 0.0;
          for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
            const int child_proc = Grids[grid1]->GridData->ReturnProcessorNumber();
            const int parent_proc = Grids[grid1]->ParentGrid->GridData->ReturnProcessorNumber();
            if (child_proc == MyProcessorNumber && parent_proc == MyProcessorNumber) {
              local_parent_grids.push_back(grid1);
              tot_w += static_cast<double>(Grids[grid1]->GridData->GetActiveSize());
            } else if (child_proc == MyProcessorNumber || parent_proc == MyProcessorNumber) {
              Grids[grid1]->GridData->InterpolateBoundaryFromParent(
                  Grids[grid1]->ParentGrid->GridData);
            }
          }
          const int nlocal = static_cast<int>(local_parent_grids.size());
          if (enzo::level::LevelPipeline::DeviceOffloadActive()) {
            if (nlocal > 0) {
              if (grid::InterpolateBoundaryFromParentBatch(Grids, local_parent_grids.data(),
                                                           nlocal) == FAIL) {
                ENZO_FAIL("Error in grid::InterpolateBoundaryFromParentBatch.");
              }
            }
          } else {
            if (nlocal > 1) {
              std::sort(local_parent_grids.begin(), local_parent_grids.end(), [&](int a, int b) {
                return Grids[a]->GridData->GetActiveSize() > Grids[b]->GridData->GetActiveSize();
              });
            }
            const int sbc_max_t = static_cast<int>(enzo_omp::max_threads());
            std::vector<int> heavy_sbc;
            std::vector<int> light_sbc;
            heavy_sbc.reserve(nlocal);
            light_sbc.reserve(nlocal);
            const double sbc_heavy_cut = (sbc_max_t > 1) ? (tot_w * 0.45) : 1.0e30;
            for (int idx = 0; idx < nlocal; idx++) {
              const int g1 = local_parent_grids[idx];
              const double w = static_cast<double>(Grids[g1]->GridData->GetActiveSize());
              if (sbc_max_t > 1 && (nlocal == 1 || (w >= 32768.0 && w > sbc_heavy_cut))) {
                heavy_sbc.push_back(g1);
              } else {
                light_sbc.push_back(g1);
              }
            }
            if (!heavy_sbc.empty()) {
              enzo_omp::ScopedNestedGuard heavy_sbc_guard(1, sbc_max_t);
              for (int g1 : heavy_sbc)
                Grids[g1]->GridData->InterpolateBoundaryFromParent(Grids[g1]->ParentGrid->GridData);
            }
            const int nlight_sbc = static_cast<int>(light_sbc.size());
            if (nlight_sbc == 1) {
              enzo_omp::ScopedNestedGuard single_sbc_guard(1, sbc_max_t);
              const int g1 = light_sbc[0];
              Grids[g1]->GridData->InterpolateBoundaryFromParent(Grids[g1]->ParentGrid->GridData);
            } else if (nlight_sbc > 1) {
              const int sbc_outer = (nlight_sbc < sbc_max_t) ? nlight_sbc : sbc_max_t;
              enzo_omp::ScopedNestedGuard sbc_guard(sbc_outer, 1);
              enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (sbc_outer > 1) schedule(dynamic, 1)
#endif
              for (int idx = 0; idx < nlight_sbc; idx++) {
                const int g1 = light_sbc[idx];
                exc_guard.run([&]() -> int {
                  return Grids[g1]->GridData->InterpolateBoundaryFromParent(
                      Grids[g1]->ParentGrid->GridData);
                });
              }
              if (exc_guard.check_or_rethrow() == FAIL) {
                return FAIL;
              }
            }
          }
        }

        //Grids[StartGrid]->GridData->PrintToScreenBoundaries(0);

        /* -------------- THIRD PASS ----------------- */
        /* In this final step, we get the messages as they come in and
	   then match them to the methods which generate the receive
	   handle. */

        if (NumberOfProcessors > 1) {
          if (CommunicationReceiveHandler() == FAIL)
            ENZO_FAIL("CommunicationReceiveHandler() failed!\n");
        }

      }  // ENDFOR grid batches

      LCAPERF_STOP("SetBC_Parent");
    }
    TIME_MSG("Copying zones in SetBoundaryConditions");
    LCAPERF_START("SetBC_Siblings");
    {
      enzo_omp::ScopedProfile prof_sib(enzo_omp::PROF_EL_SBC_SIB, level);
      for (StartGrid = 0; StartGrid < NumberOfGrids; StartGrid += GRIDS_PER_LOOP) {
        EndGrid = enzo::min(StartGrid + GRIDS_PER_LOOP, NumberOfGrids);

        if (defer_sibling_session != nullptr && NumberOfGrids <= GRIDS_PER_LOOP &&
            ShearingBoundaryDirection == -1 && !enzo::hydro::is_mhd_ct(HydroMethod)) {
          if (defer_sibling_session->begin(Grids, StartGrid, EndGrid,
                                           use_fast_sib ? SiblingList : nullptr, NumberOfGrids,
                                           MetaData, use_fast_sib, level,
                                           /*async_local_d2d=*/true) == FAIL) {
            ENZO_FAIL("SiblingHaloSession::begin failed!\n");
          }
          continue;
        }
        if (enzo::level::LevelPipeline::TryExchangeSiblingHalos(
                Grids, StartGrid, EndGrid, use_fast_sib ? SiblingList : nullptr, NumberOfGrids,
                MetaData, use_fast_sib, level)) {
          continue;
        }

        /* -------------- FIRST PASS ----------------- */
        /* b) Copy any overlapping zones for sibling grids.  */

        CommunicationDirection = COMMUNICATION_POST_RECEIVE;
        CommunicationReceiveIndex = 0;

        if (NumberOfProcessors > 1) {
#ifdef FAST_SIB
          for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
            if (Grids[grid1]->GridData->ReturnProcessorNumber() != MyProcessorNumber) {
              continue;
            }
            for (grid2 = 0; grid2 < SiblingList[grid1].NumberOfSiblings; grid2++) {
              grid *sib = SiblingList[grid1].GridList[grid2];
              if (sib->ReturnProcessorNumber() != MyProcessorNumber) {
                Grids[grid1]->GridData->CheckForOverlap(sib, MetaData->LeftFaceBoundaryCondition,
                                                        MetaData->RightFaceBoundaryCondition,
                                                        &grid::CopyZonesFromGrid);
              }
            }
          }
#else
          for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
            if (Grids[grid1]->GridData->ReturnProcessorNumber() != MyProcessorNumber) {
              continue;
            }
            for (grid2 = 0; grid2 < NumberOfGrids; grid2++) {
              if (Grids[grid2]->GridData->ReturnProcessorNumber() != MyProcessorNumber) {
                Grids[grid1]->GridData->CheckForOverlap(
                    Grids[grid2]->GridData, MetaData->LeftFaceBoundaryCondition,
                    MetaData->RightFaceBoundaryCondition, &grid::CopyZonesFromGrid);
              }
            }
          }
#endif
        }

        /* -------------- SECOND PASS ----------------- */
        /* b) Copy any overlapping zones for sibling grids.  */

        CommunicationDirection = COMMUNICATION_SEND;
#ifdef FAST_SIB
        if (NumberOfProcessors > 1) {
          for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
            const int p1 = Grids[grid1]->GridData->ReturnProcessorNumber();
            for (grid2 = 0; grid2 < SiblingList[grid1].NumberOfSiblings; grid2++) {
              grid *sib = SiblingList[grid1].GridList[grid2];
              const int p2 = sib->ReturnProcessorNumber();
              if (p1 != p2 && (p1 == MyProcessorNumber || p2 == MyProcessorNumber)) {
                Grids[grid1]->GridData->CheckForOverlap(sib, MetaData->LeftFaceBoundaryCondition,
                                                        MetaData->RightFaceBoundaryCondition,
                                                        &grid::CopyZonesFromGrid);
              }
            }
          }
        }
        [[maybe_unused]] int total_local_sib_pairs = 0;
        std::vector<int> local_sib_grids;
        local_sib_grids.reserve(EndGrid - StartGrid);
        for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
          if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber &&
              SiblingList[grid1].NumberOfSiblings > 0) {
            total_local_sib_pairs += SiblingList[grid1].NumberOfSiblings;
            local_sib_grids.push_back(grid1);
          }
        }
        const int nloc_sib = static_cast<int>(local_sib_grids.size());
        if (nloc_sib > 1) {
          std::sort(local_sib_grids.begin(), local_sib_grids.end(), [&](int a, int b) {
            const std::int64_t wa = static_cast<std::int64_t>(SiblingList[a].NumberOfSiblings) *
                                    static_cast<std::int64_t>(Grids[a]->GridData->GetActiveSize());
            const std::int64_t wb = static_cast<std::int64_t>(SiblingList[b].NumberOfSiblings) *
                                    static_cast<std::int64_t>(Grids[b]->GridData->GetActiveSize());
            return wa > wb;
          });
        }
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (nloc_sib > 1 && total_local_sib_pairs >= 6) schedule(dynamic, 1)
#endif
        for (int idx = 0; idx < nloc_sib; idx++) {
          const int g1 = local_sib_grids[idx];
          exc_guard.run([&]() -> int {
            for (int g2 = 0; g2 < SiblingList[g1].NumberOfSiblings; g2++) {
              grid *sib = SiblingList[g1].GridList[g2];
              if (sib->ReturnProcessorNumber() == MyProcessorNumber) {
                if (Grids[g1]->GridData->CheckForOverlap(sib, MetaData->LeftFaceBoundaryCondition,
                                                         MetaData->RightFaceBoundaryCondition,
                                                         &grid::CopyZonesFromGrid) == FAIL) {
                  return FAIL;
                }
              }
            }
            return SUCCESS;
          });
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          return FAIL;
        }
#else
        if (NumberOfProcessors > 1) {
          for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
            const int p1 = Grids[grid1]->GridData->ReturnProcessorNumber();
            for (grid2 = 0; grid2 < NumberOfGrids; grid2++) {
              const int p2 = Grids[grid2]->GridData->ReturnProcessorNumber();
              if (p1 != p2 && (p1 == MyProcessorNumber || p2 == MyProcessorNumber)) {
                Grids[grid1]->GridData->CheckForOverlap(
                    Grids[grid2]->GridData, MetaData->LeftFaceBoundaryCondition,
                    MetaData->RightFaceBoundaryCondition, &grid::CopyZonesFromGrid);
              }
            }
          }
        }
        [[maybe_unused]] int total_local_sib_pairs = 0;
        for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
          if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
            total_local_sib_pairs += SiblingList[grid1].NumberOfSiblings;
          }
        }
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (EndGrid - StartGrid > 1 && total_local_sib_pairs >= 6) \
    schedule(dynamic, 1)
#endif
        for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
          exc_guard.run([&]() -> int {
            if (Grids[grid1]->GridData->ReturnProcessorNumber() != MyProcessorNumber) {
              return SUCCESS;
            }
            for (int g2 = 0; g2 < NumberOfGrids; g2++) {
              if (Grids[g2]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
                if (Grids[grid1]->GridData->CheckForOverlap(
                        Grids[g2]->GridData, MetaData->LeftFaceBoundaryCondition,
                        MetaData->RightFaceBoundaryCondition, &grid::CopyZonesFromGrid) == FAIL) {
                  return FAIL;
                }
              }
            }
            return SUCCESS;
          });
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          return FAIL;
        }
#endif

        /* -------------- THIRD PASS ----------------- */

        if (NumberOfProcessors > 1) {
          if (CommunicationReceiveHandler() == FAIL)
            ENZO_FAIL("CommunicationReceiveHandler() failed!\n");
        }

        LCAPERF_STOP("SetBC_Siblings");

      }  // end loop over batchs of grids
    }

    // ENDFOR loop (for ShearingBox)

    /* c) Apply external reflecting boundary conditions, if needed.  */

    bool has_reflecting_bc = false;
    for (int dim = 0; dim < MetaData->TopGridRank; dim++) {
      if (MetaData->LeftFaceBoundaryCondition[dim] == reflecting ||
          MetaData->RightFaceBoundaryCondition[dim] == reflecting) {
        has_reflecting_bc = true;
        break;
      }
    }
    if (defer_sibling_session == nullptr) {
      if (has_reflecting_bc) {
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
        const bool use_gpu = enzo::level::LevelPipeline::DeviceOffloadActive();
#pragma omp parallel for if (NumberOfGrids > 1 && !use_gpu) schedule(static)
#endif
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          exc_guard.run([&]() -> int {
            return Grids[grid1]->GridData->CheckForExternalReflections(
                MetaData->LeftFaceBoundaryCondition, MetaData->RightFaceBoundaryCondition);
          });
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          return FAIL;
        }
      }
    }

#ifdef FORCE_MSG_PROGRESS
    CommunicationBarrier();
#endif

    CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
  }

  TIMER_STOP("SetBoundaryConditions");
  LCAPERF_STOP("SetBoundaryConditions");

  return SUCCESS;
}

#ifdef FAST_SIB
int SetBoundaryConditions(HierarchyEntry *Grids[], int NumberOfGrids, SiblingGridList SiblingList[],
                          int level, TopGridData *MetaData, ExternalBoundary *Exterior,
                          LevelHierarchyEntry *Level) {
  return SetBoundaryConditionsImpl(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                   Level, true, nullptr);
}
#else
int SetBoundaryConditions(HierarchyEntry *Grids[], int NumberOfGrids, int level,
                          TopGridData *MetaData, ExternalBoundary *Exterior,
                          LevelHierarchyEntry *Level) {
  return SetBoundaryConditionsImpl(Grids, NumberOfGrids, nullptr, level, MetaData, Exterior, Level,
                                   false, nullptr);
}
#endif

int SetBoundaryConditionsDeferred(HierarchyEntry *Grids[], int NumberOfGrids,
                                  [[maybe_unused]] SiblingGridList SiblingList[], int level,
                                  TopGridData *MetaData, ExternalBoundary *Exterior,
                                  LevelHierarchyEntry *Level,
                                  enzo::amr::SiblingHaloSession *defer_sibling_session) {
  if (defer_sibling_session != nullptr) {
    for (int dim = 0; dim < MetaData->TopGridRank; ++dim) {
      if (MetaData->LeftFaceBoundaryCondition[dim] == reflecting ||
          MetaData->RightFaceBoundaryCondition[dim] == reflecting) {
        ENZO_FAIL(
            "SetBoundaryConditionsDeferred does not support reflecting boundaries when deferring "
            "sibling halo exchange.\n");
      }
    }
  }
#ifdef FAST_SIB
  return SetBoundaryConditionsImpl(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                   Level, true, defer_sibling_session);
#else
  return SetBoundaryConditionsImpl(Grids, NumberOfGrids, nullptr, level, MetaData, Exterior, Level,
                                   false, defer_sibling_session);
#endif
}
