/***********************************************************************
/
/  PREPARE DENSITY FIELD (CALLED BY EVOLVE LEVEL)
/
/  written by: Greg Bryan
/  date:       June, 1999
/  modifiedN:  Robert Harkness
/  date:       February, 2008
/
/ ======================================================================= 
/ This routine prepares the density field for all the grids on this level,
/ both particle and baryonic densities.  It also calculates the potential
/ field if this is level 0 (since this involves communication). 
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
#include "EnzoDevicePool.h"
#include "EnzoOpenMP.h"
#include "EnzoLevelPipeline.h"
#include "PotentialBatchTypes.h"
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
#include "communication.h"
#include "CommunicationUtilities.h"
#include "phys_constants.h"
#include "ActiveParticle.h"

/* function prototypes */

int DepositParticleMassField(HierarchyEntry *Grid, FLOAT Time = -1.0);

int CommunicationBufferPurge(void);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);

int ActiveParticleDepositMass(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                              LevelHierarchyEntry *LevelArray[], int level);

int PrepareGravitatingMassField1(HierarchyEntry *Grid);
#ifdef FAST_SIB
int PrepareGravitatingMassField2a(HierarchyEntry *Grid, int grid1, SiblingGridList SiblingList[],
                                  TopGridData *MetaData, int level, FLOAT When);
#else
int PrepareGravitatingMassField2a(HierarchyEntry *Grid, TopGridData *MetaData,
                                  LevelHierarchyEntry *LevelArray[], int level, FLOAT When);
#endif

int PrepareGravitatingMassField2b(HierarchyEntry *Grid, int level);

#ifdef FAST_SIB
int ComputePotentialFieldLevelZero(TopGridData *MetaData, SiblingGridList SiblingList[],
                                   HierarchyEntry *Grids[], int NumberOfGrids);
#else
int ComputePotentialFieldLevelZero(TopGridData *MetaData, HierarchyEntry *Grids[],
                                   int NumberOfGrids);
#endif

int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);

extern int CopyPotentialFieldAverage;

static int SendRemoteDepositParticleChildren(HierarchyEntry *DepositGrid, HierarchyEntry *Grid,
                                             FLOAT DepositTime) {
  const int target_proc = DepositGrid->GridData->ReturnProcessorNumber();
  const int cur_proc = Grid->GridData->ReturnProcessorNumber();
  if (cur_proc != target_proc && cur_proc == MyProcessorNumber) {
    START_LOAD_TIMER;
    if (Grid->GridData->DepositParticlePositions(DepositGrid->GridData, DepositTime,
                                                 GRAVITATING_MASS_FIELD_PARTICLES) == FAIL) {
      return FAIL;
    }
    END_LOAD_TIMER(DepositGrid->GridData, 0);
  }
  if (Grid->NextGridThisLevel != NULL) {
    if (SendRemoteDepositParticleChildren(DepositGrid, Grid->NextGridThisLevel, DepositTime) ==
        FAIL) {
      return FAIL;
    }
  }
  if (Grid->NextGridNextLevel != NULL) {
    if (SendRemoteDepositParticleChildren(DepositGrid, Grid->NextGridNextLevel, DepositTime) ==
        FAIL) {
      return FAIL;
    }
  }
  return SUCCESS;
}

static int DepositLocalParticleSubtree(HierarchyEntry *DepositGrid, HierarchyEntry *Grid,
                                       FLOAT DepositTime) {
  if (Grid->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
    START_LOAD_TIMER;
    if (Grid->GridData->DepositParticlePositions(DepositGrid->GridData, DepositTime,
                                                 GRAVITATING_MASS_FIELD_PARTICLES) == FAIL) {
      return FAIL;
    }
    END_LOAD_TIMER(DepositGrid->GridData, 0);
  }
  if (Grid->NextGridThisLevel != NULL) {
    if (DepositLocalParticleSubtree(DepositGrid, Grid->NextGridThisLevel, DepositTime) == FAIL) {
      return FAIL;
    }
  }
  if (Grid->NextGridNextLevel != NULL) {
    if (DepositLocalParticleSubtree(DepositGrid, Grid->NextGridNextLevel, DepositTime) == FAIL) {
      return FAIL;
    }
  }
  return SUCCESS;
}

static void MarkChildUnderSubgrid(HierarchyEntry *Grid) {
  Grid->GridData->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD, 1.0, FALSE, TRUE);
  for (HierarchyEntry *sub = Grid->NextGridNextLevel; sub != NULL; sub = sub->NextGridThisLevel) {
    Grid->GridData->ZeroSolutionUnderSubgrid(sub->GridData, ZERO_UNDER_SUBGRID_FIELD, 1.0, FALSE,
                                             TRUE);
  }
}

static int SendRemoteDepositBaryonChildren(HierarchyEntry *DepositGrid, HierarchyEntry *Grid,
                                           FLOAT DepositTime) {
  const int target_proc = DepositGrid->GridData->ReturnProcessorNumber();
  const int cur_proc = Grid->GridData->ReturnProcessorNumber();
  if (cur_proc != target_proc && cur_proc == MyProcessorNumber) {
    MarkChildUnderSubgrid(Grid);
    if (Grid->GridData->DepositBaryons(DepositGrid->GridData, DepositTime) == FAIL) {
      return FAIL;
    }
  }
  if (Grid->NextGridThisLevel != NULL) {
    if (SendRemoteDepositBaryonChildren(DepositGrid, Grid->NextGridThisLevel, DepositTime) ==
        FAIL) {
      return FAIL;
    }
  }
  if (Grid->NextGridNextLevel != NULL) {
    if (SendRemoteDepositBaryonChildren(DepositGrid, Grid->NextGridNextLevel, DepositTime) ==
        FAIL) {
      return FAIL;
    }
  }
  return SUCCESS;
}

static int DepositLocalBaryonSubtree(HierarchyEntry *DepositGrid, HierarchyEntry *Grid,
                                     FLOAT DepositTime) {
  if (Grid->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
    MarkChildUnderSubgrid(Grid);
    if (Grid->GridData->DepositBaryons(DepositGrid->GridData, DepositTime) == FAIL) {
      return FAIL;
    }
  }
  if (Grid->NextGridThisLevel != NULL) {
    if (DepositLocalBaryonSubtree(DepositGrid, Grid->NextGridThisLevel, DepositTime) == FAIL) {
      return FAIL;
    }
  }
  if (Grid->NextGridNextLevel != NULL) {
    if (DepositLocalBaryonSubtree(DepositGrid, Grid->NextGridNextLevel, DepositTime) == FAIL) {
      return FAIL;
    }
  }
  return SUCCESS;
}

#define GRIDS_PER_LOOP 100000

#ifdef FAST_SIB
int PrepareDensityField(LevelHierarchyEntry *LevelArray[], int level, TopGridData *MetaData,
                        FLOAT When, SiblingGridList **SiblingGridListStorage)
#else   // !FAST_SIB
int PrepareDensityField(LevelHierarchyEntry *LevelArray[], int level, TopGridData *MetaData,
                        FLOAT When)
#endif  // end FAST_SIB
{

  /* Return if this does not concern us */
  if (!SelfGravity)
    return SUCCESS;

  LCAPERF_START("PrepareDensityField");

  int grid1, grid2, StartGrid, EndGrid;

  /* Set the time for evaluation of the fields, etc. */

  FLOAT EvaluateTime = LevelArray[level]->GridData->ReturnTime() +
                       When * LevelArray[level]->GridData->ReturnTimeStep();

  /* If level is above MaximumGravityRefinementLevel, then just
     update the gravity at the MaximumGravityRefinementLevel. */

  int reallevel = level;
  level = enzo::min(level, MaximumGravityRefinementLevel);

  /* Create an array (Grids) of all the grids. */

  HierarchyEntry **Grids;
  int NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);
  SiblingGridList *SiblingList = SiblingGridListStorage[level];
  [[maybe_unused]] const bool use_gpu_pdf = enzo::level::LevelPipeline::DeviceOffloadActive();

  /************************************************************************/
  /* Grids: Deposit particles in their GravitatingMassFieldParticles.
     (Do a batch of grids at a time; this is a loop over the batches)
  */

  if (traceMPI)
    enzo::print(tracePtr, "PrepareDensityField: Enter DepositParticleMassField (Send)\n");

#ifdef FORCE_MSG_PROGRESS
  CommunicationBarrier();
#endif

  TIME_MSG("Depositing particle mass field");
  LCAPERF_START("DepositParticleMassField");
  {
    enzo_omp::ScopedProfile prof_pdf(enzo_omp::PROF_PDF_DEPPART, level);
    for (StartGrid = 0; StartGrid < NumberOfGrids; StartGrid += GRIDS_PER_LOOP) {
      EndGrid = enzo::min(StartGrid + GRIDS_PER_LOOP, NumberOfGrids);

#ifndef BITWISE_IDENTICALITY
      if (use_gpu_pdf && enzo::level::LevelPipeline::DepositParticleMassFieldLevelDevice(
                             Grids, StartGrid, EndGrid, EvaluateTime)) {
        continue;
      }
#endif

      /* First, generate the receive calls. */

      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      if (NumberOfProcessors == 1) {
        enzo_omp::ScopedNestedGuard nested_guard(EndGrid - StartGrid, 1);
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (EndGrid - StartGrid >= 6 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
        for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
          exc_guard.run(
              [&]() -> int { return DepositParticleMassField(Grids[grid1], EvaluateTime); });
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          return FAIL;
        }
      } else {
        for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
          if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
            DepositParticleMassField(Grids[grid1], EvaluateTime);
          } else {
            if (Grids[grid1]->GridData->InitializeGravitatingMassFieldParticles(RefineBy) == FAIL) {
              ENZO_FAIL("Error in grid->InitializeGravitatingMassFieldParticles.\n");
            }
          }
        }
      }

#ifdef FORCE_MSG_PROGRESS
      CommunicationBarrier();
#endif

      if (traceMPI)
        enzo::print(tracePtr, "PrepareDensityField: Enter DepositParticleMassField (Receive)\n");

      /* Next, send data and process grids on the same processor. */

      CommunicationDirection = COMMUNICATION_SEND;
      if (NumberOfProcessors == 1) {
        const int dep_max_t = static_cast<int>(enzo_omp::max_threads());
        const int ng_dep = EndGrid - StartGrid;
        if (dep_max_t > 1 && ng_dep > 0 && !use_gpu_pdf) {
          std::vector<int> dep_heavy;
          std::vector<int> dep_light;
          dep_heavy.reserve(ng_dep);
          dep_light.reserve(ng_dep);
          auto count_subtree_particles = [](HierarchyEntry *root) -> int {
            int total = root->GridData->ReturnNumberOfParticles();
            std::vector<HierarchyEntry *> stack;
            if (root->NextGridNextLevel != NULL)
              stack.push_back(root->NextGridNextLevel);
            while (!stack.empty()) {
              HierarchyEntry *cur = stack.back();
              stack.pop_back();
              total += cur->GridData->ReturnNumberOfParticles();
              if (cur->NextGridThisLevel != NULL)
                stack.push_back(cur->NextGridThisLevel);
              if (cur->NextGridNextLevel != NULL)
                stack.push_back(cur->NextGridNextLevel);
            }
            return total;
          };
          std::vector<int> pcounts(ng_dep, 0);
          int tot_p = 0;
          for (int gi = 0; gi < ng_dep; gi++) {
            pcounts[gi] = count_subtree_particles(Grids[StartGrid + gi]);
            tot_p += pcounts[gi];
          }
          for (int gi = 0; gi < ng_dep; gi++) {
            if (ng_dep == 1 || (pcounts[gi] >= 4096 && pcounts[gi] * 3 >= tot_p)) {
              dep_heavy.push_back(StartGrid + gi);
            } else {
              dep_light.push_back(StartGrid + gi);
            }
          }
          if (!dep_heavy.empty()) {
            enzo_omp::ScopedNestedGuard dep_hguard(1, dep_max_t);
            for (int g1 : dep_heavy)
              DepositParticleMassField(Grids[g1], EvaluateTime);
          }
          if (!dep_light.empty()) {
            const int nld = static_cast<int>(dep_light.size());
            const int ld_outer = (nld < dep_max_t) ? nld : dep_max_t;
            enzo_omp::ScopedNestedGuard dep_lguard(ld_outer, 1);
            enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (ld_outer > 1) schedule(dynamic, 1)
#endif
            for (int idx = 0; idx < nld; idx++) {
              exc_guard.run([&]() -> int {
                return DepositParticleMassField(Grids[dep_light[idx]], EvaluateTime);
              });
            }
            if (exc_guard.check_or_rethrow() == FAIL) {
              return FAIL;
            }
          }
        } else {
          for (grid1 = StartGrid; grid1 < EndGrid; grid1++)
            DepositParticleMassField(Grids[grid1], EvaluateTime);
        }
      } else {
        /* Step A (master thread): send cross-rank descendant particle deposits over MPI. */
        std::vector<int> local_dep_grids;
        local_dep_grids.reserve(EndGrid - StartGrid);
        for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
          if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
            local_dep_grids.push_back(grid1);
          }
          if (Grids[grid1]->NextGridNextLevel != NULL) {
            FLOAT TimeMidStep = EvaluateTime;
            if (TimeMidStep < 0) {
              TimeMidStep = Grids[grid1]->GridData->ReturnTime() +
                            0.5 * Grids[grid1]->GridData->ReturnTimeStep();
            }
            if (SendRemoteDepositParticleChildren(Grids[grid1], Grids[grid1]->NextGridNextLevel,
                                                  TimeMidStep) == FAIL) {
              ENZO_FAIL("Error in SendRemoteDepositParticleChildren.\n");
            }
          }
        }
        /* Step B (OpenMP parallel with heavy/light nested partitioning across local target grids):
           deposit self and all local descendants into each target grid while MPI messages are in flight. */
        const int nloc = static_cast<int>(local_dep_grids.size());
        const int dep_max_t = static_cast<int>(enzo_omp::max_threads());
        if (dep_max_t > 1 && nloc > 0 && !use_gpu_pdf) {
          auto count_local_subtree_particles = [](HierarchyEntry *root) -> int {
            int total = root->GridData->ReturnNumberOfParticles();
            std::vector<HierarchyEntry *> stack;
            if (root->NextGridNextLevel != NULL)
              stack.push_back(root->NextGridNextLevel);
            while (!stack.empty()) {
              HierarchyEntry *cur = stack.back();
              stack.pop_back();
              if (cur->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
                total += cur->GridData->ReturnNumberOfParticles();
              }
              if (cur->NextGridThisLevel != NULL)
                stack.push_back(cur->NextGridThisLevel);
              if (cur->NextGridNextLevel != NULL)
                stack.push_back(cur->NextGridNextLevel);
            }
            return total;
          };
          std::vector<int> dep_heavy;
          std::vector<int> dep_light;
          dep_heavy.reserve(nloc);
          dep_light.reserve(nloc);
          std::vector<int> pcounts(nloc, 0);
          int tot_p = 0;
          for (int idx = 0; idx < nloc; idx++) {
            pcounts[idx] = count_local_subtree_particles(Grids[local_dep_grids[idx]]);
            tot_p += pcounts[idx];
          }
          for (int idx = 0; idx < nloc; idx++) {
            if (nloc == 1 || (pcounts[idx] >= 4096 && pcounts[idx] * 3 >= tot_p)) {
              dep_heavy.push_back(local_dep_grids[idx]);
            } else {
              dep_light.push_back(local_dep_grids[idx]);
            }
          }
          auto run_local_dep = [&](int g1) -> int {
            HierarchyEntry *target = Grids[g1];
            FLOAT TimeMidStep = EvaluateTime;
            if (TimeMidStep < 0) {
              TimeMidStep =
                  target->GridData->ReturnTime() + 0.5 * target->GridData->ReturnTimeStep();
            }
            START_LOAD_TIMER;
            int rc = target->GridData->DepositParticlePositions(target->GridData, TimeMidStep,
                                                                GRAVITATING_MASS_FIELD_PARTICLES);
            END_LOAD_TIMER(target->GridData, 0);
            if (rc == FAIL) {
              return FAIL;
            }
            if (target->NextGridNextLevel != NULL) {
              if (DepositLocalParticleSubtree(target, target->NextGridNextLevel, TimeMidStep) ==
                  FAIL) {
                return FAIL;
              }
            }
            return SUCCESS;
          };
          if (!dep_heavy.empty()) {
            enzo_omp::ScopedNestedGuard dep_hguard(1, dep_max_t);
            for (int g1 : dep_heavy) {
              if (run_local_dep(g1) == FAIL) {
                ENZO_FAIL("Error in local DepositParticleMassField.\n");
              }
            }
          }
          if (!dep_light.empty()) {
            const int nld = static_cast<int>(dep_light.size());
            const int ld_outer = (nld < dep_max_t) ? nld : dep_max_t;
            enzo_omp::ScopedNestedGuard dep_lguard(ld_outer, 1);
            enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (ld_outer > 1) schedule(dynamic, 1)
#endif
            for (int idx = 0; idx < nld; idx++) {
              exc_guard.run([&]() -> int { return run_local_dep(dep_light[idx]); });
            }
            if (exc_guard.check_or_rethrow() == FAIL) {
              ENZO_FAIL("Error in local DepositParticleMassField.\n");
            }
          }
        } else {
          enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (nloc > 1 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
          for (int idx = 0; idx < nloc; idx++) {
            exc_guard.run([&]() -> int {
              HierarchyEntry *target = Grids[local_dep_grids[idx]];
              FLOAT TimeMidStep = EvaluateTime;
              if (TimeMidStep < 0) {
                TimeMidStep =
                    target->GridData->ReturnTime() + 0.5 * target->GridData->ReturnTimeStep();
              }
              START_LOAD_TIMER;
              int rc = target->GridData->DepositParticlePositions(target->GridData, TimeMidStep,
                                                                  GRAVITATING_MASS_FIELD_PARTICLES);
              END_LOAD_TIMER(target->GridData, 0);
              if (rc == FAIL) {
                return FAIL;
              }
              if (target->NextGridNextLevel != NULL) {
                if (DepositLocalParticleSubtree(target, target->NextGridNextLevel, TimeMidStep) ==
                    FAIL) {
                  return FAIL;
                }
              }
              return SUCCESS;
            });
          }
          if (exc_guard.check_or_rethrow() == FAIL) {
            ENZO_FAIL("Error in local DepositParticleMassField.\n");
          }
        }
      }

      /* Finally, receive the data and process it. */

      CommunicationReceiveHandler();

    }  // ENDFOR grid batches
  }
  LCAPERF_STOP("DepositParticleMassField");

#ifdef FORCE_BUFFER_PURGE
  CommunicationBufferPurge();
#endif

#ifdef FORCE_MSG_PROGRESS
  CommunicationBarrier();
#endif

  /******************************************************************/
  /* Grids: compute the GravitatingMassField (baryons & particles). */
  /*   This is now split into two section. */

  if (traceMPI)
    enzo::print(tracePtr, "PrepareDensityField: P({}): PGMF1 (send)\n", MyProcessorNumber);

  TIME_MSG("PrepareGravitatingMassField1");
  LCAPERF_START("PrepareGravitatingMassField1");
  {
    enzo_omp::ScopedProfile prof_pdf(enzo_omp::PROF_PDF_PGMF1, level);
    for (StartGrid = 0; StartGrid < NumberOfGrids; StartGrid += GRIDS_PER_LOOP) {
      EndGrid = enzo::min(StartGrid + GRIDS_PER_LOOP, NumberOfGrids);

      if (use_gpu_pdf &&
          enzo::level::LevelPipeline::PrepareGMF1LevelDevice(Grids, StartGrid, EndGrid)) {
        continue;
      }

      /* ----- section 1 ---- */
      /* First, generate the receive calls. */

      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;

      if (NumberOfProcessors == 1) {
        enzo_omp::ScopedNestedGuard nested_guard(EndGrid - StartGrid, 1);
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (EndGrid - StartGrid >= 6 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
        for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
          exc_guard.run([&]() -> int { return PrepareGravitatingMassField1(Grids[grid1]); });
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          return FAIL;
        }
      } else {
        for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
          grid *g1 = Grids[grid1]->GridData;
          if (g1->ReturnProcessorNumber() != MyProcessorNumber) {
            if (g1->InitializeGravitatingMassField(RefineBy) == FAIL) {
              ENZO_FAIL("Error in grid->InitializeGravitatingMassField.\n");
            }
            continue;
          }
          const int pp = (Grids[grid1]->ParentGrid != NULL)
                             ? Grids[grid1]->ParentGrid->GridData->ReturnProcessorNumber()
                             : MyProcessorNumber;
          if (pp != MyProcessorNumber) {
            PrepareGravitatingMassField1(Grids[grid1]);
          } else {
            if (g1->InitializeGravitatingMassField(RefineBy) == FAIL) {
              ENZO_FAIL("Error in grid->InitializeGravitatingMassField.\n");
            }
            g1->ClearGravitatingMassField();
          }
        }
      }

      /* Next, send data and process grids on the same processor. */

      CommunicationDirection = COMMUNICATION_SEND;
      {
        std::vector<int> local_pgmf1;
        local_pgmf1.reserve(EndGrid - StartGrid);
        for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
          const int gp = Grids[grid1]->GridData->ReturnProcessorNumber();
          const int pp = (Grids[grid1]->ParentGrid != NULL)
                             ? Grids[grid1]->ParentGrid->GridData->ReturnProcessorNumber()
                             : gp;
          if (gp == MyProcessorNumber && pp == MyProcessorNumber) {
            local_pgmf1.push_back(grid1);
          } else if (gp == MyProcessorNumber || pp == MyProcessorNumber) {
            PrepareGravitatingMassField1(Grids[grid1]);
          }
        }
        const int nloc = static_cast<int>(local_pgmf1.size());
        const int pg1_max_t = static_cast<int>(enzo_omp::max_threads());
        const int pg1_outer = (nloc == 1) ? 1 : ((nloc < pg1_max_t) ? nloc : pg1_max_t);
        const int pg1_inner = (nloc == 1 && pg1_max_t > 1) ? pg1_max_t : 1;
        enzo_omp::ScopedNestedGuard pg1_guard(pg1_outer, pg1_inner);
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (pg1_outer > 1 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
        for (int idx = 0; idx < nloc; idx++) {
          exc_guard.run(
              [&]() -> int { return PrepareGravitatingMassField1(Grids[local_pgmf1[idx]]); });
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          return FAIL;
        }
      }

      /* Finally, receive the data and process it. */

      CommunicationReceiveHandler();

    }  // ENDFOR grid batches
  }
  LCAPERF_STOP("PrepareGravitatingMassField1");

#ifdef FORCE_MSG_PROGRESS
  CommunicationBarrier();
#endif

  if (traceMPI)
    enzo::print(tracePtr, "PrepareDensityField: P({}): PGMF2 (receive)\n", MyProcessorNumber);

  TIME_MSG("PrepareGravitatingMassField2");
  LCAPERF_START("PrepareGravitatingMassField2a");
  {
    enzo_omp::ScopedProfile prof_pdf(enzo_omp::PROF_PDF_PGMF2A, level);
    for (StartGrid = 0; StartGrid < NumberOfGrids; StartGrid += GRIDS_PER_LOOP) {
      EndGrid = enzo::min(StartGrid + GRIDS_PER_LOOP, NumberOfGrids);

#if defined(FAST_SIB) && !defined(BITWISE_IDENTICALITY)
      if (use_gpu_pdf && enzo::level::LevelPipeline::PrepareGMF2aLevelDevice(
                             Grids, StartGrid, EndGrid, SiblingList, MetaData, level, When)) {
        continue;
      }
#endif

      /* ----- section 2 ---- */
      /* First, generate the receive calls. */

      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
#ifdef BITWISE_IDENTICALITY
      CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
#else
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
#endif

#ifdef FAST_SIB
      for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
        if (NumberOfProcessors == 1 ||
            Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
          PrepareGravitatingMassField2a(Grids[grid1], grid1, SiblingList, MetaData, level, When);
        }
      }
#else
      for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
        if (NumberOfProcessors == 1 ||
            Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
          PrepareGravitatingMassField2a(Grids[grid1], MetaData, LevelArray, level, When);
        }
      }
#endif

#ifndef BITWISE_IDENTICALITY
      /* Next, send data and process grids on the same processor. */

      CommunicationDirection = COMMUNICATION_SEND;
#ifdef FAST_SIB
      if (NumberOfProcessors == 1) {
        enzo_omp::ScopedNestedGuard nested_guard(EndGrid - StartGrid, 1);
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (EndGrid - StartGrid > 1 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
        for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
          exc_guard.run([&]() -> int {
            return PrepareGravitatingMassField2a(Grids[grid1], grid1, SiblingList, MetaData, level,
                                                 When);
          });
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          return FAIL;
        }
      } else {
        /* Step A (master thread): send all cross-rank child baryon deposits and
         cross-rank sibling particle-mass overlaps over MPI immediately. */
        std::vector<int> local_pgmf2a;
        local_pgmf2a.reserve(EndGrid - StartGrid);
        for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
          grid *cur_grid = Grids[grid1]->GridData;
          const int p1 = cur_grid->ReturnProcessorNumber();
          if (p1 == MyProcessorNumber) {
            local_pgmf2a.push_back(grid1);
          }
          if (!SelfGravityGasOff && Grids[grid1]->NextGridNextLevel != NULL) {
            const FLOAT TimeMidStep = cur_grid->ReturnTime() + When * cur_grid->ReturnTimeStep();
            if (SendRemoteDepositBaryonChildren(Grids[grid1], Grids[grid1]->NextGridNextLevel,
                                                TimeMidStep) == FAIL) {
              ENZO_FAIL("Error in SendRemoteDepositBaryonChildren.\n");
            }
          }
          for (grid2 = 0; grid2 < SiblingList[grid1].NumberOfSiblings; grid2++) {
            grid *sib = SiblingList[grid1].GridList[grid2];
            const int p2 = sib->ReturnProcessorNumber();
            if (p1 != p2 && (p1 == MyProcessorNumber || p2 == MyProcessorNumber)) {
              cur_grid->CheckForOverlap(sib, MetaData->LeftFaceBoundaryCondition,
                                        MetaData->RightFaceBoundaryCondition,
                                        &grid::AddOverlappingParticleMassField);
            }
          }
        }
        /* Step B (OpenMP parallel with heavy/light nested partitioning across local target grids):
         deposit local baryons, add local sibling particle-mass overlaps, and apply ComovingGravitySourceTerm. */
        const int nloc = static_cast<int>(local_pgmf2a.size());
        const int pg2a_max_t = static_cast<int>(enzo_omp::max_threads());
        auto run_local_pgmf2a = [&](int g1) -> int {
          HierarchyEntry *he = Grids[g1];
          grid *cur_grid = he->GridData;
          START_LOAD_TIMER;
          int rc = SUCCESS;
          if (!SelfGravityGasOff) {
            const FLOAT TimeMidStep = cur_grid->ReturnTime() + When * cur_grid->ReturnTimeStep();
            cur_grid->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD);
            for (HierarchyEntry *sub = he->NextGridNextLevel; sub != NULL;
                 sub = sub->NextGridThisLevel) {
              cur_grid->ZeroSolutionUnderSubgrid(sub->GridData, ZERO_UNDER_SUBGRID_FIELD);
            }
            if (cur_grid->DepositBaryons(cur_grid, TimeMidStep) == FAIL) {
              rc = FAIL;
            }
            if (he->NextGridNextLevel != NULL) {
              if (DepositLocalBaryonSubtree(he, he->NextGridNextLevel, TimeMidStep) == FAIL) {
                rc = FAIL;
              }
            }
          }
          for (int s2 = 0; s2 < SiblingList[g1].NumberOfSiblings; s2++) {
            grid *sib = SiblingList[g1].GridList[s2];
            if (sib->ReturnProcessorNumber() == MyProcessorNumber) {
              cur_grid->CheckForOverlap(sib, MetaData->LeftFaceBoundaryCondition,
                                        MetaData->RightFaceBoundaryCondition,
                                        &grid::AddOverlappingParticleMassField);
            }
          }
          if (ComovingCoordinates) {
            if (cur_grid->ComovingGravitySourceTerm() == FAIL) {
              rc = FAIL;
            }
          }
          END_LOAD_TIMER(cur_grid, 0);
          return rc;
        };
        if (pg2a_max_t > 1 && nloc > 0 && !use_gpu_pdf) {
          std::vector<int> heavy_2a;
          std::vector<int> light_2a;
          heavy_2a.reserve(nloc);
          light_2a.reserve(nloc);
          double tot_w = 0.0;
          for (int idx = 0; idx < nloc; idx++) {
            tot_w += static_cast<double>(Grids[local_pgmf2a[idx]]->GridData->GetActiveSize());
          }
          for (int idx = 0; idx < nloc; idx++) {
            const int g1 = local_pgmf2a[idx];
            const double w = static_cast<double>(Grids[g1]->GridData->GetActiveSize());
            if (nloc == 1 || (w >= 32768.0 && w * 3.0 >= tot_w)) {
              heavy_2a.push_back(g1);
            } else {
              light_2a.push_back(g1);
            }
          }
          if (!heavy_2a.empty()) {
            enzo_omp::ScopedNestedGuard h2a_guard(1, pg2a_max_t);
            for (int g1 : heavy_2a) {
              if (run_local_pgmf2a(g1) == FAIL) {
                ENZO_FAIL("Error in local PrepareGravitatingMassField2a.\n");
              }
            }
          }
          if (!light_2a.empty()) {
            const int nl = static_cast<int>(light_2a.size());
            const int l_outer = (nl < pg2a_max_t) ? nl : pg2a_max_t;
            enzo_omp::ScopedNestedGuard l2a_guard(l_outer, 1);
            enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (l_outer > 1) schedule(dynamic, 1)
#endif
            for (int idx = 0; idx < nl; idx++) {
              exc_guard.run([&]() -> int { return run_local_pgmf2a(light_2a[idx]); });
            }
            if (exc_guard.check_or_rethrow() == FAIL) {
              ENZO_FAIL("Error in local PrepareGravitatingMassField2a.\n");
            }
          }
        } else {
          enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (nloc > 1 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
          for (int idx = 0; idx < nloc; idx++) {
            exc_guard.run([&]() -> int { return run_local_pgmf2a(local_pgmf2a[idx]); });
          }
          if (exc_guard.check_or_rethrow() == FAIL) {
            ENZO_FAIL("Error in local PrepareGravitatingMassField2a.\n");
          }
        }
      }
#else
      {
        enzo_omp::ScopedNestedGuard nested_guard(EndGrid - StartGrid, 1);
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (NumberOfProcessors == 1 && EndGrid - StartGrid > 1 && !use_gpu_pdf) \
    schedule(dynamic, 1)
#endif
        for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
          exc_guard.run([&]() -> int {
            return PrepareGravitatingMassField2a(Grids[grid1], MetaData, LevelArray, level, When);
          });
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          return FAIL;
        }
      }
#endif

      CommunicationReceiveHandler();
#endif /* BITWISE_IDENTICALITY */

    }  // ENDFOR grid batches
  }
  LCAPERF_STOP("PrepareGravitatingMassField2a");

#ifdef FORCE_BUFFER_PURGE
  CommunicationBufferPurge();
#endif

#ifdef FORCE_MSG_PROGRESS
  CommunicationBarrier();
#endif

  /************************************************************************/
  LCAPERF_START("PrepareGravitatingMassField2b");
  {
    enzo_omp::ScopedProfile prof_pdf(enzo_omp::PROF_PDF_PGMF2B, level);
    for (StartGrid = 0; StartGrid < NumberOfGrids; StartGrid += GRIDS_PER_LOOP) {
      EndGrid = enzo::min(StartGrid + GRIDS_PER_LOOP, NumberOfGrids);

      if (use_gpu_pdf &&
          enzo::level::LevelPipeline::PrepareGMF2bLevelDevice(Grids, StartGrid, EndGrid, level)) {
        continue;
      }

      /* ----- section 2 ---- */
      /* First, generate the receive calls. */

      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;

      for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
        if (level > 0 && NumberOfProcessors > 1) {
          const int gp = Grids[grid1]->GridData->ReturnProcessorNumber();
          const int pp = Grids[grid1]->ParentGrid->GridData->ReturnProcessorNumber();
          if (gp != MyProcessorNumber || pp == MyProcessorNumber) {
            continue;
          }
        }
        PrepareGravitatingMassField2b(Grids[grid1], level);
      }

      /* Next, send data and process grids on the same processor. */

      CommunicationDirection = COMMUNICATION_SEND;
      if (level > 0) {
        std::vector<int> local_pgmf2b;
        local_pgmf2b.reserve(EndGrid - StartGrid);
        for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
          const int gp = Grids[grid1]->GridData->ReturnProcessorNumber();
          const int pp = Grids[grid1]->ParentGrid->GridData->ReturnProcessorNumber();
          if (gp == MyProcessorNumber && pp == MyProcessorNumber) {
            local_pgmf2b.push_back(grid1);
          } else if (gp == MyProcessorNumber || pp == MyProcessorNumber) {
            PrepareGravitatingMassField2b(Grids[grid1], level);
          }
        }
        const int nloc = static_cast<int>(local_pgmf2b.size());
        const int pg2b_max_t = static_cast<int>(enzo_omp::max_threads());
        const int pg2b_outer = (nloc == 1) ? 1 : ((nloc < pg2b_max_t) ? nloc : pg2b_max_t);
        const int pg2b_inner = (nloc == 1 && pg2b_max_t > 1) ? pg2b_max_t : 1;
        enzo_omp::ScopedNestedGuard pg2b_guard(pg2b_outer, pg2b_inner);
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (pg2b_outer > 1 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
        for (int idx = 0; idx < nloc; idx++) {
          exc_guard.run([&]() -> int {
            return PrepareGravitatingMassField2b(Grids[local_pgmf2b[idx]], level);
          });
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          return FAIL;
        }
      }

      CommunicationReceiveHandler();

    }  // ENDFOR grid batches
  }
  LCAPERF_STOP("PrepareGravitatingMassField2b");

  /************************************************************************/
  /* Copy overlapping mass fields to ensure consistency and B.C.'s. */

  //  if (level > 0)

  if (traceMPI)
    enzo::print(tracePtr, "PrepareDensityField: P({}): COMF1 (send)\n", MyProcessorNumber);

  TIME_MSG("CopyOverlappingMassField");
  LCAPERF_START("CopyOverlappingMassField");
  {
    enzo_omp::ScopedProfile prof_pdf(enzo_omp::PROF_PDF_COMF, level);
    for (StartGrid = 0; StartGrid < NumberOfGrids; StartGrid += GRIDS_PER_LOOP) {
      EndGrid = enzo::min(StartGrid + GRIDS_PER_LOOP, NumberOfGrids);

#ifdef FAST_SIB
      if (use_gpu_pdf && enzo::level::LevelPipeline::CopyOverlappingMassFieldLevelDevice(
                             Grids, StartGrid, EndGrid, SiblingList, MetaData, level)) {
        continue;
      }
#endif

      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;

#ifdef FAST_SIB
      for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
        if (NumberOfProcessors > 1 &&
            Grids[grid1]->GridData->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        for (grid2 = 0; grid2 < SiblingList[grid1].NumberOfSiblings; grid2++) {
          grid *sib = SiblingList[grid1].GridList[grid2];
          if (NumberOfProcessors > 1 && sib->ReturnProcessorNumber() == MyProcessorNumber) {
            continue;
          }
          Grids[grid1]->GridData->CheckForOverlap(sib, MetaData->LeftFaceBoundaryCondition,
                                                  MetaData->RightFaceBoundaryCondition,
                                                  &grid::CopyOverlappingMassField);
        }
      }
#else
      for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
        if (NumberOfProcessors > 1 &&
            Grids[grid1]->GridData->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        for (grid2 = 0; grid2 < NumberOfGrids; grid2++) {
          if (NumberOfProcessors > 1 &&
              Grids[grid2]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
            continue;
          }
          Grids[grid1]->GridData->CheckForOverlap(
              Grids[grid2]->GridData, MetaData->LeftFaceBoundaryCondition,
              MetaData->RightFaceBoundaryCondition, &grid::CopyOverlappingMassField);
        }
      }
#endif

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
                                                      &grid::CopyOverlappingMassField);
            }
          }
        }
      }
      {
        enzo_omp::ScopedNestedGuard nested_guard(EndGrid - StartGrid, 1);
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (EndGrid - StartGrid > 1 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
        for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
          if (Grids[grid1]->GridData->ReturnProcessorNumber() != MyProcessorNumber)
            continue;
          exc_guard.run([&]() -> int {
            for (int s2 = 0; s2 < SiblingList[grid1].NumberOfSiblings; s2++) {
              grid *sib = SiblingList[grid1].GridList[s2];
              if (sib->ReturnProcessorNumber() == MyProcessorNumber) {
                if (Grids[grid1]->GridData->CheckForOverlap(
                        sib, MetaData->LeftFaceBoundaryCondition,
                        MetaData->RightFaceBoundaryCondition,
                        &grid::CopyOverlappingMassField) == FAIL) {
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
      }
#else
      for (grid1 = StartGrid; grid1 < EndGrid; grid1++)
        for (grid2 = 0; grid2 < NumberOfGrids; grid2++)
          Grids[grid1]->GridData->CheckForOverlap(
              Grids[grid2]->GridData, MetaData->LeftFaceBoundaryCondition,
              MetaData->RightFaceBoundaryCondition, &grid::CopyOverlappingMassField);
#endif

      CommunicationReceiveHandler();

    }  // ENDFOR grid batches
  }
  LCAPERF_STOP("CopyOverlappingMassField");

#ifdef FORCE_BUFFER_PURGE
  CommunicationBufferPurge();
#endif

#ifdef FORCE_MSG_PROGRESS
  CommunicationBarrier();
#endif

  CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

  /************************************************************************/
  /* Here Active particles have the opportunity to deposit mass into the
     temporary mass buffers.
   */

  ActiveParticleDepositMass(Grids, MetaData, NumberOfGrids, LevelArray, level);

  /************************************************************************/
  /* Compute the potential for the top grid. */

  if (level == 0) {
    enzo_omp::ScopedProfile prof_pdf(enzo_omp::PROF_PDF_L0POT, level);
    TIME_MSG("ComputePotentialFieldLevelZero");
    LCAPERF_START("ComputePotentialFieldLevelZero");
    TIMER_START("ComputePotentialFieldLevelZero");
    if (traceMPI)
      enzo::print(tracePtr, "PrepareDensityField: P({}): CPFLZero (send-receive)\n",
                  MyProcessorNumber);
#ifdef FAST_SIB
    ComputePotentialFieldLevelZero(MetaData, SiblingList, Grids, NumberOfGrids);
#else
    ComputePotentialFieldLevelZero(MetaData, Grids, NumberOfGrids);
#endif
    TIMER_STOP("ComputePotentialFieldLevelZero");
    LCAPERF_STOP("ComputePotentialFieldLevelZero");
  }

  /************************************************************************/
  /* Compute a first iteration of the potential and share BV's. */

  int iterate;
  if (level > 0) {
    enzo_omp::ScopedProfile prof_pdf(enzo_omp::PROF_PDF_POT, level);
    LCAPERF_START("SolveForPotential");
    TIMER_START("SolveForPotential");
    /* Order local grids by descending active size and choose outer/inner threads. */
    std::vector<int> local_pot_grids;
    local_pot_grids.reserve(NumberOfGrids);
    double pot_total_work = 0.0;
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        local_pot_grids.push_back(grid1);
        double w = static_cast<double>(Grids[grid1]->GridData->GetActiveSize());
        pot_total_work += w;
      }
    }
    const int nloc_pot = static_cast<int>(local_pot_grids.size());
    if (nloc_pot > 1) {
      std::sort(local_pot_grids.begin(), local_pot_grids.end(), [&](int a, int b) {
        return Grids[a]->GridData->GetActiveSize() > Grids[b]->GridData->GetActiveSize();
      });
    }
    /* Use outer-grid parallelism when >= 2 local patches exist (zero barriers per V-cycle
       and full CACHE_AWARE smoothing), except when 1 dominant patch holds >50% of work
       or only 1 local patch exists, in which case all threads collaborate in the low-barrier
       persistent-team MultigridSolver. */
    const int pot_max_t = static_cast<int>(enzo_omp::max_threads());
    std::vector<int> heavy_pot_grids;
    std::vector<int> light_pot_grids;
    heavy_pot_grids.reserve(nloc_pot);
    light_pot_grids.reserve(nloc_pot);
    const double pot_heavy_thresh = (pot_max_t > 1) ? (pot_total_work * 0.15) : 1.0e30;
    for (int idx = 0; idx < nloc_pot; idx++) {
      int g1 = local_pot_grids[idx];
      double w = static_cast<double>(Grids[g1]->GridData->GetActiveSize());
      if (pot_max_t > 1 && (nloc_pot == 1 || (w >= 16384.0 && w > pot_heavy_thresh) ||
                            (w >= 4096.0 && w > pot_total_work * 0.35))) {
        heavy_pot_grids.push_back(g1);
      } else {
        light_pot_grids.push_back(g1);
      }
    }
    const int nheavy_pot = static_cast<int>(heavy_pot_grids.size());
    const int nlight_pot = static_cast<int>(light_pot_grids.size());
    const int light_pot_outer = (nlight_pot < pot_max_t) ? nlight_pot : pot_max_t;

    CopyPotentialFieldAverage = 1;
    const bool use_pot_batch =
        (use_gpu_pdf && nloc_pot >= 1 && MetaData->TopGridRank == 3) ||
        (pot_max_t > 1 && nloc_pot >= 2 && nloc_pot < pot_max_t && MetaData->TopGridRank == 3);
    std::vector<grid *> batch_pot_ptrs;
    if (use_pot_batch) {
      batch_pot_ptrs.reserve(nloc_pot);
      for (int idx = 0; idx < nloc_pot; idx++)
        batch_pot_ptrs.push_back(Grids[local_pot_grids[idx]]->GridData);
    }
#ifdef BITWISE_IDENTICALITY
    const bool use_gpu_pot_plan = false;
    const bool use_fused_pot_iters = false;
#else
#ifdef FORCE_MSG_PROGRESS
    const bool pot_mpi_barriers_safe = (NumberOfProcessors == 1);
#else
    const bool pot_mpi_barriers_safe = true;
#endif
    const bool use_gpu_pot_plan = pot_mpi_barriers_safe && use_gpu_pdf &&
                                  MetaData->TopGridRank == 3 && PotentialIterations >= 1;
    enzo::grav::LevelPotentialExchangePlan pot_plan;
    if (use_gpu_pot_plan) {
      for (int idx = 0; idx < nloc_pot; ++idx) {
        grid *pg = Grids[local_pot_grids[idx]]->GridData;
        const int gd0 = pg->ReturnGravitatingMassFieldDimension(0);
        const int gd1 = pg->ReturnGravitatingMassFieldDimension(1);
        const int gd2 = pg->ReturnGravitatingMassFieldDimension(2);
        const int psz = gd0 * gd1 * gd2;
        if (psz > 0 && pg->ReturnGravitatingMassFieldCellSize() > FLOAT(0.0)) {
          pg->EnsurePotentialSlab(psz, false);
          pg->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadWrite);
        }
      }
#ifdef FAST_SIB
      enzo::grav::BuildLevelPotentialExchangePlan(Grids, NumberOfGrids, SiblingList, MetaData, true,
                                                  pot_plan);
#else
      enzo::grav::BuildLevelPotentialExchangePlan(Grids, NumberOfGrids, nullptr, MetaData, false,
                                                  pot_plan);
#endif
    }
    const bool use_fused_pot_iters = use_gpu_pot_plan && pot_plan.global_xrank_overlaps == 0 &&
                                     enzo::grav::QueryPersistentMultigridTeams() > 0;
#endif
    if (use_fused_pot_iters) {
      /* Zero cross-rank potential cuts on this level and persistent all-SM GPU
         multigrid is available: execute all PotentialIterations (fused RhsScale +
         V-cycles + outer-shell CopyPotentialField) inside a single GPU launch. */
      if (nloc_pot > 0) {
        if (grid::SolveForPotentialIterativeBatch(
                batch_pot_ptrs.data(), nloc_pot, level, EvaluateTime, PotentialIterations,
                pot_plan.local_dests.data(), static_cast<int>(pot_plan.local_dests.size()),
                pot_plan.local_overlaps.data(), static_cast<int>(pot_plan.local_overlaps.size()),
                pot_plan.max_local_shell) == FAIL) {
          ENZO_FAIL("Error in grid::SolveForPotentialIterativeBatch.\n");
        }
        if (CopyGravPotential) {
          for (int idx = 0; idx < nloc_pot; idx++)
            batch_pot_ptrs[idx]->CopyPotentialToBaryonField();
        }
      }
#ifndef BITWISE_IDENTICALITY
    } else if (use_gpu_pot_plan) {
      /* Coalesced multi-rank GPU potential iterations: keep kPotential resident on
         device across all PotentialIterations, packing all outbound cross-rank
         boundary faces in 1 batched GPU gather + 1 pinned D2H + 1 MPI super-buffer
         per peer rank, overlapped with rank-local shell copies. */
      const std::size_t send_bytes = pot_plan.total_send_elems * sizeof(Real);
      const std::size_t recv_bytes = pot_plan.total_recv_elems * sizeof(Real);
      Real *h_send = (send_bytes > 0)
                         ? static_cast<Real *>(enzo::device_pool::alloc_host_slab(send_bytes))
                         : nullptr;
      Real *h_recv = (recv_bytes > 0)
                         ? static_cast<Real *>(enzo::device_pool::alloc_host_slab(recv_bytes))
                         : nullptr;
      Real *d_send = nullptr;
      Real *d_recv = nullptr;
      if (enzo::target::unified_memory_compiled()) {
        d_send = h_send;
        d_recv = h_recv;
      } else {
        if (send_bytes > 0) {
          d_send = static_cast<Real *>(enzo::device_pool::alloc_device_slab(send_bytes));
        }
        if (recv_bytes > 0) {
          d_recv = static_cast<Real *>(enzo::device_pool::alloc_device_slab(recv_bytes));
        }
      }
      for (iterate = 0; iterate < PotentialIterations; iterate++) {
        const bool do_avg = (iterate > 0);
        CopyPotentialFieldAverage = do_avg ? 2 : 1;
        if (nloc_pot > 0) {
          if (grid::SolveForPotentialBatch(batch_pot_ptrs.data(), nloc_pot, level, EvaluateTime) ==
              FAIL) {
            ENZO_FAIL("Error in grid::SolveForPotentialBatch.\n");
          }
          if (CopyGravPotential) {
            for (int idx = 0; idx < nloc_pot; idx++)
              batch_pot_ptrs[idx]->CopyPotentialToBaryonField();
          }
        }
        if (enzo::grav::ExchangeAndApplyPotentialFacesDevice(pot_plan, do_avg, level, h_send,
                                                             d_send, h_recv, d_recv) == FAIL) {
          ENZO_FAIL("Error in ExchangeAndApplyPotentialFacesDevice.\n");
        }
      }
      if (!enzo::target::unified_memory_compiled()) {
        if (d_send != nullptr) {
          enzo::device_pool::free_device_slab(d_send, send_bytes);
        }
        if (d_recv != nullptr) {
          enzo::device_pool::free_device_slab(d_recv, recv_bytes);
        }
      }
      if (h_send != nullptr) {
        enzo::device_pool::free_host_slab(h_send, send_bytes);
      }
      if (h_recv != nullptr) {
        enzo::device_pool::free_host_slab(h_recv, recv_bytes);
      }
#endif
    } else {
      for (iterate = 0; iterate < PotentialIterations; iterate++) {
        if (iterate > 0)
          CopyPotentialFieldAverage = 2;

        if (use_pot_batch) {
          grid::SolveForPotentialBatch(batch_pot_ptrs.data(), nloc_pot, level, EvaluateTime);
          if (CopyGravPotential) {
            for (int idx = 0; idx < nloc_pot; idx++)
              batch_pot_ptrs[idx]->CopyPotentialToBaryonField();
          }
        } else {
          if (nheavy_pot > 0) {
            enzo_omp::ScopedNestedGuard heavy_pot_guard(1, pot_max_t);
            for (int idx = 0; idx < nheavy_pot; idx++) {
              int g1 = heavy_pot_grids[idx];
              Grids[g1]->GridData->SolveForPotential(level, EvaluateTime);
              if (CopyGravPotential)
                Grids[g1]->GridData->CopyPotentialToBaryonField();
            }
          }
          if (nlight_pot > 0) {
            enzo_omp::ScopedNestedGuard light_pot_guard(light_pot_outer, 1);
            enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (light_pot_outer > 1 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
            for (int idx = 0; idx < nlight_pot; idx++) {
              exc_guard.run([&]() -> int {
                int g1 = light_pot_grids[idx];
                if (Grids[g1]->GridData->SolveForPotential(level, EvaluateTime) == FAIL) {
                  return FAIL;
                }
                if (CopyGravPotential) {
                  if (Grids[g1]->GridData->CopyPotentialToBaryonField() == FAIL) {
                    return FAIL;
                  }
                }
                return SUCCESS;
              });
            }
            if (exc_guard.check_or_rethrow() == FAIL) {
              return FAIL;
            }
          }
        }

        if (traceMPI)
          enzo::print(tracePtr, "ITPOT post-recv\n");

#ifdef FORCE_MSG_PROGRESS
        CommunicationBarrier();
#endif

        TIME_MSG("CopyPotentialField");
        for (StartGrid = 0; StartGrid < NumberOfGrids; StartGrid += GRIDS_PER_LOOP) {
          EndGrid = enzo::min(StartGrid + GRIDS_PER_LOOP, NumberOfGrids);

#ifdef BITWISE_IDENTICALITY
          CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
#else
          CommunicationDirection = COMMUNICATION_POST_RECEIVE;
#endif
          CommunicationReceiveIndex = 0;
          CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
#ifdef FAST_SIB
          for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
            if (NumberOfProcessors > 1 &&
                Grids[grid1]->GridData->ReturnProcessorNumber() != MyProcessorNumber) {
              continue;
            }
            for (grid2 = 0; grid2 < SiblingList[grid1].NumberOfSiblings; grid2++) {
              grid *sib = SiblingList[grid1].GridList[grid2];
              if (NumberOfProcessors > 1 && sib->ReturnProcessorNumber() == MyProcessorNumber) {
                continue;
              }
              Grids[grid1]->GridData->CheckForOverlap(sib, MetaData->LeftFaceBoundaryCondition,
                                                      MetaData->RightFaceBoundaryCondition,
                                                      &grid::CopyPotentialField);
            }
#ifdef BITWISE_IDENTICALITY
            Grids[grid1]->GridData->CheckForOverlap(
                Grids[grid1]->GridData, MetaData->LeftFaceBoundaryCondition,
                MetaData->RightFaceBoundaryCondition, &grid::CopyPotentialField);
#else
            if (NumberOfProcessors == 1) {
              Grids[grid1]->GridData->CheckForOverlap(
                  Grids[grid1]->GridData, MetaData->LeftFaceBoundaryCondition,
                  MetaData->RightFaceBoundaryCondition, &grid::CopyPotentialField);
            }
#endif
          }  // ENDFOR grid1
#else
          for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
            if (NumberOfProcessors > 1 &&
                Grids[grid1]->GridData->ReturnProcessorNumber() != MyProcessorNumber) {
              continue;
            }
            for (grid2 = 0; grid2 < NumberOfGrids; grid2++) {
              if (NumberOfProcessors > 1 &&
                  Grids[grid2]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
                continue;
              }
              Grids[grid1]->GridData->CheckForOverlap(
                  Grids[grid2]->GridData, MetaData->LeftFaceBoundaryCondition,
                  MetaData->RightFaceBoundaryCondition, &grid::CopyPotentialField);
            }
          }
#endif

#ifndef BITWISE_IDENTICALITY
#ifdef FORCE_MSG_PROGRESS
          CommunicationBarrier();
#endif

          if (traceMPI)
            enzo::print(tracePtr, "ITPOT send\n");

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
                                                          &grid::CopyPotentialField);
                }
              }
            }
          }
          if (use_gpu_pdf) {
            grid::BeginCopyPotentialBatch();
          }
          {
            enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (EndGrid - StartGrid > 1 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
            for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
              if (Grids[grid1]->GridData->ReturnProcessorNumber() != MyProcessorNumber)
                continue;
              exc_guard.run([&]() -> int {
                for (int s2 = 0; s2 < SiblingList[grid1].NumberOfSiblings; s2++) {
                  grid *sib = SiblingList[grid1].GridList[s2];
                  if (sib->ReturnProcessorNumber() == MyProcessorNumber) {
                    if (Grids[grid1]->GridData->CheckForOverlap(
                            sib, MetaData->LeftFaceBoundaryCondition,
                            MetaData->RightFaceBoundaryCondition,
                            &grid::CopyPotentialField) == FAIL) {
                      return FAIL;
                    }
                  }
                }
                return Grids[grid1]->GridData->CheckForOverlap(
                    Grids[grid1]->GridData, MetaData->LeftFaceBoundaryCondition,
                    MetaData->RightFaceBoundaryCondition, &grid::CopyPotentialField);
              });
            }  // ENDFOR grid1
            if (exc_guard.check_or_rethrow() == FAIL) {
              return FAIL;
            }
          }
          if (use_gpu_pdf) {
            grid::FlushCopyPotentialBatch();
          }
#else
          if (use_gpu_pdf) {
            grid::BeginCopyPotentialBatch();
          }
          for (grid1 = StartGrid; grid1 < EndGrid; grid1++)
            for (grid2 = 0; grid2 < NumberOfGrids; grid2++)
              Grids[grid1]->GridData->CheckForOverlap(
                  Grids[grid2]->GridData, MetaData->LeftFaceBoundaryCondition,
                  MetaData->RightFaceBoundaryCondition, &grid::CopyPotentialField);
          if (use_gpu_pdf) {
            grid::FlushCopyPotentialBatch();
          }
#endif

          CommunicationReceiveHandler();
#endif

        }  // ENDFOR grid batches
      }  // ENDFOR iterations
    }  // ENDIF use_fused_pot_iters
    CopyPotentialFieldAverage = 0;
    TIMER_STOP("SolveForPotential");
    LCAPERF_STOP("SolveForPotential");
  }  // ENDIF level > 0

  /* if level > MaximumGravityRefinementLevel, then do final potential
     solve (and acceleration interpolation) here rather than in the main
     EvolveLevel since it involves communications. */

  if (reallevel > MaximumGravityRefinementLevel) {
    /* compute potential and acceleration on coarser level [LOCAL]
       (but only if there is at least a subgrid -- it should be only
       if there is a subgrrid on reallevel, but this is ok). */

    {
      enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (!use_gpu_pdf) schedule(guided)
#endif
      for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
        if (Grids[grid1]->NextGridNextLevel != NULL) {
          exc_guard.run([&]() -> int {
            if (Grids[grid1]->GridData->SolveForPotential(MaximumGravityRefinementLevel) == FAIL) {
              return FAIL;
            }
            if (CopyGravPotential) {
              return Grids[grid1]->GridData->CopyPotentialToBaryonField();
            }
            return Grids[grid1]->GridData->ComputeAccelerationField(
                (HydroMethod == Zeus_Hydro) ? DIFFERENCE_TYPE_STAGGERED : DIFFERENCE_TYPE_NORMAL,
                MaximumGravityRefinementLevel);
          });
        }
      }
      if (exc_guard.check_or_rethrow() == FAIL) {
        return FAIL;
      }
    }

    /* Interpolate potential for reallevel grids from coarser grids. */

    if (!CopyGravPotential) {
      int Dummy, GridCount;
      LevelHierarchyEntry *Temp, *LastTemp;
      HierarchyEntry *Temp3;
      LevelHierarchyEntry *FirstTemp = LevelArray[reallevel];

#ifdef FORCE_MSG_PROGRESS
      CommunicationBarrier();
#endif

      do {
        GridCount = 0;
        CommunicationDirection = COMMUNICATION_POST_RECEIVE;
        CommunicationReceiveIndex = 0;
        CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
        Temp = FirstTemp;
        while (Temp != NULL && GridCount++ < GRIDS_PER_LOOP) {
          Temp3 = Temp->GridHierarchyEntry;
          for (Dummy = reallevel; Dummy > MaximumGravityRefinementLevel; Dummy--)
            Temp3 = Temp3->ParentGrid;
          Temp->GridData->InterpolateAccelerations(Temp3->GridData);
          Temp = Temp->NextGridThisLevel;
        }  // ENDWHILE
        LastTemp = Temp;

        CommunicationDirection = COMMUNICATION_SEND;
        Temp = FirstTemp;
        while (Temp != LastTemp) {
          Temp3 = Temp->GridHierarchyEntry;
          for (Dummy = reallevel; Dummy > MaximumGravityRefinementLevel; Dummy--)
            Temp3 = Temp3->ParentGrid;
          Temp->GridData->InterpolateAccelerations(Temp3->GridData);
          Temp = Temp->NextGridThisLevel;
        }
        FirstTemp = LastTemp;

        CommunicationReceiveHandler();

      } while (LastTemp != NULL);

    }  // end:  if (!CopyGravPotential)

  }  // end: if (reallevel > MaximumGravityRefinementLevel)

  // --------------------------------------------------
  // MEMORY LEAK FIX
  //
  // valgrind error: "1,388,304 (67,352 direct, 1,320,952 indirect)
  // bytes in 130 blocks are definitely lost in loss record 22 of 46"
  //
  // Adding missing delete [] () for Grids[] allocated in
  // GenerateGridArray()
  // --------------------------------------------------

  delete[] Grids;

  // --------------------------------------------------

  LCAPERF_STOP("PrepareDensityField");
  return SUCCESS;
}
