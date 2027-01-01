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
#include <unordered_map>
#include <vector>
#include "ErrorExceptions.h"
#include "EnzoTiming.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoDevicePool.h"
#include "EnzoOpenMP.h"
#include "EnzoLevelPipeline.h"
#include "EnzoMpiTags.h"
#include "EnzoScratchPool.h"
#include "PotentialBatchTypes.h"
#include "PrepareDensityFieldHostExchange.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/SbcGraphRuntime.h"
#endif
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
#include "LevelAdjacencyCache.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "mpi/EnzoMpiExchange.h"
#include "mpi/EnzoMpiGpuIpcP2P.h"
#include "lb/EnzoCostModel.h"
#include "lb/EnzoLBTimer.h"
#include "phys_constants.h"
#include "ActiveParticle.h"

/* function prototypes */

int DepositParticleMassField(HierarchyEntry *Grid, FLOAT Time = -1.0);
int DepositBaryons(HierarchyEntry *Grid, FLOAT When);

int CommunicationBufferPurge(void);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);

int ActiveParticleDepositMass(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                              LevelHierarchyEntry *LevelArray[], int level);

int PrepareGravitatingMassField1(HierarchyEntry *Grid);
int PrepareGravitatingMassField2a(HierarchyEntry *Grid, int grid1, SiblingGridList SiblingList[],
                                  TopGridData *MetaData, FLOAT When);

int PrepareGravitatingMassField2b(HierarchyEntry *Grid, int level);

int ComputePotentialFieldLevelZero(TopGridData *MetaData, SiblingGridList SiblingList[],
                                   HierarchyEntry *Grids[], int NumberOfGrids);

int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);
int CreateSiblingList(HierarchyEntry **Grids, int NumberOfGrids, SiblingGridList *SiblingList,
                      int StaticLevelZero, TopGridData *MetaData, int level);

extern int CopyPotentialFieldAverage;

// Recursively send particle-mass deposits from non-target-rank descendants of Grid into
// DepositGrid->GRAVITATING_MASS_FIELD_PARTICLES at DepositTime (code units).
// Must be invoked during COMMUNICATION_SEND after target ranks post matching receives.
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

// Recursively deposit particles from local-rank descendants in Grid's subtree into
// DepositGrid->GRAVITATING_MASS_FIELD_PARTICLES at DepositTime (code units).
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

// Recursively send baryon-mass deposits from non-target-rank descendants of Grid into
// DepositGrid at DepositTime (code units), masking subgrid-covered cells beforehand.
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

// Recursively deposit baryon mass from local-rank descendants in Grid's subtree into
// DepositGrid at DepositTime (code units), masking subgrid-covered cells beforehand.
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

namespace {

// Cold level-scoped context passed by const reference across the three PrepareDensityField
// stages. Non-owning pointers reference hierarchy arrays, grid list, and sibling lists owned by
// PrepareDensityField (or caller-provided SiblingGridListStorage).
struct PrepareGravityLevelCtx {
  LevelHierarchyEntry **LevelArray = nullptr;
  int level = 0;
  int reallevel = 0;
  TopGridData *MetaData = nullptr;
  FLOAT When = FLOAT(0.0);
  FLOAT EvaluateTime = FLOAT(0.0);
  int RefinementFactor = 0;
  HierarchyEntry **Grids = nullptr;
  int NumberOfGrids = 0;
  SiblingGridList *SiblingList = nullptr;
  bool use_gpu_pdf = false;
  bool mpi_barriers_safe = true;
};

// Count particles across root's descendant subtree (or only local-rank descendants when
// local_only is true, counting root unconditionally) to split heavy vs. light OpenMP tasks.
static inline int CountSubtreeParticles(HierarchyEntry *root, bool local_only) {
  int total = root->GridData->ReturnNumberOfParticles();
  std::vector<HierarchyEntry *> stack;
  if (root->NextGridNextLevel != NULL) {
    stack.push_back(root->NextGridNextLevel);
  }
  while (!stack.empty()) {
    HierarchyEntry *cur = stack.back();
    stack.pop_back();
    if (!local_only || cur->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      total += cur->GridData->ReturnNumberOfParticles();
    }
    if (cur->NextGridThisLevel != NULL) {
      stack.push_back(cur->NextGridThisLevel);
    }
    if (cur->NextGridNextLevel != NULL) {
      stack.push_back(cur->NextGridNextLevel);
    }
  }
  return total;
}

}  // namespace

// =======================================================================
// Stage 1: DepositGravitatingMassParticlesLevel
//
// Purpose:
//   Initialize GravitatingMassFieldParticles on every grid at ctx.level and
//   deposit particles from each grid and its finer subgrid subtree at
//   ctx.EvaluateTime (code units), feeding Stage 2 mass assembly.
//
// Algorithm steps:
//   1. Attempt batched device particle deposition when BITWISE_IDENTICALITY
//      is disabled and the level pipeline reports offload success.
//   2. Post MPI receives (COMMUNICATION_POST_RECEIVE) or initialize remote
//      particle mass fields on non-owning ranks.
//   3. During COMMUNICATION_SEND, dispatch cross-rank descendant deposits on
//      the master thread and deposit local grids with heavy/light nested
//      OpenMP partitioning (single heavy patch uses inner parallelism; light
//      patches run concurrently without nesting).
//   4. Drain inbound deposits with CommunicationReceiveHandler and honor
//      optional FORCE_BUFFER_PURGE / FORCE_MSG_PROGRESS barriers.
//
// MPI / OpenMP / GPU invariants:
//   All MPI sends and CommunicationReceiveHandler run outside OpenMP parallel
//   regions. Device offload disables outer OpenMP grid loops to avoid
//   concurrent host threads racing on shared device staging buffers.
// =======================================================================
static int DepositGravitatingMassParticlesLevel(const PrepareGravityLevelCtx &ctx) {
  const int level = ctx.level;
  const FLOAT EvaluateTime = ctx.EvaluateTime;
  HierarchyEntry **Grids = ctx.Grids;
  const int NumberOfGrids = ctx.NumberOfGrids;
  [[maybe_unused]] const bool use_gpu_pdf = ctx.use_gpu_pdf;
  int grid1;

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
    enzo::lb::ScopedCallbackTimer lb_dep_timer(LoadBalancing == 5, [&](double dt) noexcept {
      enzo::lb::RecordSubcycleDepPartSec(level, dt);
    });
    bool dep_done = false;
#ifndef BITWISE_IDENTICALITY
    if (enzo::level::LevelPipeline::DepositRankParticlesLevel(Grids, 0, NumberOfGrids, level,
                                                              EvaluateTime)) {
      dep_done = true;
    }
#endif
    if (!dep_done) {
      /* First, generate the receive calls. */

      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      if (NumberOfProcessors == 1) {
        enzo_omp::ScopedNestedGuard nested_guard(NumberOfGrids, 1);
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (NumberOfGrids >= 6 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          exc_guard.run(
              [&]() -> int { return DepositParticleMassField(Grids[grid1], EvaluateTime); });
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          return FAIL;
        }
      } else {
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
            DepositParticleMassField(Grids[grid1], EvaluateTime);
          } else {
            if (Grids[grid1]->GridData->InitializeGravitatingMassFieldParticles(
                    ctx.RefinementFactor) == FAIL) {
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
        const int ng_dep = NumberOfGrids;
        if (dep_max_t > 1 && ng_dep > 0 && !use_gpu_pdf) {
          std::vector<int> dep_heavy;
          std::vector<int> dep_light;
          dep_heavy.reserve(ng_dep);
          dep_light.reserve(ng_dep);
          std::vector<int> pcounts(ng_dep, 0);
          int tot_p = 0;
          for (int gi = 0; gi < ng_dep; gi++) {
            pcounts[gi] = CountSubtreeParticles(Grids[gi], false);
            tot_p += pcounts[gi];
          }
          // Classify a single grid or any patch holding >= 1/3 of level particles (min 4096)
          // as heavy so it receives all inner OpenMP threads; remaining patches run outer-parallel.
          for (int gi = 0; gi < ng_dep; gi++) {
            if (ng_dep == 1 || (pcounts[gi] >= 4096 && pcounts[gi] * 3 >= tot_p)) {
              dep_heavy.push_back(gi);
            } else {
              dep_light.push_back(gi);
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
          for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
            DepositParticleMassField(Grids[grid1], EvaluateTime);
        }
      } else {
        /* Step A (master thread): send cross-rank descendant particle deposits over MPI. */
        std::vector<int> local_dep_grids;
        local_dep_grids.reserve(NumberOfGrids);
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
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
           deposit self and all local descendants into each target grid while MPI messages are in
           flight. */
        const int nloc = static_cast<int>(local_dep_grids.size());
        const int dep_max_t = static_cast<int>(enzo_omp::max_threads());
        if (dep_max_t > 1 && nloc > 0 && !use_gpu_pdf) {
          std::vector<int> dep_heavy;
          std::vector<int> dep_light;
          dep_heavy.reserve(nloc);
          dep_light.reserve(nloc);
          std::vector<int> pcounts(nloc, 0);
          int tot_p = 0;
          for (int idx = 0; idx < nloc; idx++) {
            pcounts[idx] = CountSubtreeParticles(Grids[local_dep_grids[idx]], true);
            tot_p += pcounts[idx];
          }
          // Partition local target grids into heavy (inner-parallel) and light (outer-parallel).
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
          // Run heavy target grids sequentially with full inner thread team, then light grids
          // concurrently with single-threaded inner deposit loops.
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
          // Single-thread or GPU-offload fallback: deposit each local target and its subtree.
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
    }
  }
  LCAPERF_STOP("DepositParticleMassField");

#ifdef FORCE_BUFFER_PURGE
  CommunicationBufferPurge();
#endif

#ifdef FORCE_MSG_PROGRESS
  CommunicationBarrier();
#endif

  return SUCCESS;
}

// =======================================================================
// Stage 2: AssembleGravitatingMassFieldLevel
//
// Purpose:
//   Allocate, zero, populate, and synchronize GravitatingMassField across
//   all grids at ctx.level (combining baryon density, overlapping particle
//   mass, and active-particle mass) before Stage 3 solves the Poisson
//   equation.
//
// Governing source:
//   Assembles the Poisson RHS density field (baryons + particles + active
//   particles), masking finer-subgrid-covered cells. ComovingGravitySourceTerm
//   subtracts the cosmic mean density (1.0 in cosmology code units where
//   GravitationalConstant == 1, or 0.0 for ProblemType 50/60/61).
//
// Algorithm steps:
//   1. PrepareGravitatingMassField1: initialize and zero total mass fields
//      (batching device zeroing via ScopedBatchZero on multi-rank CPU
//      runs) and exchange parent-level state.
//   2. PrepareGravitatingMassField2a: deposit baryons from self and
//      descendant subgrids (when SelfGravityGasOff is false), add sibling
//      particle-mass overlaps, and apply ComovingGravitySourceTerm.
//   3. PrepareGravitatingMassField2b: finalize level > 0 mass fields with
//      parent boundary coupling.
//   4. CopyOverlappingMassField: synchronize overlapping sibling faces for
//      consistency and boundary conditions, restore COMMUNICATION_SEND_RECEIVE,
//      and call ActiveParticleDepositMass.
//
// MPI / OpenMP / GPU invariants:
//   Each pass attempts its LevelPipeline GPU path first (2a skips GPU when
//   BITWISE_IDENTICALITY is defined). Under BITWISE_IDENTICALITY, multi-rank
//   2a chains receives in deterministic post order inside a serial nested
//   guard and runs ComovingGravitySourceTerm after receive completion.
// =======================================================================
static int AssembleGravitatingMassFieldLevel(const PrepareGravityLevelCtx &ctx) {
  LevelHierarchyEntry **LevelArray = ctx.LevelArray;
  const int level = ctx.level;
  TopGridData *MetaData = ctx.MetaData;
  const FLOAT When = ctx.When;
  HierarchyEntry **Grids = ctx.Grids;
  const int NumberOfGrids = ctx.NumberOfGrids;
  SiblingGridList *SiblingList = ctx.SiblingList;
  [[maybe_unused]] const bool use_gpu_pdf = ctx.use_gpu_pdf;
  int grid1, grid2;

  /******************************************************************/
  /* Grids: compute the GravitatingMassField (baryons & particles). */
  /*   This is now split into two section. */

  if (traceMPI)
    enzo::print(tracePtr, "PrepareDensityField: P({}): PGMF1 (send)\n", MyProcessorNumber);

  TIME_MSG("PrepareGravitatingMassField1");
  LCAPERF_START("PrepareGravitatingMassField1");
  {
    enzo_omp::ScopedProfile prof_pdf(enzo_omp::PROF_PDF_PGMF1, level);
    if (!(use_gpu_pdf &&
          enzo::level::LevelPipeline::PrepareGMF1LevelDevice(Grids, 0, NumberOfGrids))) {
      // Step 1: PrepareGravitatingMassField1 — post receives first (two-pass MPI protocol).

      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;

      if (NumberOfProcessors == 1) {
        enzo_omp::ScopedNestedGuard nested_guard(NumberOfGrids, 1);
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (NumberOfGrids >= 6 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          exc_guard.run([&]() -> int { return PrepareGravitatingMassField1(Grids[grid1]); });
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          return FAIL;
        }
      } else {
        // Remote grids only allocate; local grids with a remote parent post receives,
        // and parent-local grids batch-zero via ScopedBatchZero to coalesce flushes.
        enzo::device_pool::ScopedBatchZero batch_zero_gmf;
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          grid *g1 = Grids[grid1]->GridData;
          if (g1->ReturnProcessorNumber() != MyProcessorNumber) {
            if (g1->InitializeGravitatingMassField(ctx.RefinementFactor) == FAIL) {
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
            if (g1->InitializeGravitatingMassField(ctx.RefinementFactor) == FAIL) {
              ENZO_FAIL("Error in grid->InitializeGravitatingMassField.\n");
            }
            g1->ClearGravitatingMassField();
          }
        }
        batch_zero_gmf.flush();
      }

      /* Next, send data and process grids on the same processor. */

      CommunicationDirection = COMMUNICATION_SEND;
      {
        std::vector<int> local_pgmf1;
        local_pgmf1.reserve(NumberOfGrids);
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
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
    }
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
    bool pgmf2a_done = false;
#ifndef BITWISE_IDENTICALITY
    if (use_gpu_pdf && enzo::level::LevelPipeline::PrepareGMF2aLevelDevice(
                           Grids, 0, NumberOfGrids, SiblingList, MetaData, level, When)) {
      pgmf2a_done = true;
    }
#endif
    if (!pgmf2a_done) {
      // Step 2: PrepareGravitatingMassField2a — post receives before mass assembly.
#if defined(USE_MPI) && !defined(BITWISE_IDENTICALITY)
      const bool use_host_pmf_coalesced =
          (!use_gpu_pdf && NumberOfProcessors > 1 && MetaData->TopGridRank == 3 &&
           ShearingBoundaryDirection == -1);
      enzo::grav::HostMassOverlapExchange pmf_exch;
      if (use_host_pmf_coalesced) {
        pmf_exch.build_and_start(Grids, NumberOfGrids, SiblingList, MetaData,
                                 enzo::grav::HostMassOverlapOp::kAddPmf,
                                 enzo::mpi::Tag::kPrepareGmf2aSibling);
      }
#else
      const bool use_host_pmf_coalesced = false;
#endif

      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;

      for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
        if (NumberOfProcessors == 1 ||
            Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
          if (use_host_pmf_coalesced) {
            if (!SelfGravityGasOff && DepositBaryons(Grids[grid1], When) == FAIL) {
              ENZO_FAIL("Error in DepositBaryons.\n");
            }
          } else {
            PrepareGravitatingMassField2a(Grids[grid1], grid1, SiblingList, MetaData, When);
          }
        }
      }

      /* Next, send data and process grids on the same processor. */

      CommunicationDirection = COMMUNICATION_SEND;
#ifdef BITWISE_IDENTICALITY
      if (NumberOfProcessors > 1) {
        enzo::mpi::ExchangeContext::global().chain_receives_in_post_order(0, false);
      }
      if (NumberOfProcessors == 1) {
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          if (PrepareGravitatingMassField2a(Grids[grid1], grid1, SiblingList, MetaData, When) ==
              FAIL) {
            return FAIL;
          }
        }
      } else {
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          HierarchyEntry *he = Grids[grid1];
          grid *cur_grid = he->GridData;
          const int p1 = cur_grid->ReturnProcessorNumber();
          if (!SelfGravityGasOff && he->NextGridNextLevel != NULL) {
            const FLOAT TimeMidStep = cur_grid->ReturnTime() + When * cur_grid->ReturnTimeStep();
            if (SendRemoteDepositBaryonChildren(he, he->NextGridNextLevel, TimeMidStep) == FAIL) {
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
          if (p1 == MyProcessorNumber) {
            // Deposit local baryons after masking cells covered by finer subgrids.
            if (!SelfGravityGasOff) {
              const FLOAT TimeMidStep = cur_grid->ReturnTime() + When * cur_grid->ReturnTimeStep();
              cur_grid->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD);
              for (HierarchyEntry *sub = he->NextGridNextLevel; sub != NULL;
                   sub = sub->NextGridThisLevel) {
                cur_grid->ZeroSolutionUnderSubgrid(sub->GridData, ZERO_UNDER_SUBGRID_FIELD);
              }
              if (cur_grid->DepositBaryons(cur_grid, TimeMidStep) == FAIL) {
                return FAIL;
              }
              if (he->NextGridNextLevel != NULL) {
                if (DepositLocalBaryonSubtree(he, he->NextGridNextLevel, TimeMidStep) == FAIL) {
                  return FAIL;
                }
              }
            }
            // Add local-rank sibling particle-mass overlaps before draining remote MPI receives.
            for (int s2 = 0; s2 < SiblingList[grid1].NumberOfSiblings; s2++) {
              grid *sib = SiblingList[grid1].GridList[s2];
              if (sib->ReturnProcessorNumber() == MyProcessorNumber) {
                cur_grid->CheckForOverlap(sib, MetaData->LeftFaceBoundaryCondition,
                                          MetaData->RightFaceBoundaryCondition,
                                          &grid::AddOverlappingParticleMassField);
              }
            }
          }
        }
        // Drain remote overlaps serially in post order under a (1, 1) guard before applying
        // ComovingGravitySourceTerm (mean-density subtraction) in deterministic grid order.
        {
          enzo_omp::ScopedNestedGuard bitwise_recv_guard(1, 1);
          CommunicationReceiveHandler();
        }
        if (ComovingCoordinates) {
          for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
            if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
              if (Grids[grid1]->GridData->ComovingGravitySourceTerm() == FAIL) {
                return FAIL;
              }
            }
          }
        }
      }
#else
      if (NumberOfProcessors == 1) {
        enzo_omp::ScopedNestedGuard nested_guard(NumberOfGrids, 1);
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (NumberOfGrids > 1 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          exc_guard.run([&]() -> int {
            return PrepareGravitatingMassField2a(Grids[grid1], grid1, SiblingList, MetaData, When);
          });
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          return FAIL;
        }
      } else {
        /* Step A (master thread): send all cross-rank child baryon deposits and
         cross-rank sibling particle-mass overlaps over MPI immediately. */
        std::vector<int> local_pgmf2a;
        local_pgmf2a.reserve(NumberOfGrids);
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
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
          if (!use_host_pmf_coalesced) {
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
        }
        /* Step B (OpenMP parallel with heavy/light nested partitioning across local target grids):
           deposit local baryons, add local sibling particle-mass overlaps, and apply
           ComovingGravitySourceTerm. */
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
          // Add local-rank sibling particle overlaps and subtract the comoving mean density
          // inside the per-grid task to overlap CPU work with in-flight Step A MPI sends.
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
        // Partition local target grids into heavy (>= 32768 active cells and >= 1/3 of level
        // work, or single local grid) vs. light tasks for nested OpenMP scheduling.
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
          // Run heavy grids serially so inner loops use all threads, then dispatch light
          // grids outer-parallel with inner threads capped at 1 to avoid oversubscription.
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
          // Serial or GPU-offload fallback: skip nested splitting and disable outer
          // OpenMP when use_gpu_pdf is active to avoid contending on device staging.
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

#if defined(USE_MPI) && !defined(BITWISE_IDENTICALITY)
      if (use_host_pmf_coalesced) {
        pmf_exch.wait_and_apply();
      }
#endif
      CommunicationReceiveHandler();
#endif /* BITWISE_IDENTICALITY */
    }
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
    if (!(use_gpu_pdf &&
          enzo::level::LevelPipeline::PrepareGMF2bLevelDevice(Grids, 0, NumberOfGrids, level))) {
      // Step 3: PrepareGravitatingMassField2b — post parent-level boundary receives.

      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;

      for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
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
        local_pgmf2b.reserve(NumberOfGrids);
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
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
    }
  }
  LCAPERF_STOP("PrepareGravitatingMassField2b");

  /************************************************************************/
  // Step 4: CopyOverlappingMassField — sync sibling overlap faces for B.C. consistency.

  if (traceMPI)
    enzo::print(tracePtr, "PrepareDensityField: P({}): COMF1 (send)\n", MyProcessorNumber);

  TIME_MSG("CopyOverlappingMassField");
  LCAPERF_START("CopyOverlappingMassField");
  {
    enzo_omp::ScopedProfile prof_pdf(enzo_omp::PROF_PDF_COMF, level);
    bool comf_done = false;
    if (use_gpu_pdf && enzo::level::LevelPipeline::CopyOverlappingMassFieldLevelDevice(
                           Grids, 0, NumberOfGrids, SiblingList, MetaData, level)) {
      comf_done = true;
    }
    if (!comf_done) {
#if defined(USE_MPI) && !defined(BITWISE_IDENTICALITY)
      const bool use_host_comf_coalesced =
          (!use_gpu_pdf && NumberOfProcessors > 1 && MetaData->TopGridRank == 3 &&
           ShearingBoundaryDirection == -1);
      enzo::grav::HostMassOverlapExchange comf_exch;
      if (use_host_comf_coalesced) {
        comf_exch.build_and_start(Grids, NumberOfGrids, SiblingList, MetaData,
                                  enzo::grav::HostMassOverlapOp::kCopyGmf,
                                  enzo::mpi::Tag::kCopyOverlappingMass);
      }
#else
      const bool use_host_comf_coalesced = false;
#endif
      if (!use_host_comf_coalesced) {
        CommunicationDirection = COMMUNICATION_POST_RECEIVE;
        CommunicationReceiveIndex = 0;
        CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;

        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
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

        CommunicationDirection = COMMUNICATION_SEND;
        // Post cross-rank sends first, then run local-pair sibling copies while MPI is in flight.
        if (NumberOfProcessors > 1) {
          for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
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
      } else {
        CommunicationDirection = COMMUNICATION_SEND;
      }
      // Overlap local sibling mass-field copies with in-flight cross-rank sends; disable
      // outer OpenMP under use_gpu_pdf to keep device staging single-threaded.
      {
        std::vector<int> local_comf_grids;
        local_comf_grids.reserve(static_cast<std::size_t>(
            NumberOfProcessors > 1 ? (NumberOfGrids / NumberOfProcessors + 16) : NumberOfGrids));
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber &&
              SiblingList[grid1].NumberOfSiblings > 0) {
            local_comf_grids.push_back(grid1);
          }
        }
        const int nloc_comf = static_cast<int>(local_comf_grids.size());
        if (nloc_comf > 0) {
          enzo_omp::ScopedNestedGuard nested_guard(nloc_comf, 1);
          enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (nloc_comf > 1 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
          for (int idx = 0; idx < nloc_comf; idx++) {
            const int g1 = local_comf_grids[static_cast<std::size_t>(idx)];
            exc_guard.run([&]() -> int {
              for (int s2 = 0; s2 < SiblingList[g1].NumberOfSiblings; s2++) {
                grid *sib = SiblingList[g1].GridList[s2];
                if (sib->ReturnProcessorNumber() == MyProcessorNumber) {
                  if (Grids[g1]->GridData->CheckForOverlap(sib, MetaData->LeftFaceBoundaryCondition,
                                                           MetaData->RightFaceBoundaryCondition,
                                                           &grid::CopyOverlappingMassField) ==
                      FAIL) {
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
      }

      // Drain inbound sibling overlaps before restoring default send-receive mode and
      // calling ActiveParticleDepositMass on these same buffers.
#if defined(USE_MPI) && !defined(BITWISE_IDENTICALITY)
      if (use_host_comf_coalesced) {
        comf_exch.wait_and_apply();
      } else {
        CommunicationReceiveHandler();
      }
#else
      CommunicationReceiveHandler();
#endif
    }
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

  return SUCCESS;
}

// =======================================================================
// Stage 3: SolveGravityPotentialLevel
//
// Purpose:
//   Solve the gravitational potential on ctx.level and, when ctx.reallevel
//   exceeds MaximumGravityRefinementLevel, finalize coarser-level
//   accelerations and interpolate them onto ctx.reallevel grids.
//
// Boundary coupling:
//   CopyPotentialFieldAverage == 1 overwrites overlapping boundary faces on
//   iteration 0; == 2 averages 0.5 * (self + other) on subsequent iterations.
//
// Algorithm steps:
//   1. At level == 0, call ComputePotentialFieldLevelZero (root FFT solve).
//   2. At level > 0, sort local grids by descending active size, split
//      heavy vs. light OpenMP tasks, and run one of four solver paths:
//        (a) Fused GPU iterative batch (zero cross-rank overlaps and
//            persistent all-SM multigrid teams available).
//        (b) Coalesced multi-rank GPU plan with device-resident kPotential
//            and batched cross-rank face exchange.
//        (c) Coalesced multi-rank CPU plan with direct P2P MPI face
//            exchange overlapped with local shell copies.
//        (d) Legacy / BITWISE_IDENTICALITY iterative sibling
//            CopyPotentialField loop skipping isolated grids for iter > 0.
//   3. If ctx.reallevel > MaximumGravityRefinementLevel, solve potential
//      and compute accelerations on coarse parent grids and interpolate
//      accelerations onto ctx.reallevel via two-pass MPI exchange.
//
// MPI / OpenMP / GPU invariants:
//   Always resets CopyPotentialFieldAverage to 0 after level > 0 solves.
//   Pooled device/host slabs in path (b) are freed before exiting the
//   branch (unified memory aliases d_send/d_recv to h_send/h_recv and skips
//   separate device slab frees).
// =======================================================================
static int SolveGravityPotentialLevel(const PrepareGravityLevelCtx &ctx) {
  LevelHierarchyEntry **LevelArray = ctx.LevelArray;
  const int level = ctx.level;
  const int reallevel = ctx.reallevel;
  TopGridData *MetaData = ctx.MetaData;
  const FLOAT EvaluateTime = ctx.EvaluateTime;
  HierarchyEntry **Grids = ctx.Grids;
  const int NumberOfGrids = ctx.NumberOfGrids;
  SiblingGridList *SiblingList = ctx.SiblingList;
  [[maybe_unused]] const bool use_gpu_pdf = ctx.use_gpu_pdf;
  int grid1, grid2;

  /************************************************************************/
  // Step 1: Compute the level-0 potential via root FFT solve.

  if (level == 0) {
    enzo_omp::ScopedProfile prof_pdf(enzo_omp::PROF_PDF_L0POT, level);
    TIME_MSG("ComputePotentialFieldLevelZero");
    LCAPERF_START("ComputePotentialFieldLevelZero");
    TIMER_START("ComputePotentialFieldLevelZero");
    if (traceMPI)
      enzo::print(tracePtr, "PrepareDensityField: P({}): CPFLZero (send-receive)\n",
                  MyProcessorNumber);
    ComputePotentialFieldLevelZero(MetaData, SiblingList, Grids, NumberOfGrids);
    TIMER_STOP("ComputePotentialFieldLevelZero");
    LCAPERF_STOP("ComputePotentialFieldLevelZero");
  }

  /************************************************************************/
  // Step 2: Solve level > 0 potentials and iteratively exchange sibling boundary faces.

  int iterate;
  if (level > 0) {
    enzo::grav::ClearPreSolvedLevelPotential(level);
    enzo_omp::ScopedProfile prof_pdf(enzo_omp::PROF_PDF_POT, level);
    LCAPERF_START("SolveForPotential");
    TIMER_START("SolveForPotential");
    /* Order local grids by descending active size and choose outer/inner threads.
       On 3D GPU runs, MultigridSolverPersistentDevice sorts patches internally, so
       reuse thread_local staging vectors and skip host sorting and CPU partitioning. */
    const bool gpu_3d_pot_fast = (use_gpu_pdf && MetaData->TopGridRank == 3);
    static thread_local std::vector<int> local_pot_grids;
    local_pot_grids.clear();
    local_pot_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
    double pot_total_work = 0.0;
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        local_pot_grids.push_back(grid1);
        if (!gpu_3d_pot_fast) {
          double w = static_cast<double>(Grids[grid1]->GridData->GetActiveSize());
          pot_total_work += w;
        }
      }
    }
    const int nloc_pot = static_cast<int>(local_pot_grids.size());
    if (!gpu_3d_pot_fast && nloc_pot > 1) {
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
    if (!gpu_3d_pot_fast) {
      heavy_pot_grids.reserve(nloc_pot);
      light_pot_grids.reserve(nloc_pot);
      const double pot_heavy_thresh = (pot_max_t > 1) ? (pot_total_work * 0.45) : 1.0e30;
      for (int idx = 0; idx < nloc_pot; idx++) {
        int g1 = local_pot_grids[idx];
        double w = static_cast<double>(Grids[g1]->GridData->GetActiveSize());
        if (pot_max_t > 1 && (nloc_pot == 1 || (w >= 65536.0 && w > pot_heavy_thresh))) {
          heavy_pot_grids.push_back(g1);
        } else {
          light_pot_grids.push_back(g1);
        }
      }
    }
    CopyPotentialFieldAverage = 1;
    // On CPU, MultigridSolverBatch incurs 16 OpenMP barriers per V-cycle; only use it when
    // nloc_pot == 2 with large total work (>= 131072 cells) where outer parallelism would leave
    // most threads idle. For nloc_pot >= 3, outer-grid parallel fused RB-GS has 0 inner barriers.
    const bool use_pot_batch = (gpu_3d_pot_fast && nloc_pot >= 1) ||
                               (pot_max_t > 2 && nloc_pot == 2 && pot_total_work >= 131072.0 &&
                                MetaData->TopGridRank == 3);
    static thread_local std::vector<grid *> batch_pot_ptrs;
    batch_pot_ptrs.clear();
    if (use_pot_batch) {
      batch_pot_ptrs.reserve(static_cast<std::size_t>(nloc_pot));
      for (int idx = 0; idx < nloc_pot; idx++)
        batch_pot_ptrs.push_back(Grids[local_pot_grids[idx]]->GridData);
    }
#ifndef BITWISE_IDENTICALITY
    const bool pot_mpi_barriers_safe = ctx.mpi_barriers_safe;
    const bool use_gpu_pot_plan = pot_mpi_barriers_safe && use_gpu_pdf &&
                                  MetaData->TopGridRank == 3 && PotentialIterations >= 1;
    const bool use_host_pot_plan = pot_mpi_barriers_safe && !use_gpu_pdf &&
                                   NumberOfProcessors > 1 && MetaData->TopGridRank == 3 &&
                                   PotentialIterations >= 1;
    enzo::grav::LevelPotentialExchangePlan local_gpu_pot_plan;
    enzo::grav::LevelPotentialExchangePlan *pot_plan_ptr = &local_gpu_pot_plan;
    // Ensure device/host potential slabs exist before building/reusing peer exchange plans.
    if (use_gpu_pot_plan || use_host_pot_plan) {
      for (int idx = 0; idx < nloc_pot; ++idx) {
        grid *pg = Grids[local_pot_grids[idx]]->GridData;
        const int gd0 = pg->ReturnGravitatingMassFieldDimension(0);
        const int gd1 = pg->ReturnGravitatingMassFieldDimension(1);
        const int gd2 = pg->ReturnGravitatingMassFieldDimension(2);
        const int psz = gd0 * gd1 * gd2;
        if (psz > 0 && pg->ReturnGravitatingMassFieldCellSize() > FLOAT(0.0)) {
          pg->EnsurePotentialSlab(psz, false);
          if (use_gpu_pot_plan) {
            pg->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadWrite);
          }
        }
      }
      pot_plan_ptr = &enzo::grav::GetCachedLevelPotentialExchangePlan(
          level, Grids, NumberOfGrids, SiblingList, MetaData, use_gpu_pot_plan);
    }
    enzo::grav::LevelPotentialExchangePlan &pot_plan = *pot_plan_ptr;
    // Collectively initialize NVLink GPU IPC before per-rank branch selection so ranks with
    // zero cross-rank potential overlaps on P2P/IPC levels can execute their strictly
    // rank-local potential solve inside the single-rank CUDA graph without blocking peers.
    bool pot_exchange_is_p2p_only = (pot_plan.global_xrank_overlaps == 0);
#ifdef USE_MPI
    if (!pot_exchange_is_p2p_only && use_gpu_pot_plan) {
      auto &gipc = enzo::mpi::NodeGpuIpcP2P::get(enzo::mpi::GpuIpcChannelId::kDefault);
      const bool ipc_ready = gipc.ensure_initialized();
      pot_exchange_is_p2p_only = (ipc_ready || NumberOfProcessors <= 4);
    }
#endif
    const bool rank_local_no_xrank =
        (pot_plan.total_send_elems == 0 && pot_plan.total_recv_elems == 0);
    const bool use_fused_pot_iters = use_gpu_pot_plan && rank_local_no_xrank &&
                                     pot_exchange_is_p2p_only &&
                                     enzo::grav::QueryPersistentMultigridTeams() > 0;
    if (use_fused_pot_iters) {
      /* Zero cross-rank potential cuts on this rank (and strictly P2P/IPC exchange on peers)
         with persistent all-SM GPU multigrid available: execute all PotentialIterations (fused
         RhsScale + V-cycles + outer-shell CopyPotentialField) inside a single GPU graph launch.
         When called at mid-step (When == 0.5) on an unclamped gravity level without
         CopyGravPotential, also fuse ComputeLevelGravity's final post-exchange solve
         as iteration PotentialIterations (skipping the final shell copy) so EL_Grav
         reuses the already-converged device potential with zero extra RHS/launch. */
      CopyPotentialFieldAverage = (PotentialIterations > 1) ? 2 : 1;
      if (nloc_pot > 0) {
        const bool fuse_final_grav_solve =
            (!CopyGravPotential && ctx.When == FLOAT(0.5) && ctx.level == ctx.reallevel &&
             level <= MaximumGravityRefinementLevel);
        if (fuse_final_grav_solve) {
          if (enzo::grav::SolveForPotentialIterativeBatchFusedFinal(
                  batch_pot_ptrs.data(), nloc_pot, level, EvaluateTime, PotentialIterations + 1,
                  pot_plan.local_dests.data(), static_cast<int>(pot_plan.local_dests.size()),
                  pot_plan.local_overlaps.data(), static_cast<int>(pot_plan.local_overlaps.size()),
                  pot_plan.max_local_shell) == FAIL) {
            ENZO_FAIL("Error in enzo::grav::SolveForPotentialIterativeBatchFusedFinal.\n");
          }
          enzo::grav::RecordPreSolvedLevelPotential(level, EvaluateTime, batch_pot_ptrs.data(),
                                                    nloc_pot);
        } else {
          if (grid::SolveForPotentialIterativeBatch(
                  batch_pot_ptrs.data(), nloc_pot, level, EvaluateTime, PotentialIterations,
                  pot_plan.local_dests.data(), static_cast<int>(pot_plan.local_dests.size()),
                  pot_plan.local_overlaps.data(), static_cast<int>(pot_plan.local_overlaps.size()),
                  pot_plan.max_local_shell) == FAIL) {
            ENZO_FAIL("Error in grid::SolveForPotentialIterativeBatch.\n");
          }
        }
        if (CopyGravPotential) {
          for (int idx = 0; idx < nloc_pot; idx++)
            batch_pot_ptrs[idx]->CopyPotentialToBaryonField();
        }
      }
    } else if (use_gpu_pot_plan) {
      /* Coalesced multi-rank GPU potential iterations: keep kPotential resident on
         device across all PotentialIterations, packing all outbound cross-rank
         boundary faces in 1 batched GPU gather + 1 pinned D2H + 1 MPI super-buffer
         per peer rank, overlapped with rank-local shell copies. */
      const std::size_t send_bytes = pot_plan.total_send_elems * sizeof(Real);
      const std::size_t recv_bytes = pot_plan.total_recv_elems * sizeof(Real);
      bool all_ipc_send = false;
      bool all_ipc_recv = false;
#ifdef USE_MPI
      if (!enzo::target::unified_memory_compiled()) {
        auto &gipc = enzo::mpi::NodeGpuIpcP2P::get(enzo::mpi::GpuIpcChannelId::kDefault);
        const bool ipc_ready = gipc.ensure_initialized();
        if (ipc_ready) {
          all_ipc_send = true;
          all_ipc_recv = true;
          for (const auto &ss : pot_plan.send_spans) {
            if (ss.count > 0 && !gipc.is_intra_node_peer(ss.peer)) {
              all_ipc_send = false;
              break;
            }
          }
          for (const auto &rs : pot_plan.recv_spans) {
            if (rs.count > 0 && !gipc.is_intra_node_peer(rs.peer)) {
              all_ipc_recv = false;
              break;
            }
          }
        }
      }
#endif
      pot_plan.ensure_transfer_slabs(!all_ipc_send, !all_ipc_recv,
                                     enzo::target::unified_memory_compiled());
      Real *h_send = (send_bytes > 0 && !all_ipc_send) ? pot_plan.cached_h_send : nullptr;
      Real *h_recv = (recv_bytes > 0 && !all_ipc_recv) ? pot_plan.cached_h_recv : nullptr;
      Real *d_send = (send_bytes > 0) ? pot_plan.cached_d_send : nullptr;
      Real *d_recv = (recv_bytes > 0) ? pot_plan.cached_d_recv : nullptr;
      // Keep kPotential device-resident across all iterations; CopyPotentialFieldAverage
      // overwrites overlaps on iteration 0 (1) and averages 0.5*(self+other) thereafter.
      // When called at mid-step (When == 0.5) on an unclamped gravity level without
      // CopyGravPotential, also fuse ComputeLevelGravity's final post-exchange solve as
      // iteration PotentialIterations (skipping the final exchange) so EL_Grav reuses the
      // already-converged device potential with zero extra RHS scaling or MG launch.
      const bool fuse_final_grav_solve =
          (!CopyGravPotential && ctx.When == FLOAT(0.5) && ctx.level == ctx.reallevel &&
           level <= MaximumGravityRefinementLevel);
      struct MultiRankPotExCtx {
        enzo::grav::LevelPotentialExchangePlan *plan;
        int level;
        int exchange_iters;
        Real *h_send;
        Real *d_send;
        Real *h_recv;
        Real *d_recv;
        enzo::grav::MgMultiRankTrackBind mr_track;
        bool use_mr_track;
      };
      bool enable_mr_track = false;
#if defined(ENZO_GPU_GRAPHS)
      enable_mr_track = enzo::graph::graphs_enabled();
#endif
      MultiRankPotExCtx ex_ctx{&pot_plan, level, PotentialIterations, h_send, d_send, h_recv,
                               d_recv,    {},    enable_mr_track};
      auto between_cb = [](void *vctx, int outer_it) -> int {
        auto *c = static_cast<MultiRankPotExCtx *>(vctx);
        if (outer_it >= c->exchange_iters) {
          return SUCCESS;
        }
        const bool do_avg = (outer_it > 0);
        CopyPotentialFieldAverage = do_avg ? 2 : 1;
        return enzo::grav::ExchangeAndApplyPotentialFacesDevice(
            *c->plan, do_avg, c->level, c->h_send, c->d_send, c->h_recv, c->d_recv,
            c->use_mr_track ? &c->mr_track : nullptr, outer_it);
      };

      // Use persistent multi-iteration Schwarz multigrid when 3D teams are available.
      const bool can_use_persistent_multi_iter =
          (MetaData->TopGridRank == 3 && PotentialIterations >= 1 &&
           enzo::grav::QueryPersistentMultigridTeams() > 0);
      if (can_use_persistent_multi_iter) {
        const grid *const first_pot_g = (nloc_pot > 0) ? batch_pot_ptrs.front() : nullptr;
        const grid *const last_pot_g = (nloc_pot > 0) ? batch_pot_ptrs.back() : nullptr;
        const bool ov_cache_hit =
            (pot_plan.cached_patch_ov_gen == pot_plan.rebind_generation &&
             pot_plan.cached_patch_ov_nloc == nloc_pot &&
             pot_plan.cached_patch_ov_first == first_pot_g &&
             pot_plan.cached_patch_ov_last == last_pot_g && !pot_plan.cached_patch_ov.empty() &&
             pot_plan.local_dest_to_patch.size() == pot_plan.local_dest_grids.size() &&
             pot_plan.recv_dest_to_patch.size() == pot_plan.recv_dest_grids.size());
        if (!ov_cache_hit) {
          std::unordered_map<grid *, int> grid_to_slot;
          grid_to_slot.reserve(static_cast<std::size_t>(std::max(1, nloc_pot)) * 2u);
          for (int idx = 0; idx < nloc_pot; ++idx) {
            grid_to_slot[batch_pot_ptrs[static_cast<std::size_t>(idx)]] = idx;
          }
          // Mark local grids receiving local or remote potential overlap patches and map
          // each local/recv shell destination to its MG batch patch index.
          pot_plan.cached_patch_ov.assign(static_cast<std::size_t>(std::max(1, nloc_pot)), 0U);
          pot_plan.local_dest_to_patch.assign(pot_plan.local_dest_grids.size(), -1);
          for (std::size_t di = 0; di < pot_plan.local_dest_grids.size(); ++di) {
            auto it = grid_to_slot.find(pot_plan.local_dest_grids[di]);
            if (it != grid_to_slot.end()) {
              pot_plan.cached_patch_ov[static_cast<std::size_t>(it->second)] = 1U;
              pot_plan.local_dest_to_patch[di] = it->second;
            }
          }
          pot_plan.recv_dest_to_patch.assign(pot_plan.recv_dest_grids.size(), -1);
          for (std::size_t di = 0; di < pot_plan.recv_dest_grids.size(); ++di) {
            auto it = grid_to_slot.find(pot_plan.recv_dest_grids[di]);
            if (it != grid_to_slot.end()) {
              pot_plan.cached_patch_ov[static_cast<std::size_t>(it->second)] = 1U;
              pot_plan.recv_dest_to_patch[di] = it->second;
            }
          }
          pot_plan.cached_patch_ov_gen = pot_plan.rebind_generation;
          pot_plan.cached_patch_ov_nloc = nloc_pot;
          pot_plan.cached_patch_ov_first = first_pot_g;
          pot_plan.cached_patch_ov_last = last_pot_g;
        }
        const int num_pot_iters_eff =
            fuse_final_grav_solve ? (PotentialIterations + 1) : PotentialIterations;
        if (enzo::grav::SolveForPotentialIterativeBatchWithExchange(
                (nloc_pot > 0) ? batch_pot_ptrs.data() : nullptr, nloc_pot, level, EvaluateTime,
                num_pot_iters_eff, between_cb, &ex_ctx,
                (nloc_pot > 0) ? pot_plan.cached_patch_ov.data() : nullptr,
                enable_mr_track ? &ex_ctx.mr_track : nullptr, fuse_final_grav_solve) == FAIL) {
          ENZO_FAIL("Error in enzo::grav::SolveForPotentialIterativeBatchWithExchange.\n");
        }
        if (fuse_final_grav_solve && nloc_pot > 0) {
          enzo::grav::RecordPreSolvedLevelPotential(level, EvaluateTime, batch_pot_ptrs.data(),
                                                    nloc_pot);
        }
      } else {
        for (iterate = 0; iterate < PotentialIterations; iterate++) {
          const bool do_avg = (iterate > 0);
          CopyPotentialFieldAverage = do_avg ? 2 : 1;
          if (nloc_pot > 0) {
            if (grid::SolveForPotentialBatch(batch_pot_ptrs.data(), nloc_pot, level,
                                             EvaluateTime) == FAIL) {
              ENZO_FAIL("Error in grid::SolveForPotentialBatch.\n");
            }
          }
          if (enzo::grav::ExchangeAndApplyPotentialFacesDevice(pot_plan, do_avg, level, h_send,
                                                               d_send, h_recv, d_recv) == FAIL) {
            ENZO_FAIL("Error in ExchangeAndApplyPotentialFacesDevice.\n");
          }
        }
      }
      if (CopyGravPotential && nloc_pot > 0) {
        for (int idx = 0; idx < nloc_pot; idx++) {
          batch_pot_ptrs[idx]->CopyPotentialToBaryonField();
        }
      }
    } else if (use_host_pot_plan) {
      /* Coalesced multi-rank CPU potential iterations via direct P2P MPI:
         pack all outbound cross-rank boundary faces in parallel per peer, overlap
         rank-local shell copies while MPI is in flight, then parallel-apply inbound faces. */
      std::vector<std::uint8_t> has_sib_overlap(static_cast<std::size_t>(NumberOfGrids), 0U);
      for (int idx = 0; idx < nloc_pot; ++idx) {
        const int g1 = local_pot_grids[static_cast<std::size_t>(idx)];
        if (SiblingList[g1].NumberOfSiblings > 0) {
          has_sib_overlap[static_cast<std::size_t>(g1)] = 1U;
        }
      }
      // Collect local grids that have at least one overlapping sibling for iterate > 0 solves.
      std::vector<int> heavy_pot_iter;
      std::vector<int> light_pot_iter;
      heavy_pot_iter.reserve(heavy_pot_grids.size());
      light_pot_iter.reserve(light_pot_grids.size());
      for (int g1 : heavy_pot_grids) {
        if (has_sib_overlap[static_cast<std::size_t>(g1)] != 0U) {
          heavy_pot_iter.push_back(g1);
        }
      }
      for (int g1 : light_pot_grids) {
        if (has_sib_overlap[static_cast<std::size_t>(g1)] != 0U) {
          light_pot_iter.push_back(g1);
        }
      }
      bool all_batch_have_overlap = true;
      for (int idx = 0; idx < nloc_pot; ++idx) {
        if (has_sib_overlap[static_cast<std::size_t>(local_pot_grids[idx])] == 0U) {
          all_batch_have_overlap = false;
          break;
        }
      }

      // Precompute scaled Poisson RHS once across PotentialIterations using pooled scratch
      // and drive halo exchanges through persistent MPI_Recv_init / MPI_Send_init requests
      // backed by ScratchScope slabs (avoiding mmap/zero-fill/munmap cycles per step).
      enzo::ScratchScope rhs_scratch;
      std::vector<int> g1_to_loc(static_cast<std::size_t>(NumberOfGrids), -1);
      std::vector<std::size_t> pot_rhs_off(static_cast<std::size_t>(nloc_pot), 0);
      std::vector<Real *> pot_rhs_ptrs(static_cast<std::size_t>(nloc_pot), nullptr);
      std::vector<Real> pot_rhs_tol(static_cast<std::size_t>(nloc_pot), Real(0.0));
      std::size_t total_rhs_elems = 0;
      for (int idx = 0; idx < nloc_pot; ++idx) {
        const int g1 = local_pot_grids[static_cast<std::size_t>(idx)];
        g1_to_loc[static_cast<std::size_t>(g1)] = idx;
        grid *pg = Grids[g1]->GridData;
        const int psz = pg->ReturnGravitatingMassFieldDimension(0) *
                        pg->ReturnGravitatingMassFieldDimension(1) *
                        pg->ReturnGravitatingMassFieldDimension(2);
        pot_rhs_off[static_cast<std::size_t>(idx)] = total_rhs_elems;
        if (psz > 0 && pg->ReturnGravitatingMassFieldCellSize() > FLOAT(0.0)) {
          total_rhs_elems += static_cast<std::size_t>(psz);
        }
      }
      Real *rhs_pool_base =
          (total_rhs_elems > 0) ? rhs_scratch.alloc<Real>(total_rhs_elems) : nullptr;
      for (int idx = 0; idx < nloc_pot; ++idx) {
        grid *pg = Grids[local_pot_grids[static_cast<std::size_t>(idx)]]->GridData;
        const int psz = pg->ReturnGravitatingMassFieldDimension(0) *
                        pg->ReturnGravitatingMassFieldDimension(1) *
                        pg->ReturnGravitatingMassFieldDimension(2);
        if (rhs_pool_base != nullptr && psz > 0 &&
            pg->ReturnGravitatingMassFieldCellSize() > FLOAT(0.0)) {
          pot_rhs_ptrs[static_cast<std::size_t>(idx)] =
              rhs_pool_base + pot_rhs_off[static_cast<std::size_t>(idx)];
        }
      }
      // Build per-grid RHS slices in parallel from the shared ScratchScope pool.
      if (nloc_pot == 1 && pot_rhs_ptrs[0] != nullptr) {
        enzo_omp::ScopedNestedGuard rhs_guard(1, pot_max_t);
        Grids[local_pot_grids[0]]->GridData->PreparePotentialRHS(EvaluateTime, pot_rhs_ptrs[0],
                                                                 pot_rhs_tol[0]);
      } else if (nloc_pot > 1) {
        // Capture backing pointer on master thread; worker threads have empty thread_local copies.
        const int *const local_pot_data = local_pot_grids.data();
        const int rhs_outer = (nloc_pot < pot_max_t) ? nloc_pot : pot_max_t;
        enzo_omp::ScopedNestedGuard rhs_guard(rhs_outer, 1);
        enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (rhs_outer > 1) schedule(dynamic, 1)
#endif
        for (int idx = 0; idx < nloc_pot; ++idx) {
          if (pot_rhs_ptrs[static_cast<std::size_t>(idx)] != nullptr) {
            exc_guard.run([&]() -> int {
              return Grids[local_pot_data[idx]]->GridData->PreparePotentialRHS(
                  EvaluateTime, pot_rhs_ptrs[static_cast<std::size_t>(idx)],
                  pot_rhs_tol[static_cast<std::size_t>(idx)]);
            });
          }
        }
        if (exc_guard.check_or_rethrow() == FAIL) {
          return FAIL;
        }
      }

      Real *pot_send_ptr = (pot_plan.total_send_elems > 0)
                               ? rhs_scratch.alloc<Real>(pot_plan.total_send_elems)
                               : nullptr;
      Real *pot_recv_ptr = (pot_plan.total_recv_elems > 0)
                               ? rhs_scratch.alloc<Real>(pot_plan.total_recv_elems)
                               : nullptr;
      enzo::grav::HostPotentialExchangeSession pot_session;
      pot_session.init(pot_plan, level, pot_send_ptr, pot_recv_ptr);

      for (iterate = 0; iterate < PotentialIterations; ++iterate) {
        const bool do_avg = (iterate > 0);
        CopyPotentialFieldAverage = do_avg ? 2 : 1;
        const bool first_iter = (iterate == 0);
        // Pre-post persistent receives before multigrid to overlap halo arrival with V-cycles.
        pot_session.start_receives();
        if (use_pot_batch && (first_iter || all_batch_have_overlap)) {
          grid::SolveForPotentialBatchWithRHS(batch_pot_ptrs.data(), pot_rhs_ptrs.data(),
                                              pot_rhs_tol.data(), nloc_pot, level);
        } else {
          const std::vector<int> &h_list = first_iter ? heavy_pot_grids : heavy_pot_iter;
          const std::vector<int> &l_list = first_iter ? light_pot_grids : light_pot_iter;
          if (!h_list.empty()) {
            enzo_omp::ScopedNestedGuard heavy_pot_guard(1, pot_max_t);
            for (int g1 : h_list) {
              const int loc = g1_to_loc[static_cast<std::size_t>(g1)];
              if (loc >= 0 && pot_rhs_ptrs[static_cast<std::size_t>(loc)] != nullptr) {
                Grids[g1]->GridData->SolveForPotentialWithRHS(
                    level, pot_rhs_ptrs[static_cast<std::size_t>(loc)],
                    pot_rhs_tol[static_cast<std::size_t>(loc)]);
              } else {
                Grids[g1]->GridData->SolveForPotential(level, EvaluateTime);
              }
            }
          }
          // After heavy grids finish under (1, pot_max_t), run light grids outer-parallel
          // with inner threads capped at 1 to avoid nested OpenMP oversubscription.
          const int nlight_cur = static_cast<int>(l_list.size());
          const int light_cur_outer = (nlight_cur < pot_max_t) ? nlight_cur : pot_max_t;
          if (nlight_cur > 0) {
            enzo_omp::ScopedNestedGuard light_pot_guard(light_cur_outer, 1);
            enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (light_cur_outer > 1) schedule(dynamic, 1)
#endif
            for (int idx = 0; idx < nlight_cur; ++idx) {
              exc_guard.run([&]() -> int {
                const int g1 = l_list[static_cast<std::size_t>(idx)];
                const int loc = g1_to_loc[static_cast<std::size_t>(g1)];
                if (loc >= 0 && pot_rhs_ptrs[static_cast<std::size_t>(loc)] != nullptr) {
                  return Grids[g1]->GridData->SolveForPotentialWithRHS(
                      level, pot_rhs_ptrs[static_cast<std::size_t>(loc)],
                      pot_rhs_tol[static_cast<std::size_t>(loc)]);
                }
                return Grids[g1]->GridData->SolveForPotential(level, EvaluateTime);
              });
            }
            if (exc_guard.check_or_rethrow() == FAIL) {
              return FAIL;
            }
          }
        }
        if (pot_session.exchange_and_apply(do_avg) == FAIL) {
          ENZO_FAIL("Error in HostPotentialExchangeSession::exchange_and_apply.\n");
        }
      }
      if (CopyGravPotential) {
        for (int idx = 0; idx < nloc_pot; ++idx) {
          Grids[local_pot_grids[idx]]->GridData->CopyPotentialToBaryonField();
        }
      }
    } else
#endif
    {
      /* Pre-classify sibling and cross-rank overlaps once before PotentialIterations
         so isolated grids skip redundant iterate > 0 solves and empty levels skip
         POST_RECEIVE / SEND / CommunicationReceiveHandler scans entirely. */
      struct PotOverlapPair {
        int g1;
        grid *sib;
      };
      std::vector<PotOverlapPair> xrank_recv_pairs;
      std::vector<PotOverlapPair> xrank_send_pairs;
      std::vector<int> local_copy_grids;
      std::vector<std::uint8_t> has_sib_overlap(static_cast<std::size_t>(NumberOfGrids), 0U);
      local_copy_grids.reserve(static_cast<std::size_t>(nloc_pot));

      // xrank_recv_pairs holds only g1-local pairs (target posts receives), whereas
      // xrank_send_pairs includes both sides because either owning rank initiates a send.
      bool any_xrank_pot = false;
      if (NumberOfProcessors > 1) {
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          const int p1 = Grids[grid1]->GridData->ReturnProcessorNumber();
          const bool g1_local = (p1 == MyProcessorNumber);
          const int nsib = SiblingList[grid1].NumberOfSiblings;
          bool g1_has_loc_sib = false;
          for (grid2 = 0; grid2 < nsib; grid2++) {
            grid *sib = SiblingList[grid1].GridList[grid2];
            const int p2 = sib->ReturnProcessorNumber();
            if (p1 != p2) {
              if (g1_local || p2 == MyProcessorNumber) {
                any_xrank_pot = true;
                if (g1_local) {
                  xrank_recv_pairs.push_back(PotOverlapPair{grid1, sib});
                }
                xrank_send_pairs.push_back(PotOverlapPair{grid1, sib});
              }
              has_sib_overlap[static_cast<std::size_t>(grid1)] = 1U;
            } else if (g1_local) {
              g1_has_loc_sib = true;
              has_sib_overlap[static_cast<std::size_t>(grid1)] = 1U;
            }
          }
          if (g1_local && (g1_has_loc_sib || nsib > 0)) {
            local_copy_grids.push_back(grid1);
          }
        }
      } else {
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          if (SiblingList[grid1].NumberOfSiblings > 0) {
            has_sib_overlap[static_cast<std::size_t>(grid1)] = 1U;
          }
          local_copy_grids.push_back(grid1);
        }
      }

      // Build iterate > 0 active subsets containing only grids with overlapping siblings
      // whose boundary conditions can change between potential iterations.
      std::vector<int> heavy_pot_iter;
      std::vector<int> light_pot_iter;
      heavy_pot_iter.reserve(heavy_pot_grids.size());
      light_pot_iter.reserve(light_pot_grids.size());
      for (int g1 : heavy_pot_grids) {
        if (has_sib_overlap[static_cast<std::size_t>(g1)] != 0U) {
          heavy_pot_iter.push_back(g1);
        }
      }
      for (int g1 : light_pot_grids) {
        if (has_sib_overlap[static_cast<std::size_t>(g1)] != 0U) {
          light_pot_iter.push_back(g1);
        }
      }
      bool all_batch_have_overlap = true;
      for (int idx = 0; idx < nloc_pot; idx++) {
        if (has_sib_overlap[static_cast<std::size_t>(local_pot_grids[idx])] == 0U) {
          all_batch_have_overlap = false;
          break;
        }
      }

      // First pass overwrites overlaps (CopyPotentialFieldAverage == 1); later passes
      // average them (== 2) and skip isolated grids whose boundary values cannot change.
      for (iterate = 0; iterate < PotentialIterations; iterate++) {
        if (iterate > 0)
          CopyPotentialFieldAverage = 2;

        const bool first_iter = (iterate == 0);
        if (use_pot_batch && (first_iter || all_batch_have_overlap)) {
          grid::SolveForPotentialBatch(batch_pot_ptrs.data(), nloc_pot, level, EvaluateTime);
        } else {
          const std::vector<int> &h_list = first_iter ? heavy_pot_grids : heavy_pot_iter;
          const std::vector<int> &l_list = first_iter ? light_pot_grids : light_pot_iter;
          if (!h_list.empty()) {
            enzo_omp::ScopedNestedGuard heavy_pot_guard(1, pot_max_t);
            for (int g1 : h_list) {
              Grids[g1]->GridData->SolveForPotential(level, EvaluateTime);
            }
          }
          // After heavy grids use all inner threads, dispatch light grids outer-parallel
          // (disabled under use_gpu_pdf to avoid concurrent device solver launches).
          const int nlight_cur = static_cast<int>(l_list.size());
          const int light_cur_outer = (nlight_cur < pot_max_t) ? nlight_cur : pot_max_t;
          if (nlight_cur > 0) {
            enzo_omp::ScopedNestedGuard light_pot_guard(light_cur_outer, 1);
            enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (light_cur_outer > 1 && !use_gpu_pdf) schedule(dynamic, 1)
#endif
            for (int idx = 0; idx < nlight_cur; idx++) {
              exc_guard.run([&]() -> int {
                int g1 = l_list[idx];
                return Grids[g1]->GridData->SolveForPotential(level, EvaluateTime);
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
        // Exchange cross-rank potential boundary faces (or post all sibling/self overlaps for
        // np=1).
        if (NumberOfProcessors > 1) {
          if (any_xrank_pot) {
            CommunicationDirection = COMMUNICATION_POST_RECEIVE;
            CommunicationReceiveIndex = 0;
            CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
            for (const PotOverlapPair &pr : xrank_recv_pairs) {
              Grids[pr.g1]->GridData->CheckForOverlap(pr.sib, MetaData->LeftFaceBoundaryCondition,
                                                      MetaData->RightFaceBoundaryCondition,
                                                      &grid::CopyPotentialField);
            }
#ifdef BITWISE_IDENTICALITY
            enzo::mpi::ExchangeContext::global().chain_receives_in_post_order(0, false);
#endif
#ifdef FORCE_MSG_PROGRESS
            CommunicationBarrier();
#endif
            if (traceMPI)
              enzo::print(tracePtr, "ITPOT send\n");
            CommunicationDirection = COMMUNICATION_SEND;
            for (const PotOverlapPair &pr : xrank_send_pairs) {
              Grids[pr.g1]->GridData->CheckForOverlap(pr.sib, MetaData->LeftFaceBoundaryCondition,
                                                      MetaData->RightFaceBoundaryCondition,
                                                      &grid::CopyPotentialField);
            }
          }
        } else {
          // Single-rank runs still issue POST_RECEIVE then SEND to honor CheckForOverlap's
          // two-pass contract, including self-overlaps for periodic boundaries.
          CommunicationDirection = COMMUNICATION_POST_RECEIVE;
          CommunicationReceiveIndex = 0;
          CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
          for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
            for (grid2 = 0; grid2 < SiblingList[grid1].NumberOfSiblings; grid2++) {
              grid *sib = SiblingList[grid1].GridList[grid2];
              Grids[grid1]->GridData->CheckForOverlap(sib, MetaData->LeftFaceBoundaryCondition,
                                                      MetaData->RightFaceBoundaryCondition,
                                                      &grid::CopyPotentialField);
            }
            Grids[grid1]->GridData->CheckForOverlap(
                Grids[grid1]->GridData, MetaData->LeftFaceBoundaryCondition,
                MetaData->RightFaceBoundaryCondition, &grid::CopyPotentialField);
          }
          CommunicationDirection = COMMUNICATION_SEND;
        }
#ifndef BITWISE_IDENTICALITY
        if (use_gpu_pdf) {
          grid::BeginCopyPotentialBatch();
        }
#endif
        // Run local sibling and self CopyPotentialField calls while MPI is in flight,
        // batched on GPU when use_gpu_pdf is active and serialized for BITWISE_IDENTICALITY.
        const int nloc_copy = static_cast<int>(local_copy_grids.size());
        if (nloc_copy > 0) {
#if defined(_OPENMP) && !defined(BITWISE_IDENTICALITY)
          const int copy_nt = enzo::max(1, enzo::min(pot_max_t, nloc_copy));
#endif
          enzo_omp::ParallelExceptionGuard exc_guard;
#if defined(_OPENMP) && !defined(BITWISE_IDENTICALITY)
#pragma omp parallel for if (copy_nt > 1 && !use_gpu_pdf) num_threads(copy_nt) schedule(static)
#endif
          for (int ci = 0; ci < nloc_copy; ci++) {
            const int g1_loc = local_copy_grids[static_cast<std::size_t>(ci)];
            exc_guard.run([&]() -> int {
              for (int s2 = 0; s2 < SiblingList[g1_loc].NumberOfSiblings; s2++) {
                grid *sib = SiblingList[g1_loc].GridList[s2];
                if (sib->ReturnProcessorNumber() == MyProcessorNumber) {
                  if (Grids[g1_loc]->GridData->CheckForOverlap(sib,
                                                               MetaData->LeftFaceBoundaryCondition,
                                                               MetaData->RightFaceBoundaryCondition,
                                                               &grid::CopyPotentialField) == FAIL) {
                    return FAIL;
                  }
                }
              }
              return Grids[g1_loc]->GridData->CheckForOverlap(
                  Grids[g1_loc]->GridData, MetaData->LeftFaceBoundaryCondition,
                  MetaData->RightFaceBoundaryCondition, &grid::CopyPotentialField);
            });
          }  // ENDFOR ci
          if (exc_guard.check_or_rethrow() == FAIL) {
            return FAIL;
          }
        }
#ifndef BITWISE_IDENTICALITY
        if (use_gpu_pdf) {
          grid::FlushCopyPotentialBatch();
        }
        if (any_xrank_pot) {
          CommunicationReceiveHandler();
        }
#else
        if (any_xrank_pot) {
          enzo_omp::ScopedNestedGuard bitwise_pot_guard(1, 1);
          CommunicationReceiveHandler();
        }
#endif
      }  // ENDFOR iterations

      if (CopyGravPotential) {
        for (int idx = 0; idx < nloc_pot; idx++) {
          Grids[local_pot_grids[idx]]->GridData->CopyPotentialToBaryonField();
        }
      }
    }  // ENDIF use_fused_pot_iters
    CopyPotentialFieldAverage = 0;
    TIMER_STOP("SolveForPotential");
    LCAPERF_STOP("SolveForPotential");
  }  // ENDIF level > 0

  // Step 3: When reallevel > MaximumGravityRefinementLevel, finalize coarse accelerations
  // and interpolate them onto reallevel grids (two-pass MPI) before returning.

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
              if (Grids[grid1]->GridData->CopyPotentialToBaryonField() == FAIL) {
                return FAIL;
              }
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

    /* Interpolate accelerations for reallevel grids from coarser grids. */

    {
      int Dummy;
      LevelHierarchyEntry *Temp;
      HierarchyEntry *Temp3;

#ifdef FORCE_MSG_PROGRESS
      CommunicationBarrier();
#endif

      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      for (Temp = LevelArray[reallevel]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        Temp3 = Temp->GridHierarchyEntry;
        for (Dummy = reallevel; Dummy > MaximumGravityRefinementLevel; Dummy--)
          Temp3 = Temp3->ParentGrid;
        Temp->GridData->InterpolateAccelerations(Temp3->GridData);
      }

      CommunicationDirection = COMMUNICATION_SEND;
      for (Temp = LevelArray[reallevel]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        Temp3 = Temp->GridHierarchyEntry;
        for (Dummy = reallevel; Dummy > MaximumGravityRefinementLevel; Dummy--)
          Temp3 = Temp3->ParentGrid;
        Temp->GridData->InterpolateAccelerations(Temp3->GridData);
      }

      CommunicationReceiveHandler();
    }

  }  // end: if (reallevel > MaximumGravityRefinementLevel)

  return SUCCESS;
}

// =======================================================================
// PrepareDensityField (called by EvolveLevel)
//
// Purpose:
//   Orchestrate gravity source assembly and potential solves for all
//   grids at level (clamped to MaximumGravityRefinementLevel when finer).
//   Part of the two-pass MPI pipeline in EvolveLevel that posts receives
//   before issuing sends and running local work.
//
// Algorithm steps:
//   1. Compute EvaluateTime at the caller's level, clamp level to
//      MaximumGravityRefinementLevel, build the flat Grids[] array and
//      (if caller storage is absent) an owned SiblingList, and populate
//      PrepareGravityLevelCtx.
//   2. Step 1 (DepositGravitatingMassParticlesLevel): initialize and
//      deposit particle mass fields across the level and subgrid subtrees.
//   3. Step 2 (AssembleGravitatingMassFieldLevel): assemble baryon,
//      particle, and active-particle mass fields and sync sibling overlaps.
//   4. Step 3 (SolveGravityPotentialLevel): solve root FFT or subgrid
//      multigrid potentials and interpolate accelerations if reallevel >
//      MaximumGravityRefinementLevel.
//
// MPI / OpenMP / GPU invariants:
//   OwnedGridsGuard and OwnedSiblingListGuard release Grids[] and any
//   locally created sibling lists on every return path, including early
//   FAIL returns and ENZO_FAIL exceptions (owned_siblings destructs first).
// =======================================================================
int PrepareDensityField(LevelHierarchyEntry *LevelArray[], int level, TopGridData *MetaData,
                        FLOAT When, SiblingGridList **SiblingGridListStorage) {
  if (!SelfGravity)
    return SUCCESS;

  LCAPERF_START("PrepareDensityField");

  // Evaluate time uses the un-clamped caller level before capping at
  // MaximumGravityRefinementLevel.
  const FLOAT level_time = LevelArray[level]->GridData->ReturnTime();
  const FLOAT level_dt = LevelArray[level]->GridData->ReturnTimeStep();
  const FLOAT evaluate_time = level_time + When * level_dt;
  const int reallevel = level;
  level = enzo::min(level, MaximumGravityRefinementLevel);

  HierarchyEntry **Grids = NULL;
  const int NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);
  struct OwnedGridsGuard {
    HierarchyEntry **ptr = NULL;
    ~OwnedGridsGuard() { delete[] ptr; }
  } owned_grids;
  owned_grids.ptr = Grids;

  struct OwnedSiblingListGuard {
    SiblingGridList *list = NULL;
    int num_grids = 0;
    ~OwnedSiblingListGuard() {
      if (list != NULL) {
        if (!ConsumeBorrowedSiblingList(list)) {
          for (int g = 0; g < num_grids; ++g) {
            delete[] list[g].GridList;
          }
        }
        delete[] list;
      }
    }
  } owned_siblings;

  // Borrow caller-supplied sibling storage when present; otherwise build a temporary list.
  // Declaration order ensures owned_siblings destructs before owned_grids on every exit.
  SiblingGridList *SiblingList =
      (SiblingGridListStorage != NULL) ? SiblingGridListStorage[level] : NULL;
  if (SiblingList == NULL && NumberOfGrids > 0) {
    owned_siblings.list = new SiblingGridList[NumberOfGrids]();
    owned_siblings.num_grids = NumberOfGrids;
    if (CreateSiblingList(Grids, NumberOfGrids, owned_siblings.list, FALSE, MetaData, level) ==
        FAIL) {
      ENZO_FAIL("Error in CreateSiblingList in PrepareDensityField.\n");
    }
    SiblingList = owned_siblings.list;
  }

  // Under FORCE_MSG_PROGRESS on multi-rank runs, mpi_barriers_safe is false so
  // SolveGravityPotentialLevel bypasses the coalesced peer-exchange plan paths.
  PrepareGravityLevelCtx ctx;
  ctx.LevelArray = LevelArray;
  ctx.level = level;
  ctx.reallevel = reallevel;
  ctx.MetaData = MetaData;
  ctx.When = When;
  ctx.EvaluateTime = evaluate_time;
  ctx.RefinementFactor = RefineBy;
  ctx.Grids = Grids;
  ctx.NumberOfGrids = NumberOfGrids;
  ctx.SiblingList = SiblingList;
  ctx.use_gpu_pdf = enzo::level::LevelPipeline::DeviceOffloadActive();
#ifdef FORCE_MSG_PROGRESS
  ctx.mpi_barriers_safe = (NumberOfProcessors == 1);
#else
  ctx.mpi_barriers_safe = true;
#endif

  // Step 1: Deposit particles into GravitatingMassFieldParticles.
  if (DepositGravitatingMassParticlesLevel(ctx) == FAIL) {
    return FAIL;
  }

  // Step 2: Assemble total gravitating mass field (baryons, particles, active particles).
  if (AssembleGravitatingMassFieldLevel(ctx) == FAIL) {
    return FAIL;
  }

  // Step 3: Solve gravitational potential and interpolate coarse accelerations if needed.
  if (SolveGravityPotentialLevel(ctx) == FAIL) {
    return FAIL;
  }

  LCAPERF_STOP("PrepareDensityField");
  return SUCCESS;
}
