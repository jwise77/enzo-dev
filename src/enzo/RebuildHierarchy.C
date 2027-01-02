/***********************************************************************
/
/  REBUILD HIERARCHY FUNCTION
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:  August, 1995 by GB
/              Rewritten to rebuild an entire level (and below) at a time.
/  modified2:  February 2004, by Alexei Kritsuk; Added RandomForcing support.
/  modified3:  Robert Harkness
/  date:       March, 2008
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
#if defined(__GLIBC__) && defined(_OPENMP)
#include <malloc.h>
#endif
#include <algorithm>
#include <unordered_map>
#include <vector>

#include "EnzoScratchPool.h"
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "EnzoLevelPipeline.h"
#include "EnzoBoundaryTarget.h"
#include "EnzoTarget.h"
#include "graph/EvolveLevelHostFree.h"
#include "graph/GpuGraphBackend.h"

namespace enzo::stars {
void InvalidateStarCache() noexcept;
}  // namespace enzo::stars
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "HPRefinementParameters.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "FastSiblingLocator.h"
#include "LevelAdjacencyCache.h"
#include "ProperNesting.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "CommunicationUtilities.h"
#include "lb/EnzoCostModel.h"
#include "mctp/RankMCTracerStore.h"
#include "lb/EnzoLoadBalanceConfig.h"
#include "lb/EnzoRebuildLoadBalance.h"
#ifdef TRANSFER
#include "rt/EnzoRTCostModel.h"
#include "rt/RTLoadBalanceOverlay.h"
#endif
#include "mpi/EnzoMpiCollectives.h"
#include "mpi/EnzoMpiExchange.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "particles/RankActiveParticleTable.h"
#include "particles/RankParticleRebin.h"
#include "particles/RankParticleStore.h"

/* function prototypes */

void AddLevel(LevelHierarchyEntry *LevelArray[], HierarchyEntry *Grid, int level);
void WriteListOfInts(FILE *fptr, int N, int nums[]);
int ReportMemoryUsage(const char *header = NULL);
int DepositParticleMassFlaggingField(LevelHierarchyEntry *LevelArray[], int level, bool AllLocal);
int DepositActiveParticleMassFlaggingField(LevelHierarchyEntry *LevelArray[], int level,
                                           int TopGridDims[]);
int CommunicationShareGrids(HierarchyEntry *GridHierarchyPointer[], int grids,
                            int ShareParticles = TRUE);
int CommunicationLoadBalanceGrids(HierarchyEntry *GridHierarchyPointer[], int NumberOfGrids,
                                  int MoveParticles = TRUE, int level = -1);
int ComputeHPOrderAndImpedanceHierarchy(LevelHierarchyEntry *LevelArray[],
                                        const TopGridData *MetaData);
int LoadBalanceHilbertCurve(HierarchyEntry *GridHierarchyPointer[], int NumberOfGrids,
                            int MoveParticles = TRUE, int level = -1);
int DetermineSubgridSizeExtrema(std::int64_t NumberOfCells, int level,
                                int MaximumStaticSubgridLevel);
int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);
int CreateSiblingList(HierarchyEntry **Grids, int NumberOfGrids, SiblingGridList *SiblingList,
                      int StaticLevelZero, TopGridData *MetaData, int level);
int FastSiblingLocatorInitialize(ChainingMeshStructure *Mesh, int Rank, int TopGridDims[]);
int FastSiblingLocatorFinalize(ChainingMeshStructure *Mesh);
int CopyZonesFromOldGrids(LevelHierarchyEntry *OldGrids, TopGridData *MetaData,
                          ChainingMeshStructure ChainingMesh);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);
#ifdef TRANSFER
int SetSubgridMarker(TopGridData &MetaData, LevelHierarchyEntry *LevelArray[], int level,
                     int UpdateReplicatedGridsOnly);
void MarkSubgridMarkerDirtyFromLevel(int level) noexcept;
#endif
double ReturnWallTime(void);

namespace {

// Populates parent and sibling ghost zones on a newly rebuilt intermediate AMR level
// before flagging it or prolonging `fine_level + 1` across its sibling seams.
// Invalidates cached MPI neighborhood plans from `fine_level` upward and frees temporary
// grid/sibling arrays on both success and failure.
void PopulateRebuiltIntermediateLevelHalos(LevelHierarchyEntry *LevelArray[], int fine_level,
                                           TopGridData *MetaData) {
  enzo::mpi::invalidate_level_neighborhood_plans(fine_level);
  HierarchyEntry **FineGrids = NULL;
  const int n_fine = GenerateGridArray(LevelArray, fine_level, &FineGrids);
  if (n_fine > 0) {
    for (int fg = 0; fg < n_fine; ++fg) {
      FineGrids[fg]->GridData->SetLevel(fine_level);
      if (HPParams.enabled != 0) {
        FineGrids[fg]->GridData->SetEffectiveGhostZones(NumberOfGhostZones);
      }
    }
    SiblingGridList *FineSiblingList = new SiblingGridList[n_fine]();
    auto cleanup = [&]() {
      if (!ConsumeBorrowedSiblingList(FineSiblingList)) {
        for (int fg = 0; fg < n_fine; ++fg) {
          delete[] FineSiblingList[fg].GridList;
        }
      }
      delete[] FineSiblingList;
      delete[] FineGrids;
    };
    if (CreateSiblingList(FineGrids, n_fine, FineSiblingList, /*StaticLevelZero=*/0, MetaData,
                          fine_level) == FAIL) {
      cleanup();
      ENZO_FAIL("Error in CreateSiblingList during multi-level RebuildHierarchy.\n");
    }
    if (SetBoundaryConditions(FineGrids, n_fine, FineSiblingList, fine_level, MetaData, nullptr,
                              LevelArray[fine_level]) == FAIL) {
      cleanup();
      ENZO_FAIL("Error in SetBoundaryConditions during multi-level RebuildHierarchy.\n");
    }
    cleanup();
    return;
  }
  delete[] FineGrids;
}

}  // namespace

void fpcol(double *x, int n, int m, FILE *log_fptr);
bool _first = true;
static double RHperf[16];

int MustCollectParticlesToLevelZero = FALSE;  // Set only in NestedCosmologySimulationInitialize

#define NO_RH_PERF

namespace {

// Redistributes particles and MC tracers across static hierarchy levels
// [level .. max_level] and refreshes child ghost zones via 3-phase non-blocking
// InterpolateBoundaryFromParent. Collective across MPI_COMM_WORLD.
void RunStaticHierarchyRedistributionAndBC(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[],
                                           int level) {
  {
    enzo_omp::ScopedProfile prof_rh_static(enzo_omp::PROF_RH_COLLECT, level);
    enzo::particles::RebinOptions static_opts;
    static_opts.mode = enzo::particles::RebinMode::kFullHierarchy;
    static_opts.keep_local_on_static = false;
    static_opts.sync_remote_counts = false;
    if (enzo::particles::RebinAndMigrateRankParticles(LevelArray, MetaData, level, static_opts) ==
        FAIL) {
      ENZO_FAIL("Error in RebinAndMigrateRankParticles (StaticHierarchy).\n");
    }
    if (MCTracerParams.Enabled) {
      if (enzo::mctp::RankMCTracerStore::instance().redistribute_static_hierarchy(
              LevelArray, MetaData, level) == FAIL) {
        ENZO_FAIL("Error in RankMCTracerStore::redistribute_static_hierarchy.\n");
      }
    }
  }

  for (int i = level; i < MAX_DEPTH_OF_HIERARCHY - 1; i++) {
    if (LevelArray[i] == NULL)
      break;

    /* Set boundary conditions (3-phase non-blocking InterpolateBoundaryFromParent). */

    if (LevelArray[i + 1] != NULL) {
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      for (LevelHierarchyEntry *SubTemp = LevelArray[i + 1]; SubTemp != NULL;
           SubTemp = SubTemp->NextGridThisLevel) {
        if (SubTemp->GridData->InterpolateBoundaryFromParent(
                SubTemp->GridHierarchyEntry->ParentGrid->GridData) == FAIL)
          ENZO_FAIL("Error in grid->InterpolateBoundaryFromParent.");
      }
      CommunicationDirection = COMMUNICATION_SEND;
      for (LevelHierarchyEntry *SubTemp = LevelArray[i + 1]; SubTemp != NULL;
           SubTemp = SubTemp->NextGridThisLevel) {
        if (SubTemp->GridData->InterpolateBoundaryFromParent(
                SubTemp->GridHierarchyEntry->ParentGrid->GridData) == FAIL)
          ENZO_FAIL("Error in grid->InterpolateBoundaryFromParent.");
      }
      if (NumberOfProcessors > 1) {
        if (CommunicationReceiveHandler() == FAIL) {
          ENZO_FAIL("CommunicationReceiveHandler() error in StaticHierarchy prolongation.\n");
        }
      }
      CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
    }
  }
}

// Assigns sequential grid IDs, refreshes RankParticleStore global IDs and
// remote particle counts, marks SubgridMarker dirty, updates HP order/impedance,
// and invalidates stale subling, MPI neighborhood, GPU graph, and VRAM caches.
void FinalizeRebuildHierarchyMetadataAndCaches(TopGridData *MetaData,
                                               LevelHierarchyEntry *LevelArray[], int level,
                                               bool had_old_finer, bool preserved_base_slabs) {
  for (int i = level; i < MAX_DEPTH_OF_HIERARCHY - 1; i++) {
    int j = 0;
    for (LevelHierarchyEntry *Temp = LevelArray[i]; Temp; Temp = Temp->NextGridThisLevel, j++) {
      Temp->GridData->SetGridID(j);
    }
  }

  if (enzo::particles::RankParticleStore::instance().is_initialized()) {
    enzo::particles::RankParticleStore::instance().refresh_grid_global_ids();
  }
  enzo::particles::SyncRemoteGridParticleCounts(LevelArray, level);

#ifdef DEBUG_AP
  for (int i = level; i < MAX_DEPTH_OF_HIERARCHY - 1; i++) {
    int j = 0;
    for (LevelHierarchyEntry *Temp = LevelArray[i]; Temp; Temp = Temp->NextGridThisLevel, j++) {
      Temp->GridData->DebugActiveParticles(i);
    }
  }
#endif /* DEBUG_AP */

  const bool rebuilt_any_finer =
      (MetaData->StaticHierarchy != FALSE) ||
      (level < MaximumRefinementLevel && (had_old_finer || LevelArray[level + 1] != NULL));

#ifdef TRANSFER
  if (rebuilt_any_finer) {
    enzo_omp::ScopedProfile prof_rh_oth(enzo_omp::PROF_RH_OTHER, level);
    MarkSubgridMarkerDirtyFromLevel(level);
  }
#endif /* TRANSFER */

  if (G_TotalNumberOfStars > 0) {
    enzo::stars::InvalidateStarCache();
  }
  if (rebuilt_any_finer) {
    InvalidateCachedSublingLists();
    enzo::mpi::invalidate_level_neighborhood_plans(level + 1);
  }
#if defined(__GLIBC__) && defined(_OPENMP)
  if (level <= 1 && enzo_omp::max_threads() > 1 && !enzo::target::gpu_active()) {
    static double last_trim_t = -1.0e30;
    const double now_t = ReturnWallTime();
    if (now_t - last_trim_t >= 30.0) {
      last_trim_t = now_t;
      [[maybe_unused]] const int trim_rc = malloc_trim(0);
    }
  }
#endif
  if (HPParams.enabled != 0) {
    if (ComputeHPOrderAndImpedanceHierarchy(LevelArray, MetaData) == FAIL) {
      ENZO_FAIL("Error in ComputeHPOrderAndImpedanceHierarchy.\n");
    }
    /* Refresh cached MPI neighborhood plans on all levels after any HP
       EffectiveGhostZones change (bottom-up stencil propagation can widen
       coarser levels <= `level`). */
    enzo::mpi::invalidate_level_neighborhood_plans(0);
  }
  // Invalidate cached GPU command graphs and VRAM caches for rebuilt finer levels >= level + 1
  // (when base-level slabs were preserved, `level` itself retains identical grids & VRAM ptrs).
  if (rebuilt_any_finer) {
    enzo::graph::invalidate_graph_caches_from_level(level + 1);
    if (preserved_base_slabs) {
      if (level + 1 < MAX_DEPTH_OF_HIERARCHY) {
        enzo::device_pool::invalidate_level_epoch_caches(level + 1);
      }
    } else {
      enzo::device_pool::invalidate_level_epoch_caches(std::max(0, level));
    }
    if (level + 1 < MAX_DEPTH_OF_HIERARCHY) {
      enzo::device_pool::evict_registered_vram_caches_from_level(level + 1);
    }
  } else if (!preserved_base_slabs) {
    enzo::device_pool::invalidate_level_epoch_caches(std::max(0, level));
  }
}

}  // namespace

/*
 * RebuildHierarchy
 *
 * Purpose & Pipeline Role:
 *   Rebuilds the AMR grid hierarchy from `level` down through all finer levels
 *   (or redistributes particles and refreshes fine-grid boundaries when
 *   `MetaData->StaticHierarchy == TRUE`). Invoked from `EvolveLevel` and
 *   initialization after flagging criteria evolve; honors cycle-skipping and
 *   conduction-driven dynamic rebuild intervals.
 *
 * Governing AMR Mechanics & Load-Balancing Strategy:
 *   - Photon packages on levels > `level` are collected upward to `level` so
 *     radiative transfer rays survive grid reconstruction.
 *   - Under dynamic hierarchies, particles and active particles are collapsed
 *     onto `LevelArray[level]`, re-binned in a split-phase classify/commit
 *     protocol across newly created subgrids to avoid double-hop MPI transfers,
 *     and optionally held in transit (`use_lb5_transit_hold`) under
 *     `LoadBalancing == 5` until reaching `MaximumStaticSubgridLevel` or leaf
 *     levels.
 *   - New subgrids inherit parent solutions via two-stage non-blocking
 *     prolongation (with deferred MHD-CT Balsara fine-derivative exchange from
 *     old fine grids) and copy overlapping old fine-grid zones using a single
 *     shared `ChainingMesh`.
 *
 * Algorithm Steps (matching inline markers):
 *   - Pre-rebuild: Check skip/conduction cadence, reset step counters, sync
 *     standalone grids into `RankParticleStore`, start async `NumberOfCells`
 *     allreduce, and move radiative-transfer photon packages up to `level`.
 *   - Step 1 (dynamic): Snapshot LB=5 state, stash active particles/MC tracers,
 *     and collapse particles onto `LevelArray[level]` via single-hop exchange.
 *   - Step 2 (dynamic): Release old grid field payloads on levels >= `level`
 *     in parallel and delete old `HierarchyEntry` nodes on levels > `level`.
 *   - Step 3 (dynamic, per level `i`): `3a` gather parent pointers; `3b.1`
 *     deposit particle/active-particle flagging fields; `3b.2` find subgrids
 *     and share across ranks; `3c` link new subgrids into `LevelArray[i+1]`;
 *     `3g` (Phase A) classify particles onto new subgrids and bisect oversized
 *     LB=5 proxy subgrids; `3d` build shared `ChainingMesh` and solve LB=5
 *     topology placement; `3e` run two-stage prolongation (`3e-A`) and MHD-CT
 *     Balsara exchange (`3e-B`); `3f` inherit RT ray segments, copy overlapping
 *     old zones, and apply `LoadBalancing` (1/4/5); commit classified particles
 *     (Phase B); `3h` commit MC tracers and free old `LevelHierarchyEntry`
 *     wrappers.
 *   - Static branch: Single-pass particle/MC-tracer redistribution and
 *     three-phase `InterpolateBoundaryFromParent` across existing levels.
 *   - Post-rebuild: Assign grid IDs, refresh global particle IDs and remote
 *     counts, mark `SubgridMarker` dirty, invalidate star/MPI caches, trim
 *     glibc heap on coarse levels, and update HP order/impedance if enabled.
 *
 * MPI / OpenMP / GPU Residency & Conservation Invariants:
 *   - Collectives (`MPI_Allreduce`, `CommunicationSumValues`) execute across
 *     all ranks in lockstep. OpenMP regions guard C++ exceptions with
 *     `ParallelExceptionGuard` and bound nesting via `ScopedNestedGuard`.
 *   - Device offload (`FindSubgridsLevelDevice`, `InterpolateFieldValuesBatch`)
 *     is selected when active; host fallbacks call `EnsureGridsOnHost` /
 *     `RequireOnHost` before reading baryons. `CommunicationDirection` is
 *     always restored to `COMMUNICATION_SEND_RECEIVE` after each async phase.
 */

int RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level) {
  if (RebuildHierarchyCycleSkip[level] > 1 && StepsSinceRebuildHierarchy[level] > 0 &&
      StepsSinceRebuildHierarchy[level] < RebuildHierarchyCycleSkip[level]) {
    return SUCCESS;
  }

  if (ConductionDynamicRebuildHierarchy) {
    if (TimeSinceRebuildHierarchy[level] < dtRebuildHierarchy[level]) {
      return SUCCESS;
    } else {
      for (int i = level; i <= MaximumRefinementLevel; i++) {
        dtRebuildHierarchy[i] = -1.0;
        TimeSinceRebuildHierarchy[i] = 0.0;
      }
    }
  }

  /* This call rebuilds level and all finer levels; reset their step counters. */
  for (int i = level; i < MAX_DEPTH_OF_HIERARCHY; i++) {
    StepsSinceRebuildHierarchy[i] = 0;
  }

  double tt0, tt1;

  /* declarations */

  int dbx = 0;

  LCAPERF_START("RebuildHierarchy");
  TIMER_START("RebuildHierarchy");

  if (debug)
    enzo::print("RebuildHierarchy: level = {}\n", level);
  ReportMemoryUsage("Rebuild pos 1");

  bool ParticlesAreLocal;
  std::int64_t ncells;
  int i, j, grids, subgrids, MoveParticles;
  std::int64_t TotalFlaggedCells;
  int FlaggedGrids;
  LevelHierarchyEntry *Temp;

  if (_first) {
    for (i = 0; i < 16; i++)
      RHperf[i] = 0;
    _first = false;
  }

#ifdef MPI_INSTRUMENTATION
  double tmptime = starttime;
  starttime = MPI_Wtime();
  timer[0] += starttime - tmptime;
  counter[0]++;
#endif /* MPI_INSTRUMENTATION */

  /* --------------------------------------------------------------------- */
  /* For each grid on this level collect all the particles below it.
     Notice that this must be done even for static hierarchy's.  */

  /* Because we're storing particles in "empty" grids that are local
     to the subgrid, keep track of the number of particles stored
     locally.  Zero out NumberOfParticles on other processors, then
     collect the subgrid particles. */

  /* Synchronize any newly created standalone grids into RankParticleStore
     before rebuilding levels >= level (zero-copy no-op in steady state). */
  enzo::particles::RankParticleStore::instance().sync_standalone_grids_if_any(LevelArray, MetaData,
                                                                              level);

  for (i = level; i < MAX_DEPTH_OF_HIERARCHY; i++)
    for (Temp = LevelArray[i]; Temp; Temp = Temp->NextGridThisLevel)
      if (MyProcessorNumber != Temp->GridData->ReturnProcessorNumber()) {
        if (!Temp->GridData->IsStoreBackedParticleSlice()) {
          Temp->GridData->SetNumberOfParticles(0);
          Temp->GridData->SetNumberOfStars(0);
        }
        Temp->GridData->SetNumberOfActiveParticles(0);
      }

  /* The dynamic grids should be distributed enough to store the
     particles on each grid, so we'll collect the particles at the
     finest static subgrid level, which we find here. */

  int MaximumStaticSubgridLevel = -1;
  for (i = 0; i < MAX_STATIC_REGIONS; i++)
    MaximumStaticSubgridLevel = enzo::max(MaximumStaticSubgridLevel, StaticRefineRegionLevel[i]);
  if (MustCollectParticlesToLevelZero == TRUE) {
    MaximumStaticSubgridLevel = -1;  // Force particle collection to level 0 on first call.
    MustCollectParticlesToLevelZero = FALSE;
  }

  /* Calculate number of cells on each level (overlap reduction with particle collection). */

  std::int64_t NumberOfCells[MAX_DEPTH_OF_HIERARCHY] = {0};
  enzo::mpi::AsyncReduction<std::int64_t> ncells_red;
  if (SubgridSizeAutoAdjust == TRUE) {
    std::int64_t LocalCells[MAX_DEPTH_OF_HIERARCHY] = {0};
    for (i = level; i < MAX_DEPTH_OF_HIERARCHY; i++) {
      LocalCells[i] = 0;
      for (Temp = LevelArray[i]; Temp; Temp = Temp->NextGridThisLevel)
        if (MyProcessorNumber == Temp->GridData->ReturnProcessorNumber())
          LocalCells[i] += Temp->GridData->GetActiveSize();
    }
#ifdef USE_MPI
    ncells_red.start_allreduce(LocalCells, NumberOfCells, MAX_DEPTH_OF_HIERARCHY, MPI_SUM,
                               MPI_COMM_WORLD);
#else
    for (i = 0; i < MAX_DEPTH_OF_HIERARCHY; i++)
      NumberOfCells[i] = LocalCells[i];
#endif
  }

#ifdef TRANSFER
  tt0 = ReturnWallTime();
  if (RadiativeTransfer) {
    enzo_omp::ScopedProfile prof_rh(enzo_omp::PROF_RH_MOVEUP, level);
    for (i = MAX_DEPTH_OF_HIERARCHY - 1; i > level; i--) {
      grids = 0;
      for (Temp = LevelArray[i]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        grids++;
      }
      if (grids == 0) {
        continue;
      }

      /* Use pooled per-level scratch to group child grids under their
         ancestor on `level` without heap churn across rebuild cycles. */
      enzo::ScratchScope level_scratch;
      const std::size_t ngrids = static_cast<std::size_t>(grids);
      grid **GridPointer = level_scratch.alloc<grid *>(ngrids);
      HierarchyEntry **group_parents = level_scratch.alloc<HierarchyEntry *>(ngrids);
      int *group_head = level_scratch.alloc<int>(ngrids);
      int *group_tail = level_scratch.alloc<int>(ngrids);
      int *next_in_group = level_scratch.alloc<int>(ngrids);

      std::unordered_map<HierarchyEntry *, int> parent_to_group;
      parent_to_group.reserve(ngrids);
      int ngroups = 0;

      int *child_phot_counts = level_scratch.alloc_zeroed<int>(ngrids);
      int g = 0;
      for (Temp = LevelArray[i]; Temp != NULL; Temp = Temp->NextGridThisLevel, g++) {
        grid *cg = Temp->GridData;
        GridPointer[g] = cg;
        if (cg->ReturnProcessorNumber() == MyProcessorNumber) {
          if (!cg->ReturnFinishedPhotonPackages().empty()) {
            cg->ReturnPhotonPackages().append_all(cg->ReturnFinishedPhotonPackages());
            cg->ReturnFinishedPhotonPackages().clear();
          }
          child_phot_counts[g] = static_cast<int>(cg->ReturnPhotonPackages().size());
        }
        next_in_group[g] = -1;
        /* Walk parent links up to `level` and append this child to its
           ancestor's intrusive linked list (head/tail/next). */
        HierarchyEntry *parent = Temp->GridHierarchyEntry->ParentGrid;
        for (j = i - 1; j > level; j--) {
          parent = parent->ParentGrid;
        }

        auto [it, inserted] = parent_to_group.emplace(parent, ngroups);
        if (inserted) {
          const int grp = ngroups++;
          group_parents[grp] = parent;
          group_head[grp] = g;
          group_tail[grp] = g;
        } else {
          const int grp = it->second;
          next_in_group[group_tail[grp]] = g;
          group_tail[grp] = g;
        }
      }

/* Globalize child photon counts so every rank agrees on expected receives. */
#ifdef USE_MPI
      if (NumberOfProcessors > 1) {
        MPI_Allreduce(MPI_IN_PLACE, child_phot_counts, grids, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
      }
#endif
      for (int k = 0; k < grids; ++k) {
        GridPointer[k]->SetNumberOfPhotonPackages(child_phot_counts[k]);
      }

      const std::size_t ng_sz = static_cast<std::size_t>(ngroups);
      grid **mg_parents = level_scratch.alloc<grid *>(ng_sz);
      int *mg_offsets = level_scratch.alloc<int>(ng_sz);
      int *mg_counts = level_scratch.alloc<int>(ng_sz);
      int *parent_phot_counts = level_scratch.alloc_zeroed<int>(ng_sz);
      grid **mg_children = level_scratch.alloc<grid *>(ngrids);
      int child_pos = 0;
      for (int grp = 0; grp < ngroups; ++grp) {
        grid *pg = group_parents[grp]->GridData;
        mg_parents[grp] = pg;
        if (pg->ReturnProcessorNumber() == MyProcessorNumber) {
          parent_phot_counts[grp] = static_cast<int>(pg->ReturnPhotonPackages().size() +
                                                     pg->ReturnFinishedPhotonPackages().size());
        }
        mg_offsets[grp] = child_pos;
        int cnt = 0;
        for (int k = group_head[grp]; k >= 0; k = next_in_group[k]) {
          mg_children[child_pos++] = GridPointer[k];
          ++cnt;
        }
        mg_counts[grp] = cnt;
      }
/* Globalize parent package counts (active + finished) alongside grouped child slices. */
#ifdef USE_MPI
      if (NumberOfProcessors > 1 && ngroups > 0) {
        MPI_Allreduce(MPI_IN_PLACE, parent_phot_counts, ngroups, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
      }
#endif
      for (int grp = 0; grp < ngroups; ++grp) {
        mg_parents[grp]->SetNumberOfPhotonPackages(parent_phot_counts[grp]);
      }

      /* Non-blocking post-receive, send, and completion sweep for photon transfers. */
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      for (int gi = 0; gi < ngroups; gi++) {
        if (mg_parents[gi]->MoveAllPhotonPackages(mg_counts[gi], mg_children + mg_offsets[gi]) ==
            FAIL) {
          return FAIL;
        }
      }
      CommunicationDirection = COMMUNICATION_SEND;
      for (int gi = 0; gi < ngroups; gi++) {
        if (mg_parents[gi]->MoveAllPhotonPackages(mg_counts[gi], mg_children + mg_offsets[gi]) ==
            FAIL) {
          return FAIL;
        }
      }
      if (NumberOfProcessors > 1) {
        if (CommunicationReceiveHandler() == FAIL) {
          ENZO_FAIL("CommunicationReceiveHandler() error in MoveAllPhotonPackages.\n");
        }
      }
      /* Reconcile parent package totals (owner uses exact local vector sizes)
         and clear moved counts on every child grid. */
      CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
      for (int gi = 0; gi < ngroups; gi++) {
        int tot_phot = mg_parents[gi]->ReturnNumberOfPhotonPackages();
        grid **clist = mg_children + mg_offsets[gi];
        for (int k = 0; k < mg_counts[gi]; ++k) {
          tot_phot += clist[k]->ReturnNumberOfPhotonPackages();
          clist[k]->SetNumberOfPhotonPackages(0);
        }
        if (mg_parents[gi]->ReturnProcessorNumber() == MyProcessorNumber) {
          tot_phot = static_cast<int>(mg_parents[gi]->ReturnPhotonPackages().size() +
                                      mg_parents[gi]->ReturnFinishedPhotonPackages().size());
        }
        mg_parents[gi]->SetNumberOfPhotonPackages(tot_phot);
      }
    }
  }
  tt1 = ReturnWallTime();
  RHperf[0] += tt1 - tt0;
#endif

  tt0 = ReturnWallTime();
  if (dbx)
    enzo::print(stderr, "Rebuild pos 2\n");
  ReportMemoryUsage("Rebuild pos 2");
  if (level == 0) {
    grids = 0;
    for (Temp = LevelArray[0]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
      Temp->GridData->SetGridID(grids++);
    }
  }
  tt1 = ReturnWallTime();
  RHperf[1] += tt1 - tt0;

  /* --------------------------------------------------------------------- */
  /* For dynamic hierarchies, rebuild the grid structure. */

  if (dbx)
    enzo::print(stderr, "Rebuild pos 3\n");
  ReportMemoryUsage("Rebuild pos 3");
  bool had_old_finer = false;
  bool preserved_base_slabs = false;
  if (MetaData->StaticHierarchy == FALSE) {
    //    if (debug) ReportMemoryUsage("Memory usage report: Rebuild 1");

    /* 1) Stash any ActiveParticles on finer levels > level before setting
          LevelArray[level+1..] = NULL, then re-bin all regular, Star, and
          ActiveParticles on levels >= level onto LevelArray[level] in one pass
          (single-hop SparseExchangeNBX when level > MaximumStaticSubgridLevel). */

    bool single_owner_rh_subtree = (NumberOfProcessors == 1);
    if (!single_owner_rh_subtree && LevelArray[level] != NULL &&
        LevelArray[level]->GridData != NULL) {
      const int cand = LevelArray[level]->GridData->ReturnProcessorNumber();
      if (cand >= 0 && cand < NumberOfProcessors) {
        single_owner_rh_subtree = true;
        int checked = 0;
        for (int rl = level; single_owner_rh_subtree && rl < MAX_DEPTH_OF_HIERARCHY; ++rl) {
          for (LevelHierarchyEntry *le = LevelArray[rl]; le != NULL; le = le->NextGridThisLevel) {
            if (++checked > 512 || le->GridData == NULL ||
                le->GridData->ReturnProcessorNumber() != cand) {
              single_owner_rh_subtree = false;
              break;
            }
          }
        }
      }
    }

    /* On discrete GPUs, holding LB=5 transit particles populates
       RankParticleStore::pre_rebuild_level_, which disables the pure-GPU rebin index
       pipeline and forces CPU Morton sort + OpenMP scatter fallbacks across L1-L7;
       keep transit hold off on discrete GPUs unless ENZO_LB5_GPU_TRANSIT_HOLD=1. */
    const bool gpu_discrete_rh =
        (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled());
    const bool allow_lb5_gpu_transit = !gpu_discrete_rh || enzo::lb::GpuTransitHoldEnabled();
    if (LoadBalancing == 5 && !single_owner_rh_subtree) {
      enzo::particles::RankActiveParticleTable::instance().snapshot_pre_rebuild_levels(LevelArray,
                                                                                       level);
    }
    enzo::particles::RankActiveParticleTable::instance().stash_levels_for_rebuild(LevelArray,
                                                                                  level + 1);
    if (MCTracerParams.Enabled) {
      enzo::mctp::RankMCTracerStore::instance().stash_levels_for_rebuild(LevelArray, level + 1);
    }
    /* Hold deep LB=5 transit particles locally across intermediate levels when
       no active particles or smooth-radius deposition require full visibility,
       except on already single-owner fine subtrees where zero cross-rank transit exists.
       Always capture the cheap special-level snapshot on LB=5 so Bisect/Solve star counts
       never read intermediate post-commit levels. */
    const bool use_lb5_transit_hold =
        (LoadBalancing == 5 && NumberOfProcessors > 1 && !single_owner_rh_subtree &&
         allow_lb5_gpu_transit && EnabledActiveParticlesCount <= 0 &&
         DepositPositionsParticleSmoothRadius <= 0);
    if (LoadBalancing == 5) {
      if (!single_owner_rh_subtree && allow_lb5_gpu_transit) {
        enzo::particles::RankParticleStore::instance().snapshot_pre_rebuild_levels();
      } else {
        enzo::particles::RankParticleStore::instance().snapshot_pre_rebuild_special_levels();
      }
    }
    auto clear_lb5_pre_rebuild = []() noexcept {
      enzo::particles::RankParticleStore::instance().clear_pre_rebuild_levels();
      enzo::particles::RankActiveParticleTable::instance().clear_pre_rebuild_levels();
    };

    LevelHierarchyEntry *TempLevelArray[MAX_DEPTH_OF_HIERARCHY];
    for (i = level + 1; i < MAX_DEPTH_OF_HIERARCHY; i++) {
      if (LevelArray[i] != NULL) {
        had_old_finer = true;
      }
      TempLevelArray[i] = LevelArray[i];
      LevelArray[i] = NULL;
    }
    TempLevelArray[level] = LevelArray[level];

    /* On single-rank discrete-VRAM GPU runs without active/tracer particles,
       method-8 flagging, or active particle smoothing at `level`, defer permuting
       particle channels until CommitClassifiedParticles folds the sort into new
       subgrids (using `enzo_rebin_inplace_collapse` in Step 1). Verify that
       `DepositRankParticleFlaggingLevel` Path A will run on `level` so particles
       do not need per-grid CSR ordering before flagging. */
    bool has_method8_flagging = false;
    bool has_method4_flagging = false;
    bool flag_methods_gpu_ok = true;
    for (int m = 0; m < MAX_FLAGGING_METHODS; m++) {
      const int cm = CellFlaggingMethod[m];
      if (cm == 8) {
        has_method8_flagging = true;
      } else if (cm == 4) {
        has_method4_flagging = true;
      } else if (cm != INT_UNDEFINED && cm != 0 && cm != 2 && cm != 6) {
        flag_methods_gpu_ok = false;
      }
    }
    bool base_level_pmff_path_a_ok = true;
    if (has_method4_flagging) {
      if ((level < MustRefineParticlesRefineToLevel && MustRefineParticlesCreateParticles > 0) ||
          MultiRefineRegionGeometry[0] >= 0 || ProblemType == 60 || ProblemType == 61 ||
          ProblemType == 7 || ProblemType == 28 || ProblemType == 31 || EOSType != 0 ||
          GadgetEquilibriumCooling || CRModel || HydroMethod == Zeus_Hydro ||
          enzo::hydro::is_mhd(HydroMethod) || NumberOfBufferZones < 0 || !flag_methods_gpu_ok) {
        base_level_pmff_path_a_ok = false;
      } else {
        for (Temp = LevelArray[level]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
          grid *bg = Temp->GridData;
          if (bg == NULL || bg->GetGridRank() != 3 || bg->ReturnNumberOfBaryonFields() <= 0) {
            base_level_pmff_path_a_ok = false;
            break;
          }
          const FLOAT cw0 = bg->GetCellWidthSafe(0);
          if (cw0 <= FLOAT(0) || bg->GetCellWidthSafe(1) != cw0 || bg->GetCellWidthSafe(2) != cw0 ||
              DepositPositionsParticleSmoothRadius >= static_cast<Real>(cw0)) {
            base_level_pmff_path_a_ok = false;
            break;
          }
        }
      }
    }
    const bool deferred_top_permute =
        (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled() &&
         single_owner_rh_subtree && !use_lb5_transit_hold && EnabledActiveParticlesCount == 0 &&
         !MCTracerParams.Enabled && !has_method8_flagging && level < MaximumRefinementLevel &&
         level < MAX_DEPTH_OF_HIERARCHY - 1 && base_level_pmff_path_a_ok);

    tt0 = ReturnWallTime();
    {
      enzo_omp::ScopedProfile prof_rh_rebin(enzo_omp::PROF_RH_COLLECT, level);
      enzo::particles::RebinOptions top_rebin_opts;
      top_rebin_opts.mode = enzo::particles::RebinMode::kFullHierarchy;
      top_rebin_opts.keep_local_on_static = (level <= MaximumStaticSubgridLevel);
      top_rebin_opts.hold_deep_transit = use_lb5_transit_hold;
      top_rebin_opts.sync_remote_counts = false;
      top_rebin_opts.defer_channel_permute = deferred_top_permute;
      // Particles collapsed to `level` are immediately re-classified and Morton-sorted into the
      // newly built subgrids in CommitClassifiedParticles; skipping Morton sort on the transient
      // collapse avoids a redundant 30-bit radix sort and morton_key D2H across all particles.
      top_rebin_opts.force_morton_sort = 0;
      if (enzo::particles::RebinAndMigrateRankParticles(LevelArray, MetaData, level,
                                                        top_rebin_opts) == FAIL) {
        clear_lb5_pre_rebuild();
        ENZO_FAIL("Error in RebinAndMigrateRankParticles (collapse to base level).\n");
      }
    }
    tt1 = ReturnWallTime();
    RHperf[2] += tt1 - tt0;

    /* 2) Clean up (delete excess baggage) all grids on this level and below.
          And delete the old hierarchy entries at the same time. */

    {
      enzo_omp::ScopedProfile prof_rh_oth(enzo_omp::PROF_RH_OTHER, level);
      static thread_local std::vector<grid *> cleanup_grids;
      static thread_local std::vector<HierarchyEntry *> old_he_to_delete;
      cleanup_grids.clear();
      old_he_to_delete.clear();

      // Keep fine host-free-eligible base-level GPU slabs (OldBaryon, GMF, GMFP, OldAccel)
      // resident across child rebuilds so per-level VRAM descriptor caches remain valid.
      preserved_base_slabs =
          (enzo::target::gpu_active() && enzo::graph::is_level_host_free_eligible(level));
      for (i = level; i < MAX_DEPTH_OF_HIERARCHY; i++) {
        Temp = TempLevelArray[i];
        while (Temp != NULL) {
          if (Temp->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
            if (i == level && preserved_base_slabs) {
              Temp->GridData->ReleaseParticleAccelSlab();
            } else {
              cleanup_grids.push_back(Temp->GridData);
            }
          }
          if (i > level && Temp->GridHierarchyEntry != NULL) {
            old_he_to_delete.push_back(Temp->GridHierarchyEntry);
          }
          Temp = Temp->NextGridThisLevel;
        }
      }
      const int n_clean = static_cast<int>(cleanup_grids.size());
      const int n_he = static_cast<int>(old_he_to_delete.size());
      grid **cleanup_ptr = cleanup_grids.data();
      HierarchyEntry **he_ptr = old_he_to_delete.data();
      [[maybe_unused]] const bool clean_use_omp =
          ((n_clean + n_he) >= 32 && enzo_omp::max_threads() > 1);
      enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel if (clean_use_omp)
#endif
      {
        enzo::device_pool::ScopedBatchSlabFree batch_free;
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
        for (int hi = 0; hi < n_he; hi++) {
          delete he_ptr[hi];
        }
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
        for (int ci = 0; ci < n_clean; ci++) {
          exc_guard.run([&]() -> int {
            cleanup_ptr[ci]->CleanUp();
            return SUCCESS;
          });
        }
      }
      if (exc_guard.check_or_rethrow() == FAIL) {
        return FAIL;
      }
    }

    //    if (debug) ReportMemoryUsage("Memory usage report: Rebuild 3");

    /* 3) Rebuild all grids on this level and below.  Note: All the grids
          in LevelArray[level+] have been deleted. */

    if (SubgridSizeAutoAdjust == TRUE) {
      ncells_red.wait();
    }

    bool flushed_static_proxies = (level > MaximumStaticSubgridLevel);
    int deepest_built_level = level;
    // On single-rank or single-owner GPU-consolidated deep subtrees without method-8
    // individual-star must-refine flagging, defer RankStarTable / RankStarChemicalTable
    // migration until after the level loop so intermediate level commits do not repeatedly
    // scan/re-sort star tables.
    const bool single_owner_consolidated_rh =
        (single_owner_rh_subtree && !use_lb5_transit_hold && gpu_discrete_rh && level >= 2 &&
         enzo::lb::GpuConsolidateCellThreshold() > 0);
    const bool can_defer_star_table_migrate =
        (((NumberOfProcessors == 1 && LoadBalancing != 5) || single_owner_consolidated_rh) &&
         !use_lb5_transit_hold && !has_method8_flagging && EnabledActiveParticlesCount == 0);
    bool deferred_star_table_dirty = false;
    bool deferred_star_kin_synced = true;
    // Reuse SubgridClassifyState across levels so host vector capacities stay warm.
    enzo::particles::SubgridClassifyState subgrid_classify_state;
    enzo::lb::CoarseMemoryCache lb5_mem_cache;
    lb5_mem_cache.base_level = level;

    for (i = level; i < MAX_DEPTH_OF_HIERARCHY - 1; i++) {
      /* If there are no grids on this level, exit. */

      if (LevelArray[i] == NULL)
        break;
      deepest_built_level = std::max(deepest_built_level, i);

      /* Determine the subgrid minimum and maximum sizes, if
         requested.

         If we are initializing and on our first trip through
         the hierachy, use the number of cells on the parent
         level to estimate the grid efficiency parameters
      */

      if (NumberOfCells[i + 1] == 0)
        ncells = NumberOfCells[i];
      else
        ncells = NumberOfCells[i + 1];

      DetermineSubgridSizeExtrema(ncells, i + 1, MaximumStaticSubgridLevel + 1);

      /* 3a) Generate an array of grids on this level. */

      grids = 0;
      for (Temp = LevelArray[i]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        grids++;
      }
      enzo::ScratchScope build_scratch;
      HierarchyEntry **GridHierarchyPointer =
          build_scratch.alloc<HierarchyEntry *>(static_cast<std::size_t>(grids));
      j = 0;
      Temp = LevelArray[i];
      while (Temp != NULL) {
        GridHierarchyPointer[j++] = Temp->GridHierarchyEntry;
        Temp = Temp->NextGridThisLevel;
      }

      /* 3b.1) Loop over grids, creating the particle mass flagging
	 field by considering particles on all processors.  They
	 aren't on the local processor anymore to distribute memory
	 usage when running large nested grid runs.  We want to do
	 this in a separate loop from FindSubgrids to improve parallel
	 efficiency. */

      ParticlesAreLocal = (i > MaximumStaticSubgridLevel);
      MoveParticles = (ParticlesAreLocal) ? TRUE : FALSE;

      bool flag_particles_all_local = ParticlesAreLocal;
      if (use_lb5_transit_hold && ParticlesAreLocal && NumberOfProcessors > 1) {
        int loc_has_proxy =
            enzo::particles::RankParticleStore::instance().has_any_remote_proxy_slices(i) ? 1 : 0;
        int glob_has_proxy = loc_has_proxy;
#ifdef USE_MPI
        MPI_Allreduce(&loc_has_proxy, &glob_has_proxy, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
#endif
        if (glob_has_proxy != 0) {
          flag_particles_all_local = false;
        }
      }

      tt0 = ReturnWallTime();
      {
        enzo_omp::ScopedProfile prof_rh(enzo_omp::PROF_RH_FLAGDEP, i);
        DepositParticleMassFlaggingField(LevelArray, i, flag_particles_all_local);
      }
      tt1 = ReturnWallTime();
      RHperf[3] += tt1 - tt0;

      /* Deposit flagging field for active particles.

     NJG:  This is a hack so that the accretion zone of sink particles are
           resolved at all times.  While this will work fine for small number of
           particles, there will be scaling issues if one tries to do nonlocal
           refinement on large numbers of particles
       */

      tt0 = ReturnWallTime();
      DepositActiveParticleMassFlaggingField(LevelArray, i, MetaData->TopGridDims);
      tt1 = ReturnWallTime();
      RHperf[3] += tt1 - tt0;

      /* 3b.2) Loop over grids creating new (but empty!) subgrids
	 (This also properly fills out the GridHierarchy tree). */

      tt0 = ReturnWallTime();
      TotalFlaggedCells = FlaggedGrids = 0;
      {
        enzo_omp::ScopedProfile prof_rh(enzo_omp::PROF_RH_FINDSUB, i);
        if (FindSubgridsLevel(GridHierarchyPointer, grids, i, MetaData, TotalFlaggedCells,
                              FlaggedGrids) == FAIL) {
          return FAIL;
        }
      }
      /* Sum flagged counts globally across ranks for diagnostic reporting. */
      std::int64_t FlaggedCounts[2] = {TotalFlaggedCells, static_cast<std::int64_t>(FlaggedGrids)};
      CommunicationSumValues(FlaggedCounts, 2);
      TotalFlaggedCells = FlaggedCounts[0];
      FlaggedGrids = static_cast<int>(FlaggedCounts[1]);
      if (debug) {
        enzo::print("RebuildHierarchy[{}]: Flagged {}/{} grids. {} flagged cells\n", i,
                    FlaggedGrids, grids, TotalFlaggedCells);
      }
      tt1 = ReturnWallTime();
      RHperf[4] += tt1 - tt0;

      /* Share the new grids among processors. */

      tt0 = ReturnWallTime();
      {
        enzo_omp::ScopedProfile prof_rh_share(enzo_omp::PROF_RH_SHARE, i + 1);
        CommunicationShareGrids(GridHierarchyPointer, grids, MoveParticles);
      }
      tt1 = ReturnWallTime();
      RHperf[5] += tt1 - tt0;

      /* 3c) Combine the many linked-lists of subgrids into the LevelArray
	 linked list. */

      tt0 = ReturnWallTime();
      for (j = 0; j < grids; j++)
        if (GridHierarchyPointer[j]->NextGridNextLevel != NULL)
          AddLevel(LevelArray, GridHierarchyPointer[j]->NextGridNextLevel, i + 1);
      tt1 = ReturnWallTime();
      RHperf[6] += tt1 - tt0;

      /* 3g) Split-phase subgrid particle classification (Phase A): classifies
             [level_offsets_[i], N_rank) against new subgrids on LevelArray[i + 1]
             before LoadBalancing so particles jump directly to final post-LB
             subgrid owners in Phase B with zero double-hops. */

      const bool need_subgrid_rebin =
          (LevelArray[i + 1] != NULL || i == MaximumStaticSubgridLevel ||
           (deferred_top_permute && i == level));
      const int static_flush_min = (i == MaximumStaticSubgridLevel) ? level : -1;
      const bool lb5_active = (LoadBalancing == 5 && LevelArray[i + 1] != NULL &&
                               i + 1 >= LoadBalancingMinLevel && i + 1 <= LoadBalancingMaxLevel);
      // On single-rank non-LB5 runs or single-owner consolidated deep GPU levels (where LB=5
      // Bisect/Solve skip classify_state and move 0 grids), chain classify + histogram + async
      // D2H(gcnts) with zero host sync so it overlaps with FastSiblingLocator, IFV, and CopyZones.
      bool lb5_child_consolidated = false;
      if (lb5_active && single_owner_consolidated_rh && LevelArray[i + 1] != NULL) {
        const std::int64_t cons_thresh = enzo::lb::GpuConsolidateCellThreshold();
        std::int64_t child_act = 0;
        for (LevelHierarchyEntry *t = LevelArray[i + 1]; t != NULL; t = t->NextGridThisLevel) {
          if (t->GridData != NULL) {
            child_act += static_cast<std::int64_t>(t->GridData->GetActiveSize());
          }
        }
        lb5_child_consolidated = (child_act > 0 && child_act < cons_thresh);
      }
      const bool async_fuse_hist =
          (((NumberOfProcessors == 1 && !lb5_active) ||
            (single_owner_rh_subtree && (!lb5_active || lb5_child_consolidated))) &&
           enzo::target::gpu_active() && !enzo::target::unified_memory_compiled() &&
           enzo::graph::graphs_enabled() && enzo::graph::async_pipeline_enabled());
      if (need_subgrid_rebin) {
        tt0 = ReturnWallTime();
        {
          enzo_omp::ScopedProfile prof_rh(enzo_omp::PROF_RH_COLLECT, i);
          if (enzo::particles::ClassifySubgridParticles(
                  LevelArray, MetaData, i, subgrid_classify_state, -1, static_flush_min,
                  async_fuse_hist) == FAIL) {
            clear_lb5_pre_rebuild();
            ENZO_FAIL("Error in ClassifySubgridParticles.\n");
          }
        }
        tt1 = ReturnWallTime();
        RHperf[7] += tt1 - tt0;
      }

      if (lb5_active && NumberOfProcessors > 1) {
        tt0 = ReturnWallTime();
        {
          enzo_omp::ScopedProfile prof_rh_bis(enzo_omp::PROF_RH_LB, i + 1);
          enzo::lb::BisectOversizedProxySubgrids(LevelArray, MetaData, i, static_flush_min,
                                                 need_subgrid_rebin, subgrid_classify_state,
                                                 &lb5_mem_cache);
        }
        tt1 = ReturnWallTime();
        RHperf[13] += tt1 - tt0;
      }

      /* 3d) Create an array of the new subgrids and build the single ChainingMesh
             shared by LoadBalancing = 5 and CopyZonesFromOldGrids. */

      subgrids = 0;
      for (Temp = LevelArray[i + 1]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        subgrids++;
      }
      HierarchyEntry **SubgridHierarchyPointer =
          build_scratch.alloc<HierarchyEntry *>(static_cast<std::size_t>(subgrids));
      j = 0;
      Temp = LevelArray[i + 1];
      while (Temp != NULL) {
        SubgridHierarchyPointer[j++] = Temp->GridHierarchyEntry;
        Temp = Temp->NextGridThisLevel;
      }

      /* Build one ChainingMesh shared by LB=5 placement, RT ray inheritance,
         and old-zone copying across this level. */
      tt0 = ReturnWallTime();
      if (dbx)
        enzo::print(stderr, "RH: Initialize FSL \n");
      ChainingMeshStructure ChainingMesh;
      FastSiblingLocatorInitialize(&ChainingMesh, MetaData->TopGridRank, MetaData->TopGridDims);
      tt1 = ReturnWallTime();
      RHperf[9] += tt1 - tt0;

      if (dbx)
        enzo::print(stderr, "RH: FSL AddGrid entry \n");
      tt0 = ReturnWallTime();
      {
        enzo_omp::ScopedProfile prof_rh_oth(enzo_omp::PROF_RH_OTHER, i + 1);
        std::vector<grid *> subgrid_ptrs(static_cast<std::size_t>(subgrids));
        for (j = 0; j < subgrids; j++)
          subgrid_ptrs[static_cast<std::size_t>(j)] = SubgridHierarchyPointer[j]->GridData;
        FastSiblingLocatorAddGrids(&ChainingMesh, subgrid_ptrs.data(), subgrids);
      }
      tt1 = ReturnWallTime();
      RHperf[10] += tt1 - tt0;
      if (dbx)
        enzo::print(stderr, "RH: FSL AddGrid exit \n");

      /* Pre-place LB=5 subgrids before prolongation only when MHD-CT and
         RandomForcing are inactive; otherwise migrate after old-zone copies. */
      const bool lb5_pre_place =
          (lb5_active && enzo::lb::GlobalLoadBalanceConfig().pre_place_rebuild != 0 &&
           !enzo::hydro::is_mhd_ct(HydroMethod) && !RandomForcing);
      std::vector<int> lb5_target_procs;
      bool lb5_any_moved = false;
      if (lb5_active && subgrids > 0) {
        tt0 = ReturnWallTime();
        {
          enzo_omp::ScopedProfile prof_rh_lb(enzo_omp::PROF_RH_LB, i + 1);
          LevelHierarchyEntry *old_child_lvl =
              (i + 2 < MAX_DEPTH_OF_HIERARCHY) ? TempLevelArray[i + 2] : NULL;
          if (enzo::lb::SolveTopologyLoadBalanceLevel(
                  LevelArray, TempLevelArray[i + 1], MetaData, SubgridHierarchyPointer, subgrids, i,
                  ChainingMesh, subgrid_classify_state, lb5_pre_place, lb5_target_procs,
                  lb5_any_moved, &lb5_mem_cache, old_child_lvl) == FAIL) {
            FastSiblingLocatorFinalize(&ChainingMesh);
            clear_lb5_pre_rebuild();
            return FAIL;
          }
        }
        tt1 = ReturnWallTime();
        RHperf[13] += tt1 - tt0;
      }

      /* 3e) Non-blocking 2-stage prolongation from parent grids (Stage 3e-A)
             and MHD-CT old-fine-grid Balsara derivative exchange (Stage 3e-B). */

      tt0 = ReturnWallTime();
      if (lb5_pre_place && subgrids > 0) {
        enzo_omp::ScopedProfile prof_rh(enzo_omp::PROF_RH_INTERP, i + 1);
        for (j = 0; j < subgrids; j++) {
          SubgridHierarchyPointer[j]->ParentGrid->GridData->DebugCheck("Rebuild parent");
        }
        if (grid::InterpolateFieldValuesCrossRankBatch(SubgridHierarchyPointer, subgrids,
                                                       TempLevelArray[i + 1], MetaData) == FAIL) {
          FastSiblingLocatorFinalize(&ChainingMesh);
          clear_lb5_pre_rebuild();
          ENZO_FAIL("Error in grid::InterpolateFieldValuesCrossRankBatch.\n");
        }
        for (j = 0; j < subgrids; j++) {
          grid *child_g = SubgridHierarchyPointer[j]->GridData;
          if (child_g->ReturnProcessorNumber() == MyProcessorNumber) {
            child_g->DebugCheck("Rebuild child");
          }
        }
      } else {
        enzo_omp::ScopedProfile prof_rh(enzo_omp::PROF_RH_INTERP, i + 1);
        const int interp_max_t = static_cast<int>(enzo_omp::max_threads());
        const bool use_gpu_rh = enzo::level::LevelPipeline::DeviceOffloadActive();
        const bool is_mhdct = enzo::hydro::is_mhd_ct(HydroMethod);

        // Hoist and deduplicate RandomForcing field attachment across unique ParentGrids
        // BEFORE COMMUNICATION_POST_RECEIVE so NumberOfBaryonFields stays fixed across
        // multi-child parents and cross-rank transfers never hit MPI_ERR_TRUNCATE.
        std::vector<grid *> unique_parents;
        if (RandomForcing && subgrids > 0) {
          unique_parents.reserve(static_cast<std::size_t>(subgrids));
          for (j = 0; j < subgrids; j++) {
            SubgridHierarchyPointer[j]->GridData->AppendForcingToBaryonFields();
            unique_parents.push_back(SubgridHierarchyPointer[j]->ParentGrid->GridData);
          }
          std::sort(unique_parents.begin(), unique_parents.end());
          unique_parents.erase(std::unique(unique_parents.begin(), unique_parents.end()),
                               unique_parents.end());
          for (grid *pg : unique_parents) {
            pg->AppendForcingToBaryonFields();
          }
        }

        for (j = 0; j < subgrids; j++) {
          SubgridHierarchyPointer[j]->ParentGrid->GridData->DebugCheck("Rebuild parent");
        }

        // Stage 3e-A Pass 1: Post non-blocking cross-rank parent-to-child receives & sends.
        CommunicationDirection = COMMUNICATION_POST_RECEIVE;
        for (j = 0; j < subgrids; j++) {
          grid *child_g = SubgridHierarchyPointer[j]->GridData;
          grid *parent_g = SubgridHierarchyPointer[j]->ParentGrid->GridData;
          if (child_g->ReturnProcessorNumber() != parent_g->ReturnProcessorNumber()) {
            if (child_g->InterpolateFieldValues(parent_g, TempLevelArray[i + 1], MetaData) ==
                FAIL) {
              return FAIL;
            }
          }
        }

        CommunicationDirection = COMMUNICATION_SEND;
        for (j = 0; j < subgrids; j++) {
          grid *child_g = SubgridHierarchyPointer[j]->GridData;
          grid *parent_g = SubgridHierarchyPointer[j]->ParentGrid->GridData;
          if (child_g->ReturnProcessorNumber() != parent_g->ReturnProcessorNumber()) {
            if (child_g->InterpolateFieldValues(parent_g, TempLevelArray[i + 1], MetaData) ==
                FAIL) {
              return FAIL;
            }
          }
        }

        // Stage 3e-A Pass 2: Overlap strictly local (p_child == p_parent == MyProcessorNumber)
        // prolongation while cross-rank parent slices are in flight.
        std::vector<int> local_interp;
        local_interp.reserve(subgrids);
        double tot_interp_active = 0.0;
        const bool use_gpu_interp_batch = (use_gpu_rh && !RandomForcing && !is_mhdct);
        for (j = 0; j < subgrids; j++) {
          const int p_child = SubgridHierarchyPointer[j]->GridData->ReturnProcessorNumber();
          const int p_parent =
              SubgridHierarchyPointer[j]->ParentGrid->GridData->ReturnProcessorNumber();
          if (p_child == MyProcessorNumber && p_parent == MyProcessorNumber) {
            local_interp.push_back(j);
            tot_interp_active +=
                static_cast<double>(SubgridHierarchyPointer[j]->GridData->GetActiveSize());
            if (!use_gpu_interp_batch) {
              SubgridHierarchyPointer[j]->ParentGrid->GridData->RequireOnHost(
                  enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
            }
          }
        }

        auto run_local_interp = [&](int sg) -> int {
          // Keep CommunicationDirection == COMMUNICATION_SEND so MHD-CT defers MHD_CID to 3e-B
          // whenever TempLevelArray[i + 1] != NULL.
          return SubgridHierarchyPointer[sg]->GridData->InterpolateFieldValues(
              SubgridHierarchyPointer[sg]->ParentGrid->GridData, TempLevelArray[i + 1], MetaData);
        };

        const int nloc_interp = static_cast<int>(local_interp.size());
        if (use_gpu_interp_batch && nloc_interp > 0) {
          if (grid::InterpolateFieldValuesBatch(SubgridHierarchyPointer, local_interp.data(),
                                                nloc_interp, TempLevelArray[i + 1],
                                                MetaData) == FAIL) {
            ENZO_FAIL("Error in grid::InterpolateFieldValuesBatch.");
          }
        } else if (is_mhdct) {
          /* MHD-CT keeps grids sequential with inner threading to preserve
             Balsara edge-derivative state ordering. */
          enzo_omp::ScopedNestedGuard mhdct_guard(
              1, (!RandomForcing && interp_max_t > 1) ? interp_max_t : 1);
          for (int sg : local_interp) {
            if (run_local_interp(sg) == FAIL) {
              return FAIL;
            }
          }
        } else {
          if (nloc_interp > 1) {
            std::sort(local_interp.begin(), local_interp.end(), [&](int a, int b) {
              return SubgridHierarchyPointer[a]->GridData->GetActiveSize() >
                     SubgridHierarchyPointer[b]->GridData->GetActiveSize();
            });
          }

          /* Partition grids by active size: heavy grids (>= 32768 cells and
             above half the fair-share load) use inner threads, light grids
             share an outer dynamic pool. */
          std::vector<int> heavy_interp;
          std::vector<int> light_interp;
          heavy_interp.reserve(nloc_interp);
          light_interp.reserve(nloc_interp);
          const double heavy_interp_cut =
              (interp_max_t > 1) ? (tot_interp_active / static_cast<double>(2 * interp_max_t))
                                 : 1.0e30;
          for (int idx = 0; idx < nloc_interp; idx++) {
            const int sg = local_interp[idx];
            const double asz =
                static_cast<double>(SubgridHierarchyPointer[sg]->GridData->GetActiveSize());
            if (!RandomForcing && interp_max_t > 1 &&
                (nloc_interp == 1 || (asz >= 32768.0 && asz > heavy_interp_cut))) {
              heavy_interp.push_back(sg);
            } else {
              light_interp.push_back(sg);
            }
          }

          /* Execute heavy grids sequentially with the full inner thread team,
             then run light grids using outer-only nesting to avoid oversubscription. */
          if (!heavy_interp.empty()) {
            enzo_omp::ScopedNestedGuard heavy_guard(1, interp_max_t);
            for (int sg : heavy_interp) {
              if (run_local_interp(sg) == FAIL) {
                return FAIL;
              }
            }
          }
          const int nlight_interp = static_cast<int>(light_interp.size());
          if (nlight_interp == 1) {
            enzo_omp::ScopedNestedGuard single_guard(
                1, (!RandomForcing && interp_max_t > 1) ? interp_max_t : 1);
            if (run_local_interp(light_interp[0]) == FAIL) {
              return FAIL;
            }
          } else if (nlight_interp > 1) {
            const bool par_interp_ok = (!RandomForcing && interp_max_t > 1);
            const int interp_outer =
                par_interp_ok ? ((nlight_interp < interp_max_t) ? nlight_interp : interp_max_t) : 1;
            enzo_omp::ScopedNestedGuard interp_guard(interp_outer, 1);
            enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (interp_outer > 1) schedule(dynamic, 1)
#endif
            for (int idx = 0; idx < nlight_interp; idx++) {
              exc_guard.run([&]() -> int { return run_local_interp(light_interp[idx]); });
            }
            if (exc_guard.check_or_rethrow() == FAIL) {
              return FAIL;
            }
          }
        }

        // Complete cross-rank Stage 3e-A receives.
        if (NumberOfProcessors > 1) {
          enzo_omp::ScopedNestedGuard recv_guard(
              1, (!RandomForcing && interp_max_t > 1) ? interp_max_t : 1);
          if (CommunicationReceiveHandler() == FAIL) {
            ENZO_FAIL("CommunicationReceiveHandler() error in RebuildHierarchy Step 3e-A.\n");
          }
        }
        CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

        if (RandomForcing && subgrids > 0) {
          for (j = 0; j < subgrids; j++) {
            SubgridHierarchyPointer[j]->GridData->RemoveForcingFromBaryonFields();
          }
          for (grid *pg : unique_parents) {
            pg->RemoveForcingFromBaryonFields();
          }
        }

        // Stage 3e-B: Non-blocking MHD-CT Balsara fine-derivative exchange from OldFineLevel.
        if (is_mhdct && TempLevelArray[i + 1] != NULL && subgrids > 0) {
          CommunicationDirection = COMMUNICATION_POST_RECEIVE;
          for (j = 0; j < subgrids; j++) {
            if (SubgridHierarchyPointer[j]->GridData->MHD_CIDFromParent(
                    TempLevelArray[i + 1], SubgridHierarchyPointer[j]->ParentGrid->GridData,
                    MetaData) == FAIL) {
              return FAIL;
            }
          }
          /* Drain posted receives in deterministic post order before sending
             so matched Balsara fine-derivative buffers complete cleanly. */
          if (NumberOfProcessors > 1) {
            enzo::mpi::ExchangeContext::global().chain_receives_in_post_order(0, true);
          }
          CommunicationDirection = COMMUNICATION_SEND;
          for (j = 0; j < subgrids; j++) {
            if (SubgridHierarchyPointer[j]->GridData->MHD_CIDFromParent(
                    TempLevelArray[i + 1], SubgridHierarchyPointer[j]->ParentGrid->GridData,
                    MetaData) == FAIL) {
              return FAIL;
            }
          }
          if (NumberOfProcessors > 1) {
            if (CommunicationReceiveHandler() == FAIL) {
              ENZO_FAIL("CommunicationReceiveHandler() error in RebuildHierarchy Step 3e-B.\n");
            }
          }
          /* Finalize prolonged magnetic face fields on owned children after
             remote Balsara derivatives arrive; then propagate parent cost. */
          CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
          for (j = 0; j < subgrids; j++) {
            grid *child_g = SubgridHierarchyPointer[j]->GridData;
            if (child_g->ReturnProcessorNumber() == MyProcessorNumber) {
              if (child_g->MHD_ProlongFinalize() == FAIL) {
                return FAIL;
              }
            }
          }
        }

        for (j = 0; j < subgrids; j++) {
          grid *child_g = SubgridHierarchyPointer[j]->GridData;
          grid *parent_g = SubgridHierarchyPointer[j]->ParentGrid->GridData;
          if (!lb5_active) {
            child_g->SetParentCost(parent_g);
          }
          if (child_g->ReturnProcessorNumber() == MyProcessorNumber) {
            child_g->DebugCheck("Rebuild child");
          }
        }
      }
      tt1 = ReturnWallTime();
      RHperf[8] += tt1 - tt0;

      /* 3f) Copy overlapping zones from old fine grids into the new subgrids,
             reusing the single ChainingMesh built above. */

      tt0 = ReturnWallTime();
      {
        enzo_omp::ScopedProfile prof_rh(enzo_omp::PROF_RH_COPYOLD, i + 1);
#ifdef TRANSFER
        if (RadiativeTransferLoadBalance != 0 &&
            !enzo::rt::RTLoadBalanceOverlay::instance().is_in_deep_cooldown()) {
          enzo::rt::InheritRTRaySegmentsOnRebuild(TempLevelArray[i + 1], SubgridHierarchyPointer,
                                                  subgrids, MetaData, ChainingMesh);
        }
#endif
        CopyZonesFromOldGrids(TempLevelArray[i + 1], MetaData, ChainingMesh);
        // Re-center cell-centered B1..B3 (preserving thermal energy in low-beta zones when
        // DualEnergyFormalism == 0, or syncing TotalEnergy under DEF) after copying staggered
        // MagneticField faces from old fine grids over prolonged zones (skipped for legacy
        // ProperNestingBufferZones == 0 non-RK-UCT decks to preserve gold-standard-v18 parity).
        const bool enable_ct_resync = (ProperNestingBufferZones != 0 ||
                                       enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method));
        if (enzo::hydro::is_mhd_ct(HydroMethod) && enable_ct_resync && subgrids > 0) {
          const bool preserve_te =
              !DualEnergyFormalism && (enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method) ||
                                       MHDCTUseSpecificEnergy != FALSE);
          for (j = 0; j < subgrids; j++) {
            grid *child_g = SubgridHierarchyPointer[j]->GridData;
            if (child_g->ReturnProcessorNumber() == MyProcessorNumber) {
              if (child_g->CenterMagneticField(NULL, NULL, preserve_te) == FAIL) {
                ENZO_FAIL("RebuildHierarchy: CenterMagneticField failed after CopyZones.\n");
              }
              if (DualEnergyFormalism) {
                if (child_g->RestoreEnergyConsistency(ENTIRE_REGION) == FAIL) {
                  ENZO_FAIL("RebuildHierarchy: RestoreEnergyConsistency failed after CopyZones.\n");
                }
              }
            }
          }
        }
      }
      tt1 = ReturnWallTime();
      RHperf[12] += tt1 - tt0;

      /* Clean up chaining mesh. */

      FastSiblingLocatorFinalize(&ChainingMesh);

      tt0 = ReturnWallTime();
      /* Redistribute grids over processors to Load balance. */
      switch (LoadBalancing) {
        case 1:
          if (i + 1 >= LoadBalancingMinLevel && i + 1 <= LoadBalancingMaxLevel)
            CommunicationLoadBalanceGrids(SubgridHierarchyPointer, subgrids, MoveParticles, i + 1);
          break;
        case 4:
          if (i + 1 >= LoadBalancingMinLevel && i + 1 <= LoadBalancingMaxLevel)
            LoadBalanceHilbertCurve(SubgridHierarchyPointer, subgrids, MoveParticles, i + 1);
          break;
        case 5:
          if (lb5_active && !lb5_pre_place && subgrids > 0) {
            if (enzo::lb::MigratePostCopyLoadBalancedSubgrids(SubgridHierarchyPointer, subgrids,
                                                              lb5_target_procs.data(),
                                                              MoveParticles, i + 1) == FAIL) {
              clear_lb5_pre_rebuild();
              return FAIL;
            }
          }
          break;
        default:
          break;
      }
      tt1 = ReturnWallTime();
      RHperf[13] += tt1 - tt0;

      /* Commit classified particles (Phase B) directly to post-LoadBalancing
         subgrid owners in one SparseExchangeNBX hop (or retain locally until
         reaching MaximumStaticSubgridLevel / leaf level under hold_deep_transit). */

      if (need_subgrid_rebin) {
        tt0 = ReturnWallTime();
        {
          enzo_omp::ScopedProfile prof_rh_commit(enzo_omp::PROF_RH_COLLECT, i + 1);
          const bool keep_static_local = (i < MaximumStaticSubgridLevel);
          bool commit_kin_synced = false;
          const bool defer_star_now = (can_defer_star_table_migrate && !lb5_any_moved);
          if (enzo::particles::CommitClassifiedParticles(
                  LevelArray, MetaData, i, subgrid_classify_state, keep_static_local, nullptr,
                  /*sync_remote_counts=*/false,
                  /*hold_deep_transit=*/use_lb5_transit_hold,
                  /*defer_star_migrate=*/defer_star_now, &commit_kin_synced) == FAIL) {
            clear_lb5_pre_rebuild();
            ENZO_FAIL("Error in CommitClassifiedParticles.\n");
          }
          if (defer_star_now) {
            deferred_star_table_dirty = true;
            deferred_star_kin_synced = deferred_star_kin_synced && commit_kin_synced;
          } else if (deferred_star_table_dirty) {
            deferred_star_table_dirty = false;
          }
          if (i == MaximumStaticSubgridLevel) {
            flushed_static_proxies = true;
          }
        }
        tt1 = ReturnWallTime();
        RHperf[14] += tt1 - tt0;
      }

      /* 3h) Clean up the LevelHierarchy entries for the old subgrids.
	     Also, we can check to see if any old subgrids were missed. */

      if (MCTracerParams.Enabled && LevelArray[i + 1] != NULL) {
        if (enzo::mctp::RankMCTracerStore::instance().prolong_and_commit_subgrids(
                LevelArray, MetaData, i) == FAIL) {
          clear_lb5_pre_rebuild();
          ENZO_FAIL("Error in RankMCTracerStore::prolong_and_commit_subgrids.\n");
        }
      }

      while (TempLevelArray[i + 1] != NULL) {
        Temp = TempLevelArray[i + 1]->NextGridThisLevel;

        if (TempLevelArray[i + 1]->GridData != NULL)
          ENZO_FAIL("An old subgrid was not deleted.  Why?");

        /* Remove the LevelHierarchy entry for that grid. */

        delete TempLevelArray[i + 1];
        TempLevelArray[i + 1] = Temp;
      }

      if (LevelArray[i + 1] != NULL) {
        deepest_built_level = std::max(deepest_built_level, i + 1);
      }

      /* Populate ghost zones on newly built intermediate level `i + 1` before
         flagging it or prolonging `i + 2` across its sibling seams (and on
         `MaximumRefinementLevel` when HP refinement is active so smoothness
         sensors read populated sibling halos). Gated off for legacy
         `ProperNestingBufferZones == 0` non-HP/non-RK-UCT decks to preserve
         gold-standard-v18 compatibility. */
      const bool enable_rebuilt_halos = (ProperNestingBufferZones != 0 || HPParams.enabled != 0 ||
                                         enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method));
      if (LevelArray[i + 1] != NULL && enable_rebuilt_halos &&
          (i + 1 < MaximumRefinementLevel || HPParams.enabled != 0)) {
        PopulateRebuiltIntermediateLevelHalos(LevelArray, i + 1, MetaData);
      }

    }  // end: loop over levels

    if (LoadBalancing == 5) {
      enzo::lb::StragglerDebtTracker::instance().ClearLevelsAbove(deepest_built_level);
    }

    bool need_final_proxy_flush = !flushed_static_proxies;
    if (use_lb5_transit_hold && !need_final_proxy_flush) {
      int loc_has_proxy =
          enzo::particles::RankParticleStore::instance().has_any_remote_proxy_slices(level) ? 1 : 0;
      int glob_has_proxy = loc_has_proxy;
#ifdef USE_MPI
      if (NumberOfProcessors > 1) {
        MPI_Allreduce(&loc_has_proxy, &glob_has_proxy, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      }
#endif
      need_final_proxy_flush = (glob_has_proxy != 0);
    }

    /* Flush remaining static-level or LB=5 transit-hold proxy slices with
       `hold_deep_transit = false` so every particle lands on its owner before
       pre-rebuild snapshots are released. */
    if (need_final_proxy_flush) {
      tt0 = ReturnWallTime();
      {
        enzo_omp::ScopedProfile prof_rh_flush(enzo_omp::PROF_RH_COLLECT, level);
        enzo::particles::RebinOptions flush_opts;
        flush_opts.mode = enzo::particles::RebinMode::kFullHierarchy;
        flush_opts.keep_local_on_static = false;
        flush_opts.hold_deep_transit = false;
        flush_opts.sync_remote_counts = false;
        if (enzo::particles::RebinAndMigrateRankParticles(LevelArray, MetaData, level,
                                                          flush_opts) == FAIL) {
          clear_lb5_pre_rebuild();
          ENZO_FAIL("Error in RebinAndMigrateRankParticles (proxy flush).\n");
        }
      }
      tt1 = ReturnWallTime();
      RHperf[14] += tt1 - tt0;
      deferred_star_table_dirty = false;
    }

    if (deferred_star_table_dirty) {
      enzo_omp::ScopedProfile prof_rh_star(enzo_omp::PROF_RH_COLLECT, level);
      enzo::particles::FinalizeDeferredStarTableMigration(LevelArray, level,
                                                          deferred_star_kin_synced);
    }

    if (LoadBalancing == 5) {
      clear_lb5_pre_rebuild();
    }

    if (MCTracerParams.Enabled) {
      if (enzo::mctp::RankMCTracerStore::instance().flush_stashed_to_leaf_levels(
              LevelArray, MetaData, level) == FAIL) {
        ENZO_FAIL("Error in RankMCTracerStore::flush_stashed_to_leaf_levels.\n");
      }
    }

  }  // end: if (StaticHierarchy == FALSE)

  /* --------------------------------------------------------------------- */
  /* Redistribute particles: for each grid, move the particles that belong in
     it's subgrids (this only has to be done if we didn't just do a rebuild
      since the rebuild does this as it goes). */

  if (MetaData->StaticHierarchy == TRUE) {
    if (SubgridSizeAutoAdjust == TRUE) {
      ncells_red.wait();
    }
    RunStaticHierarchyRedistributionAndBC(MetaData, LevelArray, level);
  }  // end: if (StaticHierarchy == TRUE)

#ifdef MPI_INSTRUMENTATION
  endtime = MPI_Wtime();
  timer[1] += endtime - starttime;
  counter[1]++;
#endif /* MPI_INSTRUMENTATION */

  /* Done for this level. */

#ifdef RH_PERF
#ifdef USE_MPI
  CommunicationReduceValues(RHperf, 16, MPI_MAX);
#endif
  //CommunicationSumValues(RHperf, 16);
  if (debug)
    fpcol(RHperf, 16, 16, stdout);
#endif /* RH_PERF */

  FinalizeRebuildHierarchyMetadataAndCaches(MetaData, LevelArray, level, had_old_finer,
                                            preserved_base_slabs);
  ReportMemoryUsage("Rebuild pos 4");
  TIMER_STOP("RebuildHierarchy");
  LCAPERF_STOP("RebuildHierarchy");
  return SUCCESS;
}
