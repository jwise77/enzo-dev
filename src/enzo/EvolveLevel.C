/***********************************************************************
/
/  EVOLVE LEVEL FUNCTION
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  February, 1995 by GB
/              Overhauled to make sure that all the subgrid's of a grid
/              advance with in lock step (i.e. with the same timestep and
/              in order).  This was done to allow a subgrid to get it's
/              boundary values from another subgrid (with the same parent).
/              Previously, a subgrid' BVs were always interpolated from its
/              parent.
/  modified2:  August, 1995 by GB
/                1) All grids on a level are processed at the same time
/                 (rather than all the subgrids of one parent).
/                2) C routines are called to loop over subgrids
/                 (so parallelizing C compilers can be used).
/                3) Subgrid timesteps are not constant over top grid step.
/              June, 1999 by GB -- Clean up somewhat
/
/  modified3:  August, 2001 by Alexei Kritsuk
/                Added 2nd call of PrepareDensityField() to compute
/                grav. potential (to be written with other baryon fields).
/  modified4:  January, 2004 by Alexei Kritsuk
/                Added support for RandomForcing
/  modified5:  February, 2006 by Daniel Reynolds
/                Added PotentialBdry to EvolveLevel and
/                PrepareDensityField calls, so that it can be used
/                within computing isolating BCs for self-gravity.
/  modified6:  January, 2007 by Robert Harkness
/                Group and in-core i/o
/  modified7:  December, 2007 by Robert Harkness
/                Optional StaticSiblingList for root grid
/  modified8:  April, 2009 by John Wise
/                Added star particle class and radiative transfer
/  modified9:  June, 2009 by MJT, DC, JHW, TA
/                Cleaned up error handling and created new routines for
/                computing the timestep, output, handling fluxes
/  modified10: July, 2009 by Sam Skillman
/                Added shock analysis
/
/  PURPOSE:
/    This routine is the main grid evolution function.  It assumes that the
/    grids of level-1 have already been advanced by dt (passed
/    in the argument) and that their boundary values are properly set.
/    We then perform a complete update on all grids on level, including:
/       - for each grid: set the boundary values from parent/subgrids
/       - for each grid: get a list of its subgrids
/       - determine the timestep based on the minimum timestep for all grids
/       - subcycle over the grid timestep and for each grid:
/           - copy the fields to the old fields
/           - solve the hydro equations (and save fluxes around subgrid)
/           - set the boundary values from parent and/or other grids
/           - update time and check dt(min) for that grid against dt(cycle)
/           - call EvolveLevel(level+1)
/           - accumulate flux around this grid
/       - correct the solution on this grid based on subgrid solutions
/       - correct the solution on this grid based on improved subgrid fluxes
/
/    This routine essentially solves (completely) the grids of this level
/       and all finer levels and then corrects the solution of
/       grids on this level based on the improved subgrid solutions/fluxes.
/
/    Note: as a convenience, we store the current grid's fluxes (i.e. the
/          fluxes around the exterior of this grid) as the last entry in
/          the list of subgrids.
/
************************************************************************/
#include "preincludes.h"
#include "lb/EnzoLB5Diag.h"
#include "lb/EnzoLBTimer.h"
#include "lb/EnzoTopology.h"

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#ifdef _OPENMP
#include <omp.h>
#endif

#include <stdlib.h>
#include <cstdlib>
#include <stdio.h>
#include <unistd.h>
#include <math.h>
#include <algorithm>
#include <vector>

#include "EnzoTiming.h"
#include "performance.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "BrickBatch.h"
#include "EnzoLevelPipeline.h"
#include "rk/RkTypes.h"
#ifdef TRANSFER
#include "rt/DistributedSourceLET.h"
#endif
#include "SuperNova.h"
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
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "LevelAdjacencyCache.h"
#include "CommunicationUtilities.h"
#include "lb/EnzoCostModel.h"
#include "mctp/RankMCTracerStore.h"
#include "mpi/EnzoMpiCollectives.h"
#include "EvolveLevelHelpers.h"
#include "graph/EvolveLevelHostFree.h"
#ifdef TRANSFER
#include "ImplicitProblemABC.h"
#endif

/* function prototypes */

#ifdef TRANSFER
#define IMPLICIT_MACRO , ImplicitSolver
#else
#define IMPLICIT_MACRO
#endif

#define EXTRA_OUTPUT_MACRO(A, B) \
  ExtraOutput(A, LevelArray, MetaData, level, Exterior IMPLICIT_MACRO, B);
int ExtraOutput(int output_flag, LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
                int level, ExternalBoundary *Exterior
#ifdef TRANSFER
                ,
                ImplicitProblemABC *ImplicitSolver
#endif
                ,
                const char *output_string);

int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);
int SetSubgridMarker(TopGridData &MetaData, LevelHierarchyEntry *LevelArray[], int level,
                     int UpdateReplicatedGridsOnly);
int UpdateParticlePositions(grid *Grid);
int CheckEnergyConservation(HierarchyEntry *Grids[], int grid, int NumberOfGrids, int level,
                            Real dt);
int ComputeDednerWaveSpeeds(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level,
                            FLOAT dt0);
int RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level);
int ReportMemoryUsage(const char *header = NULL);
int WriteStreamData(LevelHierarchyEntry *LevelArray[], int level, TopGridData *MetaData,
                    int *CycleCount, int open = FALSE);
int CallProblemSpecificRoutines(TopGridData *MetaData, HierarchyEntry *ThisGrid, int GridNum,
                                Real *norm, Real TopGridTimeStep, int level, int LevelCycleCount[]);

int PrepareDensityField(LevelHierarchyEntry *LevelArray[], int level, TopGridData *MetaData,
                        FLOAT When, SiblingGridList **SiblingGridListStorage);

int UpdateFromFinerGrids(int level, HierarchyEntry *Grids[], int NumberOfGrids,
                         int NumberOfSubgrids[], fluxes **SubgridFluxesEstimate[],
                         LevelHierarchyEntry *SUBlingList[], TopGridData *MetaData);

int CreateFluxes(HierarchyEntry *Grids[], fluxes **SubgridFluxesEstimate[], int NumberOfGrids,
                 int NumberOfSubgrids[]);
int FinalizeFluxes(HierarchyEntry *Grids[], fluxes **SubgridFluxesEstimate[], int NumberOfGrids,
                   int NumberOfSubgrids[]);
int RadiationFieldUpdate(LevelHierarchyEntry *LevelArray[], int level, TopGridData *MetaData);
int RadiationFieldCalculateRates(FLOAT Time);

int OutputFromEvolveLevel(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, int level,
                          ExternalBoundary *Exterior, int OutputNow
#ifdef TRANSFER
                          ,
                          ImplicitProblemABC *ImplicitSolver
#endif
);

int ComputeRandomForcingNormalization(LevelHierarchyEntry *LevelArray[], int level,
                                      TopGridData *MetaData, Real *norm, Real *pTopGridTimeStep);

int ComputeStochasticForcing(TopGridData *MetaData, HierarchyEntry *Grids[], int NumberOfGrids);

int ClusterSMBHSumGasMass(HierarchyEntry *Grids[], int NumberOfGrids, int level);
int CreateSiblingList(HierarchyEntry **Grids, int NumberOfGrids, SiblingGridList *SiblingList,
                      int StaticLevelZero, TopGridData *MetaData, int level);

int CreateSUBlingList(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level,
                      SiblingGridList SiblingList[], LevelHierarchyEntry ***SUBlingList);
int DeleteSUBlingList(int NumberOfGrids, LevelHierarchyEntry **SUBlingList);

int ActiveParticleInitialize(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                             LevelHierarchyEntry *LevelArray[], int ThisLevel);
int ActiveParticleFinalize(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                           LevelHierarchyEntry *LevelArray[], int level,
                           int NumberOfNewActiveParticles[]);
int StarParticleInitialize(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                           LevelHierarchyEntry *LevelArray[], int ThisLevel,
                           int TotalStarParticleCountPrevious[]);
int StarParticleFinalize(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                         LevelHierarchyEntry *LevelArray[], int level,
                         int TotalStarParticleCountPrevious[], int &OutputNow);
int AdjustRefineRegion(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, int EL_level);
int AdjustMustRefineParticlesRefineToLevel(TopGridData *MetaData, int EL_level);

#ifdef TRANSFER
int EvolvePhotons(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], FLOAT GridTime,
                  int level, int LoopTime = TRUE);
int RadiativeTransferPrepare(LevelHierarchyEntry *LevelArray[], int level, TopGridData *MetaData,
                             Real dtLevelAbove);
int RadiativeTransferCallFLD(LevelHierarchyEntry *LevelArray[], int level, TopGridData *MetaData,
                             ImplicitProblemABC *ImplicitSolver);
#endif

int ComputeDomainBoundaryMassFlux(HierarchyEntry *Grids[], int level, int NumberOfGrids,
                                  TopGridData *MetaData);

int ComputeLevelMinTimeStep(HierarchyEntry *Grids[], int NumberOfGrids, int level, Real *dtMinOut);
int SetLevelTimeStep(HierarchyEntry *Grids[], int NumberOfGrids, int level, Real *dtThisLevelSoFar,
                     Real *dtThisLevel, Real dtLevelAbove);

void my_exit(int status);

int CallPython(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, int level,
               int from_topgrid);
//int CallEmptyInteractivePython(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
//               int level, int from_topgrid);
int CallInSitulibyt(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, int level,
                    int from_topgrid);
int MovieCycleCount[MAX_DEPTH_OF_HIERARCHY];
double LevelWallTime[MAX_DEPTH_OF_HIERARCHY];
double LevelZoneCycleCount[MAX_DEPTH_OF_HIERARCHY];
double LevelZoneCycleCountPerProc[MAX_DEPTH_OF_HIERARCHY];

static Real norm = 0.0;             //AK
static Real TopGridTimeStep = 0.0;  //AK
#ifdef STATIC_SIBLING_LIST
static int StaticLevelZero = 1;
#else
static int StaticLevelZero = 0;
#endif

namespace enzo::stars {
void InvalidateStarCache() noexcept;
}  // namespace enzo::stars

namespace {

#ifdef TRANSFER
// Re-evaluates the level CFL timestep after EvolvePhotons advances coupled
// radiation/chemistry or radiation pressure on a leaf level, shrinking
// dtThisLevel when the new timestep drops below 0.95x and refreshing ghost zones.
// Preconditions: called collectively after EvolvePhotons on a leaf level.
template <typename RecordEffGFn>
void ApplyPostEvolvePhotonsCflShrinkAndRefresh(
    HierarchyEntry *Grids[], int NumberOfGrids, SiblingGridList SiblingList[], int level,
    TopGridData *MetaData, ExternalBoundary *Exterior, LevelHierarchyEntry *LevelList,
    Real dt_so_far_before, Real t_rebuild_before, Real &dtThisLevelRef, Real &dtThisLevelSoFarRef,
    Real &tSinceRebuildRef, FLOAT &dt0, RecordEffGFn &&record_populated_eff_g) {
  bool need_bc_refresh = (RadiativeTransferCoupledRateSolver != FALSE);
  // Allow post-RT CFL shrinks on fine AMR levels and unigrid (MaximumRefinementLevel == 0)
  // root levels; AMR root levels without active subgrids must not subcycle mid-root-step.
  if (level > 0 || MaximumRefinementLevel == 0) {
    Real dt_post_rt = huge_number;
    if (ComputeLevelMinTimeStep(Grids, NumberOfGrids, level, &dt_post_rt) == FAIL) {
      ENZO_VFAIL("Error in post-EvolvePhotons ComputeLevelMinTimeStep ({}).\n", level)
    }
    if (level == 0 && dt_post_rt < huge_number) {
      dt_post_rt *= RootGridCourantSafetyNumber;
      if (MetaData->MaximumTopGridTimeStep > Real(0.0)) {
        dt_post_rt = enzo::min(dt_post_rt, MetaData->MaximumTopGridTimeStep);
      }
    }
    if (dt_post_rt > Real(0.0) && dt_post_rt < Real(0.95) * dtThisLevelRef) {
      const Real dt_old = dtThisLevelRef;
      dtThisLevelRef = dt_post_rt;
      dtThisLevelSoFarRef = dt_so_far_before + dt_post_rt;
      tSinceRebuildRef = t_rebuild_before + dt_post_rt;
      if (level == 0) {
        TopGridTimeStep = dt_post_rt;
        dt0 = dt_post_rt;
      }
      for (int grid1 = 0; grid1 < NumberOfGrids; grid1++) {
        Grids[grid1]->GridData->SetTimeStep(dtThisLevelRef);
      }
      need_bc_refresh = true;
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print(stderr, "EvolveLevel[{}]: post-EvolvePhotons CFL shrink dt {:g} -> {:g}\n",
                    level, dt_old, dt_post_rt);
      }
    }
  }
  if (need_bc_refresh) {
    if (SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                              LevelList) == FAIL) {
      ENZO_VFAIL("Error in SetBoundaryConditions after post-EvolvePhotons update ({}).\n", level)
    }
    record_populated_eff_g();
  }
}
#endif /* TRANSFER */

// Accumulates zone-cycle counters and timer metadata across all grids on `level`
// at the end of one subcycle.
void AccumulateLevelZoneCycles(HierarchyEntry *Grids[], int NumberOfGrids, int level) {
  int GridMemory = 0;
  int NumberOfCells = 0;
  int CellsTotal = 0;
  int Particles = 0;
  Real AxialRatio = Real(0.0);
  Real GridVolume = Real(0.0);
  for (int grid1 = 0; grid1 < NumberOfGrids; grid1++) {
    Grids[grid1]->GridData->CollectGridInformation(GridMemory, GridVolume, NumberOfCells,
                                                   AxialRatio, CellsTotal, Particles);
    LevelZoneCycleCount[level] += NumberOfCells;
    TIMER_ADD_CELLS(level, NumberOfCells);
    if (MyProcessorNumber == Grids[grid1]->GridData->ReturnProcessorNumber()) {
      LevelZoneCycleCountPerProc[level] += NumberOfCells;
    }
  }
  TIMER_SET_NGRIDS(level, NumberOfGrids);
}

// Re-populates ghost zones when an HP-order promotion widened EffectiveGhostZones
// during RebuildHierarchy on any rank. Collective across MPI_COMM_WORLD.
template <typename EffGhostsFn, typename RecordEffGFn>
void RefreshHpOrderPromotionHalos(HierarchyEntry *Grids[], int NumberOfGrids,
                                  SiblingGridList SiblingList[], int level, TopGridData *MetaData,
                                  ExternalBoundary *Exterior, LevelHierarchyEntry *LevelList,
                                  const std::vector<int> &populated_eff_g,
                                  EffGhostsFn &&eff_ghosts_of,
                                  RecordEffGFn &&record_populated_eff_g) {
  int need_hp_halo_refresh = 0;
  for (int grid1 = 0; grid1 < NumberOfGrids; ++grid1) {
    if (eff_ghosts_of(Grids[grid1]->GridData) > populated_eff_g[static_cast<std::size_t>(grid1)]) {
      need_hp_halo_refresh = 1;
      break;
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    int global_need = 0;
    MPI_Allreduce(&need_hp_halo_refresh, &global_need, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    need_hp_halo_refresh = global_need;
  }
#endif
  if (need_hp_halo_refresh != 0) {
    if (SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                              LevelList) == FAIL) {
      ENZO_FAIL("Error in SetBoundaryConditions after HP order promotion.\n");
    }
    record_populated_eff_g();
  }
}

}  // namespace

// Recursively integrates all grids on AMR `level` (and finer descendants) until
// elapsed level time `dtThisLevelSoFar[level]` catches up to `dtLevelAbove`
// from the parent level (or executes one root step when `level == 0`).
//
// Each subcycle follows Berger-Colella lock-step subcycling: determine the
// level timestep, prepare radiative transfer / star / active particles / gravity
// density fields, advance hydro/MHD (1-stage PPM/ZEUS or multi-stage RK2/SSPRK3),
// apply cooling/species rates, particles, star/active feedback, shocks,
// conduction, cosmic rays, and comoving expansion, recurse into `level + 1`,
// and apply conservative fine-to-coarse projection and refluxing.
//
// Algorithm steps:
//   Step 1: Collect `Grids[]`, sort `HydroGridOrder`, build `SiblingList`, and
//           adjust refine-region limits.
//   Step 2: Apply initial level BCs and clear or restore `SubgridFluxesEstimate`.
//   Step 3: Loop over subcycles: compute dt, init stars/RT/fluxes, prepare rho.
//   Step 4: Run unified Euler/RK hydro-MHD stages with gravity and accel BCs.
//   Step 5: Run MC tracers, radiation rates, cooling, particles, star/active
//           handlers, shocks, diffusion, comoving terms, and LB5 diagnostics.
//   Step 6: Evict `level - 1` old fields if needed and recurse to `level + 1`.
//   Step 7: Project finer solutions, reflux, update B-field/rad field, rebuild.
//
// MPI, OpenMP & GPU invariants: `HydroGridOrder`/`PhysicsGridOrder` place local
// grids first in descending work order for OpenMP balancing; `EvictInactiveLevel-
// OldFields` spills `level - 1` old slabs to host RAM under VRAM pressure while
// `level + 1` runs and discards `level` slabs on exit without D2H traffic.
// `UsePoissonDivergenceCleaning` overlaps its `MPI_MAX` reduction with particle
// gravity-mass deletion. `SiblingList` skips inner deletes when aliasing
// `StaticLevelZero`. `SubgridFluxesEstimate` appends each grid's exterior flux
// as the final entry for reflux correction.
int EvolveLevel(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level,
                Real dtLevelAbove, ExternalBoundary *Exterior
#ifdef TRANSFER
                ,
                ImplicitProblemABC *ImplicitSolver
#endif
                ,
                FLOAT dt0, SiblingGridList *SiblingGridListStorage[]) {
  /* Declarations */

  int dbx = 0;

  FLOAT When;
  //float dtThisLevelSoFar = 0.0, dtThisLevel, dtGrid, dtActual, dtLimit;
  //float dtThisLevelSoFar = 0.0, dtThisLevel;
  int cycle = 0, grid1;
  int OutputNow = FALSE;

  char level_name[MAX_LINE_LENGTH];
  enzo::format_to_buf(level_name, "Level_{:02d}", level);

  // Update lcaperf "level" attribute
#ifdef USE_LCAPERF
  lcaperf.attribute("level", &lcaperf_level, LCAPERF_INT);
#endif

  // Step 1: Collect all grids on this level into `Grids[]` and allocate
  // per-grid subgrid, flux-estimate, and particle-count arrays.

  HierarchyEntry **Grids;
  int NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);
  int *NumberOfNewActiveParticles = new int[NumberOfGrids]();
  int *NumberOfSubgrids = new int[NumberOfGrids];
  fluxes ***SubgridFluxesEstimate = new fluxes **[NumberOfGrids];
  int *TotalStarParticleCountPrevious = new int[NumberOfGrids];
  RunEventHooks("EvolveLevelTop", Grids, *MetaData);

  [[maybe_unused]] bool thread_grid_loop = false;
  int local_grids = 0;
  double hydro_max_work = 0.0;
  double hydro_total_work = 0.0;
  std::vector<int> HydroGridOrder(NumberOfGrids);
  for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
    HydroGridOrder[grid1] = grid1;
    Grids[grid1]->GridData->SetLevel(level);
    if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      local_grids++;
      double w = static_cast<double>(Grids[grid1]->GridData->GetActiveSize());
      hydro_total_work += w;
      if (w > hydro_max_work)
        hydro_max_work = w;
    }
  }
  // Sort `HydroGridOrder` with local grids first in descending active-cell
  // order so heavy grids launch first under OpenMP dynamic scheduling.
  if (local_grids > 0 && NumberOfGrids > 1) {
    std::sort(HydroGridOrder.begin(), HydroGridOrder.end(), [&](int a, int b) {
      const bool la = (Grids[a]->GridData->ReturnProcessorNumber() == MyProcessorNumber);
      const bool lb = (Grids[b]->GridData->ReturnProcessorNumber() == MyProcessorNumber);
      if (la != lb)
        return la;
      if (!la)
        return a < b;
      return Grids[a]->GridData->GetActiveSize() > Grids[b]->GridData->GetActiveSize();
    });
  }
  int hydro_outer_threads = 1;
  int hydro_inner_threads = 1;
  enzo_omp::choose_grid_threads(local_grids, hydro_max_work, hydro_total_work, 4096.0,
                                hydro_outer_threads, hydro_inner_threads);
#ifdef _OPENMP
  thread_grid_loop = (local_grids > 1);
#endif

  /* Create a SUBling list of the subgrids */
  LevelHierarchyEntry **SUBlingList;

  /* Initialize the chaining mesh used in the FastSiblingLocator. */

  if (dbx)
    enzo::print(stderr, "EL: Initialize FSL \n");
  SiblingGridList *SiblingList = new SiblingGridList[NumberOfGrids];
  SiblingGridListStorage[level] = SiblingList;
  {
    enzo_omp::ScopedProfile prof_sib(enzo_omp::PROF_EL_SIB, level);
    CreateSiblingList(Grids, NumberOfGrids, SiblingList, StaticLevelZero, MetaData, level);
  }

  /* Adjust the refine region so that only the finest particles
     are included.  We don't want the more massive particles
     to contaminate the high-resolution region. */

  {
    enzo_omp::ScopedProfile prof_el_oth(enzo_omp::PROF_EL_OTHER, level);
    AdjustRefineRegion(LevelArray, MetaData, level);

    //EMISSIVITY if cleared here will not reach the FLD solver in 2.0, finding better place
    /* Adjust MustRefineParticlesRefineToLevel parameter if requested */
    AdjustMustRefineParticlesRefineToLevel(MetaData, level);
  }

  // Step 2: Populate ghost zones from parents/siblings (skipped on checkpoint
  // restart) and clear or reload `SubgridFluxesEstimate`.

  if (CheckpointRestart == FALSE) {
    if (SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                              LevelArray[level]) == FAIL) {
      ENZO_FAIL("Error in SetBoundaryConditions");
    }
  }
  auto eff_ghosts_of = [](grid *g) -> int {
    return (g != NULL && g->GetEffectiveGhostZones() > 0) ? g->GetEffectiveGhostZones()
                                                          : NumberOfGhostZones;
  };
  std::vector<int> populated_eff_g(static_cast<std::size_t>(NumberOfGrids), 0);
  auto record_populated_eff_g = [&]() {
    for (int g_i = 0; g_i < NumberOfGrids; ++g_i) {
      populated_eff_g[static_cast<std::size_t>(g_i)] = eff_ghosts_of(Grids[g_i]->GridData);
    }
  };
  if (CheckpointRestart == FALSE) {
    record_populated_eff_g();
  }

  Grids[0]->GridData->SetNumberOfColours();
  /* Clear the boundary fluxes for all Grids (this will be accumulated over
     the subcycles below (i.e. during one current grid step) and used to by the
     current grid to correct the zones surrounding this subgrid (step #18).

     If we're just coming in off a CheckpointRestart, instead we take the
     fluxes that were stored in the file and then in the Grid object, and we
     put them into the SubgridFluxesEstimate array. */

  if (CheckpointRestart == TRUE) {
    enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (thread_grid_loop) schedule(dynamic)
#endif
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      exc_guard.run([&]() -> int {
        if (Grids[grid1]->GridData->FillFluxesFromStorage(&NumberOfSubgrids[grid1],
                                                          &SubgridFluxesEstimate[grid1]) != -1) {
          /*fprintf(stderr, "Level: %" ISYM" Grid: %" ISYM" NS: %" ISYM"\n",
              level, grid1, NumberOfSubgrids[grid1]);*/
        }
        return SUCCESS;
      });
    }
    if (exc_guard.check_or_rethrow() == FAIL) {
      return FAIL;
    }
  } else {
    enzo::level::LevelPipeline::ClearLevelBoundaryFluxes(Grids, NumberOfGrids, level,
                                                         thread_grid_loop);
  }

  /* After we calculate the ghost zones, we can initialize streaming
     data files (only on level 0) */

  if (MetaData->FirstTimestepAfterRestart == TRUE && level == 0)
    WriteStreamData(LevelArray, level, MetaData, MovieCycleCount);

  // Step 3: Subcycle grids on this level until elapsed time matches
  // `dtLevelAbove` (or once on level 0 / checkpoint restart entry).
  if (level == 0 && CheckpointRestart == FALSE) {
    enzo::graph::evaluate_host_free_subtree_controller(LevelArray, MetaData);
  }
  if (level > 0 && CheckpointRestart == FALSE) {
    if (enzo::graph::try_evolve_level_host_free(MetaData, LevelArray, level, dtLevelAbove)) {
      dtThisLevelSoFar[level] = dtLevelAbove;
    }
  }

  EXTRA_OUTPUT_MACRO(1, "Before Time Loop")

  while ((CheckpointRestart == TRUE) || (dtThisLevelSoFar[level] < dtLevelAbove)) {
    bool hf_nonleaf_pre_step_done = false;
    const enzo::graph::HfLeafBurstOutcome hf_rc = enzo::graph::try_evolve_level_host_free_entry(
        MetaData, LevelArray, Grids, HydroGridOrder, NumberOfGrids, NumberOfSubgrids,
        SubgridFluxesEstimate, SiblingList, level, dtLevelAbove, Exterior, &dtThisLevelSoFar[level],
        &dtThisLevel[level], cycle, OutputNow
#ifdef TRANSFER
        ,
        ImplicitSolver
#endif
    );
    if (hf_rc == enzo::graph::HfLeafBurstOutcome::kCompleted) {
      break;
    }
    if (hf_rc == enzo::graph::HfLeafBurstOutcome::kWCycleSubtreeStepDone ||
        hf_rc == enzo::graph::HfLeafBurstOutcome::kStarMidStepHandled) {
      continue;
    }
    if (hf_rc == enzo::graph::HfLeafBurstOutcome::kNonLeafPreStepDone) {
      hf_nonleaf_pre_step_done = true;
    }
    const double root_win_t0 = (level == 0) ? ReturnWallTime() : 0.0;
    if (!hf_nonleaf_pre_step_done) {
      enzo::device_pool::ScopedDeferredGpuErrorWindow deferred_err_window;
      const bool diag_on = enzo::lb5diag::enabled();
      const enzo::lb::WallTimer diag_step_timer(diag_on);
      std::vector<double> diag_hydro_s(diag_on ? static_cast<std::size_t>(NumberOfGrids) : 0u, 0.0);
      std::vector<double> diag_cool_s(diag_on ? static_cast<std::size_t>(NumberOfGrids) : 0u, 0.0);
      std::vector<double> diag_star_s(diag_on ? static_cast<std::size_t>(NumberOfGrids) : 0u, 0.0);
      std::vector<double> diag_phys_s(diag_on ? static_cast<std::size_t>(NumberOfGrids) : 0u, 0.0);
      if (diag_on) {
        enzo::lb5diag::set_current_level(level);
        enzo::lb5diag::set_cycle_time(MetaData->CycleNumber,
                                      (NumberOfGrids > 0 && Grids[0]->GridData != NULL)
                                          ? static_cast<double>(Grids[0]->GridData->ReturnTime())
                                          : static_cast<double>(MetaData->Time));
      }
      if (CheckpointRestart == FALSE) {
        TIMER_START(level_name);

        /* Reset performance counter for load balancer */
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
          Grids[grid1]->GridData->ResetCost();

#ifdef TRANSFER
        const Real dt_so_far_before = dtThisLevelSoFar[level];
        const Real t_rebuild_before = TimeSinceRebuildHierarchy[level];
#endif
        {
          enzo_omp::ScopedProfile prof_dt(enzo_omp::PROF_EL_DT, level);
          SetLevelTimeStep(Grids, NumberOfGrids, level, &dtThisLevelSoFar[level],
                           &dtThisLevel[level], dtLevelAbove);
        }

        TimeSinceRebuildHierarchy[level] += dtThisLevel[level];

        /* If StarFormationOncePerRootGridTimeStep, stars are only created
    once per root grid time step and only on MaximumRefinementLevel
    grids. The following sets the MakeStars flag for all
    MaximumRefinementLevel grids when level==0. Post star formation,
    MakeStars is unset in Grid::StarParticleHandler() in order to
    prevent further star formation until the next root grid time
    step. */

        /* Currently (September 2023) this is only implemented for H2REG_STAR
    and NORMAL_STAR. MakeStars is completely ignored in all other star makers. */

        if (level == 0) {
          TopGridTimeStep = dtThisLevel[0];
          dt0 = dtThisLevel[0];
        }

        if ((STARMAKE_METHOD(H2REG_STAR) || STARMAKE_METHOD(NORMAL_STAR)) && (level == 0) &&
            (cycle == 0) && (StarFormationOncePerRootGridTimeStep)) {
          /* At top level, set Grid::MakeStars to 1 for all grids.
         Individual star maker routines will need to check
         whether or not each cell is the highest refined. */
          LevelHierarchyEntry *Temp;
          for (int i = level; i < MAX_DEPTH_OF_HIERARCHY; i++) {
            Temp = LevelArray[i];
            while (Temp != NULL) {
              Temp->GridData->SetMakeStars();
              Temp = Temp->NextGridThisLevel;
            }
          }

          TopGridTimeStep = LevelArray[0]->GridData->ReturnTimeStep();
        }

        /* Streaming movie output (write after all parent grids are
       updated) */

        if (level > 0 || cycle == 0) {
          WriteStreamData(LevelArray, level, MetaData, MovieCycleCount);
        }

        /* Initialize the star particles */

        ActiveParticleInitialize(Grids, MetaData, NumberOfGrids, LevelArray, level);

        {
          enzo_omp::ScopedProfile prof_starif(enzo_omp::PROF_EL_STARIF, level);
          enzo::lb5diag::ScopedCommTimer diag_timer(enzo::lb5diag::COMM_EL_STARIF_LOCAL, level);
          StarParticleInitialize(Grids, MetaData, NumberOfGrids, LevelArray, level,
                                 TotalStarParticleCountPrevious);
        }

        /* Calculate ClusterSMBHColdGasMass */

        ClusterSMBHSumGasMass(Grids, NumberOfGrids, level);

#ifdef TRANSFER
        /* Initialize the radiative transfer */

        TIMER_STOP(level_name);
        {
          enzo_omp::ScopedProfile prof_el_oth(enzo_omp::PROF_EL_OTHER, level);
          RadiativeTransferPrepare(LevelArray, level, MetaData, dtLevelAbove);
          RadiativeTransferCallFLD(LevelArray, level, MetaData, ImplicitSolver);
        }

        /* Solve the radiative transfer */

        const FLOAT photon_time_before = PhotonTime;
        FLOAT GridTime = Grids[0]->GridData->ReturnTime() + dtThisLevel[level];
        EvolvePhotons(MetaData, LevelArray, GridTime, level);
        if (LevelArray[level + 1] == NULL && PhotonTime > photon_time_before &&
            (RadiativeTransferCoupledRateSolver || RadiationPressure)) {
          ApplyPostEvolvePhotonsCflShrinkAndRefresh(
              Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior, LevelArray[level],
              dt_so_far_before, t_rebuild_before, dtThisLevel[level], dtThisLevelSoFar[level],
              TimeSinceRebuildHierarchy[level], dt0, record_populated_eff_g);
        }
        TIMER_START(level_name);

#endif /* TRANSFER */

        if (level > 0 && !diag_on && LoadBalancing == 0 &&
            enzo::graph::is_level_host_free_eligible(level)) {
          const enzo::graph::HfLeafBurstOutcome prt_rc =
              enzo::graph::try_evolve_level_full_physics_host_free(
                  MetaData, LevelArray, Grids, HydroGridOrder, NumberOfGrids, NumberOfSubgrids,
                  SubgridFluxesEstimate, SiblingList, level, dtLevelAbove, Exterior,
                  &dtThisLevelSoFar[level], &dtThisLevel[level], cycle, OutputNow,
                  /*post_rt_step=*/true);
          if (prt_rc == enzo::graph::HfLeafBurstOutcome::kStarMidStepHandled) {
            TIMER_STOP(level_name);
            MetaData->FirstTimestepAfterRestart = FALSE;
            if (OutputNow) {
              OutputFromEvolveLevel(LevelArray, MetaData, level, Exterior, OutputNow
#ifdef TRANSFER
                                    ,
                                    ImplicitSolver
#endif
              );
            }
            if ((dtThisLevelSoFar[level] < dtLevelAbove) ||
                (level > 0 && !AncestorWillRebuildHierarchy(level))) {
              RebuildHierarchy(MetaData, LevelArray, level);
            }
            enzo::device_pool::flush_deferred_gpu_error_checks();
            continue;
          }
          if (prt_rc == enzo::graph::HfLeafBurstOutcome::kNonLeafPreStepDone) {
            hf_nonleaf_pre_step_done = true;
            TIMER_STOP(level_name);
            MetaData->FirstTimestepAfterRestart = FALSE;
          }
        }

        if (!hf_nonleaf_pre_step_done) {
          /* trying to clear Emissivity here after FLD uses it, doesn't work */

          {
            enzo_omp::ScopedProfile prof_flux(enzo_omp::PROF_EL_FLUX, level);
            CreateFluxes(Grids, SubgridFluxesEstimate, NumberOfGrids, NumberOfSubgrids);
          }

          if ((HydroMethod == MHD_RK) && (level == 0))
            ComputeDednerWaveSpeeds(MetaData, LevelArray, level, dt0);

          if (debug1 && HydroMethod == MHD_RK && (MyProcessorNumber == ROOT_PROCESSOR))
            enzo::print(stderr, "wave speeds: timestep: {}  C_h: {:g}  C_p: {:g}\n ",
                        enzo::full_prec(dt0), C_h, C_p);
          /* ------------------------------------------------------- */
          /* Prepare the density field (including particle density). */

          const enzo::lb::WallTimer lb_pdf_timer(LoadBalancing == 5 || diag_on);
          When = (IsRungeKuttaHydro(HydroMethod, MHD_CT_Method) && TimeStepping == 4) ? FLOAT(0.0)
                                                                                      : FLOAT(0.5);
          PrepareDensityField(LevelArray, level, MetaData, When, SiblingGridListStorage);
          const double t_lb_pdf_sec = lb_pdf_timer.elapsed();

          /* Prepare normalization for random forcing. Involves top grid only. */

          ComputeRandomForcingNormalization(LevelArray, 0, MetaData, &norm, &TopGridTimeStep);

          /* Compute stochastic force field via FFT from the spectrum. */
          if (DrivenFlowProfile) {
            if (ComputeStochasticForcing(MetaData, Grids, NumberOfGrids) == FAIL) {
              enzo::print(stderr, "Error in ComputeStochasticForcing.\n");
              return FAIL;
            }
          }

          // Optional 2nd-order Strang splitting: leading chemistry/cooling/dust half-step
          // before hydro, with coarse-level U(t_n) snapshot for exact AMR temporal interpolation
          // and ghost-zone synchronization before hydro reconstruction stencils.
          const bool strang_chem_active = (ChemistryStrangSplit != 0) &&
                                          (MultiSpecies != 0 || RadiativeCooling != 0) &&
                                          (GadgetEquilibriumCooling == 0) && (ProblemType != 62);
          enzo::level::PreStrangBaryonSnapshot pre_strang_snap;
          double t_lb_strang_lead_cool_sec = 0.0;
          if (strang_chem_active) {
            if (level < MaximumRefinementLevel) {
              enzo::level::LevelPipeline::SavePreStrangBaryonSnapshot(Grids, NumberOfGrids,
                                                                      pre_strang_snap);
            }
            if (enzo::level::LevelPipeline::RunLevelChemistryHalfStep(
                    Grids, NumberOfGrids, level, dtThisLevel[level], Real(0.5), Real(0.25),
                    t_lb_strang_lead_cool_sec) == FAIL) {
              return FAIL;
            }
            if (SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                      LevelArray[level]) == FAIL) {
              ENZO_FAIL("Error in SetBoundaryConditions after leading Strang chemistry half-step.");
            }
            record_populated_eff_g();
          }

          // Step 4: Unified Euler (1-stage) and Runge-Kutta (RK2 / SSPRK3 / SSPRK54) hydro
          // evolution, including gravity and acceleration BCs on stage 0.

          double t_lb_hydro_accum = 0.0;
          const int num_hydro_stages =
              IsRungeKuttaHydro(HydroMethod, MHD_CT_Method)
                  ? (enzo::rk::rk_stage_weights(TimeStepping, 0).final_stage + 1)
                  : 1;
          for (int stage = 0; stage < num_hydro_stages; ++stage) {
            if (stage == 0) {
              enzo::level::LevelPipeline::ComputeLevelGravity(Grids, HydroGridOrder, NumberOfGrids,
                                                              local_grids, level, MetaData, &norm,
                                                              TopGridTimeStep, LevelCycleCount);

              {
                enzo_omp::ScopedProfile prof_sab(enzo_omp::PROF_EL_SAB, level);
                if (SetAccelerationBoundary(Grids, NumberOfGrids, SiblingList, level, MetaData,
                                            Exterior, LevelArray[level],
                                            LevelCycleCount[level]) == FAIL) {
                  ENZO_FAIL("Error in SetAccelerationBoundary");
                }
              }

              {
                enzo::lb::ScopedAccumTimer lb_hydro_s0_timer(LoadBalancing == 5 || diag_on,
                                                             t_lb_hydro_accum);
                if (enzo::target::gpu_active()) {
                  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
                    grid *g = Grids[g1]->GridData;
                    if (g != NULL && g->ReturnProcessorNumber() == MyProcessorNumber &&
                        g->GetDeviceState().is_device_valid(
                            enzo::target::FieldGroupIndex::kBaryons)) {
                      enzo::device_pool::prefetch_managed_to_device(
                          g->GetDeviceBaryonSlab(), g->GetDeviceState().device_bytes(
                                                        enzo::target::FieldGroupIndex::kBaryons));
                    }
                  }
                }
                enzo_omp::ScopedProfile prof_hydro(enzo_omp::PROF_EL_HYDRO, level);
                // Dispatch batched RK2 stage or flat PPM; fall back to an OpenMP
                // per-grid loop only for grids not handled by the batched solver.
                if (IsRungeKuttaHydro(HydroMethod, MHD_CT_Method)) {
                  if (enzo::level::LevelPipeline::AdvanceLevelRK2Stage(
                          stage, Grids, HydroGridOrder, NumberOfGrids, local_grids, level,
                          LevelCycleCount, NumberOfSubgrids, SubgridFluxesEstimate, MetaData,
                          Exterior, SiblingList, LevelArray[level], LevelArray,
                          SiblingGridListStorage, &norm, TopGridTimeStep,
                          /*allow_halo_overlap=*/true) == FAIL) {
                    return FAIL;
                  }
                } else {
                  std::vector<int> rem_ppm_grids;
                  const bool solved_all_ppm = enzo::level::LevelPipeline::AdvanceLevelFlatPPM(
                      Grids, HydroGridOrder, NumberOfGrids, local_grids, level, LevelCycleCount,
                      NumberOfSubgrids, SubgridFluxesEstimate, MetaData, rem_ppm_grids);
                  // Host fallback for remaining PPM/ZEUS grids; disable outer OpenMP
                  // concurrency when GPU offload executes the active kernels.
                  if (!solved_all_ppm) {
                    const int n_rem = rem_ppm_grids.empty()
                                          ? NumberOfGrids
                                          : static_cast<int>(rem_ppm_grids.size());
                    enzo_omp::ScopedNestedGuard hydro_omp_guard(hydro_outer_threads,
                                                                hydro_inner_threads);
                    enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
                    const bool use_gpu_ppm = enzo::level::LevelPipeline::DeviceOffloadActive();
#pragma omp parallel for if (hydro_outer_threads > 1 && n_rem > 1 && !use_gpu_ppm) \
    schedule(dynamic, 1)
#endif
                    for (int idx = 0; idx < n_rem; idx++) {
                      exc_guard.run([&]() -> int {
                        int g1 = rem_ppm_grids.empty() ? HydroGridOrder[idx] : rem_ppm_grids[idx];
                        START_LOAD_TIMER;
                        // Retain old fields only when finer levels exist to prolong BCs.
                        Grids[g1]->GridData->CopyBaryonFieldToOldBaryonField(
                            level < MaximumRefinementLevel);

                        if (QuantumPressure == 1) {
                          if (Grids[g1]->GridData->SchrodingerSolver(LevelCycleCount[level]) ==
                              FAIL) {
                            return FAIL;
                          }
                        }

                        if (UseMagneticSupernovaFeedback && level == MaximumRefinementLevel) {
                          Grids[g1]->GridData->AddMagneticSupernovaeToList();
                        }

                        {
                          enzo::lb::ScopedAccumTimer diag_hydro_timer(
                              diag_on, diag_hydro_s[static_cast<std::size_t>(g1)]);
                          AdvanceGridHydroStage(Grids[g1]->GridData, stage, LevelCycleCount[level],
                                                SubgridFluxesEstimate[g1], NumberOfSubgrids[g1],
                                                level, Exterior);
                        }

                        END_LOAD_TIMER(Grids[g1]->GridData, 0);
                        return SUCCESS;
                      });
                    }
                    if (exc_guard.check_or_rethrow() == FAIL) {
                      return FAIL;
                    }
                  }
                }
              }
            } else {
              // Subsequent RK2/SSPRK3 stages reuse stage-0 gravity and overlap halos.
              enzo::lb::ScopedAccumTimer lb_hydro_s1_timer(LoadBalancing == 5 || diag_on,
                                                           t_lb_hydro_accum);
              enzo_omp::ScopedProfile prof_hydro(enzo_omp::PROF_EL_HYDRO, level);
              if (enzo::level::LevelPipeline::AdvanceLevelRK2Stage(
                      stage, Grids, HydroGridOrder, NumberOfGrids, local_grids, level,
                      LevelCycleCount, NumberOfSubgrids, SubgridFluxesEstimate, MetaData, Exterior,
                      SiblingList, LevelArray[level], LevelArray, SiblingGridListStorage, &norm,
                      TopGridTimeStep,
                      /*allow_halo_overlap=*/true) == FAIL) {
                return FAIL;
              }
            }
          }  // end unified hydro/RK stages
          const double t_lb_hydro_sec = t_lb_hydro_accum;

          if (strang_chem_active && level < MaximumRefinementLevel) {
            enzo::level::LevelPipeline::RestorePreStrangOldBaryons(pre_strang_snap);
          }

          if (MCTracerParams.Enabled) {
            if (enzo::mctp::AdvectLevelMCTracers(LevelArray, MetaData, Exterior, level,
                                                 LevelCycleCount[level]) == FAIL) {
              ENZO_FAIL("Error in AdvectLevelMCTracers.\n");
            }
          }

          const Real post_chem_dt_factor = strang_chem_active ? Real(0.5) : Real(1.0);
          const Real post_chem_time_offset = strang_chem_active ? Real(0.75) : Real(0.5);

          /* Precompute external radiation rates once on this level before the
         parallel cooling/star-formation loop to avoid concurrent updates to
         global RateData/CoolData tables. */
          if (RadiativeCooling && !GadgetEquilibriumCooling && RadiationFieldType != 0 &&
              NumberOfGrids > 0) {
            if (RadiationFieldCalculateRates(Grids[0]->GridData->ReturnTime() +
                                             post_chem_time_offset * dtThisLevel[level]) == FAIL) {
              ENZO_FAIL("Error in RadiationFieldCalculateRates.");
            }
          }

#ifdef TRANSFER
          /* Standalone optically thin FUV photoelectric heating & LW H2 dissociation when Moray
         ray tracing is disabled (RadiativeTransfer == 0): collectively build DistributedSourceLET
         across all ranks and evaluate 1/r^2 FUVRate, PeHeatingRate, and kdissH2I before cooling. */
          {
            if (enzo::rt::IsStandaloneOpticallyThinActive() && NumberOfGrids > 0) {
              const FLOAT ot_eval_time =
                  Grids[0]->GridData->ReturnTime() + post_chem_time_offset * dtThisLevel[level];
              std::vector<grid *> ot_local_grids;
              ot_local_grids.reserve(static_cast<std::size_t>(local_grids));
              for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
                if (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
                  ot_local_grids.push_back(Grids[g1]->GridData);
                }
              }
              enzo::rt::DistributedSourceLET::instance().ensure_built(
                  ot_local_grids.empty() ? nullptr : ot_local_grids.data(),
                  static_cast<int>(ot_local_grids.size()), ot_eval_time);
              if (!ot_local_grids.empty()) {
                if (grid::EvaluateOpticallyThinRadiationBatch(
                        ot_local_grids.data(), static_cast<int>(ot_local_grids.size()),
                        ot_eval_time,
                        enzo::rt::DistributedSourceLET::instance().global_source_count()) == FAIL) {
                  ENZO_FAIL("Error in grid::EvaluateOpticallyThinRadiationBatch.\n");
                }
              }
            }
          }
#endif

          // Step 5: Solve cooling/species rates, advance particles, run star/active
          // particle handlers, shocks, conduction, CRs, and comoving terms.

          int loop_status = SUCCESS;
          double t_lb_phys_mesh_sec = 0.0;
          double t_lb_phys_part_sec = 0.0;
          double t_lb_phys_ap_sec = 0.0;
          {
            enzo_omp::ScopedProfile prof_phys(enzo_omp::PROF_EL_PHYS_OTHER, level);

            enzo::level::PhysicsBatchState phys_batch;
            loop_status = enzo::level::LevelPipeline::RunLevelPhysicsPreBatch(
                Grids, NumberOfGrids, level, phys_batch, post_chem_dt_factor,
                post_chem_time_offset);
            t_lb_phys_part_sec += phys_batch.t_part_sec;
            t_lb_phys_mesh_sec += phys_batch.t_cool_batch_sec + t_lb_strang_lead_cool_sec;
            const bool defer_comoving_to_level =
                ComovingCoordinates && enzo::level::LevelPipeline::DeviceOffloadActive() &&
                EOSType == 0;
            const bool gpu_phys_fast_path =
                (loop_status == SUCCESS && enzo::target::gpu_active() &&
                 phys_batch.batched_rate_cool && phys_batch.batched_update_particles &&
                 defer_comoving_to_level && !ShockMethod && !IsotropicConduction &&
                 !AnisotropicConduction && !CRModel && !UseMagneticSupernovaFeedback &&
                 EnabledActiveParticlesCount == 0 && !diag_on && LoadBalancing == 0);

            if (gpu_phys_fast_path) {
              // Fast GPU-batched physics tail: bypass PhysicsGridOrder sort, WorkPartition,
              // per-grid WallTimer syscalls, and OpenMP fork/join when cooling, particles,
              // and comoving terms are all level-batched on GPU.
              static thread_local std::vector<int> star_work_grids;
              star_work_grids.clear();
              const bool have_skip = !phys_batch.skip_star_handler.empty();
              for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
                if (!have_skip || phys_batch.skip_star_handler[static_cast<std::size_t>(g1)] == 0) {
                  star_work_grids.push_back(g1);
                }
              }
              const int nstar_g = static_cast<int>(star_work_grids.size());
              if (nstar_g == 1) {
                const int g1 = star_work_grids[0];
                Grids[g1]->GridData->StarParticleHandler(Grids[g1]->NextGridNextLevel, level,
                                                         dtLevelAbove, TopGridTimeStep);
              } else if (nstar_g > 1) {
#ifdef _OPENMP
                const int max_st_t = enzo_omp::max_threads();
#endif
                enzo_omp::ScopedNestedGuard star_guard(nstar_g, 1);
                enzo_omp::ParallelExceptionGuard star_exc;
                const int *const star_work_grids_p = star_work_grids.data();
#ifdef _OPENMP
#pragma omp parallel for if (max_st_t > 1) schedule(dynamic, 1)
#endif
                for (int si = 0; si < nstar_g; ++si) {
                  const int g1 = star_work_grids_p[si];
                  star_exc.run([&]() -> int {
                    Grids[g1]->GridData->StarParticleHandler(Grids[g1]->NextGridNextLevel, level,
                                                             dtLevelAbove, TopGridTimeStep);
                    return SUCCESS;
                  });
                }
                if (star_exc.check_or_rethrow() == FAIL) {
                  loop_status = FAIL;
                }
              }
              if (loop_status == SUCCESS) {
                for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
                  Grids[g1]->GridData->DeleteParticleAcceleration();
                  Grids[g1]->GridData->SetTimeNextTimestep();
                }
              }
            } else {
              /* Order grids by descending work (cells + weighted particles) so star-rich
             grids start first and dominant-grid levels switch to inner-loop threads. */
              std::vector<int> PhysicsGridOrder(NumberOfGrids);
              for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
                PhysicsGridOrder[grid1] = grid1;
              }
              if (local_grids > 0 && NumberOfGrids > 1) {
                std::sort(PhysicsGridOrder.begin(), PhysicsGridOrder.end(), [&](int a, int b) {
                  const bool la =
                      (Grids[a]->GridData->ReturnProcessorNumber() == MyProcessorNumber);
                  const bool lb =
                      (Grids[b]->GridData->ReturnProcessorNumber() == MyProcessorNumber);
                  if (la != lb)
                    return la;
                  if (!la)
                    return a < b;
                  double wa =
                      static_cast<double>(Grids[a]->GridData->GetActiveSize()) +
                      16.0 * static_cast<double>(Grids[a]->GridData->ReturnNumberOfParticles());
                  double wb =
                      static_cast<double>(Grids[b]->GridData->GetActiveSize()) +
                      16.0 * static_cast<double>(Grids[b]->GridData->ReturnNumberOfParticles());
                  return wa > wb;
                });
              }
              const enzo::level::WorkPartition phys_part =
                  enzo::level::WorkPartition::PartitionByWork(Grids, PhysicsGridOrder, local_grids,
                                                              16.0, 0.45, 8192.0, 16384.0, 0.15);

              const enzo::lb::WallTimer lb_phys_loop_timer(LoadBalancing == 5);
              double lb_local_star_thread_sec = 0.0;

              auto run_phys_grid = [&](int g1) {
                if (loop_status == FAIL)
                  return;

                const bool is_loc_pg =
                    (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber);
                const enzo::lb::WallTimer pg_all_timer(is_loc_pg);
                const double t_mult_pg =
                    (!enzo::target::gpu_active())
                        ? static_cast<double>(std::max<int>(1, enzo_omp::inner_threads()))
                        : 1.0;
                double host_cell_phys_sec = 0.0;

                if (!phys_batch.batched_rate_cool) {
                  const enzo::lb::WallTimer ms_timer((LoadBalancing == 5 || diag_on) && is_loc_pg);
                  Grids[g1]->GridData->MultiSpeciesHandler(post_chem_dt_factor,
                                                           post_chem_time_offset);
                  const double dt_ms = ms_timer.stop_add(host_cell_phys_sec);
                  if (diag_on && is_loc_pg) {
                    diag_cool_s[static_cast<std::size_t>(g1)] += dt_ms;
                  }
                }

                /* Update particle positions (if present). */

                if (!phys_batch.batched_update_particles) {
                  UpdateParticlePositions(Grids[g1]->GridData);
                }

                /* Include 'star' particle creation and feedback. */

                const enzo::lb::WallTimer star_timer((diag_on || LoadBalancing == 5) && is_loc_pg);
                if (phys_batch.skip_star_handler.empty() ||
                    phys_batch.skip_star_handler[static_cast<std::size_t>(g1)] == 0) {
                  Grids[g1]->GridData->StarParticleHandler(Grids[g1]->NextGridNextLevel, level,
                                                           dtLevelAbove, TopGridTimeStep);
                }

                Grids[g1]->GridData->ActiveParticleHandler(Grids[g1]->NextGridNextLevel, level,
                                                           dtLevelAbove,
                                                           NumberOfNewActiveParticles[g1]);
                if (star_timer.active()) {
                  const double dt_st = star_timer.elapsed();
                  if (diag_on) {
                    diag_star_s[static_cast<std::size_t>(g1)] += dt_st;
                  }
                  if (LoadBalancing == 5) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
                    lb_local_star_thread_sec += dt_st * t_mult_pg;
                  }
                }

                /* Include shock-finding */

                const enzo::lb::WallTimer diff_timer(LoadBalancing == 5 && is_loc_pg);
                Grids[g1]->GridData->ShocksHandler();

                /* Compute and apply thermal conduction. */
                if (IsotropicConduction || AnisotropicConduction) {
                  if (Grids[g1]->GridData->ConductHeat() == FAIL) {
                    enzo::print(stderr, "Error in grid->ConductHeat.\n");
#ifdef _OPENMP
#pragma omp atomic write
#endif
                    loop_status = FAIL;
                  }
                }

                /* Compute and Apply Cosmic Ray Diffusion and Streaming*/
                if (CRModel) {
                  if (CRDiffusion == 1) {  // isotropic diffusion
                    if (Grids[g1]->GridData->ComputeCRDiffusion() == FAIL) {
                      enzo::print(stderr, "Error in grid->ComputeExplicitIsotropicCRDiffusion.\n");
#ifdef _OPENMP
#pragma omp atomic write
#endif
                      loop_status = FAIL;
                    }
                  } else if (CRDiffusion == 2) {  // anisotripic diffusion
                    if (Grids[g1]->GridData->ComputeAnisotropicCRDiffusion() == FAIL) {
                      enzo::print(stderr, "Error in grid->ComputeAnisotropicCRDiffusion .\n");
#ifdef _OPENMP
#pragma omp atomic write
#endif
                      loop_status = FAIL;
                    }
                  }
                  if (CRStreaming) {  // cosmic ray streaming
                    if (Grids[g1]->GridData->ComputeCRStreaming() == FAIL) {
                      enzo::print(stderr, "Error in grid->ComputeCRStreaming .\n");
#ifdef _OPENMP
#pragma omp atomic write
#endif
                      loop_status = FAIL;
                    }
                  }
                }  // end CRModel if
                if (diff_timer.active()) {
                  diff_timer.stop_add(host_cell_phys_sec);
                  Grids[g1]->GridData->AddLoadBalanceHostPhysSec(host_cell_phys_sec * t_mult_pg);
                }

                Grids[g1]->GridData->DeleteParticleAcceleration();

                /* Update current problem time of this subgrid. */

                Grids[g1]->GridData->SetTimeNextTimestep();

                /* If using comoving co-ordinates, do the expansion terms now (batched below on GPU). */

                if (ComovingCoordinates && !defer_comoving_to_level)
                  Grids[g1]->GridData->ComovingExpansionTerms();

                if (pg_all_timer.active()) {
                  const double dt_pg = pg_all_timer.elapsed();
                  Grids[g1]->GridData->AddToCost(0, dt_pg * t_mult_pg);
                  if (diag_on) {
                    diag_phys_s[static_cast<std::size_t>(g1)] += dt_pg;
                  }
                }

                if (UseMagneticSupernovaFeedback)
                  Grids[g1]->GridData->MagneticSupernovaList.clear();
              };

              // Execute partitioned physics loop; approximate wall-clock star share
              // by dividing thread-seconds by `max_threads` for LB5 phase accounting.
              phys_part.Execute(run_phys_grid, true);
              if (lb_phys_loop_timer.active()) {
                const double t_phys_wall = lb_phys_loop_timer.elapsed();
                const double eff_t =
                    (!enzo::target::gpu_active())
                        ? static_cast<double>(std::max<int>(1, enzo_omp::max_threads()))
                        : 1.0;
                const double t_star_local_wall = lb_local_star_thread_sec / eff_t;
                t_lb_phys_ap_sec += t_star_local_wall;
                t_lb_phys_mesh_sec += std::max(0.0, t_phys_wall - t_star_local_wall);
              }
            }
            // Flush deferred particle mutations, invalidate the star cache if any
            // local grid holds stars, and run deferred GPU comoving expansion.
            enzo::level::LevelPipeline::FlushLevelParticleMutations(level);
            if (G_TotalNumberOfStars > 0) {
              bool any_local_stars = false;
              for (int g1 = 0; g1 < NumberOfGrids; g1++) {
                if (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber &&
                    Grids[g1]->GridData->ReturnNumberOfStars() > 0) {
                  any_local_stars = true;
                  break;
                }
              }
              if (any_local_stars) {
                enzo::stars::InvalidateStarCache();
              }
            }
            if (defer_comoving_to_level) {
              enzo::level::LevelPipeline::ApplyLevelComovingExpansion(Grids, NumberOfGrids);
            }
          }

          if (loop_status == FAIL) {
            return FAIL;
          }

          /* Finalize (accretion, feedback etc) for Active particles. */
          ActiveParticleFinalize(Grids, MetaData, NumberOfGrids, LevelArray, level,
                                 NumberOfNewActiveParticles);
          /* Finalize (accretion, feedback, etc.) star particles */
          {
            enzo_omp::ScopedProfile prof_starif(enzo_omp::PROF_EL_STARIF, level);
            enzo::lb5diag::ScopedCommTimer diag_timer(enzo::lb5diag::COMM_EL_STARIF_LOCAL, level);
            StarParticleFinalize(Grids, MetaData, NumberOfGrids, LevelArray, level,
                                 TotalStarParticleCountPrevious, OutputNow);
          }
          if (LoadBalancing == 5) {
            const double t_dep_part = enzo::lb::ConsumeSubcycleDepPartSec(level);
            // Drain the per-subcycle star-barrier accumulator recorded by StarParticleFinalize.
            enzo::lb::ConsumeSubcycleStarBarrierSec(level);
            const double t_mesh_clean =
                std::max(0.0, t_lb_pdf_sec - t_dep_part) + t_lb_hydro_sec + t_lb_phys_mesh_sec;
            const double t_part_clean = t_dep_part + t_lb_phys_part_sec;
            // Use barrier-free local StarParticleHandler + ActiveParticleHandler wall-time for t_ap
            // (StarParticleFinalize contains multiple all-rank MPI_Allreduce barriers uncorrelated
            // with per-rank star counts).
            const double t_ap_clean = std::max(0.0, t_lb_phys_ap_sec);
            enzo::lb::FinalizeLocalSubcycleStiffnessAndPhaseSample(
                Grids, NumberOfGrids, level, MyProcessorNumber, enzo::target::gpu_active(),
                t_mesh_clean, t_part_clean, t_ap_clean);
          }

          /* For each grid: a) interpolate boundaries from the parent grid.
                      b) copy any overlapping zones from siblings. */

          EXTRA_OUTPUT_MACRO(2, "After SolveHydroEquations grid loop")

          SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                LevelArray[level]);
          record_populated_eff_g();

          if (IsRungeKuttaHydro(HydroMethod, MHD_CT_Method) &&
              HighOrderParams.amr_high_order_time_interp != 0 && TimeStepping >= 2 &&
              level < MaximumRefinementLevel) {
            if (enzo::amr::ExchangeLevelDenseOutputSlopes(Grids, NumberOfGrids, SiblingList,
                                                          MetaData, level) == FAIL) {
              return FAIL;
            }
          }

          int any_cleaned = 0;
          enzo::mpi::AsyncReduction<int> clean_red;
          if (UsePoissonDivergenceCleaning != 0) {
            bool local_cleaned = false;
            for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
              bool grid_cleaned = false;
              Grids[grid1]->GridData->PoissonSolver(level, &grid_cleaned);
              local_cleaned = local_cleaned || grid_cleaned;
            }
            any_cleaned = local_cleaned ? 1 : 0;
#ifdef USE_MPI
            clean_red.start_allreduce(&any_cleaned, &any_cleaned, 1, MPI_MAX, MPI_COMM_WORLD);
#endif
          }
          EXTRA_OUTPUT_MACRO(25, "After SBC")
          EXTRA_OUTPUT_MACRO(27, "After SBC")

          /* If cosmology, then compute grav. potential for output if needed. */

          /* For each grid, delete the GravitatingMassFieldParticles (overlapped with clean_red).
         On large-VRAM GPU runs (outside output steps), retain GMFP device slabs across
         substeps in the same RebuildHierarchy epoch so DepositRankParticlesToLevel and
         PrepareGMF2aLevelDevice avoid per-substep slab churn and hit persistent VRAM caches. */
          bool retain_gmfp_gpu = false;
          if (enzo::target::gpu_active() && !OutputNow) {
            std::size_t vfree = 0, vtot = 0;
            if (enzo::device_pool::query_vram_info_cached(0, &vfree, &vtot) &&
                vtot >= (std::size_t(24) << 30) && vfree >= (std::size_t(8) << 30)) {
              retain_gmfp_gpu = true;
            }
          }
          if (!retain_gmfp_gpu) {
            enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (thread_grid_loop) schedule(static)
#endif
            for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
              exc_guard.run([&]() -> int {
                Grids[grid1]->GridData->DeleteGravitatingMassFieldParticles();
                return SUCCESS;
              });
            }
            if (exc_guard.check_or_rethrow() == FAIL) {
              return FAIL;
            }
          }

          if (UsePoissonDivergenceCleaning != 0) {
#ifdef USE_MPI
            clean_red.wait();
#endif
            if (any_cleaned > 0) {
              SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                    LevelArray[level]);
              record_populated_eff_g();
              if (IsRungeKuttaHydro(HydroMethod, MHD_CT_Method) &&
                  HighOrderParams.amr_high_order_time_interp != 0 && TimeStepping >= 2 &&
                  level < MaximumRefinementLevel) {
                if (enzo::amr::ExchangeLevelDenseOutputSlopes(Grids, NumberOfGrids, SiblingList,
                                                              MetaData, level) == FAIL) {
                  return FAIL;
                }
              }
            }
          }

          if (diag_on && CheckpointRestart == FALSE) {
            const double diag_step_tot = diag_step_timer.elapsed();
            const auto &topo = enzo::topo::DiscoverHardwareTopology(0, 0, 0, false);
            const int my_numa =
                (MyProcessorNumber >= 0 && MyProcessorNumber < static_cast<int>(topo.ranks.size()))
                    ? topo.ranks[static_cast<std::size_t>(MyProcessorNumber)].numa_id
                    : 0;
            double loc_act_sum = 0.0;
            for (int dg = 0; dg < NumberOfGrids; ++dg) {
              grid *g = Grids[dg]->GridData;
              if (g != NULL && g->ReturnProcessorNumber() == MyProcessorNumber) {
                loc_act_sum += static_cast<double>(std::max<int>(1, g->GetActiveSize()));
              }
            }
            // Compute inverse rank-local active cell total to allocate level-wide
            // potential/hydro wall times proportionally across grids if needed.
            const double inv_act_sum = (loc_act_sum > 0.0) ? (1.0 / loc_act_sum) : 0.0;
            for (int dg = 0; dg < NumberOfGrids; ++dg) {
              grid *g = Grids[dg]->GridData;
              if (g == NULL || g->ReturnProcessorNumber() != MyProcessorNumber) {
                continue;
              }
              const std::size_t dgi = static_cast<std::size_t>(dg);
              const int act_c = std::max<int>(1, g->GetActiveSize());
              int pad_c = 1;
              for (int d = 0; d < MetaData->TopGridRank; ++d) {
                pad_c *= std::max<int>(1, g->GetGridDimension(d));
              }
              const int gid = g->GetGridID();
              double pred_c = 0.0;
              int moved_lb = 0;
              enzo::lb5diag::get_grid_lb_meta(g, pred_c, moved_lb);
              grid *pg = (Grids[dg]->ParentGrid != NULL) ? Grids[dg]->ParentGrid->GridData : NULL;
              const double w_frac = static_cast<double>(act_c) * inv_act_sum;
              enzo::lb5diag::GridTimingRow row{};
              // Populate and emit the LB5 per-grid timing diagnostic record.
              row.cycle = MetaData->CycleNumber;
              row.level = level;
              row.grid_id = gid;
              row.owner_rank = MyProcessorNumber;
              row.numa_id = my_numa;
              row.parent_id = (pg != NULL) ? pg->GetGridID() : -1;
              row.parent_rank = (pg != NULL) ? pg->ReturnProcessorNumber() : -1;
              row.active_cells = static_cast<std::int64_t>(act_c);
              row.ghost_cells = static_cast<std::int64_t>(std::max(0, pad_c - act_c));
              row.num_particles =
                  static_cast<std::int64_t>(std::max(0, g->ReturnNumberOfParticles()));
              row.num_stars = static_cast<std::int64_t>(std::max(0, g->ReturnNumberOfStars()));
              row.predicted_cost = pred_c;
              row.actual_hydro_s =
                  (diag_hydro_s[dgi] > 0.0) ? diag_hydro_s[dgi] : (t_lb_hydro_sec * w_frac);
              row.actual_pot_s = t_lb_pdf_sec * w_frac;
              row.actual_cool_s = diag_cool_s[dgi];
              row.actual_star_s = diag_star_s[dgi];
              row.actual_total_s = (row.actual_hydro_s + diag_phys_s[dgi] > 0.0)
                                       ? (row.actual_hydro_s + diag_phys_s[dgi] + row.actual_pot_s)
                                       : (diag_step_tot * w_frac);
              row.moved_last_lb = moved_lb;
              enzo::lb5diag::record_grid_timing(row);
            }
          }

          // Close level timer and clear FirstTimestepAfterRestart; checkpoint entry
          // restores per-grid `dtFixed` directly from `dtThisLevel[level]`.
          TIMER_STOP(level_name);
          MetaData->FirstTimestepAfterRestart = FALSE;
        }  // end if (!hf_nonleaf_pre_step_done) after post-RT entry

      } else {  // CheckpointRestart
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
          Grids[grid1]->GridData->SetTimeStep(dtThisLevel[level]);
      }
    }  // end if (!hf_nonleaf_pre_step_done)

    // Step 6: Spill coarser ancestor (`level - 1`) old slabs to host RAM under
    // VRAM pressure while `level + 1` evolves, then recurse into `level + 1`.
    if (LevelArray[level + 1] != NULL) {
      if (level > 0) {
        EvictInactiveLevelOldFields(LevelArray, level - 1, /*discard_device=*/false,
                                    128ull * 1024ull * 1024ull);
      }
      if (EvolveLevel(MetaData, LevelArray, level + 1, dtThisLevel[level], Exterior
#ifdef TRANSFER
                      ,
                      ImplicitSolver
#endif
                      ,
                      dt0, SiblingGridListStorage) == FAIL) {
        ENZO_VFAIL("Error in EvolveLevel ({}).\n", level)
      }
    }

#ifdef USE_LCAPERF
    // Update lcaperf "level" attribute

    lcaperf.attribute("level", &lcaperf_level, LCAPERF_INT);
#endif

    OutputFromEvolveLevel(LevelArray, MetaData, level, Exterior, OutputNow
#ifdef TRANSFER
                          ,
                          ImplicitSolver
#endif
    );
#ifdef USE_PYTHON
    LCAPERF_START("CallPython");
    CallPython(LevelArray, MetaData, level, 0);
    LCAPERF_STOP("CallPython");
#endif

    //#ifdef USE_LIBYT
    //    LCAPERF_START("CallInSitulibyt");
    //    //CallEmptyInteractivePython(LevelArray, MetaData, level, 0);
    //    CallInSitulibyt(LevelArray, MetaData, level, 0);
    //    LCAPERF_STOP("CallInSitulibyt");
    //#endif

    /* Update SubcycleNumber and the timestep counter for the
       streaming data if this is the bottom of the hierarchy -- Note
       that this not unique based on which level is the highest, it
       just keeps going */

    if (LevelArray[level + 1] == NULL) {
      MetaData->SubcycleNumber++;
      MetaData->MovieTimestepCounter++;
    }

    /* Once MBH particles are inserted throughout the whole grid hierarchy,
       turn off MBH creation (at the bottom of the hierarchy) */

    if (STARMAKE_METHOD(MBH_PARTICLE) && (LevelArray[level + 1] == NULL)) {
      StarParticleCreation -= pow(2, MBH_PARTICLE);
    }

    // Step 7: Project finer subgrid solutions onto this level, apply conservative
    // flux corrections, finalize tracers/MHD-CT/fluxes, and rebuild if needed.

    SUBlingList = new LevelHierarchyEntry *[NumberOfGrids];
    {
      enzo_omp::ScopedProfile prof_sib(enzo_omp::PROF_EL_SIB, level);
      CreateSUBlingList(MetaData, LevelArray, level, SiblingList, &SUBlingList);
    }

    EXTRA_OUTPUT_MACRO(3, "Before UFG")

    UpdateFromFinerGrids(level, Grids, NumberOfGrids, NumberOfSubgrids, SubgridFluxesEstimate,
                         SUBlingList, MetaData);

    {
      enzo_omp::ScopedProfile prof_sib(enzo_omp::PROF_EL_SIB, level);
      DeleteSUBlingList(NumberOfGrids, SUBlingList);
    }

    EXTRA_OUTPUT_MACRO(4, "After UFG")

    if (MCTracerParams.Enabled) {
      if (enzo::mctp::FinalizeLevelMCTracers(LevelArray, level) == FAIL) {
        ENZO_FAIL("Error in FinalizeLevelMCTracers.\n");
      }
    }

    if (enzo::hydro::is_mhd_ct(HydroMethod) == TRUE && MHD_ProjectE == TRUE) {
      for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
        Grids[grid1]->GridData->MHD_UpdateMagneticField(level, LevelArray[level + 1], FALSE);
      }
    }  //MHD True

    EXTRA_OUTPUT_MACRO(5, "After UMF")

    /* ------------------------------------------------------- */
    /* Add the saved fluxes (in the last subsubgrid entry) to the exterior
     fluxes for this subgrid .
     (Note: this must be done after CorrectForRefinedFluxes). */

    if (enzo::hydro::is_mhd_ct(HydroMethod) ||
        (ProperNestingBufferZones != 0 && LevelArray[level + 1] != NULL)) {
      if (SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                LevelArray[level]) == FAIL) {
        ENZO_FAIL("Error in SetBoundaryConditions");
      }
      record_populated_eff_g();
    }

    EXTRA_OUTPUT_MACRO(51, "After SBC")

    {
      enzo_omp::ScopedProfile prof_flux(enzo_omp::PROF_EL_FLUX, level);
      FinalizeFluxes(Grids, SubgridFluxesEstimate, NumberOfGrids, NumberOfSubgrids);
    }

    /* Check for mass flux across outer boundaries of domain */
    ComputeDomainBoundaryMassFlux(Grids, level, NumberOfGrids, MetaData);

    /* Recompute radiation field, if requested. */
    RadiationFieldUpdate(LevelArray, level, MetaData);

    //     //dcc cut second potential cut: Duplicate?

    //     if (SelfGravity && WritePotential) {
    //       CopyGravPotential = TRUE;
    //       When = 0.0;
    //       PrepareDensityField(LevelArray, level, MetaData, When, SiblingGridListStorage);

    //       for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
    //         if (level <= MaximumGravityRefinementLevel) {

    //           /* Compute the potential. */

    //           if (level > 0)
    //             Grids[grid1]->GridData->SolveForPotential(level);
    //           Grids[grid1]->GridData->CopyPotentialToBaryonField();
    //         }
    //       } //  end loop over grids
    //        CopyGravPotential = FALSE;

    //     } // if WritePotential

    /* Count up number of grids on this level. */

    AccumulateLevelZoneCycles(Grids, NumberOfGrids, level);

    /* Rebuild the Grids on the next level down.
       Don't bother on the last cycle if a coarser ancestor will rebuild
       this level immediately after we return. */

    StepsSinceRebuildHierarchy[level]++;
    if ((dtThisLevelSoFar[level] < dtLevelAbove) ||
        (level > 0 && !AncestorWillRebuildHierarchy(level))) {
      RebuildHierarchy(MetaData, LevelArray, level);
      if (HPParams.enabled != 0 && dtThisLevelSoFar[level] < dtLevelAbove) {
        RefreshHpOrderPromotionHalos(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                     LevelArray[level], populated_eff_g, eff_ghosts_of,
                                     record_populated_eff_g);
      }
    }

    // Flush any deferred GPU solver error flags at the end of every substep so
    // errors never propagate across substeps or into outputs.
    enzo::device_pool::flush_deferred_gpu_error_checks();

    cycle++;
    if (!hf_nonleaf_pre_step_done) {
      enzo::graph::record_host_subcycle_executed(level);
    }
    LevelCycleCount[level]++;
    LevelSubCycleCount[level]++;
    if ((MetaData->StaticHierarchy == 0) && (level < MaximumRefinementLevel)) {
      LevelSubCycleCount[level + 1] = 0;
    }
    if (level == 0) {
      enzo::device_pool::check_vram_swap_warning(ReturnWallTime() - root_win_t0, false,
                                                 MyProcessorNumber);
    }

  }  // end of loop over subcycles

  /* Level has finished its subcycle loop: its OldBaryonField/OldAccel will be overwritten
     on next entry, so discard their GPU slabs immediately without D2H traffic. */
  EvictInactiveLevelOldFields(LevelArray, level, /*discard_device=*/true,
                              64ull * 1024ull * 1024ull);

  EXTRA_OUTPUT_MACRO(6, "After Subcycle Loop")
  if (debug)
    enzo::print(stdout, "EvolveLevel[{}]: NumberOfSubCycles = {} ({} total, {} sub)\n", level,
                cycle, LevelCycleCount[level], LevelSubCycleCount[level]);

  /* If possible & desired, report on memory usage. */

  ReportMemoryUsage("Memory usage report: Evolve Level");

#ifdef USE_LCAPERF
  lcaperf.attribute("level", 0, LCAPERF_NULL);
#endif

  /* Clean up. */

  delete[] NumberOfSubgrids;
  delete[] NumberOfNewActiveParticles;
  delete[] Grids;
  delete[] SubgridFluxesEstimate;
  delete[] TotalStarParticleCountPrevious;

  dtThisLevel[level] = dtThisLevelSoFar[level] = 0.0;

  /* Clean up the sibling list. */

  const bool aliases_static_level_zero =
#ifdef STATIC_SIBLING_LIST
      (StaticLevelZero == 1 && level == 0 && NumberOfGrids > 1);
#else
      false;
#endif
  if (!ConsumeBorrowedSiblingList(SiblingList) && !aliases_static_level_zero) {
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      delete[] SiblingList[grid1].GridList;
    }
  }
  delete[] SiblingList;
  SiblingGridListStorage[level] = NULL;

  return SUCCESS;
}
