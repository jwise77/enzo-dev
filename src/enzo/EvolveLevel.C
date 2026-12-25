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
#include "EnzoLevelPipeline.h"
#ifdef TRANSFER
#include "rt/DistributedSourceLET.h"
#endif
#include "star/IndividualStarParams.h"
#include "SuperNova.h"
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
#include "CommunicationUtilities.h"
#include "lb/EnzoCostModel.h"
#include "mpi/EnzoMpiCollectives.h"
#ifdef TRANSFER
#include "ImplicitProblemABC.h"
#endif
#ifdef NEW_PROBLEM_TYPES
#include "EventHooks.h"
#else
void RunEventHooks(const char *, HierarchyEntry *Grid[], TopGridData &MetaData) {}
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

namespace {
inline bool IsRungeKuttaHydro(int method) noexcept {
  return method == HD_RK || method == MHD_RK;
}

inline void AdvanceGridHydroStage(grid *this_grid, int stage, int cycle_number,
                                  fluxes *subgrid_fluxes[], int num_subgrids, int level,
                                  ExternalBoundary *Exterior) {
  if (!enzo::hydro::is_active(HydroMethod)) {
    return;
  }
  if (!IsRungeKuttaHydro(HydroMethod)) {
    this_grid->SolveHydroEquations(cycle_number, num_subgrids, subgrid_fluxes, level);
    return;
  }
  if (stage == 0) {
    if (HydroMethod == HD_RK) {
      this_grid->RungeKutta2_1stStep(subgrid_fluxes, num_subgrids, level, Exterior);
    } else if (HydroMethod == MHD_RK) {
      this_grid->MHDRK2_1stStep(subgrid_fluxes, num_subgrids, level, Exterior);
    }
  } else {
    if (HydroMethod == HD_RK) {
      this_grid->RungeKutta2_2ndStep(subgrid_fluxes, num_subgrids, level, Exterior);
    } else if (HydroMethod == MHD_RK) {
      this_grid->MHDRK2_2ndStep(subgrid_fluxes, num_subgrids, level, Exterior);
      if (UseAmbipolarDiffusion) {
        this_grid->AddAmbipolarDiffusion();
      }
      if (UseResistivity) {
        this_grid->AddResistivity();
      }
    }
    if (UseViscosity) {
      this_grid->AddViscosity();
    }
  }
}
}  // namespace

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

/* Evict inactive OldBaryonField / OldAccel device slabs for a level to free GPU VRAM
   while keeping host mirrors lossless (or discarding when the level's subcycle loop ends). */
static void EvictInactiveLevelOldFields(LevelHierarchyEntry *LevelArray[], int target_level,
                                        bool discard_device, std::size_t min_level_bytes) {
  if (target_level < 0 || target_level >= MAX_DEPTH_OF_HIERARCHY ||
      LevelArray[target_level] == NULL || !enzo::target::gpu_active() ||
      enzo::target::unified_memory_compiled()) {
    return;
  }
  static const int evict_mode = []() noexcept -> int {
    const char *env = std::getenv("ENZO_EVICT_INACTIVE_OLD_FIELDS");
    if (env == nullptr || env[0] == '\0' || std::strcmp(env, "auto") == 0) {
      return 1;  // auto: VRAM-pressure-gated D2H spillover (dead discard always enabled)
    }
    if (env[0] == '0') {
      return 0;  // disable D2H spillover (dead discard at level exit still runs)
    }
    return 2;  // explicit "1"/"2": always evict regardless of VRAM headroom
  }();
  static const long long env_low_water_mb = []() noexcept -> long long {
    const char *env = std::getenv("ENZO_EVICT_LOW_WATER_MB");
    if (env != nullptr && env[0] != '\0') {
      char *end = nullptr;
      const long long mb = std::strtoll(env, &end, 10);
      if (end != env && mb >= 0) {
        return mb;
      }
    }
    return -1;
  }();
  if (!discard_device && evict_mode == 0) {
    return;
  }
  const std::uint32_t mask =
      discard_device
          ? (enzo::target::kOldBaryons | enzo::target::kOldAccel | enzo::target::kGravMass)
          : (enzo::target::kOldBaryons | enzo::target::kOldAccel);
  std::size_t resident_bytes = 0;
  for (LevelHierarchyEntry *t = LevelArray[target_level]; t != NULL; t = t->NextGridThisLevel) {
    grid *g = t->GridData;
    if (g != NULL && g->ReturnProcessorNumber() == MyProcessorNumber) {
      const auto &ds = g->GetDeviceState();
      resident_bytes += ds.device_bytes(enzo::target::FieldGroupIndex::kOldBaryons);
      resident_bytes += ds.device_bytes(enzo::target::FieldGroupIndex::kOldAccel);
      if (discard_device) {
        resident_bytes += ds.device_bytes(enzo::target::FieldGroupIndex::kGravMass);
      }
    }
  }
  if (resident_bytes == 0) {
    return;
  }
  if (!discard_device) {
    static bool s_pressure_evict_active = false;
    std::size_t free_bytes = 0, total_bytes = 0;
    bool vram_ok = enzo::device_pool::query_vram_info(&free_bytes, &total_bytes);
    long long eff_low_water_mb = env_low_water_mb;
    if (eff_low_water_mb < 0 && vram_ok && total_bytes > 0) {
      // Scale eviction watermark to the actual VRAM demand of finer levels (>= target_level + 2)
      // plus bounded workspace and physical HBM headroom, capped by the default 20% watermark.
      std::size_t finer_baryon_bytes = 0;
      for (int fl = target_level + 2; fl < MAX_DEPTH_OF_HIERARCHY; ++fl) {
        for (LevelHierarchyEntry *ft = LevelArray[fl]; ft != NULL; ft = ft->NextGridThisLevel) {
          grid *fg = ft->GridData;
          if (fg != NULL && fg->ReturnProcessorNumber() == MyProcessorNumber) {
            const std::size_t d_b =
                fg->GetDeviceState().device_bytes(enzo::target::FieldGroupIndex::kBaryons);
            if (d_b > 0) {
              finer_baryon_bytes += d_b;
            } else {
              const int nf = fg->ReturnNumberOfBaryonFields();
              const std::size_t st = static_cast<std::size_t>(fg->GetBaryonFieldStride());
              if (nf > 0 && st > 0) {
                finer_baryon_bytes += static_cast<std::size_t>(nf) * st * sizeof(Real);
              }
            }
          }
        }
      }
      constexpr std::size_t kMiB = 1024ull * 1024ull;
      const std::size_t default_low =
          enzo::device_pool::compute_evict_low_water_bytes(total_bytes, -1);
      const std::size_t demand_low =
          enzo::max<std::size_t>(3072ull * kMiB, 2u * finer_baryon_bytes + 2560ull * kMiB);
      eff_low_water_mb = static_cast<long long>(enzo::min(default_low, demand_low) / kMiB);
    }
    bool probe_state = s_pressure_evict_active;
    if (vram_ok &&
        enzo::device_pool::should_pressure_evict_old_fields(
            evict_mode, free_bytes, total_bytes, resident_bytes, min_level_bytes, vram_ok,
            eff_low_water_mb, &probe_state) &&
        enzo::device_pool::stats().dev_cached_bytes >= (64ull * 1024ull * 1024ull)) {
      // Reclaim idle cached device slabs before deciding to D2H-evict live parent fields.
      enzo::device_pool::trim_device_free_caches();
      vram_ok = enzo::device_pool::query_vram_info(&free_bytes, &total_bytes);
    }
    if (!enzo::device_pool::should_pressure_evict_old_fields(
            evict_mode, free_bytes, total_bytes, resident_bytes, min_level_bytes, vram_ok,
            eff_low_water_mb, &s_pressure_evict_active)) {
      return;
    }
  }
  std::size_t freed_bytes = 0;
  for (LevelHierarchyEntry *t = LevelArray[target_level]; t != NULL; t = t->NextGridThisLevel) {
    grid *g = t->GridData;
    if (g != NULL && g->ReturnProcessorNumber() == MyProcessorNumber) {
      freed_bytes += g->EvictFromDevice(mask, discard_device);
    }
  }
  if (freed_bytes > 0) {
    if (!discard_device) {
      enzo::device_pool::record_pressure_eviction(freed_bytes);
      enzo::device_pool::trim_device_free_caches();
    }
  }
}

/* Returns true if some coarser ancestor a < level will trigger RebuildHierarchy(a)
   immediately after EvolveLevel(level) returns (rebuilding level and all finer levels). */
static bool AncestorWillRebuildHierarchy(int level) {
  for (int a = level - 1; a >= 0; a--) {
    const int skip = (RebuildHierarchyCycleSkip[a] > 1) ? RebuildHierarchyCycleSkip[a] : 1;
    if (StepsSinceRebuildHierarchy[a] + 1 >= skip) {
      return true;
    }
    if (a > 0 && dtThisLevelSoFar[a] < dtThisLevel[a - 1]) {
      return false;
    }
  }
  return false;
}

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

  /* Create an array (Grids) of all the grids. */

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

  /* ================================================================== */
  /* For each grid: a) interpolate boundaries from its parent.
                    b) copy any overlapping zones.  */

  if (CheckpointRestart == FALSE) {
    if (SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                              LevelArray[level]) == FAIL) {
      ENZO_FAIL("Error in SetBoundaryConditions");
    }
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

  /* ================================================================== */
  /* Loop over grid timesteps until the elapsed time equals the timestep
     from the level above (or loop once for the top level). */

  EXTRA_OUTPUT_MACRO(1, "Before Time Loop")

  while ((CheckpointRestart == TRUE) || (dtThisLevelSoFar[level] < dtLevelAbove)) {
    const double root_win_t0 = (level == 0) ? ReturnWallTime() : 0.0;
    const bool diag_on = enzo::lb5diag::enabled();
    const double diag_step_t0 = diag_on ? ReturnWallTime() : 0.0;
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

      {
        enzo_omp::ScopedProfile prof_dt(enzo_omp::PROF_EL_DT, level);
        SetLevelTimeStep(Grids, NumberOfGrids, level, &dtThisLevelSoFar[level], &dtThisLevel[level],
                         dtLevelAbove);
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

      if ((STARMAKE_METHOD(H2REG_STAR) || STARMAKE_METHOD(NORMAL_STAR)) && (level == 0) &&
          (StarFormationOncePerRootGridTimeStep)) {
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

      WriteStreamData(LevelArray, level, MetaData, MovieCycleCount);

      /* Initialize the star particles */

      ActiveParticleInitialize(Grids, MetaData, NumberOfGrids, LevelArray, level);

      {
        enzo_omp::ScopedProfile prof_starif(enzo_omp::PROF_EL_STARIF, level);
        const double diag_si0 = diag_on ? ReturnWallTime() : 0.0;
        StarParticleInitialize(Grids, MetaData, NumberOfGrids, LevelArray, level,
                               TotalStarParticleCountPrevious);
        if (diag_on) {
          enzo::lb5diag::add_comm_stat(enzo::lb5diag::COMM_EL_STARIF_LOCAL, level,
                                       ReturnWallTime() - diag_si0);
        }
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

      FLOAT GridTime = Grids[0]->GridData->ReturnTime() + dtThisLevel[level];
      EvolvePhotons(MetaData, LevelArray, GridTime, level);
      TIMER_START(level_name);

#endif /* TRANSFER */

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

      const double t_lb_pdf0 = (LoadBalancing == 5) ? ReturnWallTime() : 0.0;
      When = 0.5;
      PrepareDensityField(LevelArray, level, MetaData, When, SiblingGridListStorage);
      const double t_lb_pdf_sec =
          (LoadBalancing == 5 || diag_on) ? std::max(0.0, ReturnWallTime() - t_lb_pdf0) : 0.0;

      /* Prepare normalization for random forcing. Involves top grid only. */

      ComputeRandomForcingNormalization(LevelArray, 0, MetaData, &norm, &TopGridTimeStep);

      /* Compute stochastic force field via FFT from the spectrum. */
      if (DrivenFlowProfile) {
        if (ComputeStochasticForcing(MetaData, Grids, NumberOfGrids) == FAIL) {
          enzo::print(stderr, "Error in ComputeStochasticForcing.\n");
          return FAIL;
        }
      }

      /* ------------------------------------------------------- */
      /* Unified Euler (1-stage) and Runge-Kutta (2-stage RK2 / 3-stage SSPRK3) evolution. */

      const double t_lb_hydro0 = (LoadBalancing == 5) ? ReturnWallTime() : 0.0;
      const int num_hydro_stages = IsRungeKuttaHydro(HydroMethod)
                                       ? ((TimeStepping == 3) ? 3 : ((TimeStepping == 1) ? 1 : 2))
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
            if (enzo::target::gpu_active()) {
              for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
                grid *g = Grids[g1]->GridData;
                if (g != NULL && g->ReturnProcessorNumber() == MyProcessorNumber &&
                    g->GetDeviceState().is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
                  enzo::device_pool::prefetch_managed_to_device(
                      g->GetDeviceBaryonSlab(),
                      g->GetDeviceState().device_bytes(enzo::target::FieldGroupIndex::kBaryons));
                }
              }
            }
            enzo_omp::ScopedProfile prof_hydro(enzo_omp::PROF_EL_HYDRO, level);
            if (IsRungeKuttaHydro(HydroMethod)) {
              if (enzo::level::LevelPipeline::AdvanceLevelRK2Stage(
                      stage, Grids, HydroGridOrder, NumberOfGrids, local_grids, level,
                      LevelCycleCount, NumberOfSubgrids, SubgridFluxesEstimate, MetaData, Exterior,
                      SiblingList, LevelArray[level], LevelArray, SiblingGridListStorage, &norm,
                      TopGridTimeStep, /*allow_halo_overlap=*/true) == FAIL) {
                return FAIL;
              }
            } else {
              std::vector<int> rem_ppm_grids;
              const bool solved_all_ppm = enzo::level::LevelPipeline::AdvanceLevelFlatPPM(
                  Grids, HydroGridOrder, NumberOfGrids, local_grids, level, LevelCycleCount,
                  NumberOfSubgrids, SubgridFluxesEstimate, MetaData, rem_ppm_grids);
              if (!solved_all_ppm) {
                const int n_rem =
                    rem_ppm_grids.empty() ? NumberOfGrids : static_cast<int>(rem_ppm_grids.size());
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
                    Grids[g1]->GridData->CopyBaryonFieldToOldBaryonField(level <
                                                                         MaximumRefinementLevel);

                    if (QuantumPressure == 1) {
                      if (Grids[g1]->GridData->SchrodingerSolver(LevelCycleCount[level]) == FAIL) {
                        return FAIL;
                      }
                    }

                    if (UseMagneticSupernovaFeedback && level == MaximumRefinementLevel) {
                      Grids[g1]->GridData->AddMagneticSupernovaeToList();
                    }

                    const double diag_h0 = diag_on ? ReturnWallTime() : 0.0;
                    AdvanceGridHydroStage(Grids[g1]->GridData, stage, LevelCycleCount[level],
                                          SubgridFluxesEstimate[g1], NumberOfSubgrids[g1], level,
                                          Exterior);
                    if (diag_on) {
                      diag_hydro_s[static_cast<std::size_t>(g1)] += ReturnWallTime() - diag_h0;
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
          enzo_omp::ScopedProfile prof_hydro(enzo_omp::PROF_EL_HYDRO, level);
          if (enzo::level::LevelPipeline::AdvanceLevelRK2Stage(
                  stage, Grids, HydroGridOrder, NumberOfGrids, local_grids, level, LevelCycleCount,
                  NumberOfSubgrids, SubgridFluxesEstimate, MetaData, Exterior, SiblingList,
                  LevelArray[level], LevelArray, SiblingGridListStorage, &norm, TopGridTimeStep,
                  /*allow_halo_overlap=*/true) == FAIL) {
            return FAIL;
          }
        }
      }  // end unified hydro/RK stages
      const double t_lb_hydro_sec =
          (LoadBalancing == 5 || diag_on) ? std::max(0.0, ReturnWallTime() - t_lb_hydro0) : 0.0;

      /* Precompute external radiation rates once on this level before the
         parallel cooling/star-formation loop to avoid concurrent updates to
         global RateData/CoolData tables. */
      if (RadiativeCooling && !GadgetEquilibriumCooling && RadiationFieldType != 0 &&
          NumberOfGrids > 0) {
        if (RadiationFieldCalculateRates(Grids[0]->GridData->ReturnTime() +
                                         0.5 * dtThisLevel[level]) == FAIL) {
          ENZO_FAIL("Error in RadiationFieldCalculateRates.");
        }
      }

#ifdef TRANSFER
      /* Standalone optically thin FUV photoelectric heating & LW H2 dissociation when Moray
         ray tracing is disabled (RadiativeTransfer == 0): collectively build DistributedSourceLET
         across all ranks and evaluate 1/r^2 FUVRate, PeHeatingRate, and kdissH2I before cooling. */
      {
        const auto &indiv_p = enzo::star::GlobalIndividualStarParams();
        if (!RadiativeTransfer && !RadiativeTransferFLD && NumberOfGrids > 0 &&
            (indiv_p.fuv_heating != 0 ||
             ((indiv_p.lw_radiation != 0 || indiv_p.ir_radiation != 0) && MultiSpecies > 1))) {
          const FLOAT ot_eval_time =
              Grids[0]->GridData->ReturnTime() + Real(0.5) * dtThisLevel[level];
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
                    ot_local_grids.data(), static_cast<int>(ot_local_grids.size()), ot_eval_time,
                    enzo::rt::DistributedSourceLET::instance().global_source_count()) == FAIL) {
              ENZO_FAIL("Error in grid::EvaluateOpticallyThinRadiationBatch.\n");
            }
          }
        }
      }
#endif

      /* Order grids by descending work (cells + weighted particles) so star-rich
         grids start first and dominant-grid levels switch to inner-loop threads. */
      std::vector<int> PhysicsGridOrder(NumberOfGrids);
      for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
        PhysicsGridOrder[grid1] = grid1;
      }
      if (local_grids > 0 && NumberOfGrids > 1) {
        std::sort(PhysicsGridOrder.begin(), PhysicsGridOrder.end(), [&](int a, int b) {
          const bool la = (Grids[a]->GridData->ReturnProcessorNumber() == MyProcessorNumber);
          const bool lb = (Grids[b]->GridData->ReturnProcessorNumber() == MyProcessorNumber);
          if (la != lb)
            return la;
          if (!la)
            return a < b;
          double wa = static_cast<double>(Grids[a]->GridData->GetActiveSize()) +
                      16.0 * static_cast<double>(Grids[a]->GridData->ReturnNumberOfParticles());
          double wb = static_cast<double>(Grids[b]->GridData->GetActiveSize()) +
                      16.0 * static_cast<double>(Grids[b]->GridData->ReturnNumberOfParticles());
          return wa > wb;
        });
      }
      const enzo::level::WorkPartition phys_part = enzo::level::WorkPartition::PartitionByWork(
          Grids, PhysicsGridOrder, local_grids, 16.0, 0.45, 8192.0, 16384.0, 0.15);

      /* Solve the cooling and species rate equations. */

      int loop_status = SUCCESS;
      double t_lb_phys_mesh_sec = 0.0;
      double t_lb_phys_part_sec = 0.0;
      double t_lb_phys_ap_sec = 0.0;
      {
        enzo_omp::ScopedProfile prof_phys(enzo_omp::PROF_EL_PHYS_OTHER, level);

        enzo::level::PhysicsBatchState phys_batch;
        loop_status = enzo::level::LevelPipeline::RunLevelPhysicsPreBatch(Grids, NumberOfGrids,
                                                                          level, phys_batch);
        t_lb_phys_part_sec += phys_batch.t_part_sec;
        t_lb_phys_mesh_sec += phys_batch.t_cool_batch_sec;
        const bool defer_comoving_to_level = ComovingCoordinates &&
                                             enzo::level::LevelPipeline::DeviceOffloadActive() &&
                                             EOSType == 0;
        const double t_phys_loop0 = (LoadBalancing == 5) ? ReturnWallTime() : 0.0;
        double lb_local_star_thread_sec = 0.0;

        auto run_phys_grid = [&](int g1) {
          if (loop_status == FAIL)
            return;

          const bool is_loc_pg =
              (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber);
          const double t_pg_all0 = is_loc_pg ? ReturnWallTime() : 0.0;
          const double t_mult_pg =
              (!enzo::target::gpu_active())
                  ? static_cast<double>(std::max<int>(1, enzo_omp::inner_threads()))
                  : 1.0;
          double host_cell_phys_sec = 0.0;

          if (!phys_batch.batched_rate_cool) {
            const double t_ms0 =
                ((LoadBalancing == 5 || diag_on) && is_loc_pg) ? ReturnWallTime() : 0.0;
            Grids[g1]->GridData->MultiSpeciesHandler();
            if ((LoadBalancing == 5 || diag_on) && is_loc_pg) {
              const double dt_ms = std::max(0.0, ReturnWallTime() - t_ms0);
              host_cell_phys_sec += dt_ms;
              if (diag_on) {
                diag_cool_s[static_cast<std::size_t>(g1)] += dt_ms;
              }
            }
          }

          /* Update particle positions (if present). */

          if (!phys_batch.batched_update_particles) {
            UpdateParticlePositions(Grids[g1]->GridData);
          }

          /* Include 'star' particle creation and feedback. */

          const double diag_st0 =
              ((diag_on || LoadBalancing == 5) && is_loc_pg) ? ReturnWallTime() : 0.0;
          if (phys_batch.skip_star_handler.empty() ||
              phys_batch.skip_star_handler[static_cast<std::size_t>(g1)] == 0) {
            Grids[g1]->GridData->StarParticleHandler(Grids[g1]->NextGridNextLevel, level,
                                                     dtLevelAbove, TopGridTimeStep);
          }

          Grids[g1]->GridData->ActiveParticleHandler(Grids[g1]->NextGridNextLevel, level,
                                                     dtLevelAbove, NumberOfNewActiveParticles[g1]);
          if ((diag_on || LoadBalancing == 5) && is_loc_pg) {
            const double dt_st = std::max(0.0, ReturnWallTime() - diag_st0);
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

          const double t_diff0 = (LoadBalancing == 5 && is_loc_pg) ? ReturnWallTime() : 0.0;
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
          if (LoadBalancing == 5 && is_loc_pg) {
            host_cell_phys_sec += std::max(0.0, ReturnWallTime() - t_diff0);
            Grids[g1]->GridData->AddLoadBalanceHostPhysSec(host_cell_phys_sec * t_mult_pg);
          }

          Grids[g1]->GridData->DeleteParticleAcceleration();

          /* Update current problem time of this subgrid. */

          Grids[g1]->GridData->SetTimeNextTimestep();

          /* If using comoving co-ordinates, do the expansion terms now (batched below on GPU). */

          if (ComovingCoordinates && !defer_comoving_to_level)
            Grids[g1]->GridData->ComovingExpansionTerms();

          if (is_loc_pg) {
            const double dt_pg = std::max(0.0, ReturnWallTime() - t_pg_all0);
            Grids[g1]->GridData->AddToCost(0, dt_pg * t_mult_pg);
            if (diag_on) {
              diag_phys_s[static_cast<std::size_t>(g1)] += dt_pg;
            }
          }

          if (UseMagneticSupernovaFeedback)
            Grids[g1]->GridData->MagneticSupernovaList.clear();
        };

        phys_part.Execute(run_phys_grid, true);
        if (LoadBalancing == 5) {
          const double t_phys_wall = std::max(0.0, ReturnWallTime() - t_phys_loop0);
          const double eff_t = (!enzo::target::gpu_active())
                                   ? static_cast<double>(std::max<int>(1, enzo_omp::max_threads()))
                                   : 1.0;
          const double t_star_local_wall = lb_local_star_thread_sec / eff_t;
          t_lb_phys_ap_sec += t_star_local_wall;
          t_lb_phys_mesh_sec += std::max(0.0, t_phys_wall - t_star_local_wall);
        }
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
        const double diag_sf0 = diag_on ? ReturnWallTime() : 0.0;
        StarParticleFinalize(Grids, MetaData, NumberOfGrids, LevelArray, level,
                             TotalStarParticleCountPrevious, OutputNow);
        if (diag_on) {
          enzo::lb5diag::add_comm_stat(enzo::lb5diag::COMM_EL_STARIF_LOCAL, level,
                                       ReturnWallTime() - diag_sf0);
        }
      }
      if (LoadBalancing == 5) {
        const double t_dep_part = enzo::lb::ConsumeSubcycleDepPartSec(level);
        [[maybe_unused]] const double t_star_barrier =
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

      /* For each grid, delete the GravitatingMassFieldParticles (overlapped with clean_red). */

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

      if (UsePoissonDivergenceCleaning != 0) {
#ifdef USE_MPI
        clean_red.wait();
#endif
        if (any_cleaned > 0) {
          SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                LevelArray[level]);
        }
      }

      if (diag_on && CheckpointRestart == FALSE) {
        const double diag_step_tot = std::max(0.0, ReturnWallTime() - diag_step_t0);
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
          row.cycle = MetaData->CycleNumber;
          row.level = level;
          row.grid_id = gid;
          row.owner_rank = MyProcessorNumber;
          row.numa_id = my_numa;
          row.parent_id = (pg != NULL) ? pg->GetGridID() : -1;
          row.parent_rank = (pg != NULL) ? pg->ReturnProcessorNumber() : -1;
          row.active_cells = static_cast<std::int64_t>(act_c);
          row.ghost_cells = static_cast<std::int64_t>(std::max(0, pad_c - act_c));
          row.num_particles = static_cast<std::int64_t>(std::max(0, g->ReturnNumberOfParticles()));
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

      TIMER_STOP(level_name);
      /* ----------------------------------------- */
      /* Evolve the next level down (recursively). */

      MetaData->FirstTimestepAfterRestart = FALSE;

    } else {  // CheckpointRestart
      // dtThisLevelSoFar set during restart
      // dtThisLevel set during restart
      // Set dtFixed on each grid to dtThisLevel
      for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
        Grids[grid1]->GridData->SetTimeStep(dtThisLevel[level]);
    }

    if (LevelArray[level + 1] != NULL) {
      /* While level+1 evolves, only level (its parent) needs OldBaryonField/OldAccel on GPU;
         losslessly spill coarser ancestor level-1's OldBaryonField/OldAccel to host RAM. */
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

    /* ------------------------------------------------------- */
    /* For each grid,
     * (a) project the subgrid's solution into this grid (step #18)
     * (b) correct for the difference between this grid's fluxes and the
     *     subgrid's fluxes. (step #19)
     */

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

    if (enzo::hydro::is_mhd_ct(HydroMethod)) {
      SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                            LevelArray[level]);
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

    int GridMemory, NumberOfCells, CellsTotal, Particles;
    Real AxialRatio, GridVolume;
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      Grids[grid1]->GridData->CollectGridInformation(GridMemory, GridVolume, NumberOfCells,
                                                     AxialRatio, CellsTotal, Particles);
      LevelZoneCycleCount[level] += NumberOfCells;
      TIMER_ADD_CELLS(level, NumberOfCells);
      if (MyProcessorNumber == Grids[grid1]->GridData->ReturnProcessorNumber())
        LevelZoneCycleCountPerProc[level] += NumberOfCells;
    }
    TIMER_SET_NGRIDS(level, NumberOfGrids);

    /* Rebuild the Grids on the next level down.
       Don't bother on the last cycle if a coarser ancestor will rebuild
       this level immediately after we return. */

    StepsSinceRebuildHierarchy[level]++;
    if ((dtThisLevelSoFar[level] < dtLevelAbove) ||
        (level > 0 && !AncestorWillRebuildHierarchy(level)))
      RebuildHierarchy(MetaData, LevelArray, level);

    cycle++;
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

  if ((NumberOfGrids > 1) || (StaticLevelZero == 1 && level != 0) || StaticLevelZero == 0) {
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      delete[] SiblingList[grid1].GridList;
    }
    delete[] SiblingList;
    SiblingGridListStorage[level] = NULL;
  }

  return SUCCESS;
}
