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
#include "CommunicationUtilities.h"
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
Eint ExtraOutput(Eint output_flag, LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
                 Eint level, ExternalBoundary *Exterior
#ifdef TRANSFER
                 ,
                 ImplicitProblemABC *ImplicitSolver
#endif
                 ,
                 const char *output_string);

Eint GenerateGridArray(LevelHierarchyEntry *LevelArray[], Eint level, HierarchyEntry **Grids[]);
Eint SetSubgridMarker(TopGridData &MetaData, LevelHierarchyEntry *LevelArray[], Eint level,
                      Eint UpdateReplicatedGridsOnly);
Eint UpdateParticlePositions(grid *Grid);
Eint CheckEnergyConservation(HierarchyEntry *Grids[], Eint grid, Eint NumberOfGrids, Eint level,
                             Real dt);
Eint ComputeDednerWaveSpeeds(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level,
                             FLOAT dt0);
Eint RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level);
Eint ReportMemoryUsage(const char *header = NULL);
Eint WriteStreamData(LevelHierarchyEntry *LevelArray[], Eint level, TopGridData *MetaData,
                     Eint *CycleCount, Eint open = FALSE);
Eint CallProblemSpecificRoutines(TopGridData *MetaData, HierarchyEntry *ThisGrid, Eint GridNum,
                                 Real *norm, Real TopGridTimeStep, Eint level,
                                 Eint LevelCycleCount[]);

#ifdef FAST_SIB
Eint PrepareDensityField(LevelHierarchyEntry *LevelArray[], Eint level, TopGridData *MetaData,
                         FLOAT When, SiblingGridList **SiblingGridListStorage);
#else   // !FAST_SIB
Eint PrepareDensityField(LevelHierarchyEntry *LevelArray[], Eint level, TopGridData *MetaData,
                         FLOAT When);
#endif  // end FAST_SIB

#ifdef FAST_SIB
Eint SetBoundaryConditions(HierarchyEntry *Grids[], Eint NumberOfGrids,
                           SiblingGridList SiblingList[], Eint level, TopGridData *MetaData,
                           ExternalBoundary *Exterior, LevelHierarchyEntry *Level);
#else
Eint SetBoundaryConditions(HierarchyEntry *Grids[], Eint NumberOfGrids, Eint level,
                           TopGridData *MetaData, ExternalBoundary *Exterior,
                           LevelHierarchyEntry *Level);
#endif

#ifdef SAB
#ifdef FAST_SIB
Eint SetAccelerationBoundary(HierarchyEntry *Grids[], Eint NumberOfGrids,
                             SiblingGridList SiblingList[], Eint level, TopGridData *MetaData,
                             ExternalBoundary *Exterior, LevelHierarchyEntry *Level,
                             Eint CycleNumber);
#else
Eint SetAccelerationBoundary(HierarchyEntry *Grids[], Eint NumberOfGrids, Eint level,
                             TopGridData *MetaData, ExternalBoundary *Exterior,
                             LevelHierarchyEntry *Level, Eint CycleNumber);
#endif
#endif

namespace {
#ifdef FAST_SIB
inline Eint InvokeSetBoundaryConditions(HierarchyEntry *Grids[], Eint NumberOfGrids,
                                        SiblingGridList SiblingList[], Eint level,
                                        TopGridData *MetaData, ExternalBoundary *Exterior,
                                        LevelHierarchyEntry *Level) {
  return SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior, Level);
}

inline Eint InvokePrepareDensityField(LevelHierarchyEntry *LevelArray[], Eint level,
                                      TopGridData *MetaData, FLOAT When,
                                      SiblingGridList **SiblingGridListStorage) {
  return PrepareDensityField(LevelArray, level, MetaData, When, SiblingGridListStorage);
}
#else
inline Eint InvokeSetBoundaryConditions(HierarchyEntry *Grids[], Eint NumberOfGrids,
                                        SiblingGridList *, Eint level, TopGridData *MetaData,
                                        ExternalBoundary *Exterior, LevelHierarchyEntry *Level) {
  return SetBoundaryConditions(Grids, NumberOfGrids, level, MetaData, Exterior, Level);
}

inline Eint InvokePrepareDensityField(LevelHierarchyEntry *LevelArray[], Eint level,
                                      TopGridData *MetaData, FLOAT When, SiblingGridList **) {
  return PrepareDensityField(LevelArray, level, MetaData, When);
}
#endif

#ifdef SAB
#ifdef FAST_SIB
inline Eint InvokeSetAccelerationBoundary(HierarchyEntry *Grids[], Eint NumberOfGrids,
                                          SiblingGridList SiblingList[], Eint level,
                                          TopGridData *MetaData, ExternalBoundary *Exterior,
                                          LevelHierarchyEntry *Level, Eint CycleNumber) {
  return SetAccelerationBoundary(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                 Level, CycleNumber);
}
#else
inline Eint InvokeSetAccelerationBoundary(HierarchyEntry *Grids[], Eint NumberOfGrids,
                                          SiblingGridList *, Eint level, TopGridData *MetaData,
                                          ExternalBoundary *Exterior, LevelHierarchyEntry *Level,
                                          Eint CycleNumber) {
  return SetAccelerationBoundary(Grids, NumberOfGrids, level, MetaData, Exterior, Level,
                                 CycleNumber);
}
#endif
#endif

inline bool IsRungeKuttaHydro(Eint method) noexcept {
  return method == HD_RK || method == MHD_RK;
}

inline void ComputeGridAccelerations(grid *this_grid, Eint level, bool copy_potential_to_baryon) {
  if (SelfGravity && level <= MaximumGravityRefinementLevel) {
    if (level > 0) {
      this_grid->SolveForPotential(level);
    }
    this_grid->ComputeAccelerations(level);
    if (copy_potential_to_baryon) {
      this_grid->CopyPotentialToBaryonField();
    }
  }
  this_grid->ComputeAccelerationFieldExternal();
#ifdef TRANSFER
  this_grid->AddRadiationPressureAcceleration();
#endif /* TRANSFER */
}

inline void AdvanceGridHydroStage(grid *this_grid, Eint stage, Eint cycle_number,
                                  fluxes *subgrid_fluxes[], Eint num_subgrids, Eint level,
                                  ExternalBoundary *Exterior) {
  if (!UseHydro) {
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

#ifdef SAB
#ifdef FAST_SIB
Eint SetAccelerationBoundary(HierarchyEntry *Grids[], Eint NumberOfGrids,
                             SiblingGridList SiblingList[], Eint level, TopGridData *MetaData,
                             ExternalBoundary *Exterior, LevelHierarchyEntry *Level,
                             Eint CycleNumber);
#else
Eint SetAccelerationBoundary(HierarchyEntry *Grids[], Eint NumberOfGrids, Eint level,
                             TopGridData *MetaData, ExternalBoundary *Exterior,
                             LevelHierarchyEntry *Level, Eint CycleNumber);
#endif
#endif

Eint UpdateFromFinerGrids(Eint level, HierarchyEntry *Grids[], Eint NumberOfGrids,
                          Eint NumberOfSubgrids[], fluxes **SubgridFluxesEstimate[],
                          LevelHierarchyEntry *SUBlingList[], TopGridData *MetaData);

Eint CreateFluxes(HierarchyEntry *Grids[], fluxes **SubgridFluxesEstimate[], Eint NumberOfGrids,
                  Eint NumberOfSubgrids[]);
Eint FinalizeFluxes(HierarchyEntry *Grids[], fluxes **SubgridFluxesEstimate[], Eint NumberOfGrids,
                    Eint NumberOfSubgrids[]);
Eint RadiationFieldUpdate(LevelHierarchyEntry *LevelArray[], Eint level, TopGridData *MetaData);
Eint RadiationFieldCalculateRates(FLOAT Time);

Eint OutputFromEvolveLevel(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, Eint level,
                           ExternalBoundary *Exterior, Eint OutputNow
#ifdef TRANSFER
                           ,
                           ImplicitProblemABC *ImplicitSolver
#endif
);

Eint ComputeRandomForcingNormalization(LevelHierarchyEntry *LevelArray[], Eint level,
                                       TopGridData *MetaData, Real *norm, Real *pTopGridTimeStep);

Eint ComputeStochasticForcing(TopGridData *MetaData, HierarchyEntry *Grids[], Eint NumberOfGrids);

Eint ClusterSMBHSumGasMass(HierarchyEntry *Grids[], Eint NumberOfGrids, Eint level);
Eint CreateSiblingList(HierarchyEntry **Grids, Eint NumberOfGrids, SiblingGridList *SiblingList,
                       Eint StaticLevelZero, TopGridData *MetaData, Eint level);

#ifdef FAST_SIB
Eint CreateSUBlingList(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level,
                       SiblingGridList SiblingList[], LevelHierarchyEntry ***SUBlingList);
#else
Eint CreateSUBlingList(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level,
                       LevelHierarchyEntry ***SUBlingList);
#endif /* FAST_SIB */
Eint DeleteSUBlingList(Eint NumberOfGrids, LevelHierarchyEntry **SUBlingList);

Eint ActiveParticleInitialize(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                              LevelHierarchyEntry *LevelArray[], Eint ThisLevel);
Eint ActiveParticleFinalize(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                            LevelHierarchyEntry *LevelArray[], Eint level,
                            Eint NumberOfNewActiveParticles[]);
Eint StarParticleInitialize(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                            LevelHierarchyEntry *LevelArray[], Eint ThisLevel, Star *&AllStars,
                            Eint TotalStarParticleCountPrevious[]);
Eint StarParticleFinalize(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                          LevelHierarchyEntry *LevelArray[], Eint level, Star *&AllStars,
                          Eint TotalStarParticleCountPrevious[], Eint &OutputNow);
Eint AdjustRefineRegion(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, Eint EL_level);
Eint AdjustMustRefineParticlesRefineToLevel(TopGridData *MetaData, Eint EL_level);

#ifdef TRANSFER
Eint EvolvePhotons(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Star *&AllStars,
                   FLOAT GridTime, Eint level, Eint LoopTime = TRUE);
Eint RadiativeTransferPrepare(LevelHierarchyEntry *LevelArray[], Eint level, TopGridData *MetaData,
                              Star *&AllStars, Real dtLevelAbove);
Eint RadiativeTransferCallFLD(LevelHierarchyEntry *LevelArray[], Eint level, TopGridData *MetaData,
                              Star *AllStars, ImplicitProblemABC *ImplicitSolver);
#endif

Eint ComputeDomainBoundaryMassFlux(HierarchyEntry *Grids[], Eint level, Eint NumberOfGrids,
                                   TopGridData *MetaData);

Eint SetLevelTimeStep(HierarchyEntry *Grids[], Eint NumberOfGrids, Eint level,
                      Real *dtThisLevelSoFar, Real *dtThisLevel, Real dtLevelAbove);

void my_exit(Eint status);

Eint CallPython(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, Eint level,
                Eint from_topgrid);
//int CallEmptyInteractivePython(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
//               int level, int from_topgrid);
Eint CallInSitulibyt(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, Eint level,
                     Eint from_topgrid);
Eint MovieCycleCount[MAX_DEPTH_OF_HIERARCHY];
double LevelWallTime[MAX_DEPTH_OF_HIERARCHY];
double LevelZoneCycleCount[MAX_DEPTH_OF_HIERARCHY];
double LevelZoneCycleCountPerProc[MAX_DEPTH_OF_HIERARCHY];

static Real norm = 0.0;             //AK
static Real TopGridTimeStep = 0.0;  //AK
#ifdef STATIC_SIBLING_LIST
static Eint StaticLevelZero = 1;
#else
static Eint StaticLevelZero = 0;
#endif

extern Eint RK2SecondStepBaryonDeposit;

/* Evict inactive OldBaryonField / OldAccel device slabs for a level to free GPU VRAM
   while keeping host mirrors lossless (or discarding when the level's subcycle loop ends). */
static void EvictInactiveLevelOldFields(LevelHierarchyEntry *LevelArray[], Eint target_level,
                                        bool discard_device, std::size_t min_level_bytes) {
  if (target_level < 0 || target_level >= MAX_DEPTH_OF_HIERARCHY ||
      LevelArray[target_level] == NULL || !enzo::target::gpu_active() ||
      enzo::target::unified_memory_compiled()) {
    return;
  }
  static const int evict_mode = []() noexcept -> int {
    const char *env = std::getenv("ENZO_EVICT_INACTIVE_OLD_FIELDS");
    if (env == nullptr || env[0] == '\0') {
      return 1;  // auto (evict when level's OldBaryon/OldAccel VRAM >= min_level_bytes)
    }
    if (env[0] == '0') {
      return 0;  // disabled
    }
    if (env[0] == '2') {
      return 2;  // forced regardless of level size
    }
    return 1;
  }();
  if (evict_mode == 0) {
    return;
  }
  std::size_t resident_bytes = 0;
  for (LevelHierarchyEntry *t = LevelArray[target_level]; t != NULL; t = t->NextGridThisLevel) {
    grid *g = t->GridData;
    if (g != NULL && g->ReturnProcessorNumber() == MyProcessorNumber) {
      const auto &ds = g->GetDeviceState();
      resident_bytes += ds.device_bytes(enzo::target::FieldGroupIndex::kOldBaryons);
#ifdef SAB
      resident_bytes += ds.device_bytes(enzo::target::FieldGroupIndex::kOldAccel);
#endif
    }
  }
  if (resident_bytes == 0 || (evict_mode == 1 && resident_bytes < min_level_bytes)) {
    return;
  }
  const std::uint32_t mask = enzo::target::kOldBaryons
#ifdef SAB
                             | enzo::target::kOldAccel
#endif
      ;
  std::size_t freed_bytes = 0;
  for (LevelHierarchyEntry *t = LevelArray[target_level]; t != NULL; t = t->NextGridThisLevel) {
    grid *g = t->GridData;
    if (g != NULL && g->ReturnProcessorNumber() == MyProcessorNumber) {
      freed_bytes += g->EvictFromDevice(mask, discard_device);
    }
  }
  if (freed_bytes > 0) {
    enzo::device_pool::trim_free_caches();
  }
}

/* Returns true if some coarser ancestor a < level will trigger RebuildHierarchy(a)
   immediately after EvolveLevel(level) returns (rebuilding level and all finer levels). */
static bool AncestorWillRebuildHierarchy(Eint level) {
  for (Eint a = level - 1; a >= 0; a--) {
    const Eint skip = (RebuildHierarchyCycleSkip[a] > 1) ? RebuildHierarchyCycleSkip[a] : 1;
    if (StepsSinceRebuildHierarchy[a] + 1 >= skip) {
      return true;
    }
    if (a > 0 && dtThisLevelSoFar[a] < dtThisLevel[a - 1]) {
      return false;
    }
  }
  return false;
}

Eint EvolveLevel(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level,
                 Real dtLevelAbove, ExternalBoundary *Exterior
#ifdef TRANSFER
                 ,
                 ImplicitProblemABC *ImplicitSolver
#endif
                 ,
                 FLOAT dt0, SiblingGridList *SiblingGridListStorage[]) {
  /* Declarations */

  Eint dbx = 0;

  FLOAT When;
  //float dtThisLevelSoFar = 0.0, dtThisLevel, dtGrid, dtActual, dtLimit;
  //float dtThisLevelSoFar = 0.0, dtThisLevel;
  Eint cycle = 0, grid1;
  Eint OutputNow = FALSE;

  char level_name[MAX_LINE_LENGTH];
  enzo::format_to_buf(level_name, "Level_{:02d}", level);

  // Update lcaperf "level" attribute
#ifdef USE_LCAPERF
  lcaperf.attribute("level", &lcaperf_level, LCAPERF_INT);
#endif

  /* Create an array (Grids) of all the grids. */

  HierarchyEntry **Grids;
  Eint NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);
  Eint *NumberOfNewActiveParticles = new Eint[NumberOfGrids]();
  Eint *NumberOfSubgrids = new Eint[NumberOfGrids];
  fluxes ***SubgridFluxesEstimate = new fluxes **[NumberOfGrids];
  Eint *TotalStarParticleCountPrevious = new Eint[NumberOfGrids];
  RunEventHooks("EvolveLevelTop", Grids, *MetaData);

  [[maybe_unused]] bool thread_grid_loop = false;
  Eint local_grids = 0;
  double hydro_max_work = 0.0;
  double hydro_total_work = 0.0;
  std::vector<Eint> HydroGridOrder(NumberOfGrids);
  for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
    HydroGridOrder[grid1] = grid1;
    if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      local_grids++;
      double w = static_cast<double>(Grids[grid1]->GridData->GetActiveSize());
      hydro_total_work += w;
      if (w > hydro_max_work)
        hydro_max_work = w;
    }
  }
  if (local_grids > 0 && NumberOfGrids > 1) {
    std::sort(HydroGridOrder.begin(), HydroGridOrder.end(), [&](Eint a, Eint b) {
      const bool la = (Grids[a]->GridData->ReturnProcessorNumber() == MyProcessorNumber);
      const bool lb = (Grids[b]->GridData->ReturnProcessorNumber() == MyProcessorNumber);
      if (la != lb)
        return la;
      if (!la)
        return a < b;
      return Grids[a]->GridData->GetActiveSize() > Grids[b]->GridData->GetActiveSize();
    });
  }
  Eint hydro_outer_threads = 1;
  Eint hydro_inner_threads = 1;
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
    if (InvokeSetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                    LevelArray[level]) == FAIL) {
#ifdef FAST_SIB
      ENZO_FAIL("Error in SetBoundaryConditions (FastSib)");
#else
      ENZO_FAIL("Error in SetBoundaryConditions (SlowSib)");
#endif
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
      exc_guard.run([&]() -> Eint {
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
        for (Eint i = level; i < MAX_DEPTH_OF_HIERARCHY; i++) {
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

      Star *AllStars = NULL;
      {
        enzo_omp::ScopedProfile prof_starif(enzo_omp::PROF_EL_STARIF, level);
        StarParticleInitialize(Grids, MetaData, NumberOfGrids, LevelArray, level, AllStars,
                               TotalStarParticleCountPrevious);
      }

      /* Calculate ClusterSMBHColdGasMass */

      ClusterSMBHSumGasMass(Grids, NumberOfGrids, level);

#ifdef TRANSFER
      /* Initialize the radiative transfer */

      TIMER_STOP(level_name);
      {
        enzo_omp::ScopedProfile prof_el_oth(enzo_omp::PROF_EL_OTHER, level);
        RadiativeTransferPrepare(LevelArray, level, MetaData, AllStars, dtLevelAbove);
        RadiativeTransferCallFLD(LevelArray, level, MetaData, AllStars, ImplicitSolver);
      }

      /* Solve the radiative transfer */

      FLOAT GridTime = Grids[0]->GridData->ReturnTime() + dtThisLevel[level];
      EvolvePhotons(MetaData, LevelArray, AllStars, GridTime, level);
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

      When = 0.5;
      InvokePrepareDensityField(LevelArray, level, MetaData, When, SiblingGridListStorage);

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
      /* Unified Euler (1-stage) and Runge-Kutta (2-stage) hydro evolution. */

      const Eint num_hydro_stages = IsRungeKuttaHydro(HydroMethod) ? 2 : 1;
      for (Eint stage = 0; stage < num_hydro_stages; ++stage) {
        if (stage == 0) {
          enzo::level::LevelPipeline::ComputeLevelGravity(Grids, HydroGridOrder, NumberOfGrids,
                                                          local_grids, level, MetaData, &norm,
                                                          TopGridTimeStep, LevelCycleCount);

#ifdef SAB
          {
            enzo_omp::ScopedProfile prof_sab(enzo_omp::PROF_EL_SAB, level);
            InvokeSetAccelerationBoundary(Grids, NumberOfGrids, SiblingList, level, MetaData,
                                          Exterior, LevelArray[level], LevelCycleCount[level]);
          }
#endif  // SAB

          {
            enzo_omp::ScopedProfile prof_hydro(enzo_omp::PROF_EL_HYDRO, level);
            std::vector<Eint> rem_ppm_grids;
            const bool solved_all_ppm = enzo::level::LevelPipeline::AdvanceLevelFlatPPM(
                Grids, HydroGridOrder, NumberOfGrids, local_grids, level, LevelCycleCount,
                NumberOfSubgrids, SubgridFluxesEstimate, MetaData, rem_ppm_grids);
            if (!solved_all_ppm) {
              const Eint n_rem =
                  rem_ppm_grids.empty() ? NumberOfGrids : static_cast<Eint>(rem_ppm_grids.size());
              enzo_omp::ScopedNestedGuard hydro_omp_guard(hydro_outer_threads, hydro_inner_threads);
              enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
              const bool use_gpu_ppm = enzo::level::LevelPipeline::DeviceOffloadActive();
#pragma omp parallel for if (hydro_outer_threads > 1 && n_rem > 1 && !use_gpu_ppm) \
    schedule(dynamic, 1)
#endif
              for (Eint idx = 0; idx < n_rem; idx++) {
                exc_guard.run([&]() -> Eint {
                  Eint g1 = rem_ppm_grids.empty() ? HydroGridOrder[idx] : rem_ppm_grids[idx];
                  START_LOAD_TIMER;
                  Grids[g1]->GridData->CopyBaryonFieldToOldBaryonField();

                  if (QuantumPressure == 1) {
                    if (Grids[g1]->GridData->SchrodingerSolver(LevelCycleCount[level]) == FAIL) {
                      return FAIL;
                    }
                  }

                  if (UseMagneticSupernovaFeedback && level == MaximumRefinementLevel) {
                    Grids[g1]->GridData->AddMagneticSupernovaeToList();
                  }

                  AdvanceGridHydroStage(Grids[g1]->GridData, stage, LevelCycleCount[level],
                                        SubgridFluxesEstimate[g1], NumberOfSubgrids[g1], level,
                                        Exterior);

                  END_LOAD_TIMER(Grids[g1]->GridData, 0);
                  return SUCCESS;
                });
              }
              if (exc_guard.check_or_rethrow() == FAIL) {
                return FAIL;
              }
            }
          }
        } else {
          InvokeSetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                      LevelArray[level]);

          RK2SecondStepBaryonDeposit = 1;
          if (RK2SecondStepBaryonDeposit && SelfGravity && UseHydro) {
            When = 0.5;
            InvokePrepareDensityField(LevelArray, level, MetaData, When, SiblingGridListStorage);

            for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
              ComputeGridAccelerations(Grids[grid1]->GridData, level, false);
            }
#ifdef SAB
            InvokeSetAccelerationBoundary(Grids, NumberOfGrids, SiblingList, level, MetaData,
                                          Exterior, LevelArray[level], LevelCycleCount[level]);
#endif  // SAB
          }

          for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
            AdvanceGridHydroStage(Grids[grid1]->GridData, stage, LevelCycleCount[level],
                                  SubgridFluxesEstimate[grid1], NumberOfSubgrids[grid1], level,
                                  Exterior);
          }
        }
      }  // end unified hydro/RK stages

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

      /* Order grids by descending work (cells + weighted particles) so star-rich
         grids start first and dominant-grid levels switch to inner-loop threads. */
      std::vector<Eint> PhysicsGridOrder(NumberOfGrids);
      for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
        PhysicsGridOrder[grid1] = grid1;
      }
      if (local_grids > 0 && NumberOfGrids > 1) {
        std::sort(PhysicsGridOrder.begin(), PhysicsGridOrder.end(), [&](Eint a, Eint b) {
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

      Eint loop_status = SUCCESS;
      {
        enzo_omp::ScopedProfile prof_phys(enzo_omp::PROF_EL_PHYS_OTHER, level);

        enzo::level::PhysicsBatchState phys_batch;
        loop_status =
            enzo::level::LevelPipeline::RunLevelPhysicsPreBatch(Grids, NumberOfGrids, phys_batch);
        const bool defer_comoving_to_level = ComovingCoordinates &&
                                             enzo::level::LevelPipeline::DeviceOffloadActive() &&
                                             EOSType == 0;

        auto run_phys_grid = [&](Eint g1) {
          if (loop_status == FAIL)
            return;

          START_LOAD_TIMER;

          if (!phys_batch.batched_rate_cool) {
            Grids[g1]->GridData->MultiSpeciesHandler();
          }

          /* Update particle positions (if present). */

          if (!phys_batch.batched_update_particles) {
            UpdateParticlePositions(Grids[g1]->GridData);
          }

          /* Include 'star' particle creation and feedback. */

          if (phys_batch.skip_star_handler.empty() ||
              phys_batch.skip_star_handler[static_cast<std::size_t>(g1)] == 0) {
            Grids[g1]->GridData->StarParticleHandler(Grids[g1]->NextGridNextLevel, level,
                                                     dtLevelAbove, TopGridTimeStep);
          }

          Grids[g1]->GridData->ActiveParticleHandler(Grids[g1]->NextGridNextLevel, level,
                                                     dtLevelAbove, NumberOfNewActiveParticles[g1]);

          /* Include shock-finding */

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

          /* Gravity: clean up AccelerationField. */

#ifndef SAB
          if ((level != MaximumGravityRefinementLevel ||
               MaximumGravityRefinementLevel == MaximumRefinementLevel) &&
              !PressureFree)
            Grids[g1]->GridData->DeleteAccelerationField();
#endif  //!SAB

          Grids[g1]->GridData->DeleteParticleAcceleration();

          if (UseFloor)
            Grids[g1]->GridData->SetFloor();

          /* Update current problem time of this subgrid. */

          Grids[g1]->GridData->SetTimeNextTimestep();

          /* If using comoving co-ordinates, do the expansion terms now (batched below on GPU). */

          if (ComovingCoordinates && !defer_comoving_to_level)
            Grids[g1]->GridData->ComovingExpansionTerms();

          END_LOAD_TIMER(Grids[g1]->GridData, 0);

          if (UseMagneticSupernovaFeedback)
            Grids[g1]->GridData->MagneticSupernovaList.clear();
        };

        phys_part.Execute(run_phys_grid, true);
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
        StarParticleFinalize(Grids, MetaData, NumberOfGrids, LevelArray, level, AllStars,
                             TotalStarParticleCountPrevious, OutputNow);
      }

      /* For each grid: a) interpolate boundaries from the parent grid.
                      b) copy any overlapping zones from siblings. */

      EXTRA_OUTPUT_MACRO(2, "After SolveHydroEquations grid loop")

      InvokeSetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                  LevelArray[level]);

      if (UsePoissonDivergenceCleaning != 0) {
        bool local_cleaned = false;
        for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
          bool grid_cleaned = false;
          Grids[grid1]->GridData->PoissonSolver(level, &grid_cleaned);
          local_cleaned = local_cleaned || grid_cleaned;
        }
        Eint any_cleaned = local_cleaned ? 1 : 0;
        CommunicationAllSumValues(&any_cleaned, 1);
        EXTRA_OUTPUT_MACRO(25, "After SBC")
        if (any_cleaned > 0) {
          InvokeSetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                      LevelArray[level]);
        }
      } else {
        EXTRA_OUTPUT_MACRO(25, "After SBC")
      }
      EXTRA_OUTPUT_MACRO(27, "After SBC")

      /* If cosmology, then compute grav. potential for output if needed. */

      /* For each grid, delete the GravitatingMassFieldParticles. */

      enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (thread_grid_loop) schedule(static)
#endif
      for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
        exc_guard.run([&]() -> Eint {
          Grids[grid1]->GridData->DeleteGravitatingMassFieldParticles();
          return SUCCESS;
        });
      }
      if (exc_guard.check_or_rethrow() == FAIL) {
        return FAIL;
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
#ifdef FAST_SIB
      CreateSUBlingList(MetaData, LevelArray, level, SiblingList, &SUBlingList);
#else
      CreateSUBlingList(MetaData, LevelArray, level, &SUBlingList);
#endif /* FAST_SIB */
    }

    EXTRA_OUTPUT_MACRO(3, "Before UFG")

    UpdateFromFinerGrids(level, Grids, NumberOfGrids, NumberOfSubgrids, SubgridFluxesEstimate,
                         SUBlingList, MetaData);

    {
      enzo_omp::ScopedProfile prof_sib(enzo_omp::PROF_EL_SIB, level);
      DeleteSUBlingList(NumberOfGrids, SUBlingList);
    }

    EXTRA_OUTPUT_MACRO(4, "After UFG")

    if (UseMHDCT == TRUE && MHD_ProjectE == TRUE) {
      for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
        Grids[grid1]->GridData->MHD_UpdateMagneticField(level, LevelArray[level + 1], FALSE);
      }
    }  //MHD True

    EXTRA_OUTPUT_MACRO(5, "After UMF")

    /* ------------------------------------------------------- */
    /* Add the saved fluxes (in the last subsubgrid entry) to the exterior
     fluxes for this subgrid .
     (Note: this must be done after CorrectForRefinedFluxes). */

    if (UseMHDCT) {
      InvokeSetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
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

    // #ifdef FAST_SIB
    //       PrepareDensityField(LevelArray, SiblingList, level, MetaData, When);
    // #else   // !FAST_SIB
    //       PrepareDensityField(LevelArray, level, MetaData, When);
    // #endif  // end FAST_SIB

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

    Eint GridMemory, NumberOfCells, CellsTotal, Particles;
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
      // Need this check to match that from CreateSiblingList.C and
      // Grid_FastSiblingLocatorFindSiblings.C
      if (NumberOfGrids == 1)
        delete SiblingList[grid1].GridList;
      else
        delete[] SiblingList[grid1].GridList;
    }
    delete[] SiblingList;
    SiblingGridListStorage[level] = NULL;
  }

  return SUCCESS;
}
