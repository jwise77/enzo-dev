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
#include "EnzoDevicePool.h"
#include "EnzoGpuBatch.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ppm/PpmKernels.h"
#include "FastSiblingLocator.h"
#include "Hierarchy.h"

Eint EnzoSolveRateAndCoolEquationsBatch(grid **Grids, Eint NumberOfGrids,
                                        Eint RTCoupledSolverIntermediateStep);
bool EnzoBatchPreFilterPop3Cluster(HierarchyEntry *Grids[], Eint NumberOfGrids,
                                   std::vector<std::uint8_t> &skip_star_out);
bool EnzoComputeLevelGravityAccelBatch(grid **Grids, Eint NumberOfGrids, Eint level);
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
#ifdef _OPENMP
#pragma omp parallel for if (thread_grid_loop) schedule(dynamic)
#endif
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      if (Grids[grid1]->GridData->FillFluxesFromStorage(&NumberOfSubgrids[grid1],
                                                        &SubgridFluxesEstimate[grid1]) != -1) {
        /*fprintf(stderr, "Level: %" ISYM" Grid: %" ISYM" NS: %" ISYM"\n",
            level, grid1, NumberOfSubgrids[grid1]);*/
      }
    }
  } else {
    [[maybe_unused]] const bool use_gpu_clear = enzo::target::gpu_active();
    enzo::device_pool::ScopedBatchZero batch_zero_fluxes;
#ifdef _OPENMP
#pragma omp parallel for if (thread_grid_loop && !use_gpu_clear) schedule(dynamic)
#endif
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      Grids[grid1]->GridData->ClearBoundaryFluxes();
      if (level > 0)
        Grids[grid1]->GridData->ClearAvgElectricField();
    }
    batch_zero_fluxes.flush();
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
          {
            enzo_omp::ScopedProfile prof_grav(enzo_omp::PROF_EL_GRAV, level);
            const Eint grav_max_t = static_cast<Eint>(enzo_omp::max_threads());
            double grav_tot_w = 0.0;
            for (Eint idx = 0; idx < NumberOfGrids; idx++) {
              Eint g1 = HydroGridOrder[idx];
              if (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
                grav_tot_w +=
                    static_cast<double>(Grids[g1]->GridData->GetActiveSize()) +
                    8.0 * static_cast<double>(Grids[g1]->GridData->ReturnNumberOfParticles());
              }
            }
            std::vector<Eint> HeavyGravGrids;
            std::vector<Eint> LightGravGrids;
            HeavyGravGrids.reserve(local_grids);
            LightGravGrids.reserve(NumberOfGrids);
            const double grav_heavy_thresh = (grav_max_t > 1) ? (grav_tot_w * 0.45) : 1.0e30;
            for (Eint idx = 0; idx < NumberOfGrids; idx++) {
              Eint g1 = HydroGridOrder[idx];
              if (Grids[g1]->GridData->ReturnProcessorNumber() != MyProcessorNumber) {
                LightGravGrids.push_back(g1);
                continue;
              }
              double w = static_cast<double>(Grids[g1]->GridData->GetActiveSize()) +
                         8.0 * static_cast<double>(Grids[g1]->GridData->ReturnNumberOfParticles());
              if (grav_max_t > 1 && (local_grids == 1 || (w >= 8192.0 && w > grav_heavy_thresh))) {
                HeavyGravGrids.push_back(g1);
              } else {
                LightGravGrids.push_back(g1);
              }
            }
            [[maybe_unused]] const bool use_gpu_grav = enzo::target::gpu_active();
            const bool use_grav_pot_batch =
                ((use_gpu_grav && local_grids >= 1) ||
                 (grav_max_t > 1 && local_grids >= 2 && local_grids < grav_max_t)) &&
                SelfGravity && level > 0 && level <= MaximumGravityRefinementLevel &&
                MetaData->TopGridRank == 3;
            bool batched_grav_accel = false;
            if (use_grav_pot_batch) {
              std::vector<grid *> gbatch;
              gbatch.reserve(local_grids);
              for (Eint idx = 0; idx < NumberOfGrids; idx++) {
                Eint g1 = HydroGridOrder[idx];
                if (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
                  CallProblemSpecificRoutines(MetaData, Grids[g1], g1, &norm, TopGridTimeStep,
                                              level, LevelCycleCount);
                  gbatch.push_back(Grids[g1]->GridData);
                }
              }
              grid::SolveForPotentialBatch(gbatch.data(), static_cast<Eint>(gbatch.size()), level);
              if (use_gpu_grav && !gbatch.empty()) {
                batched_grav_accel = EnzoComputeLevelGravityAccelBatch(
                    gbatch.data(), static_cast<Eint>(gbatch.size()), level);
              }
            }
            auto run_grav_grid = [&](Eint g1) {
              START_LOAD_TIMER;

              const bool is_loc_g =
                  (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber);
              if (!use_grav_pot_batch || !is_loc_g) {
                CallProblemSpecificRoutines(MetaData, Grids[g1], g1, &norm, TopGridTimeStep, level,
                                            LevelCycleCount);
              }
              /* Gravity: compute acceleration field for grid and particles. */
              if (SelfGravity) {
                if (level <= MaximumGravityRefinementLevel) {
                  if (level > 0 && (!use_grav_pot_batch || !is_loc_g))
                    Grids[g1]->GridData->SolveForPotential(level);
                  if (!batched_grav_accel || !is_loc_g) {
                    Grids[g1]->GridData->ComputeAccelerations(level);
                  }
                  Grids[g1]->GridData->CopyPotentialToBaryonField();
                }
              }  // end: if (SelfGravity)

              Grids[g1]->GridData->ComputeAccelerationFieldExternal();

#ifdef TRANSFER
              if (!batched_grav_accel || !is_loc_g) {
                Grids[g1]->GridData->AddRadiationPressureAcceleration();
              }
#endif /* TRANSFER */

#ifdef SAB
              END_LOAD_TIMER(Grids[g1]->GridData, 0);
#endif
            };

            if (!HeavyGravGrids.empty()) {
              enzo_omp::ScopedNestedGuard heavy_grav_guard(1, grav_max_t);
              for (Eint g1 : HeavyGravGrids)
                run_grav_grid(g1);
            }
            if (!LightGravGrids.empty()) {
              const Eint nlg = static_cast<Eint>(LightGravGrids.size());
              const Eint lg_outer = (nlg < grav_max_t) ? nlg : grav_max_t;
              enzo_omp::ScopedNestedGuard light_grav_guard(lg_outer, 1);
#ifdef _OPENMP
#pragma omp parallel for if (lg_outer > 1 && !use_gpu_grav) schedule(dynamic, 1)
#endif
              for (Eint idx = 0; idx < nlg; idx++)
                run_grav_grid(LightGravGrids[idx]);
            }
          }

#ifdef SAB
          {
            enzo_omp::ScopedProfile prof_sab(enzo_omp::PROF_EL_SAB, level);
            InvokeSetAccelerationBoundary(Grids, NumberOfGrids, SiblingList, level, MetaData,
                                          Exterior, LevelArray[level], LevelCycleCount[level]);
          }
#endif  // SAB

          {
            enzo_omp::ScopedProfile prof_hydro(enzo_omp::PROF_EL_HYDRO, level);
            const int max_t = enzo_omp::max_threads();
            const bool use_gpu_ppm = enzo::target::gpu_active();
            const bool use_ss_ppm = !enzo::ppm::ForceLegacyFortranPPM();
            const bool ppm_flat_eligible =
                ((use_gpu_ppm || max_t > 1) && local_grids >= 1 && UseHydro &&
                 HydroMethod == PPM_DirectEuler && !UseMHDCT && !UseCUDA &&
                 ReconstructionMethod == PPM && QuantumPressure == 0 &&
                 !UseMagneticSupernovaFeedback && TestProblemData.GloverChemistryModel == 0 &&
                 OutputOnDensity == 0 && StopFirstTimeAtDensity <= 0.0 &&
                 StopFirstTimeAtMetalEnrichedDensity <= 0.0 && MetaData->TopGridRank == 3);
            const bool use_flat_ppm =
                (ppm_flat_eligible && (use_gpu_ppm || local_grids < 4 * max_t));
            std::vector<Eint> heavy_ppm_grids;
            std::vector<Eint> light_ppm_grids;
            if (ppm_flat_eligible && !use_flat_ppm) {
              double tot_hydro_act = 0.0;
              for (Eint li = 0; li < local_grids; li++)
                tot_hydro_act +=
                    static_cast<double>(Grids[HydroGridOrder[li]]->GridData->GetActiveSize());
              const double heavy_hydro_cut = tot_hydro_act / static_cast<double>(2 * max_t);
              for (Eint idx = 0; idx < NumberOfGrids; idx++) {
                const Eint g1 = HydroGridOrder[idx];
                if (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
                  const double asz = static_cast<double>(Grids[g1]->GridData->GetActiveSize());
                  if (asz >= 32768.0 && asz > heavy_hydro_cut) {
                    heavy_ppm_grids.push_back(g1);
                    continue;
                  }
                }
                light_ppm_grids.push_back(g1);
              }
            }
            const bool run_flat_subset = use_flat_ppm || !heavy_ppm_grids.empty();
            const Eint n_flat_grids =
                use_flat_ppm ? local_grids : static_cast<Eint>(heavy_ppm_grids.size());
            if (run_flat_subset) {
              struct FlatPPMGrid {
                Eint g1;
                grid *g;
                Eint dims[MAX_DIMENSION];
                Eint nxz, nyz, nzz;
                std::int64_t GridGlobalStart[MAX_DIMENSION];
                Real *CellWidthTemp[MAX_DIMENSION];
                Eint GravityOn;
                Eint NumberOfColours;
                Eint colnum[MAX_NUMBER_OF_BARYON_FIELDS];
                Real MinimumSupportEnergyCoefficient;
                Real *Pressure;
                Eint size;
                bool prepped;
              };
              std::vector<FlatPPMGrid> fgrids(n_flat_grids);
              std::size_t tot_p = 0;
              std::size_t tot_cw = 0;
              Eint n_tasks[3] = {0, 0, 0};
              for (Eint li = 0; li < n_flat_grids; li++) {
                const Eint g1 = use_flat_ppm ? HydroGridOrder[li] : heavy_ppm_grids[li];
                grid *g = Grids[g1]->GridData;
                fgrids[li].g1 = g1;
                fgrids[li].g = g;
                Eint sz = 1;
                for (Eint d = 0; d < 3; d++) {
                  fgrids[li].dims[d] = g->GetGridDimension(d);
                  sz *= fgrids[li].dims[d];
                  tot_cw += static_cast<std::size_t>(fgrids[li].dims[d]);
                }
                fgrids[li].nxz = g->GetGridEndIndex(0) - g->GetGridStartIndex(0) + 1;
                fgrids[li].nyz = g->GetGridEndIndex(1) - g->GetGridStartIndex(1) + 1;
                fgrids[li].nzz = g->GetGridEndIndex(2) - g->GetGridStartIndex(2) + 1;
                fgrids[li].size = sz;
                fgrids[li].prepped = false;
                tot_p += static_cast<std::size_t>(sz);
                if (fgrids[li].nxz > 1)
                  n_tasks[0] += fgrids[li].dims[2];
                if (fgrids[li].nyz > 1)
                  n_tasks[1] += fgrids[li].dims[0];
                if (fgrids[li].nzz > 1)
                  n_tasks[2] += fgrids[li].dims[1];
              }
              static std::vector<Real> flat_pressure_arena;
              static std::vector<Real> flat_cw_arena;
              if (!use_ss_ppm && flat_pressure_arena.size() < tot_p)
                flat_pressure_arena.resize(tot_p);
              if (flat_cw_arena.size() < tot_cw)
                flat_cw_arena.resize(tot_cw);
              Real *p_ptr = use_ss_ppm ? nullptr : flat_pressure_arena.data();
              Real *cw_ptr = flat_cw_arena.data();
              std::vector<std::pair<Eint, Eint>> tasks[3];
              if (!use_ss_ppm) {
                for (Eint d = 0; d < 3; d++)
                  tasks[d].reserve(static_cast<std::size_t>(n_tasks[d]));
              }
              for (Eint li = 0; li < n_flat_grids; li++) {
                if (!use_ss_ppm) {
                  fgrids[li].Pressure = p_ptr;
                  p_ptr += fgrids[li].size;
                }
                for (Eint d = 0; d < 3; d++) {
                  fgrids[li].CellWidthTemp[d] = cw_ptr;
                  cw_ptr += fgrids[li].dims[d];
                }
                if (!use_ss_ppm) {
                  if (fgrids[li].nxz > 1)
                    for (Eint k = 0; k < fgrids[li].dims[2]; k++)
                      tasks[0].emplace_back(li, k);
                  if (fgrids[li].nyz > 1)
                    for (Eint i = 0; i < fgrids[li].dims[0]; i++)
                      tasks[1].emplace_back(li, i);
                  if (fgrids[li].nzz > 1)
                    for (Eint j = 0; j < fgrids[li].dims[1]; j++)
                      tasks[2].emplace_back(li, j);
                }
              }

              TIMER_START("SolveHydroEquations");
              const Eint ixyz = LevelCycleCount[level] % 3;
              Eint prep_fail = FALSE;
              Eint failed_dir = -1;
              Eint failed_slice = -1;

              if (use_ss_ppm) {
                std::vector<grid *> b_grids(n_flat_grids);
                for (Eint li = 0; li < n_flat_grids; li++) {
                  b_grids[li] = fgrids[li].g;
                }
                if (grid::CopyBaryonFieldToOldBaryonFieldBatch(b_grids.data(), n_flat_grids) ==
                    FAIL) {
                  prep_fail = TRUE;
                }
                if (!prep_fail) {
                  enzo::device_pool::ScopedBatchZero batch_zero_subflux;
                  for (Eint li = 0; li < n_flat_grids; li++) {
                    FlatPPMGrid &fg = fgrids[li];
                    if (fg.g->PreparePPM_DE_Context(
                            NumberOfSubgrids[fg.g1], SubgridFluxesEstimate[fg.g1], level,
                            fg.GridGlobalStart, fg.CellWidthTemp, fg.GravityOn, fg.NumberOfColours,
                            fg.colnum, fg.MinimumSupportEnergyCoefficient) == FAIL) {
                      prep_fail = TRUE;
                      break;
                    }
                  }
                  batch_zero_subflux.flush();
                }
                if (!prep_fail) {
                  std::vector<Eint> b_nsub(n_flat_grids);
                  std::vector<fluxes *const *> b_sflux(n_flat_grids);
                  std::vector<const std::int64_t *> b_ggs(n_flat_grids);
                  std::vector<const Real *const *> b_cw(n_flat_grids);
                  std::vector<Eint> b_grav(n_flat_grids);
                  std::vector<Eint> b_ncol(n_flat_grids);
                  std::vector<const Eint *> b_colnum(n_flat_grids);
                  std::vector<Real> b_minsup(n_flat_grids);
                  for (Eint li = 0; li < n_flat_grids; li++) {
                    FlatPPMGrid &fg = fgrids[li];
                    b_nsub[li] = NumberOfSubgrids[fg.g1];
                    b_sflux[li] = SubgridFluxesEstimate[fg.g1];
                    b_ggs[li] = fg.GridGlobalStart;
                    b_cw[li] = fg.CellWidthTemp;
                    b_grav[li] = fg.GravityOn;
                    b_ncol[li] = fg.NumberOfColours;
                    b_colnum[li] = fg.colnum;
                    b_minsup[li] = fg.MinimumSupportEnergyCoefficient;
                  }
                  grid::SolvePPM_DE_Batch(b_grids.data(), n_flat_grids, LevelCycleCount[level],
                                          b_nsub.data(), b_sflux.data(), b_ggs.data(), b_cw.data(),
                                          b_grav.data(), b_ncol.data(), b_colnum.data(),
                                          b_minsup.data());
                }
              } else {
                {
                  enzo_omp::ScopedNestedGuard single_guard(1, max_t);
                  for (Eint li = 0; li < n_flat_grids; li++) {
                    FlatPPMGrid &fg = fgrids[li];
                    if (n_flat_grids == 1 || fg.size >= 32768) {
                      fg.g->RequireOnHost(
                          enzo::target::kBaryons | enzo::target::kOldBaryons | enzo::target::kAccel,
                          enzo::target::AccessMode::kReadWrite);
                      fg.g->CopyBaryonFieldToOldBaryonField();
                      if (fg.g->PreparePPM_DE_Context(
                              NumberOfSubgrids[fg.g1], SubgridFluxesEstimate[fg.g1], level,
                              fg.GridGlobalStart, fg.CellWidthTemp, fg.GravityOn,
                              fg.NumberOfColours, fg.colnum,
                              fg.MinimumSupportEnergyCoefficient) == FAIL) {
                        prep_fail = TRUE;
                        break;
                      }
                      fg.g->ComputePressure(fg.g->ReturnTime(), fg.Pressure,
                                            fg.MinimumSupportEnergyCoefficient);
                      fg.prepped = true;
                    }
                  }
                }

                if (!prep_fail) {
                  enzo_omp::ScopedNestedGuard flat_guard(max_t, 1);
#ifdef _OPENMP
#pragma omp parallel num_threads(max_t)
#endif
                  {
                    if (n_flat_grids > 1) {
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
                      for (Eint li = 0; li < n_flat_grids; li++) {
                        FlatPPMGrid &fg = fgrids[li];
                        if (fg.prepped)
                          continue;
                        fg.g->RequireOnHost(enzo::target::kBaryons | enzo::target::kOldBaryons |
                                                enzo::target::kAccel,
                                            enzo::target::AccessMode::kReadWrite);
                        fg.g->CopyBaryonFieldToOldBaryonField();
                        if (fg.g->PreparePPM_DE_Context(
                                NumberOfSubgrids[fg.g1], SubgridFluxesEstimate[fg.g1], level,
                                fg.GridGlobalStart, fg.CellWidthTemp, fg.GravityOn,
                                fg.NumberOfColours, fg.colnum,
                                fg.MinimumSupportEnergyCoefficient) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
                          prep_fail = TRUE;
                        } else {
                          fg.g->ComputePressure(fg.g->ReturnTime(), fg.Pressure,
                                                fg.MinimumSupportEnergyCoefficient);
                        }
                      }
                    }

                    if (!prep_fail) {
                      for (Eint step = 0; step < 3; step++) {
                        const Eint dir = (ixyz + step) % 3;
                        const Eint nt = static_cast<Eint>(tasks[dir].size());
                        if (n_flat_grids == 1) {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
                          for (Eint ti = 0; ti < nt; ti++) {
                            const Eint li = tasks[dir][ti].first;
                            const Eint sl = tasks[dir][ti].second;
                            FlatPPMGrid &fg = fgrids[li];
                            Eint rc = SUCCESS;
                            if (dir == 0) {
                              rc = fg.g->xEulerSweep(
                                  sl, NumberOfSubgrids[fg.g1], SubgridFluxesEstimate[fg.g1],
                                  fg.GridGlobalStart, fg.CellWidthTemp, fg.GravityOn,
                                  fg.NumberOfColours, fg.colnum, fg.Pressure);
                            } else if (dir == 1) {
                              rc = fg.g->yEulerSweep(
                                  sl, NumberOfSubgrids[fg.g1], SubgridFluxesEstimate[fg.g1],
                                  fg.GridGlobalStart, fg.CellWidthTemp, fg.GravityOn,
                                  fg.NumberOfColours, fg.colnum, fg.Pressure);
                            } else {
                              rc = fg.g->zEulerSweep(
                                  sl, NumberOfSubgrids[fg.g1], SubgridFluxesEstimate[fg.g1],
                                  fg.GridGlobalStart, fg.CellWidthTemp, fg.GravityOn,
                                  fg.NumberOfColours, fg.colnum, fg.Pressure);
                            }
                            if (rc == FAIL) {
#ifdef _OPENMP
#pragma omp critical(flat_ppm_err)
#endif
                              {
                                if (failed_dir < 0 || (failed_dir == dir && sl < failed_slice)) {
                                  failed_dir = dir;
                                  failed_slice = sl;
                                }
                              }
                            }
                          }
                        } else {
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
                          for (Eint ti = 0; ti < nt; ti++) {
                            const Eint li = tasks[dir][ti].first;
                            const Eint sl = tasks[dir][ti].second;
                            FlatPPMGrid &fg = fgrids[li];
                            Eint rc = SUCCESS;
                            if (dir == 0) {
                              rc = fg.g->xEulerSweep(
                                  sl, NumberOfSubgrids[fg.g1], SubgridFluxesEstimate[fg.g1],
                                  fg.GridGlobalStart, fg.CellWidthTemp, fg.GravityOn,
                                  fg.NumberOfColours, fg.colnum, fg.Pressure);
                            } else if (dir == 1) {
                              rc = fg.g->yEulerSweep(
                                  sl, NumberOfSubgrids[fg.g1], SubgridFluxesEstimate[fg.g1],
                                  fg.GridGlobalStart, fg.CellWidthTemp, fg.GravityOn,
                                  fg.NumberOfColours, fg.colnum, fg.Pressure);
                            } else {
                              rc = fg.g->zEulerSweep(
                                  sl, NumberOfSubgrids[fg.g1], SubgridFluxesEstimate[fg.g1],
                                  fg.GridGlobalStart, fg.CellWidthTemp, fg.GravityOn,
                                  fg.NumberOfColours, fg.colnum, fg.Pressure);
                            }
                            if (rc == FAIL) {
#ifdef _OPENMP
#pragma omp critical(flat_ppm_err)
#endif
                              {
                                if (failed_dir < 0 || (failed_dir == dir && sl < failed_slice)) {
                                  failed_dir = dir;
                                  failed_slice = sl;
                                }
                              }
                            }
                          }
                        }
                        if (failed_dir >= 0)
                          break;
                      }
                      if (EOSType > 0 && failed_dir < 0) {
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
                        for (Eint li = 0; li < n_flat_grids; li++) {
                          fgrids[li].g->ComputePressure(fgrids[li].g->ReturnTime(),
                                                        fgrids[li].Pressure);
                        }
                      }
                    }
                  }
                }
              }
              TIMER_STOP("SolveHydroEquations");
              if (prep_fail) {
                ENZO_FAIL("Error in PreparePPM_DE_Context.\n");
              }
              if (failed_dir == 0) {
                ENZO_VFAIL("Error in xEulerSweep.  k = {}\n", failed_slice)
              } else if (failed_dir == 1) {
                ENZO_VFAIL("Error in yEulerSweep.  i = {}\n", failed_slice)
              } else if (failed_dir == 2) {
                ENZO_VFAIL("Error in zEulerSweep.  j = {}\n", failed_slice)
              }
            }
            if (!use_flat_ppm) {
              const Eint n_rem = heavy_ppm_grids.empty()
                                     ? NumberOfGrids
                                     : static_cast<Eint>(light_ppm_grids.size());
              enzo_omp::ScopedNestedGuard hydro_omp_guard(hydro_outer_threads, hydro_inner_threads);
#ifdef _OPENMP
#pragma omp parallel for if (hydro_outer_threads > 1 && n_rem > 1 && !use_gpu_ppm) \
    schedule(dynamic, 1)
#endif
              for (Eint idx = 0; idx < n_rem; idx++) {
                Eint g1 = heavy_ppm_grids.empty() ? HydroGridOrder[idx] : light_ppm_grids[idx];
                START_LOAD_TIMER;
                Grids[g1]->GridData->CopyBaryonFieldToOldBaryonField();

                if (QuantumPressure == 1) {
                  Grids[g1]->GridData->SchrodingerSolver(LevelCycleCount[level]);
                }

                if (UseMagneticSupernovaFeedback && level == MaximumRefinementLevel) {
                  Grids[g1]->GridData->AddMagneticSupernovaeToList();
                }

                AdvanceGridHydroStage(Grids[g1]->GridData, stage, LevelCycleCount[level],
                                      SubgridFluxesEstimate[g1], NumberOfSubgrids[g1], level,
                                      Exterior);

                END_LOAD_TIMER(Grids[g1]->GridData, 0);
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
      double phys_total_work = 0.0;
      for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
        PhysicsGridOrder[grid1] = grid1;
        if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
          double w = static_cast<double>(Grids[grid1]->GridData->GetActiveSize()) +
                     16.0 * static_cast<double>(Grids[grid1]->GridData->ReturnNumberOfParticles());
          phys_total_work += w;
        }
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
      /* Partition local grids into heavy grids (executed sequentially with all
         inner threads collaborating inside cooling/particles/star-feedback) and
         light grids (executed in parallel across outer threads). */
      const Eint phys_max_t = static_cast<Eint>(enzo_omp::max_threads());
      std::vector<Eint> HeavyPhysGrids;
      std::vector<Eint> LightPhysGrids;
      HeavyPhysGrids.reserve(local_grids);
      LightPhysGrids.reserve(NumberOfGrids);
      const double heavy_thresh = (phys_max_t > 1) ? (phys_total_work * 0.15) : 1.0e30;
      for (Eint idx = 0; idx < NumberOfGrids; idx++) {
        Eint g1 = PhysicsGridOrder[idx];
        const bool is_loc = (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber);
        if (!is_loc) {
          LightPhysGrids.push_back(g1);
          continue;
        }
        double w = static_cast<double>(Grids[g1]->GridData->GetActiveSize()) +
                   16.0 * static_cast<double>(Grids[g1]->GridData->ReturnNumberOfParticles());
        const double asz = static_cast<double>(Grids[g1]->GridData->GetActiveSize());
        if (phys_max_t > 1 && (local_grids == 1 || (asz >= 16384.0 && w > heavy_thresh) ||
                               (w >= 8192.0 && w > phys_total_work * 0.45))) {
          HeavyPhysGrids.push_back(g1);
        } else {
          LightPhysGrids.push_back(g1);
        }
      }

      /* Solve the cooling and species rate equations. */

      Eint loop_status = SUCCESS;
      {
        enzo_omp::ScopedProfile prof_phys(enzo_omp::PROF_EL_PHYS_OTHER, level);

        bool batched_rate_cool = false;
        bool batched_update_particles = false;
        std::vector<std::uint8_t> skip_star_handler;
        if (enzo::target::gpu_active()) {
          bool use_grackle_flag = false;
#ifdef USE_GRACKLE
          use_grackle_flag = (grackle_data->use_grackle == TRUE);
#endif
          if (!use_grackle_flag && MultiSpecies && RadiativeCooling &&
              GadgetEquilibriumCooling == 0 && ProblemType != 62) {
            std::vector<grid *> phys_grids;
            phys_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
            for (Eint g1 = 0; g1 < NumberOfGrids; ++g1) {
              if (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber)
                phys_grids.push_back(Grids[g1]->GridData);
            }
            if (!phys_grids.empty()) {
              if (EnzoSolveRateAndCoolEquationsBatch(
                      phys_grids.data(), static_cast<Eint>(phys_grids.size()), FALSE) == FAIL) {
                loop_status = FAIL;
              }
            }
            batched_rate_cool = true;
          }
          if (loop_status == SUCCESS) {
            batched_update_particles =
                EnzoGpuBatch::UpdateParticlePositionsLevelDevice(Grids, NumberOfGrids);
            EnzoBatchPreFilterPop3Cluster(Grids, NumberOfGrids, skip_star_handler);
          }
        }

        auto run_phys_grid = [&](Eint g1) {
          if (loop_status == FAIL)
            return;

          START_LOAD_TIMER;

          if (!batched_rate_cool) {
            Grids[g1]->GridData->MultiSpeciesHandler();
          }

          /* Update particle positions (if present). */

          if (!batched_update_particles) {
            UpdateParticlePositions(Grids[g1]->GridData);
          }

          /* Include 'star' particle creation and feedback. */

          if (skip_star_handler.empty() || skip_star_handler[static_cast<std::size_t>(g1)] == 0) {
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

          if (ComovingCoordinates && !(enzo::target::gpu_active() && EOSType == 0))
            Grids[g1]->GridData->ComovingExpansionTerms();

          END_LOAD_TIMER(Grids[g1]->GridData, 0);

          if (UseMagneticSupernovaFeedback)
            Grids[g1]->GridData->MagneticSupernovaList.clear();
        };

        if (!HeavyPhysGrids.empty()) {
          enzo_omp::ScopedNestedGuard heavy_guard(1, phys_max_t);
          for (Eint g1 : HeavyPhysGrids) {
            run_phys_grid(g1);
          }
        }
        if (!LightPhysGrids.empty()) {
          const Eint nlight = static_cast<Eint>(LightPhysGrids.size());
          const Eint light_outer = (nlight < phys_max_t) ? nlight : phys_max_t;
          const Eint light_inner = (nlight == 1 && phys_max_t > 1) ? phys_max_t : 1;
          enzo_omp::ScopedNestedGuard light_guard(light_outer, light_inner);
#ifdef _OPENMP
          const bool use_gpu_phys = enzo::target::gpu_active();
#pragma omp parallel for if (light_outer > 1 && !use_gpu_phys) schedule(dynamic, 1)
#endif
          for (Eint idx = 0; idx < nlight; idx++) {
            run_phys_grid(LightPhysGrids[idx]);
          }
        }
        if (ComovingCoordinates && enzo::target::gpu_active() && EOSType == 0) {
          if (!EnzoGpuBatch::ComovingExpansionTermsLevelDevice(Grids, NumberOfGrids)) {
            for (Eint g1 = 0; g1 < NumberOfGrids; g1++) {
              Grids[g1]->GridData->ComovingExpansionTerms();
            }
          }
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

#ifdef _OPENMP
#pragma omp parallel for if (thread_grid_loop) schedule(static)
#endif
      for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
        Grids[grid1]->GridData->DeleteGravitatingMassFieldParticles();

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
