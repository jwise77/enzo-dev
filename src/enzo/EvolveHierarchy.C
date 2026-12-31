/***********************************************************************
/
/  EVOLVE HIERARCHY FUNCTION
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  February, 1995 by GB
/              Changed to reflect changes in EvolveGrid & EvolveTopGrid.
/  modified2:  July, 1995 by GB
/              Changed to reflect new routine EvolveLevel.
/  modified3:  February, 2006 by Daniel Reynolds
/              Updated call interface to ComputePotentialFieldLevelZero
/  modified4:  February, 2007 by Robert Harkness
/              Group and in-core i/o
/  modified5:  December, 2007 by Robert Harkness
/              Remove calls to ComputePotential to allow use of the
/              Fast Sibling Locator to remedy Ncpu^2 scaling
/  modified6:  February, 2008 by Robert Harkness
/              Conditional calls to MPI_Barrier to force MPICH progress
/  modified7:  October, 2009 by Ji-hoon Kim
/              Added particle splitter routine
/
/  PURPOSE:
/    This routine is responsible for the evolution of the grid hierarchy.
/    It assumes the hierarchy is already constructed and the grids
/    initialized.  The routine then loops over time until one of the
/    stopping criteria is reached.  This routine also handles data dumps,
/    history dumps and restarts dumps (although the later two have not
/    yet been implemented).
/
************************************************************************/
#include "preincludes.h"
#include "lb/EnzoLB5Diag.h"
#include "lb/EnzoTopology.h"

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <stdio.h>
#include <vector>

#include "EnzoTiming.h"
#include "EnzoChemicalRegistry.h"
#include "phys_constants.h"
#include "star/IndividualStarParams.h"
#include "performance.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "BrickBatch.h"
#include "EnzoHydroConfig.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "FastSiblingLocator.h"
#include "StochasticForcing.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "LevelAdjacencyCache.h"
#include "CosmologyParameters.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "particles/RankParticleStore.h"
#ifdef TRANSFER
#include "ImplicitProblemABC.h"
#endif

// function prototypes

int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);
int CreateSiblingList(HierarchyEntry **Grids, int NumberOfGrids, SiblingGridList *SiblingList,
                      int StaticLevelZero, TopGridData *MetaData, int level);
int RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level);

int EvolveLevel(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level,
                Real dtLevelAbove, ExternalBoundary *Exterior
#ifdef TRANSFER
                ,
                ImplicitProblemABC *ImplicitSolver
#endif
                ,
                FLOAT dt0, SiblingGridList *SiblingGridListStorage[]);

#include "DumpPathHelpers.h"
#include "MustRefineParticleMassBins.h"

int CopyOverlappingZones(grid *CurrentGrid, TopGridData *MetaData,
                         LevelHierarchyEntry *LevelArray[], int level);
int TestGravityCheckResults(LevelHierarchyEntry *LevelArray[]);
int TestGravitySphereCheckResults(LevelHierarchyEntry *LevelArray[]);
int CheckForOutput(HierarchyEntry *TopGrid, TopGridData &MetaData, ExternalBoundary *Exterior,
#ifdef TRANSFER
                   ImplicitProblemABC *ImplicitSolver,
#endif
                   int Restart = FALSE);
int CheckForStopNext(const TopGridData &MetaData, int Restart, int &Stop, int &StoppedByStopNext);
int CheckForTimeAction(LevelHierarchyEntry *LevelArray[], TopGridData &MetaData);
int CheckForResubmit(TopGridData &MetaData, int &Stop);
int CheckForLibytCall(LevelHierarchyEntry *LevelArray[], TopGridData &MetaData);
int OutputLevelInformation(FILE *fptr, TopGridData &MetaData, LevelHierarchyEntry *LevelArray[]);
int PrepareGravitatingMassField(HierarchyEntry *Grid, TopGridData *MetaData,
                                LevelHierarchyEntry *LevelArray[], int level);
int ReduceFragmentation(HierarchyEntry &TopGrid, TopGridData &MetaData, ExternalBoundary *Exterior,
                        LevelHierarchyEntry *LevelArray[]);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);
double ReturnWallTime(void);
int Enzo_Dims_create(int nnodes, int ndims, int *dims);
int FOF(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int WroteData,
        int FOFOnly = FALSE);
int StarParticleCountOnly(LevelHierarchyEntry *LevelArray[]);
int ParticleSplitter(LevelHierarchyEntry *LevelArray[], int ThisLevel, TopGridData *MetaData);
int MagneticFieldResetter(LevelHierarchyEntry *LevelArray[], int ThisLevel, TopGridData *MetaData);
void PrintMemoryUsage(const char *str);
int SetEvolveRefineRegion(FLOAT time);
#ifdef TRANSFER
void MarkSubgridMarkerDirtyFromLevel(int level) noexcept;
#endif

int SetStellarMassThreshold(FLOAT time);
int SetStellarFeedbackEfficiency(FLOAT time);
int CallInSitulibyt(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, int level,
                    int from_topgrid);

#ifdef MEM_TRACE
std::int64_t mused(void);
#endif
#ifdef USE_PYTHON
int CallPython(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, int level,
               int from_topgrid);
#endif

#define NO_REDUCE_FRAGMENTATION

// Drives top-level time integration of an initialized AMR hierarchy from
// `MetaData.Time` until a time, cycle, wall-clock CPU, restart, stop-next, or
// output-count stopping condition is met.
//
// Determines root-grid timesteps via `RootGridCourantSafetyNumber`, clamped to
// `MaximumTopGridTimeStep`, output redshifts, time actions, data/libyt dump
// intervals, and `StopTime` (or reuses `dtThisLevel[0]` on `CheckpointRestart`).
// Also advances `MaximumRefinementLevel` when `max_refinement_physical_scale_pc`
// requires finer proper cell spacing as cosmological/code length units grow.
//
// Algorithm steps:
//   Step 1: Sync domain BCs, attach RandomForcing, and fill root-grid BCs.
//   Step 2: Emit initial output/libyt checks, split particles, initial rebuild.
//   Step 3: Enter main top-grid evolution loop until `Stop` is set.
//   Step 4: Compute minimum root-grid `dt` (GPU batched or OpenMP reduction).
//   Step 5: Advance the full AMR hierarchy via `EvolveLevel(level = 0)`.
//   Step 6: Update clock, broadcast stop/restart flags, rebuild, and dump I/O.
//   Step 7: Report final stats, run gravity test checks, final dump, RunFinished.
//
// MPI & residency invariants: `Stop`/`Restart` decisions are made on
// `ROOT_PROCESSOR` and broadcast to all ranks; `RandomForcing` slots are attached
// only during Step 1 boundary sync and detached before Step 2.
int EvolveHierarchy(HierarchyEntry &TopGrid, TopGridData &MetaData, ExternalBoundary *Exterior,
#ifdef TRANSFER
                    ImplicitProblemABC *ImplicitSolver,
#endif
                    LevelHierarchyEntry *LevelArray[], Real Initialdt) {

  Real dt;

  int i, Stop = FALSE;
  int StoppedByOutput = FALSE;
  int Restart = FALSE;
  double tlev0 = 0.0, tlev1 = 0.0, treb0 = 0.0, treb1 = 0.0, tloop0 = 0.0, tloop1 = 0.0;
  LevelHierarchyEntry *Temp;
  double LastCPUTime;

  LCAPERF_BEGIN("EL");
  LCAPERF_START("EvolveHierarchy");

  SyncDomainBoundaryConditions(MetaData.LeftFaceBoundaryCondition,
                               MetaData.RightFaceBoundaryCondition);

  if (MetaData.Time >= MetaData.StopTime)
    Stop = TRUE;
  if (MetaData.CycleNumber >= MetaData.StopCycle)
    Stop = TRUE;
  MetaData.StartCPUTime = LastCPUTime = ReturnWallTime();
  MetaData.LastCycleCPUTime = 0.0;

  // Reset CPUTime, if it's very large (absolute UNIX time), which
  // was the default from before.
  if (MetaData.CPUTime > 1e2 * MetaData.StopCPUTime)
    MetaData.CPUTime = 0.0;

  // Step 1: Synchronize domain BCs, attach RandomForcing slots to BaryonFields
  // temporarily, and exchange/apply root-grid external and overlapping BCs.

  if (RandomForcing) {  //AK
    Temp = LevelArray[0];
    while (Temp != NULL) {
      Temp->GridData->AppendForcingToBaryonFields();
      Temp = Temp->NextGridThisLevel;
    }
    Exterior->AppendForcingToBaryonFields();
  }

  /* Set top grid boundary conditions. */

  Temp = LevelArray[0];

  PrintMemoryUsage("Enter EH");

#ifdef FORCE_MSG_PROGRESS
  CommunicationBarrier();
#endif

  bool used_gpu_top_bc = false;
#if !defined(BITWISE_IDENTICALITY) && !defined(FORCE_MSG_PROGRESS)
  if (enzo::target::gpu_active() && ShearingBoundaryDirection == -1 &&
      !enzo::hydro::is_mhd_ct(HydroMethod)) {
    HierarchyEntry **TopGrids = NULL;
    const int n0 = GenerateGridArray(LevelArray, 0, &TopGrids);
    if (n0 > 0 && TopGrids != NULL) {
      for (int g1 = 0; g1 < n0; ++g1) {
        if (TopGrids[g1]->GridData->SetExternalBoundaryValues(Exterior) == FAIL) {
          Exterior->Prepare(TopGrids[g1]->GridData);
        }
      }
      SiblingGridList *TopSibs = new SiblingGridList[n0];
      CreateSiblingList(TopGrids, n0, TopSibs, FALSE, &MetaData, 0);
      if (enzo::amr::ExchangeSiblingHalosCoalesced(TopGrids, 0, n0, TopSibs, &MetaData, 0) ==
          FAIL) {
        ENZO_FAIL("Error in ExchangeSiblingHalosCoalesced (EvolveHierarchy L0 init).");
      }
      if (!ConsumeBorrowedSiblingList(TopSibs)) {
        for (int g1 = 0; g1 < n0; ++g1) {
          delete[] TopSibs[g1].GridList;
        }
      }
      delete[] TopSibs;
      delete[] TopGrids;
      used_gpu_top_bc = true;
    }
  }
#endif

  if (!used_gpu_top_bc) {
    CommunicationReceiveIndex = 0;
    CommunicationDirection = COMMUNICATION_POST_RECEIVE;
    CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;

    while (Temp != NULL) {
      if (Temp->GridData->SetExternalBoundaryValues(Exterior) == FAIL) {
        //      ENZO_FAIL("Error in grid->SetExternalBoundaryValues.\n");
        Exterior->Prepare(Temp->GridData);
      }
      if (CopyOverlappingZones(Temp->GridData, &MetaData, LevelArray, 0) == FAIL)
        ENZO_FAIL("Error in CopyOverlappingZones.");
      Temp = Temp->NextGridThisLevel;
    }

    CommunicationDirection = COMMUNICATION_SEND;

    Temp = LevelArray[0];
    while (Temp != NULL) {
      if (CopyOverlappingZones(Temp->GridData, &MetaData, LevelArray, 0) == FAIL)
        ENZO_FAIL("Error in CopyOverlappingZones.");
      Temp = Temp->NextGridThisLevel;
    }

#ifdef FORCE_MSG_PROGRESS
    CommunicationBarrier();
#endif

    CommunicationReceiveHandler();
  }

  // Re-apply non-periodic external BCs on multi-grid level 0 after sibling copies so
  // corner/edge ghost tubes overhanging sibling ghost slabs match single-rank execution.
  if (LevelArray[0] != NULL && LevelArray[0]->NextGridThisLevel != NULL && Exterior != NULL) {
    bool has_nonperiodic_bc = false;
    bool has_reflecting_bc = false;
    for (int dim = 0; dim < MetaData.TopGridRank; ++dim) {
      if (MetaData.LeftFaceBoundaryCondition[dim] != periodic ||
          MetaData.RightFaceBoundaryCondition[dim] != periodic) {
        has_nonperiodic_bc = true;
      }
      if (MetaData.LeftFaceBoundaryCondition[dim] == reflecting ||
          MetaData.RightFaceBoundaryCondition[dim] == reflecting) {
        has_reflecting_bc = true;
      }
    }
    if (has_nonperiodic_bc) {
      CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
      Temp = LevelArray[0];
      while (Temp != NULL) {
        if (Temp->GridData->SetExternalBoundaryValues(Exterior) == FAIL) {
          Exterior->Prepare(Temp->GridData);
        }
        Temp = Temp->NextGridThisLevel;
      }
      if (has_reflecting_bc) {
        Temp = LevelArray[0];
        while (Temp != NULL) {
          if (Temp->GridData->CheckForExternalReflections(MetaData.LeftFaceBoundaryCondition,
                                                          MetaData.RightFaceBoundaryCondition) ==
              FAIL) {
            ENZO_FAIL("Error in CheckForExternalReflections (EvolveHierarchy L0 init).");
          }
          Temp = Temp->NextGridThisLevel;
        }
      }
    }
  }

#ifdef FORCE_MSG_PROGRESS
  CommunicationBarrier();
#endif

  PrintMemoryUsage("Bdry set");

  /* Remove RandomForcingFields from BaryonFields when BCs are set. */

  if (RandomForcing) {  //AK
    LevelHierarchyEntry *Temp = LevelArray[0];
    while (Temp != NULL) {
      Temp->GridData->DetachForcingFromBaryonFields();
      Temp = Temp->NextGridThisLevel;
    }
    Exterior->DetachForcingFromBaryonFields();
  }

  // Step 2: Run initial output and optional inline libyt checks before the
  // first particle split or hierarchy rebuild.

  CheckForOutput(&TopGrid, MetaData, Exterior,
#ifdef TRANSFER
                 ImplicitSolver,
#endif
                 Restart);

  PrintMemoryUsage("Output");

#ifdef USE_LIBYT
  LCAPERF_START("CallInSitulibyt");
  CheckForLibytCall(LevelArray, MetaData);
  LCAPERF_STOP("CallInSitulibyt");
#endif

  /* Compute the acceleration field so ComputeTimeStep can find dtAccel.
     (Actually, this is a huge pain-in-the-ass, so only do it if the
      problem really requires it). */

  /*
  if (ProblemType == 21) {
    PrepareGravitatingMassField(&TopGrid, &MetaData, LevelArray, 0);
    ComputePotentialFieldLevelZero(&MetaData, Grids, NumberOfGrids);
    TopGrid.GridData->ComputeAccelerationField(GRIDS);
  }
*/

  /* Detect DM IC mass bins before the initial hierarchy rebuild (fresh start and restart). */
  DetectMustRefineParticleMassBins(LevelArray, &MetaData);

  /* Particle Splitter. Split particles into 13 (=1+12) child
     particles. The hierarchy is rebuilt inside this routine. */

  if (MetaData.FirstTimestepAfterRestart == TRUE && ParticleSplitterIterations > 0) {
    ParticleSplitter(LevelArray, 0, &MetaData);

  } else {
    /* Do the first grid regeneration. */

    if (CheckpointRestart == FALSE) {
      RebuildHierarchy(&MetaData, LevelArray, 0);
    } else {
      // CheckpointRestart skips the initial RebuildHierarchy(0); assign
      // 0-based per-level GridIDs (matching RebuildHierarchy) and mark
      // SubgridMarker dirty from level 0 so EnsureSubgridMarkerValid
      // materializes every level before RestartPhotons/EvolvePhotons runs.
      for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY - 1; ++lvl) {
        int gid = 0;
        for (LevelHierarchyEntry *T = LevelArray[lvl]; T != NULL; T = T->NextGridThisLevel) {
          T->GridData->SetGridID(gid++);
        }
      }
      if (enzo::particles::RankParticleStore::instance().is_initialized()) {
        enzo::particles::RankParticleStore::instance().refresh_grid_global_ids();
      }
#ifdef TRANSFER
      MarkSubgridMarkerDirtyFromLevel(0);
#endif
    }

  }  // ENDELSE particle splitting

  PrintMemoryUsage("1st rebuild");

  /* Reset magnetic fields if requested. */

  if (MetaData.FirstTimestepAfterRestart == TRUE && ResetMagneticField == TRUE)
    MagneticFieldResetter(LevelArray, 0, &MetaData);

  if (MetaData.FirstTimestepAfterRestart == TRUE &&
      enzo::chem::GlobalConfig().reset_abundances != 0)
    enzo::chem::ResetAbundancesOnHierarchy(LevelArray);

  if (enzo::lb5diag::enabled()) {
    const auto &topo = enzo::topo::DiscoverHardwareTopology(0, 0, 0, false);
    const int my_numa =
        (MyProcessorNumber >= 0 && MyProcessorNumber < static_cast<int>(topo.ranks.size()))
            ? topo.ranks[static_cast<std::size_t>(MyProcessorNumber)].numa_id
            : 0;
    enzo::lb5diag::set_context(MyProcessorNumber, my_numa, MetaData.CycleNumber,
                               static_cast<double>(MetaData.Time));
  }

  /* Open the OutputLevelInformation file. */

  FILE *LevelInfofptr = NULL;

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    LevelInfofptr = fopen("OutputLevelInformation.out", "w");
    fclose(LevelInfofptr);
  }

  /* For top-level timestepping with radiative star particles, we want
     to restrict the timesteps.  Collect info here. */

  StarParticleCountOnly(LevelArray);

#ifdef USE_LCAPERF
  std::int32_t lcaperf_iter;
#endif

  LCAPERF_STOP("EvolveHierarchy");
  LCAPERF_END("EH");

  SiblingGridList *SiblingGridListStorage[MAX_DEPTH_OF_HIERARCHY];
  for (int level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    SiblingGridListStorage[level] = NULL;
  }

  // Step 3: Main root-grid evolution loop until a stopping condition fires.

  while (!Stop) {
    TIMER_START("Total");

#ifdef USE_LCAPERF
    lcaperf_iter = MetaData.CycleNumber;
    static bool isFirstCall = true;
    if ((lcaperf_iter % LCAPERF_DUMP_FREQUENCY) == 0 || isFirstCall)
      lcaperf.begin("EL");
    isFirstCall = false;
    lcaperf.attribute("timestep", &lcaperf_iter, LCAPERF_INT);
    lcaperf.start("EL");
#endif

#ifdef USE_MPI
    tloop0 = MPI_Wtime();
#endif

#ifdef MEM_TRACE
    enzo::print(memtracePtr, "==== CYCLE {} ====\n", MetaData.CycleNumber);
#endif
    PrintMemoryUsage("Top");

    /* Output level information to log file. */

    if (MyProcessorNumber == ROOT_PROCESSOR) {
      LevelInfofptr = fopen("OutputLevelInformation.out", "a");
      if (LevelInfofptr == NULL)
        ENZO_FAIL("Can't open OutputLevelInformation.out!");
    }

    // OutputLevelInformation() only needs to be called by all processors
    // when lcaperf is enabled.

    OutputLevelInformation(LevelInfofptr, MetaData, LevelArray);

    if (MyProcessorNumber == ROOT_PROCESSOR)
      fclose(LevelInfofptr);

    // Step 4: Compute minimum root-grid timestep across local grids (GPU batch
    // or OpenMP min-reduction) and clamp to output, action, and stop targets.

    Real dtProc = huge_number;
    Temp = LevelArray[0];

    // Start skipping
    if (CheckpointRestart == FALSE) {
      std::vector<HierarchyEntry *> level0_entries;
      while (Temp != NULL) {
        level0_entries.push_back(Temp->GridHierarchyEntry);
        Temp = Temp->NextGridThisLevel;
      }
      const int n0 = static_cast<int>(level0_entries.size());
      if (enzo::target::gpu_active() && n0 > 0) {
        dtProc = grid::ComputeTimeStepBatched(level0_entries.data(), n0, 0);
      } else {
#ifdef _OPENMP
#pragma omp parallel for if (n0 > 1) schedule(dynamic, 1) reduction(min : dtProc)
#endif
        for (int g0 = 0; g0 < n0; g0++) {
          Real dtProcTemp = level0_entries[g0]->GridData->ComputeTimeStep();
          if (dtProcTemp < dtProc)
            dtProc = dtProcTemp;
        }
      }

      dt = RootGridCourantSafetyNumber * CommunicationMinValue(dtProc);
      dt = enzo::min(MetaData.MaximumTopGridTimeStep, dt);

      if (debug)
        enzo::print(stderr, "dt, Initialdt: {:g} {:g} \n", dt, Initialdt);
      if (Initialdt != 0) {
        dt = enzo::min(dt, Initialdt);
        if (debug)
          enzo::print(stderr, "dt, Initialdt: {:g} {:g} \n", dt, Initialdt);
        Initialdt = 0;
      }

      /* Make sure timestep doesn't go past an output. */

      if (ComovingCoordinates)
        for (i = 0; i < MAX_NUMBER_OF_OUTPUT_REDSHIFTS; i++)
          if (CosmologyOutputRedshift[i] != -1)
            dt = enzo::min(1.0001 * (CosmologyOutputRedshiftTime[i] - MetaData.Time), dt);
      for (i = 0; i < MAX_TIME_ACTIONS; i++)
        if (TimeActionTime[i] > 0 && TimeActionType[i] > 0)
          dt = enzo::min(1.0001 * (TimeActionTime[i] - MetaData.Time), dt);
      if (MetaData.dtDataDump > 0.0) {
        while (MetaData.TimeLastDataDump + MetaData.dtDataDump < MetaData.Time)
          MetaData.TimeLastDataDump += MetaData.dtDataDump;
        dt = enzo::min(1.0001 * (MetaData.TimeLastDataDump + MetaData.dtDataDump - MetaData.Time),
                       dt);
      }
#ifdef USE_LIBYT
      if (dtLibytCall > 0.0) {
        while (TimeLastLibytCall + dtLibytCall < MetaData.Time) {
          TimeLastLibytCall += dtLibytCall;
        }
        dt = enzo::min(1.0001 * (TimeLastLibytCall + dtLibytCall - MetaData.Time), dt);
      }
#endif

      /* Set the time step.  If it will cause Time += dt > StopTime, then
         set dt = StopTime - Time */

      dt = enzo::min(MetaData.StopTime - MetaData.Time, dt);
    } else {
      dt = dtThisLevel[0];
    }

    /* Set the time step.  If it will cause Time += dt > StopTime, then
       set dt = StopTime - Time */

    dt = enzo::min(MetaData.StopTime - MetaData.Time, dt);
    Temp = LevelArray[0];
    // Stop skipping

    // Set dt from stored in CheckpointRestart
    while (Temp != NULL) {
      Temp->GridData->SetTimeStep(dt);
      Temp = Temp->NextGridThisLevel;
    }

#ifdef CONFIG_TESTING
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print("enzo-test: MetaData.CycleNumber {}\n", MetaData.CycleNumber);
      enzo::print("enzo-test: dt {:.14g}\n", dt);
      enzo::print("enzo-test: MetaData.Time {}\n", enzo::full_prec(MetaData.Time));
      fflush(stdout);
    }
#endif

    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr, "TopGrid dt = {:e}     time = {}    cycle = {}", dt,
                  enzo::full_prec(MetaData.Time), MetaData.CycleNumber);

      if (ComovingCoordinates) {
        FLOAT a, dadt;
        CosmologyComputeExpansionFactor(MetaData.Time, &a, &dadt);
        enzo::print(stderr, "    z = {}", enzo::full_prec((1 + InitialRedshift) / a - 1));
      }
      enzo::print(stderr, "\n");
    }
    //}

    /* Inline halo finder */

    FOF(&MetaData, LevelArray, MetaData.WroteData);

    /* If provided, set RefineRegion from evolving RefineRegion 
       OR set MustRefineRegion from evolving MustRefineRegion 
       OR set CoolingRefineRegion from evolving CoolingRefineRegion */
    if ((RefineRegionTimeType == 1) || (RefineRegionTimeType == 0) ||
        (MustRefineRegionTimeType == 1) || (MustRefineRegionTimeType == 0) ||
        (CoolingRefineRegionTimeType == 1) || (CoolingRefineRegionTimeType == 0)) {
      if (SetEvolveRefineRegion(MetaData.Time) == FAIL)
        ENZO_FAIL("Error in SetEvolveRefineRegion.");
    }

    /* Set evolving stellar mass threshold */
    if (StarMakerMinimumMassRamp > 0) {
      if (SetStellarMassThreshold(MetaData.Time) == FAIL)
        ENZO_FAIL("Error in SetStellarMassThreshold.");
    }

    /* Set evolving feedback efficiency */
    if (StarFeedbackThermalEfficiencyRamp > 0) {
      if (SetStellarFeedbackEfficiency(MetaData.Time) == FAIL)
        ENZO_FAIL("Error in SetStellarFeedbackEfficiency.");
    }

    /* Dynamically advance MaximumRefinementLevel to maintain physical resolution scale */
    {
      auto &iprm = enzo::star::GlobalIndividualStarParams();
      if (iprm.max_refinement_physical_scale_pc > static_cast<Real>(0) &&
          MaximumRefinementLevel + 1 < MAX_DEPTH_OF_HIERARCHY - 1) {
        Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1,
             VelocityUnits = 1;
        if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                     MetaData.Time) == FAIL) {
          ENZO_FAIL("Error in GetUnits.");
        }
        const double max_dx_pc =
            (static_cast<double>(TopGridDx[0]) /
             std::pow(static_cast<double>(RefineBy), static_cast<double>(MaximumRefinementLevel))) *
            static_cast<double>(LengthUnits) / pc_cm;
        if (max_dx_pc > static_cast<double>(iprm.max_refinement_physical_scale_pc)) {
          MaximumRefinementLevel++;
          if (MaximumGravityRefinementLevel >= MaximumRefinementLevel - 1) {
            MaximumGravityRefinementLevel++;
          }
          if (MaximumParticleRefinementLevel >= 0) {
            MaximumParticleRefinementLevel++;
            DepositPositionsParticleSmoothRadius =
                (DomainRightEdge[0] - DomainLeftEdge[0]) /
                (Real(MetaData.TopGridDims[0]) *
                 enzo::pow(Real(RefineBy), Real(MaximumParticleRefinementLevel)));
          }
          if (iprm.refine_to_level > 0) {
            iprm.refine_to_level++;
          } else if (iprm.refine_to_level < 0 && MustRefineParticlesRefineToLevel > 0) {
            MustRefineParticlesRefineToLevel++;
          }
          if (MustRefineParticlesNumMassBins > 0 && MustRefineParticlesMassBinsDetected) {
            if (iprm.refine_to_level < 0 && MustRefineParticlesRefineToLevel > 0) {
              MustRefineParticlesMassBinsDetected = FALSE;
            } else {
              MustRefineParticlesBinTargetLevel[MustRefineParticlesNumMassBins - 1] =
                  MaximumRefinementLevel;
            }
          }
        }
      }
    }

    /* Evolve the stochastic forcing spectrum and add
     *  the force to the acceleration fields */
    if (DrivenFlowProfile)
      Forcing.Evolve(dt);

    // Step 5: Advance level 0 and all recursively subcycled finer levels by dt.

#ifdef USE_MPI
#ifdef SYNC_TIMING
    CommunicationBarrier();
#endif
    tlev0 = MPI_Wtime();
#endif

    /* Zeroing out the rootgrid Emissivity before EvolveLevel is called 
       so when rootgrid emissivity values are calculated they are put in 
       clean rootgrid array */
#ifdef EMISSIVITY
/*
    if(StarMakerEmissivityField > 0){
      LevelHierarchyEntry *RootTemp;
      RootTemp = LevelArray[0];
      while (RootTemp != NULL) {
	RootTemp->GridData->ClearEmissivity();
	RootTemp = RootTemp->NextGridThisLevel;
      }
    }
*/
#endif

    if (EvolveLevel(&MetaData, LevelArray, 0, dt, Exterior
#ifdef TRANSFER
                    ,
                    ImplicitSolver
#endif
                    ,
                    dt, SiblingGridListStorage) == FAIL) {
      if (NumberOfProcessors == 1) {
        enzo::print(stderr, "Error in EvolveLevel.\n");
        enzo::print(stderr, "--> Dumping data (output number {}).\n", MetaData.DataDumpNumber);
        Group_WriteAllData(MetaData.DataDumpName, MetaData.DataDumpNumber, &TopGrid, MetaData,
                           Exterior
#ifdef TRANSFER
                           ,
                           ImplicitSolver
#endif
        );
      }
      return FAIL;
    }

#ifdef USE_MPI
#ifdef SYNC_TIMING
    CommunicationBarrier();
#endif
    tlev1 = MPI_Wtime();
#endif

    // Step 6: Advance clock/cycle counters, evaluate stop/restart limits on
    // ROOT_PROCESSOR, broadcast `{Stop, Restart}`, and rebuild/check outputs.

    MetaData.Time += dt;
    MetaData.CycleNumber++;
    MetaData.LastCycleCPUTime = ReturnWallTime() - LastCPUTime;
    MetaData.CPUTime += MetaData.LastCycleCPUTime;
    LastCPUTime = ReturnWallTime();

    if (MyProcessorNumber == ROOT_PROCESSOR) {
      if (MetaData.Time >= MetaData.StopTime) {
        if (MyProcessorNumber == ROOT_PROCESSOR)
          enzo::print("Stopping on top grid time limit.\n");
        Stop = TRUE;
      } else if (MetaData.CycleNumber >= MetaData.StopCycle) {
        if (MyProcessorNumber == ROOT_PROCESSOR)
          enzo::print("Stopping on top grid cycle limit.\n");
        Stop = TRUE;
      } else if (MetaData.CPUTime >= MetaData.StopCPUTime) {
        if (MyProcessorNumber == ROOT_PROCESSOR)
          enzo::print("Stopping on CPU time limit.\n");
        Stop = TRUE;
      } else if ((ReturnWallTime() - MetaData.StartCPUTime >= MetaData.dtRestartDump &&
                  MetaData.dtRestartDump > 0) ||
                 (MetaData.CycleNumber - MetaData.CycleLastRestartDump >=
                      MetaData.CycleSkipRestartDump &&
                  MetaData.CycleSkipRestartDump > 0)) {
        if (MyProcessorNumber == ROOT_PROCESSOR)
          enzo::print("Stopping to restart.\n");
        Stop = TRUE;
        Restart = TRUE;
      }
    }  // ENDIF ROOT_PROCESSOR

    int stop_restart[2] = {Stop, Restart};
    CommunicationBroadcastValues(stop_restart, 2, ROOT_PROCESSOR);
    Stop = stop_restart[0];
    Restart = stop_restart[1];

    /* If not restarting, rebuild the grids from level 0. */

#ifdef USE_MPI
    treb0 = MPI_Wtime();
#endif

    PrintMemoryUsage("Pre loop rebuild");

    if (ProblemType != 25 && Restart == FALSE)
      RebuildHierarchy(&MetaData, LevelArray, 0);

    PrintMemoryUsage("Post loop rebuild");

#ifdef USE_MPI
    treb1 = MPI_Wtime();
#endif

    /* Check for time-actions. */

    CheckForTimeAction(LevelArray, MetaData);

    /* Check for output. */

    {
      enzo_omp::ScopedProfile prof_io(enzo_omp::PROF_IO_DUMP, 0);
      CheckForOutput(&TopGrid, MetaData, Exterior,
#ifdef TRANSFER
                     ImplicitSolver,
#endif
                     Restart);
    }

    int StoppedByStopNext = FALSE;
    CheckForStopNext(MetaData, Restart, Stop, StoppedByStopNext);

    /* Call inline analysis. */

#ifdef USE_PYTHON
    LCAPERF_START("CallPython");
    CallPython(LevelArray, &MetaData, 0, 1);
    LCAPERF_STOP("CallPython");
#endif

#ifdef USE_LIBYT
    LCAPERF_START("CallInSitulibyt");
    CheckForLibytCall(LevelArray, MetaData);
    LCAPERF_STOP("CallInSitulibyt");
#endif

    /* Check for resubmission */

    if (!Restart && !StoppedByStopNext) {
      CheckForResubmit(MetaData, Stop);
    }

    /* If stopping, inline halo finder one more time */

    if (Stop && !Restart)
      FOF(&MetaData, LevelArray, TRUE);

    /* Try to cut down on memory fragmentation. */

#ifdef REDUCE_FRAGMENTATION

    if (MetaData.WroteData && !Stop)
      ReduceFragmentation(TopGrid, MetaData, Exterior, LevelArray);

#endif /* REDUCE_FRAGMENTATION */

#ifdef USE_LCAPERF
    lcaperf.stop("EL");
    if (((lcaperf_iter + 1) % LCAPERF_DUMP_FREQUENCY) == 0)
      lcaperf.end("EL");
#endif

    PrintMemoryUsage("Bot");

    for (i = 0; i < MAX_NUMBER_OF_TASKS; i++) {
      TaskMemory[i] = -1;
    }

#ifdef MEM_TRACE

    /*
  MPI_Datatype DataTypeInt = enzo::mpi_type<std::int64_t>();
  int ThisTask;
  int TaskCount;
  int Count = 1;
  int stat;

  stat = MPI_Comm_size(MPI_COMM_WORLD, &TaskCount);
  stat = MPI_Comm_rank(MPI_COMM_WORLD, &ThisTask);
  stat = MPI_Allgather(&MemInUse, Count, DataTypeInt, TaskMemory, Count, DataTypeInt, MPI_COMM_WORLD);

  if (ThisTask == 0 ) {
    for ( i = 0; i < TaskCount; i++) {
      enzo::print(stderr, "TaskMemory : Task {}  Memory {}\n", i, TaskMemory[i]);
    }
  }
*/

#endif /* MEM_TRACE */
#ifdef USE_MPI
    tloop1 = MPI_Wtime();
#endif

    FILE *evlog;

    if (MyProcessorNumber == ROOT_PROCESSOR) {
      evlog = fopen("Evtime", "a");
      enzo::print(evlog, "{:8d}  {:16.9e}  {:16.9e}  {:16.9e}  {:12d}  {:12d}\n",
                  MetaData.CycleNumber, tlev1 - tlev0, treb1 - treb0, tloop1 - tloop0,
                  NumberOfProcessors, NumberOfCores);
      fclose(evlog);
    }

    TIMER_STOP("Total");
    if ((MetaData.CycleNumber - 1) % TimingCycleSkip == 0)
      TIMER_WRITE(MetaData.CycleNumber);

    /* If simulation is set to stop after writing a set number of outputs, check that here. */

    if (MetaData.NumberOfOutputsBeforeExit && MetaData.WroteData) {
      MetaData.OutputsLeftBeforeExit--;
      if (MetaData.OutputsLeftBeforeExit <= 0) {
        if (MyProcessorNumber == ROOT_PROCESSOR) {
          enzo::print(stderr, "Exiting after writing {} datadumps.\n",
                      MetaData.NumberOfOutputsBeforeExit);
        }
        Stop = TRUE;
        StoppedByOutput = TRUE;
      }
    }

  }  // ===== end of main loop ====

#ifdef USE_LCAPERF
  if (((lcaperf_iter + 1) % LCAPERF_DUMP_FREQUENCY) != 0)
    lcaperf.end("EL");
  lcaperf.attribute("timestep", 0, LCAPERF_NULL);
#endif

  MetaData.CPUTime = ReturnWallTime() - MetaData.StartCPUTime;

  // Step 7: Report final time, cycle, wallclock, and OpenMP/LB5 diagnostics.

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print("Time     = {:9f}   CycleNumber = {:6d}    Wallclock   = {:9f}\n", MetaData.Time,
                MetaData.CycleNumber, MetaData.CPUTime);
    enzo::print("StopTime = {:9f}   StopCycle   = {:6d}\n", MetaData.StopTime, MetaData.StopCycle);
  }
  enzo_omp::profile_report();
  enzo::lb5diag::flush_all();

  /* If we are running problem 23, TestGravity, then check the results. */

  if (ProblemType == 23)
    TestGravityCheckResults(LevelArray);
  if (ProblemType == 25 && NumberOfProcessors == 0)
    TestGravitySphereCheckResults(LevelArray);

  /* if we are doing data dumps, then do one last one */

  if ((MetaData.dtDataDump != 0.0 || MetaData.CycleSkipDataDump != 0) && !MetaData.WroteData) {
    enzo_omp::ScopedProfile prof_io(enzo_omp::PROF_IO_DUMP, 0);
    const bool use_time_dump = (MetaData.dtDataDump > 0.0) && (MetaData.CycleSkipDataDump <= 0 ||
                                                               MetaData.Time >= MetaData.StopTime);
    char *final_name =
        use_time_dump ? enzo::io::EffectiveTimeDumpName(MetaData) : MetaData.DataDumpName;
    const char *final_dir =
        use_time_dump ? enzo::io::EffectiveTimeDumpDir(MetaData) : MetaData.DataDumpDir;
    const int final_num =
        use_time_dump ? enzo::io::CurrentTimeDumpNumber(MetaData) : MetaData.DataDumpNumber;
    if (Group_WriteAllData(final_name, final_num, &TopGrid, MetaData, Exterior,
#ifdef TRANSFER
                           ImplicitSolver,
#endif
                           -666, FALSE, final_dir) == FAIL)
      ENZO_FAIL("Error in Group_WriteAllData.");
    MetaData.WroteData = TRUE;
    int StoppedByStopNext = FALSE;
    CheckForStopNext(MetaData, Restart, Stop, StoppedByStopNext);
  }
  // #else
  //     if (WriteAllData(MetaData.DataDumpName, MetaData.DataDumpNumber,
  // 		     &TopGrid, MetaData, Exterior,
  //#ifdef TRANSFER
  //		     ImplicitSolver,
  //#endif
  //                   -666) == FAIL) {
  //       ENZO_FAIL("Error in WriteAllData.\n");
  //     }
  // #endif

  /* Write a file to indicate that we're finished. */

  FILE *Exit_fptr;
  if (!Restart && !StoppedByOutput && MyProcessorNumber == ROOT_PROCESSOR) {
    if ((Exit_fptr = fopen("RunFinished", "w")) == NULL)
      ENZO_FAIL("Error opening RunFinished.");
    enzo::print(Exit_fptr, "Finished on cycle {}\n", MetaData.CycleNumber);
    fclose(Exit_fptr);
  }

  if (NumberOfProcessors > 1)

    enzo::print("Communication: processor {} CommunicationTime = {:f}\n", MyProcessorNumber,
                CommunicationTime);

  /* done */

  return SUCCESS;
}
