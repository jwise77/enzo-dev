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
#include "performance.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "PotentialBatchTypes.h"
#include "lb/EnzoRebuildLoadBalance.h"
#ifdef TRANSFER
#include "rt/RTLoadBalanceOverlay.h"
#include "mpi/EnzoMpiAsyncRT.h"
#endif
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "StochasticForcing.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "CosmologyParameters.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#ifdef TRANSFER
#include "ImplicitProblemABC.h"
#endif

// function prototypes

int RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level);

int EvolveLevel(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level,
                Real dtLevelAbove, ExternalBoundary *Exterior
#ifdef TRANSFER
                ,
                ImplicitProblemABC *ImplicitSolver
#endif
                ,
                FLOAT dt0, SiblingGridList *SiblingGridListStorage[]);

int WriteAllData(char *basename, int filenumber, HierarchyEntry *TopGrid, TopGridData &MetaData,
                 ExternalBoundary *Exterior,
#ifdef TRANSFER
                 ImplicitProblemABC *ImplicitSolver,
#endif
                 FLOAT WriteTime = -1);

int Group_WriteAllData(char *basename, int filenumber, HierarchyEntry *TopGrid,
                       TopGridData &MetaData, ExternalBoundary *Exterior,
#ifdef TRANSFER
                       ImplicitProblemABC *ImplicitSolver,
#endif
                       FLOAT WriteTime = -1, int RestartDump = FALSE);

int CopyOverlappingZones(grid *CurrentGrid, TopGridData *MetaData,
                         LevelHierarchyEntry *LevelArray[], int level);
int TestGravityCheckResults(LevelHierarchyEntry *LevelArray[]);
int TestGravitySphereCheckResults(LevelHierarchyEntry *LevelArray[]);
int CheckForOutput(HierarchyEntry *TopGrid, TopGridData &MetaData, ExternalBoundary *Exterior,
#ifdef TRANSFER
                   ImplicitProblemABC *ImplicitSolver,
#endif
                   int Restart = FALSE);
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

  /* Attach RandomForcingFields to BaryonFields temporarily to apply BCs */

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

  /* Check for output. */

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

  /* Particle Splitter. Split particles into 13 (=1+12) child
     particles. The hierarchy is rebuilt inside this routine. */

  if (MetaData.FirstTimestepAfterRestart == TRUE && ParticleSplitterIterations > 0) {
    ParticleSplitter(LevelArray, 0, &MetaData);

  } else {
    /* Do the first grid regeneration. */

    if (CheckpointRestart == FALSE) {
      RebuildHierarchy(&MetaData, LevelArray, 0);
    }

  }  // ENDELSE particle splitting

  PrintMemoryUsage("1st rebuild");

  /* Reset magnetic fields if requested. */

  if (MetaData.FirstTimestepAfterRestart == TRUE && ResetMagneticField == TRUE)
    MagneticFieldResetter(LevelArray, 0, &MetaData);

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

  /* ====== MAIN LOOP ===== */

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

    /* Compute minimum timestep on the top level. */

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

    /* Evolve the stochastic forcing spectrum and add
     *  the force to the acceleration fields */
    if (DrivenFlowProfile)
      Forcing.Evolve(dt);

    /* Evolve the top grid (and hence the entire hierarchy). */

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
#ifdef TRANSFER
    if (enzo::rt::RTLoadBalanceOverlay::instance().FlushPersistentOverlayIfActive(0) == FAIL) {
      ENZO_FAIL("Error flushing persistent RTLoadBalanceOverlay in EvolveHierarchy.\n");
    }
#endif

#ifdef USE_MPI
#ifdef SYNC_TIMING
    CommunicationBarrier();
#endif
    tlev1 = MPI_Wtime();
#endif

    /* Add time and check stopping criteria (steps #21 & #22)
       (note the topgrid is also keeping its own time but this statement will
       keep the two in synch). */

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

    if (!Restart)
      CheckForResubmit(MetaData, Stop);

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

#ifdef MEM_TRACE
    std::int64_t MemInUse;
    if (MetaData.WroteData) {
      MemInUse = mused();
      MemInUse = CommunicationMaxValue(MemInUse);
      if (MemInUse > MemoryLimit) {
        if (MyProcessorNumber == ROOT_PROCESSOR)
          enzo::print("Stopping due to memory limit.\n");
        Stop = TRUE;
      }
    }
#endif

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

  /* Done, so report on current time, etc. */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print("Time     = {:9f}   CycleNumber = {:6d}    Wallclock   = {:9f}\n", MetaData.Time,
                MetaData.CycleNumber, MetaData.CPUTime);
    enzo::print("StopTime = {:9f}   StopCycle   = {:6d}\n", MetaData.StopTime, MetaData.StopCycle);
  }
  enzo_omp::profile_report();
  if (enzo_omp::profile_enabled()) {
    enzo::lb::PrintRebuildLBProfileSummary();
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      const auto &ps = enzo::grav::GlobalPotHostProfStats();
      double loc_p[6] = {ps.t_plan_s,  ps.t_mg_s,   ps.t_pack_s,
                         ps.t_local_s, ps.t_wait_s, ps.t_apply_s};
      double sum_p[6] = {}, max_p[6] = {};
      MPI_Reduce(loc_p, sum_p, 6, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
      MPI_Reduce(loc_p, max_p, 6, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
      if (MyProcessorNumber == ROOT_PROCESSOR && ps.plan_calls > 0) {
        const double inv_p = 1.0 / static_cast<double>(NumberOfProcessors);
        std::printf(
            "[PDF_POT_PROF] plans=%lld exchs=%lld | mean(max): plan=%.3f(%.3f)s mg=%.3f(%.3f)s "
            "pack=%.3f(%.3f)s local=%.3f(%.3f)s wait=%.3f(%.3f)s apply=%.3f(%.3f)s\n",
            ps.plan_calls, ps.exch_calls, sum_p[0] * inv_p, max_p[0], sum_p[1] * inv_p, max_p[1],
            sum_p[2] * inv_p, max_p[2], sum_p[3] * inv_p, max_p[3], sum_p[4] * inv_p, max_p[4],
            sum_p[5] * inv_p, max_p[5]);
        std::fflush(stdout);
      }
    }
#endif
  }
#ifdef TRANSFER
  if (enzo_omp::profile_enabled()) {
    enzo::rt::RTLoadBalanceOverlay::instance().PrintProfileSummary();
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      const auto &as = enzo::mpi::global_async_rt_stats();
      long long loc_c[8] = {as.issend_msgs,      as.issend_pkts,  as.mrecv_msgs,
                            as.mrecv_pkts,       as.ibarriers_started, as.iallred_completed,
                            as.consensus_kdone,  as.step_iters};
      long long sum_c[8] = {};
      MPI_Reduce(loc_c, sum_c, 8, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
      double loc_t[4] = {as.t_post_s, as.t_round_s, as.t_wave_s, as.t_tail_s};
      double sum_t[4] = {};
      double min_t[4] = {};
      double max_t[4] = {};
      MPI_Reduce(loc_t, sum_t, 4, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
      MPI_Reduce(loc_t, min_t, 4, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD);
      MPI_Reduce(loc_t, max_t, 4, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
      if (MyProcessorNumber == ROOT_PROCESSOR && sum_c[7] > 0) {
        const double inv_p = 1.0 / static_cast<double>(NumberOfProcessors);
        std::printf(
            "[RT_ASYNC_SUM] avg_rank: sends=%.0f (pkts=%.0f, %.1f/msg) recvs=%.0f "
            "iallred=%.0f kdone=%.0f iters=%.0f | t_post=%.3fs "
            "t_round=%.3f[%.3f..%.3f]s t_wave=%.3f[%.3f..%.3f]s t_tail=%.3f[%.3f..%.3f]s\n",
            sum_c[0] * inv_p, sum_c[1] * inv_p,
            (sum_c[0] > 0) ? (static_cast<double>(sum_c[1]) / static_cast<double>(sum_c[0])) : 0.0,
            sum_c[2] * inv_p, sum_c[5] * inv_p, sum_c[6] * inv_p, sum_c[7] * inv_p,
            sum_t[0] * inv_p, sum_t[1] * inv_p, min_t[1], max_t[1], sum_t[2] * inv_p, min_t[2],
            max_t[2], sum_t[3] * inv_p, min_t[3], max_t[3]);
        std::fflush(stdout);
      }
    }
#endif
  }
#endif
  enzo::lb5diag::flush_all();

  /* If we are running problem 23, TestGravity, then check the results. */

  if (ProblemType == 23)
    TestGravityCheckResults(LevelArray);
  if (ProblemType == 25 && NumberOfProcessors == 0)
    TestGravitySphereCheckResults(LevelArray);

  /* if we are doing data dumps, then do one last one */

  if ((MetaData.dtDataDump != 0.0 || MetaData.CycleSkipDataDump != 0) && !MetaData.WroteData) {
    enzo_omp::ScopedProfile prof_io(enzo_omp::PROF_IO_DUMP, 0);
    //#ifdef USE_HDF5_GROUPS
    if (Group_WriteAllData(MetaData.DataDumpName, MetaData.DataDumpNumber, &TopGrid, MetaData,
                           Exterior,
#ifdef TRANSFER
                           ImplicitSolver,
#endif
                           -666) == FAIL)
      ENZO_FAIL("Error in Group_WriteAllData.");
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
