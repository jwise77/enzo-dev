/***********************************************************************
/
/  AMR MAIN CODE
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified:   Robert Harkness
/  date:       August 12th 2006
/              May 13th 2008
/
/  PURPOSE:
/    This is main() for the amr code.  It interprets the arguments and
/    then calls the appropriate routines depending on whether we are
/    doing a new run, a restart, an extraction, or a projection.
/
************************************************************************/

#include "preincludes.h"

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <unistd.h>
#ifdef __GLIBC__
#include <malloc.h>
#endif

#define DEFINE_STORAGE
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoDebugFlag.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "units.h"
#include "flowdefs.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#ifdef NEW_PROBLEM_TYPES
#include "ProblemType.h"
#endif
#ifdef TRANSFER
#include "ImplicitProblemABC.h"
#endif
#include "DebugTools.h"
#undef DEFINE_STORAGE
#include "graph/GpuGraphBackend.h"
#include "lb/EnzoCostModel.h"
#include "lb/EnzoKalmanWarmStart.h"
#include "lb/EnzoLoadBalanceConfig.h"
#include "lb/EnzoTopology.h"
#include "mctp/RankMCTracerStore.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarChemicalTable.h"
#ifdef USE_PYTHON
int InitializePythonInterface(int argc, char **argv);
int FinalizePythonInterface();
#endif
#ifdef USE_LIBYT
int InitializeLibytInterface(int argc, char **argv);
int FinalizeLibytInterface();
#endif

// Function prototypes

int InitializeNew(char *filename, HierarchyEntry &TopGrid, TopGridData &tgd,
                  ExternalBoundary &Exterior, Real *Initialdt);
int InitializeMovieFile(TopGridData &MetaData, HierarchyEntry &TopGrid);

int InitializeLocal(int restart, HierarchyEntry &TopGrid, TopGridData &MetaData);

int Group_ReadAllData(char *filename, HierarchyEntry *TopGrid, TopGridData &tgd,
                      ExternalBoundary *Exterior, Real *Initialdt, bool ReadParticlesOnly = false);

int MHDCT_EnergyToggle(HierarchyEntry &TopGrid, TopGridData &MetaData, ExternalBoundary *Exterior,
                       LevelHierarchyEntry *LevelArray[]);

int EvolveHierarchy(HierarchyEntry &TopGrid, TopGridData &tgd, ExternalBoundary *Exterior,
#ifdef TRANSFER
                    ImplicitProblemABC *ImplicitSolver,
#endif
                    LevelHierarchyEntry *Array[], Real Initialdt);

int OutputLevelInformation(FILE *fptr, TopGridData &tgd, LevelHierarchyEntry *Array[]);
int ProjectToPlane(TopGridData &MetaData, LevelHierarchyEntry *LevelArray[], int ProjectStart[],
                   int ProjectEnd[], FLOAT ProjectStartCoordinates[], FLOAT ProjectEndCoordinates[],
                   int ProjectLevel, int ProjectionDimension, const char *ProjectionFileName,
                   int ProjectionSmooth, ExternalBoundary *Exterior);
int ProjectToPlane2(char *ParameterFile, HierarchyEntry &TopGrid, TopGridData &MetaData,
                    LevelHierarchyEntry *LevelArray[], int ProjectStartTemp[], int ProjectEndTemp[],
                    FLOAT ProjectStartCoordinate[], FLOAT ProjectEndCoordinate[], int ProjectLevel,
                    int ProjectionDimension, const char *ProjectionFileName, int ProjectionSmooth,
#ifdef TRANSFER
                    ImplicitProblemABC *ImplicitSolver,
#endif
                    ExternalBoundary *Exterior);
int OutputAsParticleData(TopGridData &MetaData, LevelHierarchyEntry *LevelArray[],
                         int RegionStart[], int RegionEnd[], FLOAT RegionStartCoordinates[],
                         FLOAT RegionEndCoordinates[], int RegionLevel, const char *OutputFileName);
int InterpretCommandLine(int argc, char *argv[], char *myname, int &restart, int &debug,
                         int &InformationOutput, int &OutputAsParticleDataFlag, int &project,
                         int &ProjectionDimension, int &ProjectionSmooth, int &velanyl,
                         char *ParameterFile[], int RegionStart[], int RegionEnd[],
                         FLOAT RegionStartCoordinates[], FLOAT RegionEndCoordinates[], int &Level,
                         int &HaloFinderOnly, int &WritePotentialOnly, int &SmoothedDarkMatterOnly,
                         int &WriteCoolingTimeOnly, int &WriteDustTemperatureOnly,
                         int MyProcessorNumber);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);
int SetDefaultGlobalValues(TopGridData &MetaData);

int Group_WriteAllData(char *basename, int filenumber, HierarchyEntry *TopGrid,
                       TopGridData &MetaData, ExternalBoundary *Exterior,
#ifdef TRANSFER
                       ImplicitProblemABC *ImplicitSolver,
#endif
                       FLOAT WriteTime = -1, int RestartDump = FALSE);

int FastSiblingLocatorInitialize(ChainingMeshStructure *Mesh, int Rank, int TopGridDims[]);
int FastSiblingLocatorFinalize(ChainingMeshStructure *Mesh);

int RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level);
int CopyOverlappingZones(grid *CurrentGrid, TopGridData *MetaData,
                         LevelHierarchyEntry *LevelArray[], int level);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);
int CreateSiblingList(HierarchyEntry **Grids, int NumberOfGrids, SiblingGridList *SiblingList,
                      int StaticLevelZero, TopGridData *MetaData, int level);

int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);

int CommunicationInitialize(int *argc, char **argv[]);
int CommunicationFinalize();

int CommunicationPartitionGrid(HierarchyEntry *Grid, int gridnum);
int CommunicationCombineGrids(HierarchyEntry *OldHierarchy, HierarchyEntry **NewHierarchyPointer,
                              FLOAT WriteTime);
void DeleteGridHierarchy(HierarchyEntry *GridEntry);
int OutputPotentialFieldOnly(char *ParameterFile, LevelHierarchyEntry *LevelArray[],
                             HierarchyEntry *TopGrid, TopGridData &MetaData,
                             ExternalBoundary &Exterior,
#ifdef TRANSFER
                             ImplicitProblemABC *ImplicitSolver,
#endif
                             int OutputDM);
int OutputSmoothedDarkMatterOnly(char *ParameterFile, LevelHierarchyEntry *LevelArray[],
                                 HierarchyEntry *TopGrid, TopGridData &MetaData,
                                 ExternalBoundary &Exterior
#ifdef TRANSFER
                                 ,
                                 ImplicitProblemABC *ImplicitSolver
#endif
);
int OutputCoolingTimeOnly(char *ParameterFile, LevelHierarchyEntry *LevelArray[],
                          HierarchyEntry *TopGrid, TopGridData &MetaData, ExternalBoundary &Exterior
#ifdef TRANSFER
                          ,
                          ImplicitProblemABC *ImplicitSolver
#endif
);
int OutputDustTemperatureOnly(char *ParameterFile, LevelHierarchyEntry *LevelArray[],
                              HierarchyEntry *TopGrid, TopGridData &MetaData,
                              ExternalBoundary &Exterior
#ifdef TRANSFER
                              ,
                              ImplicitProblemABC *ImplicitSolver
#endif
);

void CommunicationAbort(int);
void WriteConfigure(FILE *fp);
int FOF(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int WroteData = 1,
        int FOFOnly = FALSE);

#ifdef TASKMAP
int GetNodeFreeMemory(void);
#endif

#ifdef TRANSFER
int RadiativeTransferInitialize(char *ParameterFile, HierarchyEntry &TopGrid, TopGridData &MetaData,
                                ExternalBoundary &Exterior, ImplicitProblemABC *&ImplicitSolver,
                                LevelHierarchyEntry *LevelArray[]);
#endif

#ifdef USE_LCAPERF
void lcaperfInitialize(int max_level);
#endif

void my_exit(int status);
void PrintMemoryUsage(const char *str);

#ifdef SHARED_LIBRARY
#define MAIN_NAME enzo_main
#else
#define MAIN_NAME main
#endif

/***********************************************************************
/
/  PURPOSE:
/    Top-level Enzo entry point (main, or enzo_main under SHARED_LIBRARY).
/    Coordinates runtime initialization, CLI dispatch, restart or fresh
/    problem setup, optional one-shot analysis/export modes, radiative
/    transfer, topology-aware load-balancing calibration, EvolveHierarchy,
/    and instrumentation teardown.
/
/  RUNTIME & MEMORY INVARIANTS:
/    Disables dynamic OpenMP team resizing (omp_set_dynamic(0)) and tunes
/    glibc mallopt (M_MMAP_THRESHOLD = 64 MiB, M_TRIM_THRESHOLD = -1) so
/    temporary AMR allocations stay in user-space arenas rather than
/    triggering mmap/munmap page faults and cross-core TLB shootdowns.
/    Syncs domain boundary conditions and populates RankParticleStore
/    before any analysis, tracer, or evolution step runs.
/
/  ALGORITHM STEPS:
/    Step 1: Initialize MPI/communications, OpenMP/mallopt settings, default
/            timers, task-memory tracking, and build metadata file.
/    Step 2: Parse CLI arguments; load restart/analysis hierarchies via
/            Group_ReadAllData (partitioning a single unsplit top grid on
/            restart) and handle one-shot diagnostic/export flags.
/    Step 3: For fresh runs, call InitializeNew, ingest particles/tracers/
/            star-chemical tables, initialize radiative transfer, attach
/            Python/libyt hooks, and toggle MHD-CT energy mode.
/    Step 4: Discover hardware topology, reset/warm-start level cost
/            models, and calibrate multi-tier MPI latencies when
/            LoadBalancing == 5 and CostModel == 1.
/    Step 5: Advance the hierarchy via EvolveHierarchy inside the
/            EnzoFatalException guard, closing movie files on failure.
/    Step 6: Flush optional MPI/memory/flow trace logs and call my_exit.
/
/  MPI / OPENMP / GPU & EXIT INVARIANTS:
/    Executes collectively across all ranks; ROOT_PROCESSOR writes build
/    info and status banners. Escaping EnzoFatalException triggers
/    CommunicationAbort across all ranks; normal completion calls my_exit.
/
************************************************************************/
int MAIN_NAME(int argc, char *argv[]) {
  int i;

  // Step 1: Initialize communications, OpenMP/mallopt state, timers, and task map.

  CommunicationInitialize(&argc, &argv);

  //#define DEBUG_MPI
#ifdef DEBUG_MPI
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    int impi = 0;
    char hostname[256];
    gethostname(hostname, sizeof(hostname));
    enzo::print("PID {} on {} ready for debugger attach\n", getpid(), hostname);
    fflush(stdout);
    while (impi == 0)
      sleep(5);
  }
#endif

#ifdef USE_GRACKLE
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    grackle_verbose = 1;
  }
#endif

  int int_argc;
  int_argc = argc;

#ifdef USE_MPI
  double t_init0, t_init1;

  t_init0 = MPI_Wtime();
#endif /* USE_MPI */

#ifdef _OPENMP
  omp_set_dynamic(0);
#endif
#ifdef __GLIBC__
  /* Keep temporary AMR particle/grid allocations (< 64 MB) in per-thread
     user-space arenas instead of triggering kernel mmap/munmap page faults
     and cross-core TLB shootdowns. */
  mallopt(M_MMAP_THRESHOLD, 64 * 1024 * 1024);
  mallopt(M_TRIM_THRESHOLD, -1);
#endif

  // Create enzo timer and initialize default timers
  enzo_timer = new enzo_timing::enzo_timer();
  TIMER_REGISTER("CommunicationTranspose");
  TIMER_REGISTER("ComputePotentialFieldLevelZero");
  TIMER_REGISTER("RebuildHierarchy");
  TIMER_REGISTER("SetBoundaryConditions");
  TIMER_REGISTER("SolveHydroEquations");
  TIMER_REGISTER("Total");

#ifdef USE_LCAPERF

  // Initialize lcaperf performance collecting

  lcaperfInitialize(MaximumRefinementLevel);

#endif

  // Task Mapping

  for (i = 0; i < MAX_NUMBER_OF_TASKS; i++) {
    TaskMemory[i] = -1;
  }

#ifdef TASKMAP
  GetNodeFreeMemory();
#endif

  // Begin

#ifdef MPI_INSTRUMENTATION
  Start_Wall_Time = MPI_Wtime();
#endif

  ExternalBoundaryTypeIO = FALSE;
  ExternalBoundaryValueIO = FALSE;

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    FILE *opf;
    opf = fopen("Enzo_Build", "w");
    WriteConfigure(opf);
    fclose(opf);
  }

  // Main declarations

  TopGridData MetaData;
  HierarchyEntry TopGrid;
  ExternalBoundary Exterior;
  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY];

  // Initialize

  int restart = FALSE, OutputAsParticleDataFlag = FALSE, InformationOutput = FALSE,
      HaloFinderOnly = FALSE, WritePotentialOnly = FALSE, SmoothedDarkMatterOnly = FALSE,
      WriteCoolingTimeOnly = FALSE, WriteDustTemperatureOnly = FALSE, project = FALSE,
      ProjectionDimension = INT_UNDEFINED, ProjectionSmooth = FALSE, velanyl = FALSE;
  debug = FALSE;
  enzo::set_debug_all_ranks(false);
  flow_trace_on = FALSE;
  char *ParameterFile = NULL;
  char *myname = argv[0];

  int RegionStart[MAX_DIMENSION], RegionEnd[MAX_DIMENSION], RegionLevel;
  FLOAT RegionStartCoordinates[MAX_DIMENSION], RegionEndCoordinates[MAX_DIMENSION];

  Real Initialdt = 0;

#ifdef FLOW_TRACE
  char pid[MAX_TASK_TAG_SIZE];
  char flow_trace_log[MAX_NAME_LENGTH];
  enzo::format_to_buf(pid, "{:04d}", MyProcessorNumber);
  enzo::copy_str(flow_trace_log, "FlowTrace.");
  enzo::append_str(flow_trace_log, pid);
  flow_trace_fptr = fopen(flow_trace_log, "w");
  flow_trace_level = 0;
  flow_trace_on = TRUE;
#endif

  if (flow_trace_on)
    flow_trace1("ENZO");

#ifdef TRANSFER
  ImplicitProblemABC *ImplicitSolver = NULL;
#endif

  // Reset per-rank MPI instrumentation counters and build rank-tagged perf/trace filenames.
#ifdef MPI_INSTRUMENTATION
  char perfname[MAX_NAME_LENGTH];

  flagging_count = 0;
  moving_count = 0;
  in_count = 0;
  out_count = 0;
  flagging_pct = 0.0;
  moving_pct = 0.0;

  GlobalCommunication = 0.0;
  RecvComm = 0.0;
  WaitComm = 0.0;

  for (i = 0; i < MAX_COUNTERS; i++) {
    timer[i] = 0.0;
    counter[i] = 0;
  }

  enzo::format_to_buf(perfname, "perfdata_{}.{}", NumberOfProcessors, MyProcessorNumber);
  perfname[strlen(perfname)] = '\0';

  enzo::format_to_buf(tracename, "trace_{}.{}", NumberOfProcessors, MyProcessorNumber);
  tracename[strlen(tracename)] = '\0';

#ifdef MPI_TRACE
  tracePtr = fopen(tracename, "w");
  traceMPI = TRUE;
#else
  traceMPI = FALSE;
  tracePtr = NULL;
#endif /* MPI_TRACE */

#endif /* MPI_INSTRUMENTATION */

#ifdef MEM_TRACE
  enzo::format_to_buf(memtracename, "mem_{}.{}", NumberOfProcessors, MyProcessorNumber);
  memtracename[strlen(memtracename)] = '\0';
  memtracePtr = fopen(memtracename, "w");
  traceMEM = TRUE;
#endif /* MEM_TRACE */

  // START

  for (int level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    LevelArray[level] = NULL;
  }

  // Step 2: Parse CLI arguments, load restart/analysis data, and dispatch one-shot modes.

  if (InterpretCommandLine(int_argc, argv, myname, restart, debug, InformationOutput,
                           OutputAsParticleDataFlag, project, ProjectionDimension, ProjectionSmooth,
                           velanyl, &ParameterFile, RegionStart, RegionEnd, RegionStartCoordinates,
                           RegionEndCoordinates, RegionLevel, HaloFinderOnly, WritePotentialOnly,
                           SmoothedDarkMatterOnly, WriteCoolingTimeOnly, WriteDustTemperatureOnly,
                           MyProcessorNumber) == FAIL) {
    if (int_argc == 1) {
      my_exit(EXIT_SUCCESS);
    } else {
      my_exit(EXIT_FAILURE);
    }
  }

  // If we need to read the parameter file as a restart file, do it now

  if (restart || OutputAsParticleDataFlag || InformationOutput || project || velanyl ||
      WritePotentialOnly || WriteCoolingTimeOnly || SmoothedDarkMatterOnly ||
      WriteDustTemperatureOnly) {
    SetDefaultGlobalValues(MetaData);

    if (debug)
      enzo::print("Reading parameter file {}\n", ParameterFile);

    bool ReadParticlesOnly = (HaloFinderOnly == TRUE);
    if (Group_ReadAllData(ParameterFile, &TopGrid, MetaData, &Exterior, &Initialdt,
                          ReadParticlesOnly) == FAIL) {
      if (MyProcessorNumber == ROOT_PROCESSOR)
        enzo::print(stderr, "Error in Group_ReadAllData {}\n", ParameterFile);
      my_exit(EXIT_FAILURE);
    }

#ifdef NEW_PROBLEM_TYPES
    if (ProblemType == -978) {
      CurrentProblemType = select_problem_type(ProblemTypeName);
      /* This gives us the poblem type, but we do not yet have
       our event hooks set up.  When the day comes that event hooks are all
       stored in parameter files, this will not be necessary. */
      CurrentProblemType->InitializeFromRestart(TopGrid, MetaData);
    }
#endif

    // TA: Changed this:
    //    if (!ParallelRootGridIO && restart && TopGrid.NextGridThisLevel == NULL) {
    // thinking that TopGrid.NextGridThisLevel == NULL when was ParallelRootGridIO == 0
    // in the run that wrote this restart dump.
    // Removing it however lets one to restart from a single grid
    // but write parallel root grid io for all new outputs

    if (restart && TopGrid.NextGridThisLevel == NULL && !HaloFinderOnly) {
      int ParallelRootGridIOHold = ParallelRootGridIO;
      if (TopGrid.NextGridThisLevel == NULL && ParallelRootGridIO == TRUE)
        ParallelRootGridIO = FALSE;
      CommunicationPartitionGrid(&TopGrid, 0);  // partition top grid if necessary
      ParallelRootGridIO = ParallelRootGridIOHold;
    }

    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr, "Successfully read ParameterFile {}.\n", ParameterFile);
    }

    AddLevel(LevelArray, &TopGrid, 0);  // recursively add levels
    SyncDomainBoundaryConditions(MetaData.LeftFaceBoundaryCondition,
                                 MetaData.RightFaceBoundaryCondition);
    enzo::particles::RankParticleStore::instance().initialize(MetaData.TopGridRank,
                                                              NumberOfParticleAttributes);
    enzo::particles::RankParticleStore::instance().ingest_hierarchy(LevelArray, 0);
    enzo::particles::RankParticleStore::instance().ensure_next_particle_id_initialized(LevelArray,
                                                                                       &MetaData);
    if (MCTracerParams.Enabled) {
      if (enzo::mctp::RankMCTracerStore::instance().finalize_restart_load(LevelArray, MetaData) ==
          FAIL) {
        ENZO_FAIL("Error finalizing Monte Carlo tracer particles on restart.\n");
      }
    }
    if (restart && enzo::particles::RankStarChemicalTable::instance().read_hdf5_for_restart(
                       ParameterFile) == FAIL) {
      ENZO_FAIL("Error reading star_abundances HDF5 archive on restart.\n");
    }

    // Initialize streaming files if necessary
    InitializeMovieFile(MetaData, TopGrid);
  }

  // Information dump

  if (InformationOutput) {
    OutputLevelInformation(stdout, MetaData, LevelArray);
    my_exit(EXIT_SUCCESS);
  }

  // Output fields as particle data

  if (OutputAsParticleDataFlag) {
    if (OutputAsParticleData(MetaData, LevelArray, RegionStart, RegionEnd, RegionStartCoordinates,
                             RegionEndCoordinates, RegionLevel, "amr.particles") == FAIL)
      my_exit(EXIT_FAILURE);
    else
      my_exit(EXIT_SUCCESS);
  }

  // Project 3D field to 2D plane

  if (project == 1) {
    if (ProjectToPlane(MetaData, LevelArray, RegionStart, RegionEnd, RegionStartCoordinates,
                       RegionEndCoordinates, RegionLevel, ProjectionDimension, "amr.project",
                       ProjectionSmooth, &Exterior) == FAIL)
      my_exit(EXIT_FAILURE);
    else
      my_exit(EXIT_SUCCESS);
  }

  int dim, dim1, dim2;
  char proj_name[100];
  if (project == 2) {
    dim1 = (ProjectionDimension == -1) ? 0 : ProjectionDimension;
    dim2 = (ProjectionDimension == -1) ? MetaData.TopGridRank : ProjectionDimension + 1;
    for (dim = dim1; dim < dim2; dim++) {
      enzo::format_to_buf(proj_name, "project_{:04d}_{:c}.h5", MetaData.CycleNumber,
                          (std::int32_t)(120 + dim));
      if (MyProcessorNumber == ROOT_PROCESSOR)
        enzo::print("ProjectToPlane: dimension {}.  Output {}\n", dim, proj_name);
      if (ProjectToPlane2(ParameterFile, TopGrid, MetaData, LevelArray, RegionStart, RegionEnd,
                          RegionStartCoordinates, RegionEndCoordinates, RegionLevel, dim, proj_name,
                          ProjectionSmooth,
#ifdef TRANSFER
                          ImplicitSolver,
#endif
                          &Exterior) == FAIL)
        my_exit(EXIT_FAILURE);
      else
        my_exit(EXIT_SUCCESS);
    }  // ENDFOR dim
  }

  if (HaloFinderOnly) {
    InlineHaloFinder = TRUE;
    HaloFinderSubfind = FALSE;
    FOF(&MetaData, LevelArray, TRUE, TRUE);
    my_exit(EXIT_SUCCESS);
  }

  // Single-shot derived-field outputs; each writes its product and exits without evolving.
  if (WritePotentialOnly) {
    OutputPotentialFieldOnly(ParameterFile, LevelArray, &TopGrid, MetaData, Exterior,
#ifdef TRANSFER
                             ImplicitSolver,
#endif
                             SmoothedDarkMatterOnly);
    my_exit(EXIT_SUCCESS);
  }

  if (SmoothedDarkMatterOnly) {
    OutputSmoothedDarkMatterOnly(ParameterFile, LevelArray, &TopGrid, MetaData, Exterior
#ifdef TRANSFER
                                 ,
                                 ImplicitSolver
#endif
    );
    my_exit(EXIT_SUCCESS);
  }

  if (WriteCoolingTimeOnly) {
    OutputCoolingTimeOnly(ParameterFile, LevelArray, &TopGrid, MetaData, Exterior
#ifdef TRANSFER
                          ,
                          ImplicitSolver
#endif
    );
    my_exit(EXIT_SUCCESS);
  }

  if (WriteDustTemperatureOnly) {
    OutputDustTemperatureOnly(ParameterFile, LevelArray, &TopGrid, MetaData, Exterior
#ifdef TRANSFER
                              ,
                              ImplicitSolver
#endif
    );
    my_exit(EXIT_SUCCESS);
  }

  /* Do vector analysis */

  if (velanyl) {
    VelAnyl = 1;
    //   RebuildHierarchy(&MetaData, LevelArray, 0);

    //     for (int level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    //       HierarchyEntry **Grids;
    //       int NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);
    //       if (LevelArray[level] != NULL) {
    // 	/* Initialize the chaining mesh used in the FastSiblingLocator. */

    // 	ChainingMeshStructure ChainingMesh;
    // 	FastSiblingLocatorInitialize(&ChainingMesh, MetaData.TopGridRank,
    // 				     MetaData.TopGridDims);
    // 	SiblingGridList *SiblingList = new SiblingGridList[NumberOfGrids];
    // 	if (SiblingList == NULL) {
    // 	  fprintf(stderr, "Error allocating SiblingList\n");
    // 	  return FAIL;
    // 	}

    // 	/* Add all the grids to the chaining mesh. */

    // 	for (int grid1 = 0; grid1 < NumberOfGrids; grid1++)
    // 	  Grids[grid1]->GridData->FastSiblingLocatorAddGrid(&ChainingMesh);

    // 	/* For each grid, get a list of possible siblings from the chaining mesh. */

    // 	for (int grid1 = 0; grid1 < NumberOfGrids; grid1++)
    // 	  if (Grids[grid1]->GridData->FastSiblingLocatorFindSiblings(
    // 					   &ChainingMesh, &SiblingList[grid1],
    // 					   MetaData.LeftFaceBoundaryCondition,
    // 					   MetaData.RightFaceBoundaryCondition) == FAIL) {
    // 	    fprintf(stderr, "Error in grid->FastSiblingLocatorFindSiblings.\n");
    // 	    return FAIL;
    // 	  }

    // 	/* Clean up the chaining mesh. */

    // 	FastSiblingLocatorFinalize(&ChainingMesh);

    // 	if (SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, &MetaData,
    // 				  &Exterior, LevelArray[level]) == FAIL) {
    // 	  printf("error setboundary");
    // 	}
    //       }
    //     }

    //     if (Group_WriteAllData(MetaData.DataDumpName, MetaData.DataDumpNumber-1,
    //                      &TopGrid, MetaData,
    // #ifdef TRANSFER
    //                      ImplicitSolver,
    // #endif
    //                      &Exterior) == FAIL) {
    //       fprintf(stderr, "Error in WriteAllData.\n");
    //       return FAIL;
    //     }
    //     my_exit(EXIT_SUCCESS);
  }

  // Step 3: Initialize a fresh run, radiative transfer, script hooks, and MHD-CT energy mode.

  PrintMemoryUsage("Call initialize");
  if (restart && enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
    enzo::particles::RankParticleStore::instance().require_on_device(
        0, enzo::target::AccessMode::kReadOnly);
  }
  double omp_prof_init_t0 = enzo_omp::profile_enabled() ? enzo_omp::profile_wtime() : 0.0;

  if (!restart) {
    if (InitializeNew(ParameterFile, TopGrid, MetaData, Exterior, &Initialdt) == FAIL) {
      if (MyProcessorNumber == ROOT_PROCESSOR)
        enzo::print(stderr, "Error in Parameter File {}.\n", ParameterFile);
      my_exit(EXIT_FAILURE);
    } else {
      SyncDomainBoundaryConditions(MetaData.LeftFaceBoundaryCondition,
                                   MetaData.RightFaceBoundaryCondition);
      if (MyProcessorNumber == ROOT_PROCESSOR)
        enzo::print(stderr, "Successfully read in parameter file {}.\n", ParameterFile);
      //      Exterior.Prepare(TopGrid.GridData);
      AddLevel(LevelArray, &TopGrid, 0);  // recursively add levels
      SyncDomainBoundaryConditions(MetaData.LeftFaceBoundaryCondition,
                                   MetaData.RightFaceBoundaryCondition);
      enzo::particles::RankParticleStore::instance().initialize(MetaData.TopGridRank,
                                                                NumberOfParticleAttributes);
      enzo::particles::RankParticleStore::instance().ingest_hierarchy(LevelArray, 0);
      enzo::particles::RankParticleStore::instance().ensure_next_particle_id_initialized(LevelArray,
                                                                                         &MetaData);
      if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
        enzo::particles::RankParticleStore::instance().require_on_device(
            0, enzo::target::AccessMode::kReadOnly);
      }
      enzo::particles::RankStarChemicalTable::instance().reconcile_after_initial_partition();
      if (MCTracerParams.Enabled) {
        if (enzo::mctp::RankMCTracerStore::instance().seed_initial_tracers(LevelArray, MetaData) ==
            FAIL) {
          ENZO_FAIL("Error seeding initial Monte Carlo tracer particles.\n");
        }
      }
    }

#ifdef USE_MPI
    CommunicationBarrier();
    t_init1 = MPI_Wtime();
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(stderr, "INITIALIZATION TIME = {:16.8e}\n", (t_init1 - t_init0));
    CommunicationBarrier();
#endif /* USE_MPI */
  }

  /* Initialize the radiative transfer */

#ifdef TRANSFER
  if (RadiativeTransferInitialize(ParameterFile, TopGrid, MetaData, Exterior, ImplicitSolver,
                                  LevelArray) == FAIL) {
    enzo::print(stderr, "Error in RadiativeTransferInitialize.\n");
    my_exit(EXIT_FAILURE);
  }
#endif

  PrintMemoryUsage("Call evolve hierarchy");

#ifdef USE_PYTHON
  // We initialize our Python interface now
  if (debug)
    enzo::print(stdout, "Initializing Python interface\n");
  InitializePythonInterface(argc, argv);
#endif

#ifdef USE_LIBYT
  // libyt handles the python initialization for us
  if (debug)
    enzo::print(stdout, "Initializing libyt interface\n");
  InitializeLibytInterface(argc, argv);
#endif

  MHDCT_EnergyToggle(TopGrid, MetaData, &Exterior, LevelArray);

  // Step 4: Initialize hardware topology, clean cold-start Kalman/straggler state, and run the
  // gated < 5 ms concurrent multi-tier communication calibration when LoadBalancing == 5 and
  // CostModel == 1.
  {
    const auto &lb_cfg = enzo::lb::GlobalLoadBalanceConfig();
    const auto &hw_topo = enzo::topo::DiscoverHardwareTopology(
        lb_cfg.ranks_per_numa, lb_cfg.nodes_per_switch, lb_cfg.switches_per_group,
        /*force_rediscover=*/true);
    enzo::lb::ResetAllLevelCostModels();
    int warmed_levels = 0;
    if (LoadBalancing == 5 && enzo::lb::EffectiveLoadBalanceCostModel(lb_cfg) == 1) {
      warmed_levels = enzo::lb::WarmStartAllLevelCostModelsFromHierarchy(
          LevelArray, MaximumRefinementLevel, NumberOfProcessors, enzo_omp::max_threads(),
          hw_topo.gpu_active);
    }
    const bool calibrate_mpi =
        (LoadBalancing == 5 && enzo::lb::EffectiveLoadBalanceCostModel(lb_cfg) == 1 &&
         NumberOfProcessors > 1);
    enzo::topo::CalibrateTopologyTiers(hw_topo, enzo::topo::GlobalTierCommModel(), calibrate_mpi);
    if (LoadBalancing == 5 && lb_cfg.verbosity >= 1 && MyProcessorNumber == ROOT_PROCESSOR) {
      const auto &cm = enzo::topo::GlobalTierCommModel();
      const auto &ws_db = enzo::lb::KalmanWarmStartDatabase::instance();
      enzo::print(
          "EnzoTopology: ranks={} (numas={}, nodes={}, switches={}, groups={}, gpu={}), "
          "CostModel={}, pre_place={}, imb_tol={:.3f}, calibrated={}, warm_start_levels={} "
          "(db_entries={})\n",
          hw_topo.num_ranks, hw_topo.num_numas, hw_topo.num_nodes, hw_topo.num_switches,
          hw_topo.num_groups, hw_topo.gpu_active ? 1 : 0,
          enzo::lb::EffectiveLoadBalanceCostModel(lb_cfg), lb_cfg.pre_place_rebuild,
          lb_cfg.imbalance_tolerance, cm.calibrated ? 1 : 0, warmed_levels,
          static_cast<int>(ws_db.size()));
    }
  }

  // Step 5: Advance the hierarchy in EvolveHierarchy under the fatal-exception abort guard.
  if (enzo_omp::profile_enabled()) {
    enzo_omp::profile_add(enzo_omp::PROF_INIT_TOTAL, 0,
                          enzo_omp::profile_wtime() - omp_prof_init_t0);
  }
  if (debug)
    enzo::print(stderr, "INITIALDT ::::::::::: {:16.8e}\n", Initialdt);
  try {
    if (EvolveHierarchy(TopGrid, MetaData, &Exterior,
#ifdef TRANSFER
                        ImplicitSolver,
#endif
                        LevelArray, Initialdt) == FAIL) {
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print(stderr, "Error in EvolveHierarchy.\n");
      }
      // Close the streaming files
      if (MovieSkipTimestep != INT_UNDEFINED) {
        enzo::print(stderr, "Closing movie file.\n");
        MetaData.AmiraGrid.AMRHDF5Close();
        MetaData.AmiraGrid.AMRHDF5CloseSeparateParticles();
      }
      my_exit(EXIT_FAILURE);
    } else {
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print(stderr, "Successful run, exiting.\n");
      }
    }
  } catch (EnzoFatalException &) {
    enzo::print(stderr, "Failure reported on processor {}\n", MyProcessorNumber);
    CommunicationAbort(EXIT_FAILURE);
  }

  if (flow_trace_on)
    flow_trace2("ENZO");

  // Step 6: Flush optional MPI/memory/flow instrumentation logs and exit cleanly.

#ifdef MPI_INSTRUMENTATION

  End_Wall_Time = MPI_Wtime();
  WallTime = End_Wall_Time - Start_Wall_Time;

  filePtr = fopen(perfname, "w");
  enzo::print(filePtr, "Elapsed wall time:                   {:12.6e}\n", WallTime);
  enzo::print(filePtr, "Communication time:                  {:12.6e}\n", CommunicationTime);
  enzo::print(filePtr, "Global communication time:           {:12.6e}\n", GlobalCommunication);
  enzo::print(filePtr, "Receive communication time:          {:12.6e}\n", RecvComm);
  enzo::print(filePtr, "Waiting communication time:          {:12.6e}\n", WaitComm);

  enzo::print(filePtr, "\n\n");
  enzo::print(filePtr, "Transferring region       ({:8d} times) {:12.6e}\n", counter[5], timer[5]);
  enzo::print(filePtr, "Sending particles         ({:8d} times) {:12.6e}\n", counter[7], timer[7]);
  enzo::print(filePtr, "Transferring particles    ({:8d} times) {:12.6e}\n", counter[9], timer[9]);
  enzo::print(filePtr, "Transferring Fluxes       ({:8d} times) {:12.6e}\n", counter[12],
              timer[12]);
  enzo::print(filePtr, "ShareGrids                ({:8d} times) {:12.6e}\n", counter[13],
              timer[13]);
  enzo::print(filePtr, "Transpose                 ({:8d} times) {:12.6e}\n", counter[14],
              timer[14]);
  enzo::print(filePtr, "BroadcastValue            ({:8d} times) {:12.6e}\n", counter[15],
              timer[15]);
  enzo::print(filePtr, "MinValue                  ({:8d} times) {:12.6e}\n", counter[16],
              timer[16]);
  enzo::print(filePtr, "UpdateStarParticleCount   ({:8d} times) {:12.6e}\n", counter[11],
              timer[11]);

  enzo::print(filePtr, "\n\n");
  // Rebuild/LB stats: timer[3]=LB ratio, timer[6,8,10]=transfer sizes, timer[5,7,9]=durations.
  enzo::print(filePtr, "RebuildHierarchy          ({:8d} times) {:12.6e}\n", counter[1], timer[1]);
  enzo::print(filePtr, "RebuildHierarchy interval ({:8d} times) {:12.6e}\n", counter[0], timer[0]);
  enzo::print(filePtr, "Load balancing            ({:8d} times) {:12.6e}\n", counter[2], timer[2]);
  enzo::print(filePtr, "Region transfer size      ({:8d} times) {:12.6e}\n", counter[5], timer[6]);
  enzo::print(filePtr, "Particles sent            ({:8d} times) {:12.6e}\n", counter[7], timer[8]);
  enzo::print(filePtr, "Particle transfer size    ({:8d} times) {:12.6e}\n", counter[9], timer[10]);

  enzo::print(filePtr, "\n\n");
  enzo::print(filePtr, "Number of load balancing calls {}/{} (LOAD_BALANCE_RATIO={:f})\n",
              counter[3], counter[2], timer[3]);
  enzo::print(filePtr, "Number of flagging cells  ({:8d} times) {:12.6e}\n", counter[4], timer[4]);

  enzo::print(filePtr, "\n\n");

  if (flagging_count != 0)
    enzo::print(filePtr, "Average percentage of flagging cells {:12.6e}(= {:12.6e}/{})\n",
                flagging_pct / flagging_count, flagging_pct, flagging_count);
  else
    enzo::print(filePtr, "Average percentage of flagging cells 0\n");

  if (moving_count != 0)
    enzo::print(filePtr, "Average percentage of moving cells   {:12.6e}(= {:12.6e}/{})\n",
                moving_pct / moving_count, moving_pct, moving_count);
  else
    enzo::print(filePtr, "Average percentage of moving cells 0\n");

  fclose(filePtr);

#ifdef MPI_TRACE
  fclose(tracePtr);
#endif /* MPI_TRACE */

#endif /* MPI_INSTRUMENTATION */

#ifdef MEM_TRACE
  fclose(memtracePtr);
#endif /* MEM_TRACE */

#ifdef FLOW_TRACE
  fclose(flow_trace_fptr);
#endif

  my_exit(EXIT_SUCCESS);
}

// Finalize optional Python/libyt hooks and terminate with status. On EXIT_SUCCESS,
// rank 0 logs exit, shuts down RankParticleStore, calls CommunicationFinalize(),
// and exits cleanly; EXIT_FAILURE or unknown status logs to stderr, raises
// ENZO_FAIL, and aborts all MPI ranks via CommunicationAbort(status).
void my_exit(int status) {
#ifdef USE_PYTHON
  FinalizePythonInterface();
#endif

#ifdef USE_LIBYT
  FinalizeLibytInterface();
#endif

  if (status == EXIT_SUCCESS) {
    if (MyProcessorNumber == 0) {
      enzo::print(stdout, "{}:{} Exiting.\n", __FILE__, __LINE__);
    }

    enzo::particles::RankParticleStore::instance().shutdown();
    enzo::graph::shutdown_backend();
    CommunicationFinalize();

    exit(status);

  } else if (status == EXIT_FAILURE) {
    enzo::print(stderr, "{}:{} {} ABORT ON EXIT_FAILURE!\n", __FILE__, __LINE__, MyProcessorNumber);

    ENZO_FAIL("my_exit has been called.");
    CommunicationAbort(status);

  } else {
    enzo::print(stderr, "{}:{} {} ABORT ON UNKNOWN EXIT VALUE {}!\n", __FILE__, __LINE__,
                MyProcessorNumber, status);

    ENZO_FAIL("my_exit has been called without a known exit value.");
    CommunicationAbort(status);
  }
}
