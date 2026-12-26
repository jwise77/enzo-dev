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
#include "lb/EnzoCostModel.h"
#include "lb/EnzoLoadBalanceConfig.h"
#include "lb/EnzoTopology.h"
#include "particles/RankParticleStore.h"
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

int ReadAllData(char *filename, HierarchyEntry *TopGrid, TopGridData &tgd,
                ExternalBoundary *Exterior, Real *Inititaldt);
int Group_ReadAllData(char *filename, HierarchyEntry *TopGrid, TopGridData &tgd,
                      ExternalBoundary *Exterior, Real *Initialdt, bool ReadParticlesOnly = false);

int MHDCT_EnergyToggle(HierarchyEntry &TopGrid, TopGridData &MetaData, ExternalBoundary *Exterior,
                       LevelHierarchyEntry *LevelArray[]);

int EvolveHierarchy(HierarchyEntry &TopGrid, TopGridData &tgd, ExternalBoundary *Exterior,
#ifdef TRANSFER
                    ImplicitProblemABC *ImplicitSolver,
#endif
                    LevelHierarchyEntry *Array[], Real Initialdt);

void ExtractSection(HierarchyEntry &TopGrid, TopGridData &tgd, LevelHierarchyEntry *Array[],
                    ExternalBoundary *Exterior, int ExtractStart[], int ExtractEnd[],
                    FLOAT ProjectStartCoordinates[], FLOAT ProjectEndCoordinates[],
                    int ExtractLevel);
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
                         int &extract, int &InformationOutput, int &OutputAsParticleDataFlag,
                         int &project, int &ProjectionDimension, int &ProjectionSmooth,
                         int &velanyl, char *ParameterFile[], int RegionStart[], int RegionEnd[],
                         FLOAT RegionStartCoordinates[], FLOAT RegionEndCoordinates[], int &Level,
                         int &HaloFinderOnly, int &WritePotentialOnly, int &SmoothedDarkMatterOnly,
                         int &WriteCoolingTimeOnly, int &WriteDustTemperatureOnly,
                         int MyProcessorNumber);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);
int SetDefaultGlobalValues(TopGridData &MetaData);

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

//  ENZO Main Program

#ifdef SHARED_LIBRARY
#define MAIN_NAME enzo_main
#else
#define MAIN_NAME main
#endif

int MAIN_NAME(int argc, char *argv[]) {
  int i;

  // Initialize Communications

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

#ifdef OOC_BOUNDARY
  ExternalBoundaryIO = TRUE;
  ExternalBoundaryTypeIO = FALSE;
  ExternalBoundaryValueIO = FALSE;
#else
  ExternalBoundaryIO = FALSE;
  ExternalBoundaryTypeIO = FALSE;
  ExternalBoundaryValueIO = FALSE;
#endif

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
  extract = FALSE;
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

  // Interpret command-line arguments

  if (InterpretCommandLine(int_argc, argv, myname, restart, debug, extract, InformationOutput,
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

  const double startup_prof_t0 = enzo_omp::profile_enabled() ? enzo_omp::profile_wtime() : 0.0;
  double startup_prof_t_read = 0.0;
  double startup_prof_t_ingest = 0.0;

  if (restart || OutputAsParticleDataFlag || extract || InformationOutput || project || velanyl ||
      WritePotentialOnly || WriteCoolingTimeOnly || SmoothedDarkMatterOnly ||
      WriteDustTemperatureOnly) {
    SetDefaultGlobalValues(MetaData);

    if (debug)
      enzo::print("Reading parameter file {}\n", ParameterFile);

    // First expect to read in packed-HDF5

#ifdef USE_HDF5_GROUPS
    bool ReadParticlesOnly = (HaloFinderOnly == TRUE);
    if (Group_ReadAllData(ParameterFile, &TopGrid, MetaData, &Exterior, &Initialdt,
                          ReadParticlesOnly) == FAIL) {
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print(stderr, "Error in Group_ReadAllData {}\n", ParameterFile);
        enzo::print(stderr, "Probably not in a packed-HDF5 format. Trying other read routines.\n");
      }
#endif
      // If not packed-HDF5, then try usual HDF5 or HDF4
      if (ReadAllData(ParameterFile, &TopGrid, MetaData, &Exterior, &Initialdt) == FAIL) {
        if (MyProcessorNumber == ROOT_PROCESSOR)
          enzo::print(stderr, "Error in ReadAllData {}.\n", ParameterFile);
        my_exit(EXIT_FAILURE);
      }
#ifdef USE_HDF5_GROUPS
    }
#endif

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
    const double startup_prof_t1 = enzo_omp::profile_enabled() ? enzo_omp::profile_wtime() : 0.0;
    startup_prof_t_read = startup_prof_t1 - startup_prof_t0;

    AddLevel(LevelArray, &TopGrid, 0);  // recursively add levels
    SyncDomainBoundaryConditions(MetaData.LeftFaceBoundaryCondition,
                                 MetaData.RightFaceBoundaryCondition);
    enzo::particles::RankParticleStore::instance().initialize(MetaData.TopGridRank,
                                                              NumberOfParticleAttributes);
    enzo::particles::RankParticleStore::instance().ingest_hierarchy(LevelArray, 0);
    enzo::particles::RankParticleStore::instance().ensure_next_particle_id_initialized(LevelArray,
                                                                                       &MetaData);

    // Initialize streaming files if necessary
    InitializeMovieFile(MetaData, TopGrid);
    if (enzo_omp::profile_enabled()) {
      startup_prof_t_ingest = enzo_omp::profile_wtime() - startup_prof_t1;
    }
  }

  // Information dump

  if (InformationOutput) {
    OutputLevelInformation(stdout, MetaData, LevelArray);
    my_exit(EXIT_SUCCESS);
  }

  // Extract a grid subsection (doesn't return)

  if (extract) {
    ExtractSection(TopGrid, MetaData, LevelArray, &Exterior, RegionStart, RegionEnd,
                   RegionStartCoordinates, RegionEndCoordinates, RegionLevel);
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

  // Normal start: Open and read parameter file

  PrintMemoryUsage("Call initialize");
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

  // Initialize hardware topology, clean cold-start Kalman/straggler state, and run the gated
  // < 5 ms concurrent multi-tier communication calibration when LoadBalancing == 5 & CostModel == 1.
  {
    const auto &lb_cfg = enzo::lb::GlobalLoadBalanceConfig();
    const auto &hw_topo = enzo::topo::DiscoverHardwareTopology(
        lb_cfg.ranks_per_numa, lb_cfg.nodes_per_switch, lb_cfg.switches_per_group,
        /*force_rediscover=*/true);
    enzo::lb::ResetAllLevelCostModels();
    const bool calibrate_mpi =
        (LoadBalancing == 5 && enzo::lb::EffectiveLoadBalanceCostModel(lb_cfg) == 1 &&
         NumberOfProcessors > 1);
    enzo::topo::CalibrateTopologyTiers(hw_topo, enzo::topo::GlobalTierCommModel(), calibrate_mpi);
    if (LoadBalancing == 5 && lb_cfg.verbosity >= 1 && MyProcessorNumber == ROOT_PROCESSOR) {
      const auto &cm = enzo::topo::GlobalTierCommModel();
      enzo::print(
          "EnzoTopology: ranks={} (numas={}, nodes={}, switches={}, groups={}, gpu={}), "
          "CostModel={}, pre_place={}, imb_tol={:.3f}, calibrated={}\n",
          hw_topo.num_ranks, hw_topo.num_numas, hw_topo.num_nodes, hw_topo.num_switches,
          hw_topo.num_groups, hw_topo.gpu_active ? 1 : 0,
          enzo::lb::EffectiveLoadBalanceCostModel(lb_cfg), lb_cfg.pre_place_rebuild,
          lb_cfg.imbalance_tolerance, cm.calibrated ? 1 : 0);
      enzo::print(
          "CalibrateTopologyTiers: alpha_us=[{:.2f}, {:.2f}, {:.2f}, {:.2f}, {:.2f}], "
          "gamma_stage={:.2e}, bw_GBs=[{:.2f}, {:.2f}, {:.2f}, {:.2f}, {:.2f}]\n",
          cm.alpha(1) * 1.0e6, cm.alpha(2) * 1.0e6, cm.alpha(3) * 1.0e6, cm.alpha(4) * 1.0e6,
          cm.alpha(5) * 1.0e6, cm.gamma_stage_sec_per_byte,
          1.0e-9 / std::max(1.0e-15, cm.gamma(1)), 1.0e-9 / std::max(1.0e-15, cm.gamma(2)),
          1.0e-9 / std::max(1.0e-15, cm.gamma(3)), 1.0e-9 / std::max(1.0e-15, cm.gamma(4)),
          1.0e-9 / std::max(1.0e-15, cm.gamma(5)));
    }
  }

  // Call the main evolution routine
  const double startup_prof_t_evolve0 =
      enzo_omp::profile_enabled() ? enzo_omp::profile_wtime() : 0.0;
  if (enzo_omp::profile_enabled()) {
    const double t_init_rt = startup_prof_t_evolve0 - omp_prof_init_t0;
    enzo_omp::profile_add(enzo_omp::PROF_INIT_TOTAL, 0, t_init_rt);
#ifdef USE_MPI
    double loc_st[3] = {startup_prof_t_read, startup_prof_t_ingest, t_init_rt};
    double max_st[3] = {0.0, 0.0, 0.0};
    MPI_Reduce(loc_st, max_st, 3, MPI_DOUBLE, MPI_MAX, ROOT_PROCESSOR, MPI_COMM_WORLD);
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print("[STARTUP_PROF] max_rank: read_all={:.3f}s ingest={:.3f}s init_rt_topo={:.3f}s "
                  "(r0: {:.3f}s / {:.3f}s / {:.3f}s)\n",
                  max_st[0], max_st[1], max_st[2], loc_st[0], loc_st[1], loc_st[2]);
    }
#else
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print("[STARTUP_PROF] read_all={:.3f}s ingest={:.3f}s init_rt_topo={:.3f}s\n",
                  startup_prof_t_read, startup_prof_t_ingest, t_init_rt);
    }
#endif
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

  // Terminate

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

void my_exit(int status) {
  // Exit gracefully if successful; abort on error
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
