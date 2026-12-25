/***********************************************************************
/
/  READ IN THE DATA HIERARCHY (DATA & RESTART DUMP)
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:  Alexei Kritsuk, Jan 2004 now reads RandomForcing fields //AK
/  modified2:  Robert Harkness, Jan 2006
/              Read Unigrid Grid-to-MPI task map
/              This is necessary only for ultra-large grids on
/              node memory challenged systems
/  modified3:  Robert Harkness, Jan 2007
/              For in-core driver
/  modified4:  Michael Kuhlen, October 2010, HDF5 hierarchy
/
/  PURPOSE:
/
************************************************************************/

// This function reads in the data hierarchy (TopGrid)

#include <hdf5.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <map>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "RepartitionRootGrids.h"

extern std::map<HierarchyEntry *, int> OriginalGridID;
#ifdef USE_HDF5_GROUPS
extern std::map<HierarchyEntry *, int> OriginalTaskID;
#endif

/* function prototypes */

static int ReadDataGridCounter = 0;

namespace {
inline bool ReadGridPointerLine(FILE *fptr, const char *field_name, int &grid_id, int &next_id) {
  char line[MAX_LINE_LENGTH];
  while (fgets(line, sizeof(line), fptr) != NULL) {
    const char *p = line;
    while (*p == ' ' || *p == '\t')
      ++p;
    if (*p == '\n' || *p == '\r' || *p == '\0')
      continue;
    const char prefix[] = "Pointer: Grid[";
    if (std::strncmp(p, prefix, sizeof(prefix) - 1) != 0)
      return false;
    p += sizeof(prefix) - 1;
    if (enzo::scan_values(p, grid_id) != 1)
      return false;
    const char *arrow = std::strstr(p, "]->");
    if (arrow == NULL)
      return false;
    p = arrow + 3;
    const std::size_t flen = std::strlen(field_name);
    if (std::strncmp(p, field_name, flen) != 0)
      return false;
    p += flen;
    while (*p == ' ' || *p == '\t')
      ++p;
    if (*p != '=')
      return false;
    return enzo::scan_values(p + 1, next_id) == 1;
  }
  return false;
}
}  // namespace

int Group_ReadDataHierarchy(FILE *fptr, hid_t Hfile_id, HierarchyEntry *Grid, TopGridData &MetaData,
                            int GridID, HierarchyEntry *ParentGrid, hid_t file_id,
                            int NumberOfRootGrids, int *RootGridProcessors, bool ReadParticlesOnly,
                            FILE *log_fptr, int InitialLBNumGrids, const int *InitialLBProcessors) {
  int TestGridID = 0, NextGridThisLevelID = 0, NextGridNextLevelID = 0;
  int Task = 0;

  char DataFilename[MAX_LINE_LENGTH];
  for (int i = 0; i < MAX_LINE_LENGTH; i++)
    DataFilename[i] = 0;

  if (HierarchyFileInputFormat == 1) {
    /* Read header info for this grid */

    if (enzo::fscan_param_line(fptr, "Grid", TestGridID) != 1) {
      ENZO_VFAIL("Error reading Grid # in grid {}.\n", GridID)
    }
    if (TestGridID != GridID) {
      ENZO_VFAIL("Unexpected GridID = {} while reading grid {}.\n", TestGridID, GridID)
    }

    enzo::fscan_param_line(fptr, "Task", Task);
  }

  /* Create new grid and fill out hierarchy entry. */

  Grid->GridData = new grid;
  Grid->NextGridThisLevel = NULL;
  Grid->NextGridNextLevel = NULL;
  Grid->ParentGrid = ParentGrid;

  if (HierarchyFileInputFormat % 2 == 0) {
    TestGridID = GridID;

    Grid->GridData->ReadHierarchyInformationHDF5(Hfile_id, TestGridID, Task, NextGridThisLevelID,
                                                 NextGridNextLevelID, DataFilename, log_fptr);
  }

  Task = Task % NumberOfProcessors;
  //  if ( MyProcessorNumber == 0 )
  //    fprintf(stderr, "Reading Grid %" ISYM" assigned to Task %" ISYM"\n", TestGridID, Task);

#ifdef SINGLE_HDF5_OPEN_ON_INPUT

  // Explicit task mapping cannot be used if SINGLE_HDF5_OPEN_ON_INPUT is in effect

#ifdef ENABLE_TASKMAP
  ENZO_FAIL("Task map cannot be used with SINGLE_HDF5_OPEN_ON_INPUT!\n");
#endif

  // Use grid-to-processor mapping from last dump

  //  if ( MyProcessorNumber == 0 )
  //    fprintf(stderr, "Using dumped task assignment: GridID = %" ISYM"  MPI Task = %" ISYM"\n", GridID, Task);

  Grid->GridData->SetProcessorNumber(Task);

#else

#ifdef ENABLE_TASKMAP

  //  if ( MyProcessorNumber == 0 )
  //    fprintf(stderr, "Task map assignment: GridID = %" ISYM"  MPI Task = %" ISYM"\n", GridID, TaskMap[GridID-1]);

  Grid->GridData->SetProcessorNumber(TaskMap[GridID - 1]);

#else

  // Use grid-to-processor mapping from last dump (or simple cyclic map)

  //  if ( MyProcessorNumber == 0 )
  //    fprintf(stderr, "Using dumped task assignment: GridID = %" ISYM"  MPI Task = %" ISYM"\n", GridID, Task);

  if (InitialLBProcessors != NULL && GridID >= 1 && GridID <= InitialLBNumGrids) {
    // Use pre-read memory-balanced & parent-locality-preserving hierarchy distribution.
    Task = InitialLBProcessors[GridID - 1];
  } else {
    /* If requested, reset the grid processors. */

    if (ResetLoadBalancing) {
      if (GridID <= NumberOfRootGrids) {
        Task = (GridID - 1) % NumberOfProcessors;
      } else {
        Task = ParentGrid->GridData->ReturnProcessorNumber();
      }
    }

    // If provided Hilbert-curve load balancing of root grids, use these instead.
    if ((LoadBalancing == 4 || LoadBalancing == 5) && RootGridProcessors != NULL) {
      if (GridID <= NumberOfRootGrids) {
        Task = RootGridProcessors[GridID - 1];
      } else if (StaticRefineRegionLevel[0] == INT_UNDEFINED) {
        // Load the child on the same processor as its parent only if
        // it's not a zoom-in calculation
        Task = ParentGrid->GridData->ReturnProcessorNumber();
      }
    }
  }

  Grid->GridData->SetProcessorNumber(Task);

#endif

#endif /* SINGLE OPEN */

  int NewProc = ReadDataGridCounter % NumberOfProcessors;

#ifdef USE_CYCLIC_CPU_DISTRIBUTION

  Grid->GridData->SetProcessorNumber(NewProc);

  if (MyProcessorNumber == 0)
    enzo::print(stderr,
                "TASKMAP DISABLED: Grid->Processor assignment:  GridID = {}  MPI Task = {}\n",
                GridID, NewProc);

#endif

#ifdef USE_PERMUTED_CPU_DISTRIBUTION

  Grid->GridData->SetProcessorNumber(ProcMap);

  if (MyProcessorNumber == 0)
    enzo::print(stderr,
                "TASKMAP DISABLED: Grid->Processor assignment:  GridID = {}  MPI Task = {}\n",
                GridID, ProcMap);

#endif

  if (!LoadGridDataAtStart) {
    // For stand alone analysis tools,
    // use the cyclic method, since there is no mapping between
    // the original data distribution, and the current
    // number of processors
    Grid->GridData->SetProcessorNumber(NewProc);
  }

  ReadDataGridCounter++;

  if (RepartitionRootGridsOnRestart == TRUE && ParentGrid == NULL && LoadGridDataAtStart &&
      !RandomForcing && !MCTracerParams.Enabled && !ReadParticlesOnly &&
      MetaData.TopGridRank == 3) {
    enzo::io::ValidateRepartitionRootGridsConfig(Grid->GridData);
  }

  /* Read grid data for this grid. */
  const bool defer_root_data = (RepartitionRootGridsOnRestart == TRUE && ParentGrid == NULL &&
                                LoadGridDataAtStart && !RandomForcing && !MCTracerParams.Enabled &&
                                !ReadParticlesOnly && MetaData.TopGridRank == 3);

  /* We pass in the global here as a parameter to the function */
  if (LoadGridDataAtStart && !defer_root_data) {
    if (Grid->GridData->Group_ReadGrid(fptr, GridID, file_id, DataFilename, TRUE, TRUE,
                                       ReadParticlesOnly
#ifdef NEW_GRID_IO
                                       ,
                                       CheckpointRestart
#endif
                                       ) == FAIL) {
      ENZO_VFAIL("Error in grid->Group_ReadGrid (grid {}).\n", GridID)
    }
  } else {
    if (Grid->GridData->Group_ReadGrid(fptr, GridID, file_id, DataFilename, TRUE, FALSE) == FAIL) {
      ENZO_VFAIL("Error in grid->Group_ReadGrid (grid {}).\n", GridID)
    }
    if (defer_root_data) {
      enzo::io::RecordDiskRootGridMetadata(GridID, Grid->GridData->ReturnProcessorNumber(),
                                           Grid->GridData, DataFilename);
    } else if (Grid->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      // Store grid and task id for later grid opening
      OriginalGridID[Grid] = GridID;
#ifdef USE_HDF5_GROUPS
      OriginalTaskID[Grid] = Task;
#endif
    }
  }

  /* Initialize grid hydrodynamics parameters */
  Grid->GridData->SetHydroParameters(MetaData.CourantSafetyNumber, MetaData.PPMFlatteningParameter,
                                     MetaData.PPMDiffusionParameter,
                                     MetaData.PPMSteepeningParameter);
  if (SelfGravity) {
    if (Grid->GridData->ReturnGravityBoundaryType() == GravityUndefined) {
      if (Grid->ParentGrid == NULL)  // Top grid
        Grid->GridData->SetGravityParameters(MetaData.GravityBoundary);
      else
        Grid->GridData->SetGravityParameters(SubGridIsolated);
    }
  }

  /* Read RandomForcingFields for the grid(s) on level 0. //AK */

  if (RandomForcing && ParentGrid == NULL && extract != TRUE && LoadGridDataAtStart)
    if (Grid->GridData->ReadRandomForcingFields(fptr, DataFilename) == FAIL) {
      ENZO_VFAIL("Error in grid->ReadRandomForcingFields (grid {}).\n", GridID)
    }

  if (HierarchyFileInputFormat == 1) {
    /* Read pointer information for the next grid this level. */

    if (!ReadGridPointerLine(fptr, "NextGridThisLevel", TestGridID, NextGridThisLevelID)) {
      ENZO_VFAIL("Error reading NextGridThisLevel pointer for grid {}.\n", GridID)
    }
    if (TestGridID != GridID) {
      ENZO_VFAIL("GridID = {} does not match grid(1) {}.\n", TestGridID, GridID)
    }
  }

  /* If the pointer was non-zero, then read that grid. */

  if (NextGridThisLevelID != 0) {
    Grid->NextGridThisLevel = new HierarchyEntry;
    if (Group_ReadDataHierarchy(fptr, Hfile_id, Grid->NextGridThisLevel, MetaData,
                                NextGridThisLevelID, ParentGrid, file_id, NumberOfRootGrids,
                                RootGridProcessors, ReadParticlesOnly, log_fptr, InitialLBNumGrids,
                                InitialLBProcessors) == FAIL)
      ENZO_FAIL("Error in Group_ReadDataHierarchy(1).");
  }

  if (HierarchyFileInputFormat == 1) {
    /* Read pointer information for the next grid next level. */

    if (!ReadGridPointerLine(fptr, "NextGridNextLevel", TestGridID, NextGridNextLevelID)) {
      ENZO_VFAIL("Error reading NextGridNextLevel pointer for grid {}.\n", GridID)
    }
    if (TestGridID != GridID) {
      ENZO_VFAIL("GridID = {} does not match grid(2) {}.\n", TestGridID, GridID)
    }
  }

  /* If the pointer was non-zero, then read that grid. */

  if (NextGridNextLevelID != 0) {
    Grid->NextGridNextLevel = new HierarchyEntry;
    if (Group_ReadDataHierarchy(fptr, Hfile_id, Grid->NextGridNextLevel, MetaData,
                                NextGridNextLevelID, Grid, file_id, NumberOfRootGrids,
                                RootGridProcessors, ReadParticlesOnly, log_fptr, InitialLBNumGrids,
                                InitialLBProcessors) == FAIL)
      ENZO_FAIL("Error in Group_ReadDataHierarchy(2).");
  }

  return SUCCESS;
}
