/***********************************************************************
/
/  READ IN THE DATA HIERARCHY (DATA & RESTART DUMP)
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:  Alexei Kritsuk, Jan 2004 now reads RandomForcing fields //AK
/  modified2:  Robert harkness, Jan 2006
/              Read Unigrid Grid-to-MPI task map
/              This is necessary only for ultra-large grids on
/              node memory challenged systems
/  modified3:  Michael Kuhlen, October 2010, HDF5 hierarchy
/
/  PURPOSE:
/
************************************************************************/

// This function reads in the data hierarchy (TopGrid)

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

extern std::map<HierarchyEntry *, Eint> OriginalGridID;

/* function prototypes */

static Eint ReadDataGridCounter = 0;

namespace {
inline bool ReadGridPointerLine(FILE *fptr, const char *field_name, Eint &grid_id, Eint &next_id) {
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

Eint ReadDataHierarchy(FILE *fptr, hid_t Hfile_id, HierarchyEntry *Grid, Eint GridID,
                       HierarchyEntry *ParentGrid, FILE *log_fptr, Eint InitialLBNumGrids,
                       const Eint *InitialLBProcessors) {
  Eint TestGridID = 0, NextGridThisLevelID = 0, NextGridNextLevelID = 0;
  Eint Task = 0;

  char DataFilename[MAX_LINE_LENGTH];

  //dcollins, August 5 2009.  Updated failsafe for old files that don't have Task defined.
  Eint NewProc = ReadDataGridCounter % NumberOfProcessors;

  if (HierarchyFileInputFormat == 1) {
    /* Read header info for this grid */

    if (enzo::fscan_param_line(fptr, "Grid", TestGridID) != 1) {
      ENZO_VFAIL("Error reading Grid # in grid {}.\n", GridID)
    }
    if (TestGridID != GridID) {
      ENZO_VFAIL("Unexpected GridID = {} while reading grid {}.\n", TestGridID, GridID)
    }

    if (enzo::fscan_param_line(fptr, "Task", Task) != 1) {
      Task = NewProc;
    }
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

  if (MyProcessorNumber == 0)
    enzo::print(stderr, "Reading Grid {} assigned to Task {}\n", TestGridID, Task);

  // If explicit task mapping is enabled (for Unigrid) then use that map

#ifdef ENABLE_TASKMAP

  if (MyProcessorNumber == 0)
    enzo::print(stderr, "Task map assignment: GridID = {}  MPI Task = {}\n", GridID,
                TaskMap[GridID - 1]);

  Grid->GridData->SetProcessorNumber(TaskMap[GridID - 1]);

#else

  // Use pre-read balanced task assignment if available, else dumped assignment
  if (InitialLBProcessors != NULL && GridID >= 1 && GridID <= InitialLBNumGrids) {
    Task = InitialLBProcessors[GridID - 1];
  } else if (Task > NumberOfProcessors - 1) {
    Task = NewProc;
  }

  if (MyProcessorNumber == 0) {
    enzo::print(stderr, "Using dumped task assignment: GridID = {}  MPI Task = {}\n", GridID, Task);
  }

  Grid->GridData->SetProcessorNumber(Task);

#endif

  //dcollins: moved higher in the code.
  //int NewProc = ReadDataGridCounter % NumberOfProcessors;
  //int ProcMap = ABS(NewProc - NumberOfProcessors) % NumberOfProcessors;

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

  /* Read grid data for this grid. */

  if (LoadGridDataAtStart) {
    if (Grid->GridData->ReadGrid(fptr, GridID, DataFilename) == FAIL) {
      ENZO_VFAIL("Error in grid->ReadGrid (grid {}).\n", GridID)
    }
  } else {
    if (Grid->GridData->ReadGrid(fptr, GridID, DataFilename, TRUE, FALSE) == FAIL) {
      ENZO_VFAIL("Error in grid->ReadGrid (grid {}).\n", GridID)
    }
    // Store grid id for later grid opening
    if (Grid->GridData->ReturnProcessorNumber() == MyProcessorNumber)
      OriginalGridID[Grid] = GridID;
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
    if (ReadDataHierarchy(fptr, Hfile_id, Grid->NextGridThisLevel, NextGridThisLevelID, ParentGrid,
                          log_fptr, InitialLBNumGrids, InitialLBProcessors) == FAIL) {
      ENZO_FAIL("Error in ReadDataHierarchy(1).\n");
    }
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
    if (ReadDataHierarchy(fptr, Hfile_id, Grid->NextGridNextLevel, NextGridNextLevelID, Grid,
                          log_fptr, InitialLBNumGrids, InitialLBProcessors) == FAIL) {
      ENZO_FAIL("Error in ReadDataHierarchy(2).\n");
    }
  }

  return SUCCESS;
}
