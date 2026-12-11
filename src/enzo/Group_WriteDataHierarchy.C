/***********************************************************************
/
/  WRITE OUT THE DATA HIERARCHY (DATA & RESTART DUMP)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Robert Harkness, July 2006
/              Pass through HDF5 file id to group routines
/  modified2:  Michael Kuhlen, October 2010, HDF5 hierarchy
/
/  PURPOSE:
/
************************************************************************/

// This function writes out the data hierarchy (TopGrid)

#include <hdf5.h>
#include <string.h>
#include <stdio.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"

/* function prototypes */

Eint Group_WriteDataHierarchy(FILE *fptr, TopGridData &MetaData, HierarchyEntry *Grid,
                              char *base_name, Eint &GridID, FLOAT WriteTime, hid_t file_id,
                              Eint CheckpointDump = FALSE) {
  Eint OriginalID, NextGridThisLevelID, NextGridNextLevelID;

  /* Write out header info for this grid */

  if (MyProcessorNumber == ROOT_PROCESSOR && HierarchyFileOutputFormat > 0)
    enzo::print(fptr, "\nGrid = {}\n", GridID);
  OriginalID = GridID;

  /* Write out grid data for this grid (if WriteTime is < 0 then output
     at the grid's time, otherwise interpolate to WriteTime and output). */

#ifndef NEW_GRID_IO
  if (CheckpointDump == TRUE) {
    enzo::print(stderr, "Sorry, you need the new Grid IO to use checkpoints.\n");
    return SUCCESS;
  }
#endif

  if ((WriteTime < 0) || (CheckpointDump == TRUE)) {
    if (Grid->GridData->Group_WriteGrid(fptr, base_name, GridID, file_id
#ifdef NEW_GRID_IO
                                        ,
                                        CheckpointDump
#endif
                                        ) == FAIL) {
      ENZO_FAIL("Error in grid->Group_WriteGrid.\n");
    }
  } else if (Grid->GridData->Group_WriteGridInterpolate(WriteTime, fptr, base_name, GridID,
                                                        file_id) == FAIL) {
    ENZO_FAIL("Error in grid->Group_WriteGridInterpolate.\n");
  }

  /* Write out pointer information for the next grid this level */

  NextGridThisLevelID = GridID + 1;
  if (Grid->NextGridThisLevel == NULL)
    NextGridThisLevelID = 0;
  if (MyProcessorNumber == ROOT_PROCESSOR && HierarchyFileOutputFormat > 0)
    enzo::print(fptr, "Pointer: Grid[{}]->NextGridThisLevel = {}\n", OriginalID,
                NextGridThisLevelID);

  if (NextGridThisLevelID != 0) {
    GridID++;
    if (Group_WriteDataHierarchy(fptr, MetaData, Grid->NextGridThisLevel, base_name, GridID,
                                 WriteTime, file_id, CheckpointDump) == FAIL) {
      ENZO_FAIL("Error in Group_WriteDataHierarchy(1).\n");
    }
  }

  /* Write out pointer information for the next grid next level */

  NextGridNextLevelID = GridID + 1;
  if (Grid->NextGridNextLevel == NULL)
    NextGridNextLevelID = 0;
  if (MyProcessorNumber == ROOT_PROCESSOR && HierarchyFileOutputFormat > 0)
    enzo::print(fptr, "Pointer: Grid[{}]->NextGridNextLevel = {}\n", OriginalID,
                NextGridNextLevelID);

  if (NextGridNextLevelID != 0) {
    GridID++;
    if (Group_WriteDataHierarchy(fptr, MetaData, Grid->NextGridNextLevel, base_name, GridID,
                                 WriteTime, file_id, CheckpointDump) == FAIL) {
      ENZO_FAIL("Error in Group_WriteDataHierarchy(1).\n");
    }
  }

  return SUCCESS;
}
