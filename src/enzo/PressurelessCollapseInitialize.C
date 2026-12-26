/***********************************************************************
/
/  INITIALIZE A 1D PRESSURELESS COLLAPSE
/
/  written by: Greg Bryan
/  date:       April, 1995
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine intializes a new simulation based on the parameter file.
//

#include <string.h>
#include <stdio.h>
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
#include "CosmologyParameters.h"
#include "EnzoProblemInitHelpers.h"

// Initialize a 1D pressureless planar collapse test on the root grid.
// Reads PressurelessCollapse* parameters from fptr (code units), populates the
// slab density profile via TopGrid.GridData->PressurelessCollapseInitializeGrid,
// registers hydro field labels, and writes parameters to Outfptr on rank 0.
int PressurelessCollapseInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                   TopGridData &MetaData) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  int ret;

  /* Error check. */

  if (ComovingCoordinates)
    enzo::print(stderr, "PressurelessCollapse: ComovingCoordinates are ON?\n");
  if (!SelfGravity)
    enzo::print(stderr, "PressurelessCollapse: gravity is off!?!");
  if (CellFlaggingMethod[0] < 2)
    enzo::print(stderr, "PressurelessCollapse: check CellFlaggingMethod.\n");
  if (MetaData.GravityBoundary != TopGridIsolated)
    enzo::print(stderr, "PressurelessCollapse: check GravityBoundary.\n");
  if (PressureFree != TRUE)
    enzo::print(stderr, "PressurelessCollapse: PressureFree is not ON!\n");

  /* set default parameters */

  int PressurelessCollapseDirection = 0;  // along the x-axis
  Real PressurelessCollapseInitialDensity = 1;
  int PressurelessCollapseNumberOfCells = INT_UNDEFINED;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "PressurelessCollapseDirection", PressurelessCollapseDirection);
    ret += enzo::read_param(line, "PressurelessCollapseInitialDensity",
                            PressurelessCollapseInitialDensity);
    ret += enzo::read_param(line, "PressurelessCollapseNumberOfCells",
                            PressurelessCollapseNumberOfCells);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "PressurelessCollapse"))
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);
  }

  /* set up grid */

  if (TopGrid.GridData->PressurelessCollapseInitializeGrid(
          PressurelessCollapseDirection, PressurelessCollapseInitialDensity,
          PressurelessCollapseNumberOfCells) == FAIL) {
    ENZO_FAIL("Error in PressurelessCollapseInitializeGrid.\n");
  }

  /* set up field names and units */

  enzo::init::RegisterGlobalFieldSchema(
      enzo::init::BuildBasicHydroFieldSchema(MetaData.TopGridRank, false), false);

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "PressurelessCollapseDirection      = {}\n",
                PressurelessCollapseDirection);
    enzo::print(Outfptr, "PressurelessCollapseInitialDensity = {:f}\n\n",
                PressurelessCollapseInitialDensity);
  }

  return SUCCESS;
}
