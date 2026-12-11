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
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"

Eint PressurelessCollapseInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                    TopGridData &MetaData) {
  const char *DensName = "Density";
  const char *TEName = "TotalEnergy";
  const char *Vel1Name = "x-velocity";
  const char *Vel2Name = "y-velocity";
  const char *Vel3Name = "z-velocity";

  /* declarations */

  char line[MAX_LINE_LENGTH];
  Eint ret;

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

  Eint PressurelessCollapseDirection = 0;  // along the x-axis
  Real PressurelessCollapseInitialDensity = 1;
  Eint PressurelessCollapseNumberOfCells = INT_UNDEFINED;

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

  DataLabel[0] = DensName;
  DataLabel[1] = TEName;
  DataLabel[2] = Vel1Name;
  DataLabel[3] = Vel2Name;
  DataLabel[4] = Vel3Name;

  DataUnits[0] = NULL;
  DataUnits[1] = NULL;
  DataUnits[2] = NULL;
  DataUnits[3] = NULL;
  DataUnits[4] = NULL;

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "PressurelessCollapseDirection      = {}\n",
                PressurelessCollapseDirection);
    enzo::print(Outfptr, "PressurelessCollapseInitialDensity = {:f}\n\n",
                PressurelessCollapseInitialDensity);
  }

  return SUCCESS;
}
