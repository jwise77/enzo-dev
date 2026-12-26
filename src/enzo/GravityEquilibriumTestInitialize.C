/***********************************************************************
/
/  INITIALIZE PLANE PARALLEL ATMOSPHERE TO TEST GRAVITY-PRESSURE EQUILIBRIUM
/
/  written by: Greg Bryan
/  date:       June, 1996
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
#include <math.h>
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
#include "EnzoProblemInitHelpers.h"

void WriteListOfFloats(FILE *fptr, int N, Real floats[]);

// Reads the plane-parallel hydrostatic atmosphere parameter
// (GravityEquilibriumTestScaleHeight in code length units), initializes the
// TopGrid baryon fields, registers the global hydro field schema, and echoes
// the active parameter value on ROOT_PROCESSOR.
int GravityEquilibriumTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                     TopGridData &MetaData) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  int ret;

  /* Error check. */

  if (!UniformGravity)
    enzo::print(stderr, "warning: UniformGravity is off, should be on");

  /* set default parameters */

  Real GravityEquilibriumTestScaleHeight = 0.1;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "GravityEquilibriumTestScaleHeight",
                            GravityEquilibriumTestScaleHeight);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "GravityEquilibriumTest") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  /* Set up grid. */

  if (TopGrid.GridData->GravityEquilibriumTestInitializeGrid(GravityEquilibriumTestScaleHeight) ==
      FAIL) {
    ENZO_FAIL("Error in GravityEquilibriumTestInitializeGrid.\n");
  }

  /* set up field names and units */

  enzo::init::RegisterGlobalFieldSchema(
      enzo::init::BuildBasicHydroFieldSchema(MetaData.TopGridRank, DualEnergyFormalism != 0),
      false);

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR)

    enzo::print(Outfptr, "GravityEquilibriumTestScaleHeight = {:g}\n",
                GravityEquilibriumTestScaleHeight);

  return SUCCESS;
}
