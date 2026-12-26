/***********************************************************************
/
/  INITIALIZE AN FDM SIMULATION FOR A 1D TEST
/
/  written by: Xinyu Li
/  date:       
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
#include "ExternalBoundary.h"
#include "Fluxes.h"
#include "GridList.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "EnzoProblemInitHelpers.h"

/* Parse fuzzy dark matter (light boson) 1D test parameters (LightBosonCenter,
   LightBosonProblemType) from fptr, initialize TopGrid via
   LightBosonInitializeGrid in code units, register the light-boson field
   schema, and write parameters to Outfptr on ROOT_PROCESSOR. */
int LightBosonInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                         TopGridData &MetaData) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  int ret;

  /* set default parameters */

  FLOAT LightBosonCenter = 0.5;  //
  int LightBosonProblemType = 1;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "LightBosonCenter", LightBosonCenter);
    ret += enzo::read_param(line, "LightBosonProblemType", LightBosonProblemType);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "LightBoson"))
      enzo::print(stderr,
                  "LightBoson warning: the following parameter line was not interpreted:\n{}\n",
                  line);
  }

  /* set up grid */

  if (TopGrid.GridData->LightBosonInitializeGrid(LightBosonCenter, LightBosonProblemType) == FAIL) {
    ENZO_FAIL("Error in LightBosonInitializeGrid (called from LightBosonInitialize).\n");
  }

  /* set up field names and units */

  enzo::init::RegisterGlobalFieldSchema(enzo::init::BuildLightBosonFieldSchema(), false);

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "LightBosonCenter     = {:f}\n", LightBosonCenter);
    enzo::print(Outfptr, "LightBosonProblemType = {}\n", LightBosonProblemType);
  }

  return SUCCESS;
}
