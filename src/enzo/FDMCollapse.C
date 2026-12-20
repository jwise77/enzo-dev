
/***********************************************************************
/
/  INITIALIZE A COLLAPSE TEST
/
/  written by: Greg Bryan
/  date:       May, 1998
/  modified1:
/
/  PURPOSE:
/    Set up a number of spherical objects
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine intializes a new simulation based on the parameter file.
//

#include <stdlib.h>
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
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "EnzoProblemInitHelpers.h"

Eint FDMCollapseInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                           TopGridData &MetaData) {
  Eint CollapseTestUseParticles = FALSE;
  Real CollapseTestParticleMeanDensity = FLOAT_UNDEFINED;

  /* declarations */

  char line[MAX_LINE_LENGTH];
  Eint ret;

  /* set up grid */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "CollapseTestUseParticles", CollapseTestUseParticles);
    ret +=
        enzo::read_param(line, "CollapseTestParticleMeanDensity", CollapseTestParticleMeanDensity);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "CollapseTest") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);
  }

  if (TopGrid.GridData->FDMCollapseInitializeGrid(CollapseTestUseParticles,
                                                  CollapseTestParticleMeanDensity) == FAIL) {
    ENZO_FAIL("Error in FDMCollapseInitializeGrid.");
  }

  /* set up field names and units */

  enzo::init::RegisterGlobalFieldSchema(
      enzo::init::BuildFDMCollapseFieldSchema(MetaData.TopGridRank), false);

  return SUCCESS;
}
