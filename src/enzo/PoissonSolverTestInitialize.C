#include <string.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "EnzoProblemInitHelpers.h"

void WriteListOfFloats(FILE *fptr, int N, Real floats[]);
void WriteListOfFloats(FILE *fptr, int N, FLOAT floats[]);

/*
 * Initialize the MHD divergence-cleaning Poisson solver test in code units.
 * Verifies an MHD HydroMethod is active, reads test geometry and refinement flags from
 * fptr, populates TopGrid (and startup subgrids with project_to_parent = false if enabled),
 * and registers the Poisson solver test field schema. Collective across all MPI ranks.
 */
int PoissonSolverTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData) {
  if (!enzo::hydro::is_mhd(HydroMethod))
    ENZO_FAIL("DivergenceCleaning only useful with MHD simulations");

  /* declarations */

  char line[MAX_LINE_LENGTH];

  /* set default parameters */

  int TestType = 0;
  Real TestGeometryControl = 1;
  int RefineAtStart = 0;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    /* read parameters */

    enzo::read_param(line, "PoissonSolverTestType", TestType);
    enzo::read_param(line, "PoissonSolverTestGeometryControl", TestGeometryControl);
    enzo::read_param(line, "PoissonSolverTestRefineAtStart", RefineAtStart);
    /* if the line is suspicious, issue a warning */

  }  // end input from parameter file

  if (TopGrid.GridData->PoissonSolverTestInitializeGrid(TestType, TestGeometryControl) == FAIL) {
    enzo::print(stderr, "Error in PoissonSolverTestInitializeGrid.\n");
    return FAIL;
  }

  /* If requested, refine the grid to the desired level. */

  if (RefineAtStart) {
    enzo::init::RefineAtStartOptions opts;
    opts.project_to_parent = false;
    if (enzo::init::RefineHierarchyAtStart(
            MetaData, TopGrid,
            [&](grid *subgrid, int /*child_level*/) {
              if (subgrid->PoissonSolverTestInitializeGrid(TestType, TestGeometryControl) == FAIL) {
                ENZO_FAIL("Error in PoissonSolverTestInitializeGrid.\n");
              }
              return SUCCESS;
            },
            opts) == FAIL) {
      ENZO_FAIL("Error in RebuildHierarchy.\n");
    }
  }  // end: if (RefineAtStart)

  /* set up field names and units */

  enzo::init::RegisterGlobalFieldSchema(enzo::init::BuildPoissonSolverTestFieldSchema(), false);

  return SUCCESS;
}
