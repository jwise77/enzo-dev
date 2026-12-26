/***********************************************************************
/
/  INITIALIZE MHD 3D TEST
/
/  written by: Peng Wang
/  date:       June, 2007
/  modified1:
/
/
************************************************************************/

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

void WriteListOfFloats(FILE *fptr, int N, Real floats[]);
void WriteListOfFloats(FILE *fptr, int N, FLOAT floats[]);

/*
 * Initialize a 3D MHD test problem from left/right state parameters.
 * Parses Left/Right density, velocity, pressure, B-field, and MHD3DProblemType from fptr,
 * resolves code units at MetaData.Time via GetUnits, initializes TopGrid (and optional
 * startup AMR levels), and registers the HydroRK MHD/CR/species schema. Collective over MPI.
 */
int MHD3DTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData) {
  /* declarations */

  char line[MAX_LINE_LENGTH];

  /* set default parameters */

  int RefineAtStart = FALSE;
  int MHD3DProblemType = 0;
  Real rhol = 1.0, rhou = 1.0, vxl = 0, vxu = 0, vyl = 0, vyu = 0, pl = 1.0, pu = 1.0, Bxl = 0.0,
       Bxu = 0.0, Byl = 0.0, Byu = 0.0;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    /* read parameters */
    enzo::read_param(line, "RefineAtStart", RefineAtStart);
    enzo::read_param(line, "LeftVelocityX", vxl);
    enzo::read_param(line, "LeftVelocityY", vyl);
    enzo::read_param(line, "LeftPressure", pl);
    enzo::read_param(line, "LeftDensity", rhol);
    enzo::read_param(line, "LeftBx", Bxl);
    enzo::read_param(line, "LeftBy", Byl);
    enzo::read_param(line, "RightVelocityX", vxu);
    enzo::read_param(line, "RightVelocityY", vyu);
    enzo::read_param(line, "RightPressure", pu);
    enzo::read_param(line, "RightDensity", rhou);
    enzo::read_param(line, "RightBx", Bxu);
    enzo::read_param(line, "RightBy", Byu);
    enzo::read_param(line, "MHD3DProblemType", MHD3DProblemType);

  }  // end input from parameter file

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               MetaData.Time) == FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }

  /* set up grid */

  if (TopGrid.GridData->MHD3DTestInitializeGrid(MHD3DProblemType, rhol, rhou, vxl, vxu, vyl, vyu,
                                                pl, pu, Bxl, Bxu, Byl, Byu) == FAIL) {
    enzo::print(stderr, "Error in MHD3DTestInitializeGrid.\n");
    return FAIL;
  }

  /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */

  enzo::init::SetDefaultMinMassForRefinement(MetaData);

  /* If requested, refine the grid to the desired level. */

  if (RefineAtStart) {
    if (enzo::init::RefineHierarchyAtStart(MetaData, TopGrid, [&](grid *g, int /*child_level*/) {
          if (g->MHD3DTestInitializeGrid(MHD3DProblemType, rhol, rhou, vxl, vxu, vyl, vyu, pl, pu,
                                         Bxl, Bxu, Byl, Byu) == FAIL) {
            enzo::print(stderr, "Error in MHD3DTestInitializeGrid.\n");
            return FAIL;
          }
          return SUCCESS;
        }) == FAIL) {
      return FAIL;
    }
  }  // end: if (RefineAtStart)

  /* set up field names and units */

  enzo::init::HydroRKSchemaOptions schema_opts;
  schema_opts.include_mhd = true;
  schema_opts.include_cr = true;
  schema_opts.include_species = true;
  enzo::init::RegisterGlobalFieldSchema(enzo::init::BuildHydroRKFieldSchema(schema_opts), false);

  /* Write parameters to parameter output file */

  /*if (MyProcessorNumber == ROOT_PROCESSOR) {
    fprintf(Outfptr, "RefineAtStart      = %" ISYM"\n",
	    RefineAtStart);
    fprintf(Outfptr, "LeftDensity       = %" FSYM"\n",
	    rhol);
    fprintf(Outfptr, "RightDensity          = %" FSYM"\n",
	    rhor);
    fprintf(Outfptr, "LeftVelocityX = %" FSYM"\n",
	    vxl);
    fprintf(Outfptr, "RightVelocityX = %" FSYM"\n",
            vxr);
    fprintf(Outfptr, "LeftVelocityY = %" FSYM"\n",
	    vyl);
    fprintf(Outfptr, "RightVelocityY = %" FSYM"\n",
            vyr);
    fprintf(Outfptr, "LeftBx = %" FSYM"\n",
	    Bxl);
    fprintf(Outfptr, "RightBx = %" FSYM"\n",
	    Bxr);
    fprintf(Outfptr, "LeftBy = %" FSYM"\n",
	    Byl);
    fprintf(Outfptr, "RightBy = %" FSYM"\n",
	    Byr);
    fprintf(Outfptr, "LeftPressure = %" FSYM"\n",
            pl);
    fprintf(Outfptr, "RightPressure = %" FSYM"\n",
            pr);
	    }*/

  return SUCCESS;
}
