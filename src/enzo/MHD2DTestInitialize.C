/***********************************************************************
/
/  INITIALIZE MHD 2D TEST
/
/  written by: Peng Wang
/  date:       June, 2007
/  modified1: Tom Abel 2010 
/            added many new tests including the Wengen Coliding Flow test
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
#define DEFINE_STORAGE
#include "MHD2DTestGlobalData.h"
#undef DEFINE_STORAGE

void WriteListOfFloats(FILE *fptr, int N, Real floats[]);
void WriteListOfFloats(FILE *fptr, int N, FLOAT floats[]);

/*
 * Initialize a 2D MHD test problem (shock tubes, colliding flows, instabilities).
 * Reads Lower/Upper states, RampWidth, and problem type from fptr, initializes all
 * level-0 grids in code units (via GetUnits at MetaData.Time), optionally refines
 * at startup, and registers the HydroRK MHD field schema. Collective across MPI ranks.
 */
int MHD2DTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                        int SetBaryonFields) {
  /* declarations */

  char line[MAX_LINE_LENGTH];

  /* set default parameters */

  int RefineAtStart = FALSE;
  int MHD2DProblemType = 0;
  RampWidth = 0.05;
  LowerDensity = 1.0;
  UpperDensity = 1.0;
  LowerVelocityX = 0;
  UpperVelocityX = 0;
  LowerVelocityY = 0;
  UpperVelocityY = 0;
  LowerPressure = 1.0;
  UpperPressure = 1.0;
  LowerBx = 0.0;
  UpperBx = 0.0;
  LowerBy = 0.0;
  UpperBy = 0.0;
  UseColour = FALSE;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    /* read parameters */
    enzo::read_param(line, "RefineAtStart", RefineAtStart);
    enzo::read_param(line, "LowerVelocityX", LowerVelocityX);
    enzo::read_param(line, "LowerVelocityY", LowerVelocityY);
    enzo::read_param(line, "LowerPressure", LowerPressure);
    enzo::read_param(line, "LowerDensity", LowerDensity);
    enzo::read_param(line, "LowerBx", LowerBx);
    enzo::read_param(line, "LowerBy", LowerBy);
    enzo::read_param(line, "UpperVelocityX", UpperVelocityX);
    enzo::read_param(line, "UpperVelocityY", UpperVelocityY);
    enzo::read_param(line, "UpperPressure", UpperPressure);
    enzo::read_param(line, "UpperDensity", UpperDensity);
    enzo::read_param(line, "UpperBx", UpperBx);
    enzo::read_param(line, "UpperBy", UpperBy);
    enzo::read_param(line, "MHD2DProblemType", MHD2DProblemType);
    enzo::read_param(line, "RampWidth", RampWidth);
    enzo::read_param(line, "UseColour", UseColour);

    //        fprintf(stderr, "%" ISYM" MHD2DTestInitialize !!!!!!!!!!\n", RefineAtStart);
    /* if the line is suspicious, issue a warning */

    /*
    if (ret == 0 && strstr(line, "=") && strstr(line, "CollapseTest") 
	&& line[0] != '#')
      fprintf(stderr, "warning: the following parameter line was not interpreted:\n%s\n", line);
    */

  }  // end input from parameter file

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               MetaData.Time) == FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }

  /* set up grid */
  HierarchyEntry *CurrentGrid;  // all level 0 grids on this processor first
  CurrentGrid = &TopGrid;
  int count = 0;
  while (CurrentGrid != NULL) {
    enzo::print("count {} {}\n", count++, MyProcessorNumber);
    if (CurrentGrid->GridData->MHD2DTestInitializeGrid(
            MHD2DProblemType, UseColour, RampWidth, LowerDensity, UpperDensity, LowerVelocityX,
            UpperVelocityX, LowerVelocityY, UpperVelocityY, LowerPressure, UpperPressure, LowerBx,
            UpperBx, LowerBy, UpperBy, SetBaryonFields) == FAIL) {
      enzo::print(stderr, "Error in MHD2DTestInitializeGrid.\n");
      return FAIL;
    }
    CurrentGrid = CurrentGrid->NextGridThisLevel;

  }  // while CurrentGrid

  /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */

  enzo::init::SetDefaultMinMassForRefinement(MetaData);

  /* If requested, refine the grid to the desired level. */

  if (SetBaryonFields && RefineAtStart) {
    if (enzo::init::RefineHierarchyAtStart(MetaData, TopGrid, [&](grid *g, int /*child_level*/) {
          if (g->MHD2DTestInitializeGrid(
                  MHD2DProblemType, UseColour, RampWidth, LowerDensity, UpperDensity,
                  LowerVelocityX, UpperVelocityX, LowerVelocityY, UpperVelocityY, LowerPressure,
                  UpperPressure, LowerBx, UpperBx, LowerBy, UpperBy, SetBaryonFields) == FAIL) {
            enzo::print(stderr, "Error in MHD2DTestInitializeGrid.\n");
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
  schema_opts.mhd_when_use_mhd = true;
  schema_opts.include_phip = true;
  schema_opts.include_sn_colour = (UseColour == TRUE);
  enzo::init::RegisterGlobalFieldSchema(enzo::init::BuildHydroRKFieldSchema(schema_opts));

  return SUCCESS;
}
