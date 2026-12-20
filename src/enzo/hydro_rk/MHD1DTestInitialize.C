/***********************************************************************
/
/  INITIALIZE MHD 1D TEST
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
#include "EnzoPhysConstants.h"
#include "EnzoProblemInitHelpers.h"

Eint WriteAllData(char *basename, Eint filenumber, HierarchyEntry *TopGrid, TopGridData &MetaData,
                  ExternalBoundary *Exterior, FLOAT WriteTime);
void WriteListOfFloats(FILE *fptr, Eint N, Real floats[]);
void WriteListOfFloats(FILE *fptr, Eint N, FLOAT floats[]);

Eint MHD1DTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                         TopGridData &MetaData) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  Eint ret;

  /* set default parameters */

  Eint RefineAtStart = FALSE;
  Real LeftDensity = 1.0, RightDensity = 1.0, LeftVelocityX = 0, RightVelocityX = 0,
       LeftVelocityY = 0, RightVelocityY = 0, LeftVelocityZ = 0, RightVelocityZ = 0,
       LeftPressure = 1.0, RightPressure = 1.0, LeftBx = 0.0, RightBx = 0.0, LeftBy = 0.0,
       RightBy = 0.0, LeftBz = 0.0, RightBz = 0.0;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */
    ret += enzo::read_param(line, "RefineAtStart", RefineAtStart);
    ret += enzo::read_param(line, "LeftVelocityX", LeftVelocityX);
    ret += enzo::read_param(line, "LeftVelocityY", LeftVelocityY);
    ret += enzo::read_param(line, "LeftVelocityZ", LeftVelocityZ);
    ret += enzo::read_param(line, "LeftPressure", LeftPressure);
    ret += enzo::read_param(line, "LeftDensity", LeftDensity);
    ret += enzo::read_param(line, "LeftBx", LeftBx);
    ret += enzo::read_param(line, "LeftBy", LeftBy);
    ret += enzo::read_param(line, "LeftBz", LeftBz);
    ret += enzo::read_param(line, "RightVelocityX", RightVelocityX);
    ret += enzo::read_param(line, "RightVelocityY", RightVelocityY);
    ret += enzo::read_param(line, "RightVelocityZ", RightVelocityZ);
    ret += enzo::read_param(line, "RightPressure", RightPressure);
    ret += enzo::read_param(line, "RightDensity", RightDensity);
    ret += enzo::read_param(line, "RightBx", RightBx);
    ret += enzo::read_param(line, "RightBy", RightBy);
    ret += enzo::read_param(line, "RightBz", RightBz);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "CollapseTest") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               MetaData.Time) == FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }
  double PressureUnits = DensityUnits * pow(VelocityUnits, 2);
  double MagneticUnits = sqrt(4.0 * M_PI * PressureUnits);

  enzo::print(
      "DensityUnits={:g},VelocityUnits={:g},LengthUnits={:g},TimeUnits={:g} ({:g} "
      "yr),PressureUnits={:g}\n",
      DensityUnits, VelocityUnits, LengthUnits, TimeUnits, TimeUnits / enzo::phys::yr_s,
      PressureUnits);

  if (UsePhysicalUnit) {
    LeftDensity /= DensityUnits;
    RightDensity /= DensityUnits;
    LeftVelocityX /= VelocityUnits;
    RightVelocityX /= VelocityUnits;
    LeftVelocityY /= VelocityUnits;
    RightVelocityY /= VelocityUnits;
    LeftVelocityZ /= VelocityUnits;
    RightVelocityZ /= VelocityUnits;
    LeftPressure /= PressureUnits;
    RightPressure /= PressureUnits;
    LeftBx /= MagneticUnits;
    RightBx /= MagneticUnits;
    LeftBy /= MagneticUnits;
    RightBy /= MagneticUnits;
    LeftBz /= MagneticUnits;
    RightBz /= MagneticUnits;
  }

  /* set up grid */

  if (TopGrid.GridData->MHD1DTestInitializeGrid(
          LeftDensity, RightDensity, LeftVelocityX, RightVelocityX, LeftVelocityY, RightVelocityY,
          LeftVelocityZ, RightVelocityZ, LeftPressure, RightPressure, LeftBx, RightBx, LeftBy,
          RightBy, LeftBz, RightBz) == FAIL) {
    enzo::print(stderr, "Error in MHD1DTestInitializeGrid.\n");
    return FAIL;
  }

  /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */

  enzo::init::SetDefaultMinMassForRefinement(MetaData);

  /* If requested, refine the grid to the desired level. */

  if (RefineAtStart) {
    if (enzo::init::RefineHierarchyAtStart(MetaData, TopGrid, [&](grid *g, Eint /*child_level*/) {
          if (g->MHD1DTestInitializeGrid(LeftDensity, RightDensity, LeftVelocityX, RightVelocityX,
                                         LeftVelocityY, RightVelocityY, LeftVelocityZ,
                                         RightVelocityZ, LeftPressure, RightPressure, LeftBx,
                                         RightBx, LeftBy, RightBy, LeftBz, RightBz) == FAIL) {
            enzo::print(stderr, "Error in MHD1DTestInitializeGrid.\n");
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
  enzo::init::RegisterGlobalFieldSchema(enzo::init::BuildHydroRKFieldSchema(schema_opts));

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "RefineAtStart      = {}\n", RefineAtStart);
    enzo::print(Outfptr, "LeftDensity       = {:f}\n", LeftDensity);
    enzo::print(Outfptr, "RightDensity          = {:f}\n", RightDensity);
    enzo::print(Outfptr, "LeftVelocityX = {:f}\n", LeftVelocityX);
    enzo::print(Outfptr, "RightVelocityX = {:f}\n", RightVelocityX);
    enzo::print(Outfptr, "LeftVelocityY = {:f}\n", LeftVelocityY);
    enzo::print(Outfptr, "RightVelocityY = {:f}\n", RightVelocityY);
    enzo::print(Outfptr, "LeftBx = {:f}\n", LeftBx);
    enzo::print(Outfptr, "RightBx = {:f}\n", RightBx);
    enzo::print(Outfptr, "LeftBy = {:f}\n", LeftBy);
    enzo::print(Outfptr, "RightBy = {:f}\n", RightBy);
    enzo::print(Outfptr, "LeftPressure = {:f}\n", LeftPressure);
    enzo::print(Outfptr, "RightPressure = {:f}\n", RightPressure);
  }
  //return FAIL;
  return SUCCESS;
}
