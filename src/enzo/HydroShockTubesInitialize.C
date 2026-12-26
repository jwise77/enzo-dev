#include "preincludes.h"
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

/* Parse HydroShockTubes* parameters, initialize TopGrid (and optional AMR start
   subgrids via RefineHierarchyAtStart) for a 2- or 3-region Riemann shock tube in
   code units, register field labels, and write active parameters on ROOT_PROCESSOR. */
int HydroShockTubesInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                              TopGridData &MetaData) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  int ret;

  /* set default parameters */

  int RefineAtStart = FALSE;
  Real InitialDiscontinuity = 0.5, SecondDiscontinuity = FLOAT_UNDEFINED, LeftDensity = 1.0,
       RightDensity = 1.0, CenterDensity = 1.0, LeftVelocityX = 0.0, RightVelocityX = 0.0,
       CenterVelocityX = 0.0, LeftVelocityY = 0.0, RightVelocityY = 0.0, CenterVelocityY = 0.0,
       LeftVelocityZ = 0.0, RightVelocityZ = 0.0, CenterVelocityZ = 0.0, LeftPressure = 1.0,
       RightPressure = 1.0, CenterPressure = 1.0;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */
    ret += enzo::read_param(line, "HydroShockTubesRefineAtStart", RefineAtStart);
    ret += enzo::read_param(line, "HydroShockTubesInitialDiscontinuity", InitialDiscontinuity);
    ret += enzo::read_param(line, "HydroShockTubesSecondDiscontinuity", SecondDiscontinuity);
    ret += enzo::read_param(line, "HydroShockTubesLeftVelocityX", LeftVelocityX);
    ret += enzo::read_param(line, "HydroShockTubesLeftVelocityY", LeftVelocityY);
    ret += enzo::read_param(line, "HydroShockTubesLeftVelocityZ", LeftVelocityZ);
    ret += enzo::read_param(line, "HydroShockTubesLeftPressure", LeftPressure);
    ret += enzo::read_param(line, "HydroShockTubesLeftDensity", LeftDensity);
    ret += enzo::read_param(line, "HydroShockTubesRightVelocityX", RightVelocityX);
    ret += enzo::read_param(line, "HydroShockTubesRightVelocityY", RightVelocityY);
    ret += enzo::read_param(line, "HydroShockTubesRightVelocityZ", RightVelocityZ);
    ret += enzo::read_param(line, "HydroShockTubesRightPressure", RightPressure);
    ret += enzo::read_param(line, "HydroShockTubesRightDensity", RightDensity);
    ret += enzo::read_param(line, "HydroShockTubesCenterVelocityX", CenterVelocityX);
    ret += enzo::read_param(line, "HydroShockTubesCenterVelocityY", CenterVelocityY);
    ret += enzo::read_param(line, "HydroShockTubesCenterVelocityZ", CenterVelocityZ);
    ret += enzo::read_param(line, "HydroShockTubesCenterPressure", CenterPressure);
    ret += enzo::read_param(line, "HydroShockTubesCenterDensity", CenterDensity);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "HydroShockTubes") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               MetaData.Time) == FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }

  /* check if SecondDiscontinuity is defined, if not, then make it
     sit on top of InitialDiscontinuity (to mimic a 2-region shock) */

  if (SecondDiscontinuity == FLOAT_UNDEFINED) {
    SecondDiscontinuity = InitialDiscontinuity;
  }

  /* set up grid */

  TopGrid.GridData->HydroShockTubesInitializeGrid(
      InitialDiscontinuity, SecondDiscontinuity, LeftDensity, RightDensity, CenterDensity,
      LeftVelocityX, RightVelocityX, CenterVelocityX, LeftVelocityY, RightVelocityY,
      CenterVelocityY, LeftVelocityZ, RightVelocityZ, CenterVelocityZ, LeftPressure, RightPressure,
      CenterPressure);

  /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */

  enzo::init::SetDefaultMinMassForRefinement(MetaData);

  /* If requested, refine the grid to the desired level. */

  if (RefineAtStart) {
    if (enzo::init::RefineHierarchyAtStart(
            MetaData, TopGrid, [&](grid *subgrid, int /*child_level*/) {
              subgrid->HydroShockTubesInitializeGrid(
                  InitialDiscontinuity, SecondDiscontinuity, LeftDensity, RightDensity,
                  CenterDensity, LeftVelocityX, RightVelocityX, CenterVelocityX, LeftVelocityY,
                  RightVelocityY, CenterVelocityY, LeftVelocityZ, RightVelocityZ, CenterVelocityZ,
                  LeftPressure, RightPressure, CenterPressure);
              return SUCCESS;
            }) == FAIL) {
      return FAIL;
    }
  }  // end: if (RefineAtStart)

  /* set up field names and units */

  enzo::init::RegisterGlobalFieldSchema(
      enzo::init::BuildHydroShockTubesFieldSchema(TopGrid.GridData->GetGridRank()), false);

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "HydroShockTubesRefineAtStart        = {}\n", RefineAtStart);
    enzo::print(Outfptr, "HydroShockTubesInitialDiscontinuity = {:f}\n", InitialDiscontinuity);
    enzo::print(Outfptr, "HydroShockTubesLeftDensity          = {:f}\n", LeftDensity);
    enzo::print(Outfptr, "HydroShockTubesRightDensity         = {:f}\n", RightDensity);
    enzo::print(Outfptr, "HydroShockTubesLeftVelocityX        = {:f}\n", LeftVelocityX);
    enzo::print(Outfptr, "HydroShockTubesRightVelocityX       = {:f}\n", RightVelocityX);
    enzo::print(Outfptr, "HydroShockTubesLeftVelocityY        = {:f}\n", LeftVelocityY);
    enzo::print(Outfptr, "HydroShockTubesRightVelocityY       = {:f}\n", RightVelocityY);
    enzo::print(Outfptr, "HydroShockTubesLeftVelocityZ        = {:f}\n", LeftVelocityZ);
    enzo::print(Outfptr, "HydroShockTubesRightVelocityZ       = {:f}\n", RightVelocityZ);
    enzo::print(Outfptr, "HydroShockTubesLeftPressure         = {:f}\n", LeftPressure);
    enzo::print(Outfptr, "HydroShockTubesRightPressure        = {:f}\n", RightPressure);

    enzo::print(Outfptr, "HydroShockTubesSecondDiscontinuity = {:f}\n", SecondDiscontinuity);
    enzo::print(Outfptr, "HydroShockTubesCenterDensity       = {:f}\n", CenterDensity);
    enzo::print(Outfptr, "HydroShockTubesCenterVelocityX     = {:f}\n", CenterVelocityX);
    enzo::print(Outfptr, "HydroShockTubesCenterVelocityY     = {:f}\n", CenterVelocityY);
    enzo::print(Outfptr, "HydroShockTubesCenterVelocityZ     = {:f}\n", CenterVelocityZ);
    enzo::print(Outfptr, "HydroShockTubesCenterPressure      = {:f}\n", CenterPressure);
  }
  //return FAIL;
  return SUCCESS;
}
