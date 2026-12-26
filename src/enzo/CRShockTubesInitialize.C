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
 * Purpose: Entry-point initializer for 1D/3D cosmic-ray shock-tube tests
 * (Left/Center/Right Riemann states separated by InitialDiscontinuity and
 * SecondDiscontinuity), populating TopGrid and optional AMR subgrids.
 *
 * Physics & Units: Configures piecewise-constant hydro/MHD + CR energy states
 * (velocity, thermal pressure, density, CR energy density, and B-field) after
 * evaluating code units at MetaData.Time via GetUnits().
 *
 * Algorithm Steps:
 *   Step 1: Initialize default Riemann-state parameters and parse fptr inputs.
 *   Step 2: Resolve code units and initialize TopGrid via CRShockTubesInitializeGrid.
 *   Step 3: Apply minimum refinement mass defaults and refine hierarchy if requested.
 *   Step 4: Register global CR-test field schema and echo parameters to Outfptr.
 *
 * Residency & Invariants: CPU-only initialization executed identically on all
 * MPI ranks; Outfptr parameter dump is restricted to ROOT_PROCESSOR.
 */
int CRShockTubesInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                           TopGridData &MetaData) {
  char line[MAX_LINE_LENGTH];
  int ret;

  // Step 1: Initialize default Left/Center/Right Riemann-state parameters.

  int RefineAtStart = FALSE;
  Real InitialDiscontinuity = 0.5, SecondDiscontinuity = 0.5, LeftDensity = 1.0, RightDensity = 1.0,
       CenterDensity = 1.0, LeftVelocityX = 0.0, RightVelocityX = 0.0, CenterVelocityX = 0.0,
       LeftVelocityY = 0.0, RightVelocityY = 0.0, CenterVelocityY = 0.0, LeftVelocityZ = 0.0,
       RightVelocityZ = 0.0, CenterVelocityZ = 0.0, LeftPressure = 1.0, RightPressure = 1.0,
       CenterPressure = 1.0, LeftCRDensity = 1.0, RightCRDensity = 1.0, CenterCRDensity = 1.0,
       LeftBx = 0.0, RightBx = 0.0, CenterBx = 0.0, LeftBy = 0.0, RightBy = 0.0, CenterBy = 0.0,
       LeftBz = 0.0, RightBz = 0.0, CenterBz = 0.0;

  // Read shock-tube parameters from input deck.
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;
    ret += enzo::read_param(line, "HydroShockTubesRefineAtStart", RefineAtStart);
    ret += enzo::read_param(line, "HydroShockTubesInitialDiscontinuity", InitialDiscontinuity);
    ret += enzo::read_param(line, "HydroShockTubesSecondDiscontinuity", SecondDiscontinuity);
    ret += enzo::read_param(line, "HydroShockTubesLeftVelocityX", LeftVelocityX);
    ret += enzo::read_param(line, "HydroShockTubesLeftVelocityY", LeftVelocityY);
    ret += enzo::read_param(line, "HydroShockTubesLeftVelocityZ", LeftVelocityZ);
    ret += enzo::read_param(line, "HydroShockTubesLeftPressure", LeftPressure);
    ret += enzo::read_param(line, "HydroShockTubesLeftDensity", LeftDensity);
    ret += enzo::read_param(line, "HydroShockTubesLeftCREnDensity", LeftCRDensity);
    ret += enzo::read_param(line, "HydroShockTubesRightVelocityX", RightVelocityX);
    ret += enzo::read_param(line, "HydroShockTubesRightVelocityY", RightVelocityY);
    ret += enzo::read_param(line, "HydroShockTubesRightVelocityZ", RightVelocityZ);
    ret += enzo::read_param(line, "HydroShockTubesRightPressure", RightPressure);
    ret += enzo::read_param(line, "HydroShockTubesRightDensity", RightDensity);
    ret += enzo::read_param(line, "HydroShockTubesRightCREnDensity", RightCRDensity);
    ret += enzo::read_param(line, "HydroShockTubesCenterVelocityX", CenterVelocityX);
    ret += enzo::read_param(line, "HydroShockTubesCenterVelocityY", CenterVelocityY);
    ret += enzo::read_param(line, "HydroShockTubesCenterVelocityZ", CenterVelocityZ);
    ret += enzo::read_param(line, "HydroShockTubesCenterPressure", CenterPressure);
    ret += enzo::read_param(line, "HydroShockTubesCenterDensity", CenterDensity);
    ret += enzo::read_param(line, "HydroShockTubesCenterCREnDensity", CenterCRDensity);
    ret += enzo::read_param(line, "HydroShockTubesLeftBx", LeftBx);
    ret += enzo::read_param(line, "HydroShockTubesRightBx", RightBx);
    ret += enzo::read_param(line, "HydroShockTubesCenterBx", CenterBx);
    ret += enzo::read_param(line, "HydroShockTubesLeftBy", LeftBy);
    ret += enzo::read_param(line, "HydroShockTubesRightBy", RightBy);
    ret += enzo::read_param(line, "HydroShockTubesCenterBy", CenterBy);
    ret += enzo::read_param(line, "HydroShockTubesLeftBz", LeftBz);
    ret += enzo::read_param(line, "HydroShockTubesRightBz", RightBz);
    ret += enzo::read_param(line, "HydroShockTubesCenterBz", CenterBz);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "HydroShockTubes") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  // Step 2: Evaluate code units at MetaData.Time and populate TopGrid states.
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               MetaData.Time) == FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }

  TopGrid.GridData->CRShockTubesInitializeGrid(
      InitialDiscontinuity, SecondDiscontinuity, LeftDensity, RightDensity, CenterDensity,
      LeftVelocityX, RightVelocityX, CenterVelocityX, LeftVelocityY, RightVelocityY,
      CenterVelocityY, LeftVelocityZ, RightVelocityZ, CenterVelocityZ, LeftPressure, RightPressure,
      CenterPressure, LeftCRDensity, RightCRDensity, CenterCRDensity, LeftBx, RightBx, CenterBx,
      LeftBy, RightBy, CenterBy, LeftBz, RightBz, CenterBz);

  // Step 3: Set default minimum refinement mass and refine AMR subgrids if requested.
  enzo::init::SetDefaultMinMassForRefinement(MetaData);

  if (RefineAtStart) {
    if (enzo::init::RefineHierarchyAtStart(
            MetaData, TopGrid, [&](grid *subgrid, int /*child_level*/) {
              subgrid->CRShockTubesInitializeGrid(
                  InitialDiscontinuity, SecondDiscontinuity, LeftDensity, RightDensity,
                  CenterDensity, LeftVelocityX, RightVelocityX, CenterVelocityX, LeftVelocityY,
                  RightVelocityY, CenterVelocityY, LeftVelocityZ, RightVelocityZ, CenterVelocityZ,
                  LeftPressure, RightPressure, CenterPressure, LeftCRDensity, RightCRDensity,
                  CenterCRDensity, LeftBx, RightBx, CenterBx, LeftBy, RightBy, CenterBy, LeftBz,
                  RightBz, CenterBz);
              return SUCCESS;
            }) == FAIL) {
      return FAIL;
    }
  }  // end: if (RefineAtStart)

  // Step 4: Register global CR-test field schema and write parameters on root rank.
  enzo::init::RegisterGlobalFieldSchema(enzo::init::BuildCRTestFieldSchema(), false);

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
    enzo::print(Outfptr, "HydroShockTubesLeftCREnDensity        = {:f}\n", LeftCRDensity);
    enzo::print(Outfptr, "HydroShockTubesRightCREnDensity       = {:f}\n", RightCRDensity);

    enzo::print(Outfptr, "HydroShockTubesSecondDiscontinuity = {:f}\n", SecondDiscontinuity);
    enzo::print(Outfptr, "HydroShockTubesCenterDensity       = {:f}\n", CenterDensity);
    enzo::print(Outfptr, "HydroShockTubesCenterVelocityX     = {:f}\n", CenterVelocityX);
    enzo::print(Outfptr, "HydroShockTubesCenterVelocityY     = {:f}\n", CenterVelocityY);
    enzo::print(Outfptr, "HydroShockTubesCenterVelocityZ     = {:f}\n", CenterVelocityZ);
    enzo::print(Outfptr, "HydroShockTubesCenterPressure      = {:f}\n", CenterPressure);
    enzo::print(Outfptr, "HydroShockTubesCenterCREnDensity     = {:f}\n", CenterCRDensity);
    enzo::print(Outfptr, "HydroShockTubesLeftBx     = {:f}\n", LeftBx);
    enzo::print(Outfptr, "HydroShockTubesRightBx     = {:f}\n", RightBx);
    enzo::print(Outfptr, "HydroShockTubesCenterBx     = {:f}\n", CenterBx);
    enzo::print(Outfptr, "HydroShockTubesLeftBy     = {:f}\n", LeftBy);
    enzo::print(Outfptr, "HydroShockTubesRightBy     = {:f}\n", RightBy);
    enzo::print(Outfptr, "HydroShockTubesCenterBy     = {:f}\n", CenterBy);
    enzo::print(Outfptr, "HydroShockTubesLeftBz     = {:f}\n", LeftBz);
    enzo::print(Outfptr, "HydroShockTubesRightBz     = {:f}\n", RightBz);
    enzo::print(Outfptr, "HydroShockTubesCenterBz     = {:f}\n", CenterBz);
  }

  return SUCCESS;
}
