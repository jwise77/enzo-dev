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
 * Purpose: Initializes a cosmic-ray transport test problem (CRTransportTestType)
 * with uniform gas density, pressure, velocity, magnetic field, and a test-specific
 * CR energy profile centered at CRTransportTestCenter (code length units).
 * Outputs & Residency: Populates TopGrid and optional AMR subgrids, registers the
 * CR-test field schema, and writes parameters to Outfptr on ROOT_PROCESSOR (CPU).
 */
int CRTransportTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                              TopGridData &MetaData) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  int ret;

  /* set default parameters */

  int RefineAtStart = FALSE;
  int TestType = 0;

  Real Center = 0.5, GasDensity = 1.0, VelocityX = 0.0, VelocityY = 0.0, VelocityZ = 0.0,
       GasPressure = 0.0, CREnergyDensity = 1.0, Bx = 0.0, By = 0.0, Bz = 0.0;

  /* read input from file */
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;
    /* read parameters */

    ret += enzo::read_param(line, "CRTransportTestType", TestType);
    ret += enzo::read_param(line, "CRTransportTestRefineAtStart", RefineAtStart);
    ret += enzo::read_param(line, "CRTransportTestCenter", Center);
    ret += enzo::read_param(line, "CRTransportTestVelocityX", VelocityX);
    ret += enzo::read_param(line, "CRTransportTestVelocityY", VelocityY);
    ret += enzo::read_param(line, "CRTransportTestVelocityZ", VelocityZ);
    ret += enzo::read_param(line, "CRTransportTestGasPressure", GasPressure);
    ret += enzo::read_param(line, "CRTransportTestDensity", GasDensity);
    ret += enzo::read_param(line, "CRTransportTestCREnergyDensity", CREnergyDensity);
    ret += enzo::read_param(line, "CRTransportTestBx", Bx);
    ret += enzo::read_param(line, "CRTransportTestBy", By);
    ret += enzo::read_param(line, "CRTransportTestBz", Bz);

    if (ret == 0 && strstr(line, "=") && strstr(line, "CRTransportTest") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               MetaData.Time) == FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }

  /* set up grid */
  TopGrid.GridData->CRTransportTestInitializeGrid(TestType, Center, GasDensity, VelocityX,
                                                  VelocityY, VelocityZ, GasPressure,
                                                  CREnergyDensity, Bx, By, Bz);

  /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */
  enzo::print("CRTransportTestInitialize\n");
  enzo::init::SetDefaultMinMassForRefinement(MetaData);

  /* If requested, refine the grid to the desired level. */

  if (RefineAtStart) {
    if (enzo::init::RefineHierarchyAtStart(
            MetaData, TopGrid, [&](grid *subgrid, int /*child_level*/) {
              subgrid->CRTransportTestInitializeGrid(TestType, Center, GasDensity, VelocityX,
                                                     VelocityY, VelocityZ, GasPressure,
                                                     CREnergyDensity, Bx, By, Bz);
              return SUCCESS;
            }) == FAIL) {
      return FAIL;
    }
  }  // end: if (RefineAtStart)

  /* set up field names and units */

  enzo::init::RegisterGlobalFieldSchema(enzo::init::BuildCRTestFieldSchema(), false);

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "CRTransportTestRefineAtStart        = {}\n", RefineAtStart);
    enzo::print(Outfptr, "CRTransportTestCenter = {:f}\n", Center);
    enzo::print(Outfptr, "CRTransportTestDensity          = {:f}\n", GasDensity);
    enzo::print(Outfptr, "CRTransportTestVelocityX        = {:f}\n", VelocityX);
    enzo::print(Outfptr, "CRTransportTestVelocityY        = {:f}\n", VelocityY);
    enzo::print(Outfptr, "CRTransportTestVelocityZ       = {:f}\n", VelocityZ);
    enzo::print(Outfptr, "CRTransportTestGasPressure         = {:f}\n", GasPressure);
    enzo::print(Outfptr, "CRTransportCREnergyDensity       = {:f}\n", CREnergyDensity);
    enzo::print(Outfptr, "CRTransportTestBx     = {:f}\n", Bx);
    enzo::print(Outfptr, "CRTransportTestBy     = {:f}\n", By);
    enzo::print(Outfptr, "CRTransportTestBz     = {:f}\n", Bz);
  }

  return SUCCESS;
}
