
/***********************************************************************
/
/  INITIALIZE A ZELDOVICH PANCAKE
/
/  written by: Greg Bryan
/  date:       April, 1995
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
#include "CosmologyParameters.h"
#include "EnzoProblemInitHelpers.h"
#include "phys_constants.h"

void WriteListOfFloats(FILE *fptr, int N, Real floats[]);

// Initializes the cosmological Zeldovich pancake test on the host CPU. Requires
// ComovingCoordinates to be enabled, parses ZeldovichPancake* parameters from fptr
// (temperature in K, initial gas velocity in km/s, uniform B-field in Gauss),
// converts B to code units via GetUnits at InitialTimeInCodeUnits, populates TopGrid
// via ZeldovichPancakeInitializeGrid, registers the field schema, and writes
// parameters (converting B back to Gauss) to Outfptr on ROOT_PROCESSOR.
int ZeldovichPancakeInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                               TopGridData &MetaData) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  int ret;

  /* Error check. */

  if (!ComovingCoordinates) {
    ENZO_FAIL("ComovingCoordinates must be TRUE!\n");
  }

  if (!SelfGravity)
    enzo::print(stderr, "ZeldovichPancake: gravity is off!?!\n");
  if (CellFlaggingMethod[0] < 2)
    enzo::print(stderr, "ZeldovichPancake: check CellFlaggingMethod.\n");

  /* set default parameters */

  int ZeldovichPancakeDirection = 0;                         // along the x-axis
  Real ZeldovichPancakeCentralOffset = 0.0;                  // no offset
  Real ZeldovichPancakeOmegaBaryonNow = 1.0;                 // standard
  Real ZeldovichPancakeOmegaCDMNow = 0.0;                    // no dark matter
  Real ZeldovichPancakeCollapseRedshift = 1.0;               // free parameter
  Real ZeldovichPancakeInitialTemperature = 100;             // whatever
  Real ZeldovichPancakeInitialGasVelocity = 0.0;             // km/s
  Real ZeldovichPancakeInitialUniformBField[MAX_DIMENSION];  // in Gauss

  for (int dim = 0; dim < MAX_DIMENSION; dim++) {
    ZeldovichPancakeInitialUniformBField[dim] = 0.0;
  }

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "ZeldovichPancakeDirection", ZeldovichPancakeDirection);
    ret += enzo::read_param(line, "ZeldovichPancakeCentralOffset", ZeldovichPancakeCentralOffset);
    ret += enzo::read_param(line, "ZeldovichPancakeOmegaBaryonNow", ZeldovichPancakeOmegaBaryonNow);
    ret += enzo::read_param(line, "ZeldovichPancakeOmegaCDMNow", ZeldovichPancakeOmegaCDMNow);
    ret += enzo::read_param(line, "ZeldovichPancakeCollapseRedshift",
                            ZeldovichPancakeCollapseRedshift);
    ret += enzo::read_param(line, "ZeldovichPancakeInitialTemperature",
                            ZeldovichPancakeInitialTemperature);
    ret += enzo::read_param(line, "ZeldovichPancakeInitialGasVelocity",
                            ZeldovichPancakeInitialGasVelocity);
    ret += enzo::read_param_array(line, "ZeldovichPancakeInitialUniformBField",
                                  ZeldovichPancakeInitialUniformBField, 3);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "ZeldovichPancake"))
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);
  }

  /* Convert from Gauss */
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1,
       PressureUnits = 1., MagneticUnits = 1.;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               InitialTimeInCodeUnits) == FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }
  PressureUnits = DensityUnits * (LengthUnits / TimeUnits) * (LengthUnits / TimeUnits);
  MagneticUnits = sqrt(PressureUnits * 4.0 * pi);

  for (int dim = 0; dim < MAX_DIMENSION; dim++)
    ZeldovichPancakeInitialUniformBField[dim] /= MagneticUnits;

  /* set up grid */

  if (TopGrid.GridData->ZeldovichPancakeInitializeGrid(
          ZeldovichPancakeDirection, ZeldovichPancakeCentralOffset, ZeldovichPancakeOmegaBaryonNow,
          ZeldovichPancakeOmegaCDMNow, ZeldovichPancakeCollapseRedshift,
          ZeldovichPancakeInitialTemperature, ZeldovichPancakeInitialGasVelocity,
          ZeldovichPancakeInitialUniformBField) == FAIL) {
    ENZO_FAIL("Error in ZeldovichPancakeInitializeGrid.\n");
  }

  /* set up field names and units */

  enzo::init::RegisterGlobalFieldSchema(enzo::init::BuildZeldovichPancakeFieldSchema());

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "ZeldovichPancakeDirection          = {}\n", ZeldovichPancakeDirection);
    enzo::print(Outfptr, "ZeldovichPancakeCentralOffset      = {:f}\n",
                ZeldovichPancakeCentralOffset);
    enzo::print(Outfptr, "ZeldovichPancakeOmegaBaryonNow     = {:f}\n",
                ZeldovichPancakeOmegaBaryonNow);
    enzo::print(Outfptr, "ZeldovichPancakeOmegaCDMNow        = {:f}\n",
                ZeldovichPancakeOmegaCDMNow);
    enzo::print(Outfptr, "ZeldovichPancakeCollapseRedshift   = {:f}\n",
                ZeldovichPancakeCollapseRedshift);
    enzo::print(Outfptr, "ZeldovichPancakeInitialTemperature = {:f}\n",
                ZeldovichPancakeInitialTemperature);
    enzo::print(Outfptr, "ZeldovichPancakeInitialGasVelocity = {:f}\n",
                ZeldovichPancakeInitialGasVelocity);

    for (int dim = 0; dim < MAX_DIMENSION; dim++)
      ZeldovichPancakeInitialUniformBField[dim] *= MagneticUnits;
    enzo::print(Outfptr, "ZeldovichPancakeInitialUniformBField = ");
    WriteListOfFloats(Outfptr, 3, ZeldovichPancakeInitialUniformBField);
  }

  return SUCCESS;
}
