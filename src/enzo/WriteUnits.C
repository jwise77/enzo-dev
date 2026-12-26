/***********************************************************************
/
/  WRITES UNITS TO AN OUTPUT FILE
/
/  written by: Elizabeth Tasker
/  date:       May, 2005
/  modified1:
/
/  PURPOSE:
/
/  NOTE: 
/
************************************************************************/

#include <string.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "units.h"

// Write global code-to-CGS unit conversion factors (`GlobalMassUnits` [g],
// `GlobalDensityUnits` [g/cm^3], `GlobalTimeUnits` [s], `GlobalLengthUnits` [cm])
// into the `[Physical Units]` section of parameter file stream `fptr`.
int WriteUnits(FILE *fptr) {
  /* write output to file */

  enzo::ParamSection sec(fptr, "Physical Units");
  sec.write_full("MassUnits", GlobalMassUnits);
  sec.write_full("DensityUnits", GlobalDensityUnits);
  sec.write_full("TimeUnits", GlobalTimeUnits);
  sec.write_full("LengthUnits", GlobalLengthUnits);

  return SUCCESS;
}
