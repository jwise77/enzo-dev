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

Eint WriteUnits(FILE *fptr) {
  /* write output to file */

  enzo::write_param_full(fptr, "MassUnits", GlobalMassUnits);
  enzo::write_param_full(fptr, "DensityUnits", GlobalDensityUnits);
  enzo::write_param_full(fptr, "TimeUnits", GlobalTimeUnits);
  enzo::write_param_full(fptr, "LengthUnits", GlobalLengthUnits);

  return SUCCESS;
}
