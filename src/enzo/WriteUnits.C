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
#include "units.h"

Eint WriteUnits(FILE *fptr)
{

  /* write output to file */

  enzo::print(fptr, "MassUnits = {}\n", enzo::full_prec(GlobalMassUnits));
  enzo::print(fptr, "DensityUnits    = {}\n", enzo::full_prec(GlobalDensityUnits));
  enzo::print(fptr, "TimeUnits    = {}\n", enzo::full_prec(GlobalTimeUnits));
  enzo::print(fptr, "LengthUnits  = {}\n", enzo::full_prec(GlobalLengthUnits));
     
  return SUCCESS;
}
