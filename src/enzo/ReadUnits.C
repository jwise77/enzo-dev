/***********************************************************************
/
/  READS UNITS FROM INPUT FILE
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
#include <math.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "units.h"
#include "phys_constants.h"

// Parses CGS-to-code scale factors (MassUnits, DensityUnits, LengthUnits, TimeUnits) from
// fptr into Global*Units. Enforces GlobalMassUnits = GlobalDensityUnits * GlobalLengthUnits^3
// (preferring MassUnits if both are set) and sets GlobalTimeUnits = 1/sqrt(G * DensityUnits)
// when SelfGravity is active and TimeUnits was omitted; rank 0 emits diagnostics.
int ReadUnits(FILE *fptr) {
  char line[MAX_LINE_LENGTH];

  /* Set defaults. */

  GlobalMassUnits = 1.0;
  GlobalDensityUnits = 1.0;
  GlobalLengthUnits = 1.0;
  GlobalTimeUnits = 1.0;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    /* read parameters */
    enzo::read_param(line, "MassUnits", GlobalMassUnits);
    enzo::read_param(line, "DensityUnits", GlobalDensityUnits);
    enzo::read_param(line, "LengthUnits", GlobalLengthUnits);
    enzo::read_param(line, "TimeUnits", GlobalTimeUnits);
  }

  /* If both mass and density units specified, use only mass and print warning */

  if (GlobalDensityUnits != 1.0 && GlobalMassUnits != 1.0) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(stderr,
                  "Warning! Density and Mass units are both defined. Using only MassUnits.\n");
    GlobalDensityUnits = 1.0;
  }

  /* if only one of density/mass units specifed, calculate the other one */
  if (GlobalMassUnits == 1.0)
    GlobalMassUnits = (double)(double(GlobalDensityUnits) * pow(GlobalLengthUnits, 3));
  else if (GlobalDensityUnits == 1.0)
    GlobalDensityUnits = (Real)(double(GlobalMassUnits) / pow(GlobalLengthUnits, 3));

  /* When Gravity is used one does not have the freedom to set Length, Density and time units */
  /* We blindly assume here  that if you specified the DensityUnits you want to set the time units
     accordingly.  Tom Abel 2009  
  I doubt this will cause a problem ... but when you read this it probably did ... */
  if (GlobalTimeUnits == 1 && GlobalDensityUnits != 1) {
    if (SelfGravity) {
      GlobalTimeUnits = 1 / sqrt(GravConst * GlobalDensityUnits);
      if (MyProcessorNumber == ROOT_PROCESSOR)
        enzo::print(
            stderr,
            "****** ReadUnits: Set Time Units based on Density Units u_t = 1./sqrt(G u_rho).\n");
    } else {
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print(stderr, "****** Warning! TimeUnits = 1.0 at the moment! \n");
        enzo::print(stderr, "****** You have to choose your own TimeUnits when SelfGravity = 0.\n");
      }
    }
  }

  if (debug)
    enzo::print(stderr, "****** ReadUnits:  {:e} {:e} {:e} {:e} *******\n", GlobalMassUnits,
                GlobalDensityUnits, GlobalLengthUnits, GlobalTimeUnits);

  return SUCCESS;
}
