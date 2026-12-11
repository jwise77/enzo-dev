/***********************************************************************
/
/  COMPUTE AND RETURN THE RADIATION UNITS
/
/  written by: Daniel R. Reynolds
/  date:       June 2008
/  modified1:
/
/  PURPOSE:  Returns the radiation units in CGS:
/
/  
/  NOTE: 
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include "macros_and_parameters.h"
#include "units.h"
#include "typedefs.h"
#include "global_data.h"
#include "phys_constants.h"

/* function prototypes */

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, double *MassUnits, FLOAT Time);

Eint RadiationGetUnits(Real *RadiationUnits, FLOAT Time)

{
  double MassUnits = 1.0;
  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1.0, TimeUnits = 1.0,
       VelocityUnits = 1.0;

  // Get Enzo units
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               &MassUnits, Time) == FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }

  *RadiationUnits = DensityUnits * VelocityUnits * VelocityUnits;

  return SUCCESS;
}
