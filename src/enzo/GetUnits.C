/***********************************************************************
/
/  COMPUTE AND RETURN THE UNITS
/
/  written by: Elizabeth Tasker
/  date:       May, 2005
/  modified1:
/
/  PURPOSE:  Returns the units in CGS:
/
/  
/  NOTE: 
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include <cmath>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "units.h"
#include "typedefs.h"
#include "global_data.h"
#include "phys_constants.h"
#include "TopGridData.h"

// Compute CGS conversion factors (g cm^-3, cm, K per mu, s, cm s^-1) and
// optional MassUnits (g; DensityUnits * LengthUnits^3 in comoving runs or
// GlobalMassUnits otherwise) at simulation time Time.
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, double *MassUnits, FLOAT Time) {
  if (GetUnits(DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }
  if (MassUnits != nullptr) {
    *MassUnits =
        ComovingCoordinates
            ? (static_cast<double>(*DensityUnits) * std::pow(static_cast<double>(*LengthUnits), 3))
            : GlobalMassUnits;
  }
  return SUCCESS;
}

// Compute CGS conversion factors for density, length, temperature (K assuming
// mu = 1), time, and velocity at simulation time Time from CosmologyGetUnits
// or Global*Units.
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time) {
  /* If using cosmology, get cosmology units */
  if (ComovingCoordinates) {
    if (CosmologyGetUnits(DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits,
                          Time) == FAIL) {
      enzo::print(stderr, "Error in CosmologyGetUnits.\n");
      return FAIL;
    }
  } else {
    /* Determine the units. */
    *DensityUnits = GlobalDensityUnits;
    *LengthUnits = GlobalLengthUnits;
    *TemperatureUnits = mh * pow(GlobalLengthUnits / GlobalTimeUnits, 2) / kboltz;  // K
    *TimeUnits = GlobalTimeUnits;
    *VelocityUnits = GlobalLengthUnits / GlobalTimeUnits;  // cm s^-1
  }
  return SUCCESS;
}
