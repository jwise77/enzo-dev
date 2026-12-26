/***********************************************************************
/
/  ADD ANY MASS MARKED FOR ACCRETION ONTO THE STAR PARTICLE
/
/  written by: John Wise
/  date:       March, 2009
/  modified1: Ji-hoon Kim
/             September, 2009
/
************************************************************************/
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Star.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "phys_constants.h"

/* Accumulate scheduled (accretion_time/accretion_rate) and pending (DeltaMass) accretion
   onto this->Mass [Msun], update velocity and Metallicity conservatively, and prune
   consumed entries from the accretion schedule.
   Units: time and dt are code time; accretion_rate is in Msun/s (scaled by TimeUnits);
   Mass and DeltaMass are in Msun; vel is code velocity. Host-only per-Star update. */
int Star::Accrete(void) {
  if (this->CurrentGrid == NULL || (this->naccretions == 0 && fabs(this->DeltaMass) < tiny_number))
    return SUCCESS;

  int dim, i, n, count;
  FLOAT time = CurrentGrid->Time;
  Real dt = CurrentGrid->dtFixed;
  Real this_dt = 0.0;

  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, time);

  /* Sum up prescribed mass accretion, then add to mass */

  n = 0;
  while (n < naccretions && accretion_time[n] <= time + dt) {
    if (n + 1 == naccretions)
      this_dt = time - accretion_time[n];
    else
      this_dt = accretion_time[n + 1] - accretion_time[n];
    DeltaMass += accretion_rate[n++] * this_dt * TimeUnits;
  }

  //  printf("star::Accrete: old_Mass = %lf, DeltaMass = %f\n", Mass, DeltaMass);
  double old_mass = static_cast<double>(Mass);
  Mass = static_cast<Real>(old_mass + static_cast<double>(DeltaMass));
  //  FinalMass += (double)(DeltaMass);
  //  printf("star::Accrete: new_Mass = %lf, DeltaMass = %f\n", Mass, DeltaMass);

  /* Conserve momentum: change star particle velocity due to accreted material */

  /* [1] For BlackHole, 
     it is now accurately done in Star_SubtractAccretedMassFromCell */

  /* [2] For Star Formation, 
     We can still do this in approximate way (JHW, Jan10) */

  double ratio1, ratio2;

  if (type != MBH && type != BlackHole) {
    ratio2 = (Mass > static_cast<Real>(0))
                 ? (static_cast<double>(DeltaMass) / static_cast<double>(Mass))
                 : 0.0;
    ratio1 = 1.0 - ratio2;
    Metallicity = ratio1 * Metallicity + ratio2 * deltaZ;
    deltaZ = 0.0;
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      vel[dim] = ratio1 * vel[dim] + ratio2 * delta_vel[dim];
      delta_vel[dim] = 0.0;
    }
  } else {
    deltaZ = 0.0;
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      delta_vel[dim] = 0.0;
    }
  }

  /* [3] For MBH, 
     because gas mass is added to MBH from many cells with zero net momentum,
     just decrease the particle's velocity accordingly. */

  if (type == MBH && Mass > static_cast<Real>(0)) {
    const Real v_scale = static_cast<Real>(old_mass / static_cast<double>(Mass));
    vel[0] *= v_scale;
    vel[1] *= v_scale;
    vel[2] *= v_scale;
  }

  /* Keep the last accretion_rate for future use */

  if (n > 0)
    last_accretion_rate = accretion_rate[n - 1];

  enzo::print(stdout,
              "star::Accrete:  last_accretion_rate = {} SolarMass/yr, time = {}, accretion_time[0] "
              "= {}, this_dt = {}, DeltaMass = {}, Mass = {:f}\n",
              enzo::full_prec(last_accretion_rate * yr_s), enzo::full_prec(time),
              enzo::full_prec(accretion_time != NULL ? accretion_time[0] : FLOAT(0.0)),
              enzo::full_prec(this_dt), enzo::full_prec(DeltaMass), Mass);

  /* Remove consumed entries from the accretion schedule (0 heap allocs when <= 2 remain). */

  const int total_prev = naccretions;
  const int remain = total_prev - n;
  if (remain > 0) {
    FLOAT stack_t[2];
    Real stack_r[2];
    FLOAT *temp_time = (remain <= 2) ? stack_t : new FLOAT[remain];
    Real *temp_rate = (remain <= 2) ? stack_r : new Real[remain];
    count = 0;
    for (i = 0; i < total_prev; i++) {
      if (accretion_time[i] > time + dt && count < remain) {
        temp_rate[count] = accretion_rate[i];
        temp_time[count] = accretion_time[i];
        count++;
      }
    }
    SetAccretionSchedule(count, temp_time, temp_rate);
    if (remain > 2) {
      delete[] temp_rate;
      delete[] temp_time;
    }
  } else {
    FreeAccretionSchedule();
  }

  return SUCCESS;
}
