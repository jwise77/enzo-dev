/***********************************************************************
/
/  REFLECTS CHANGES IN STAR PARTICLE IN NORMAL PARTICLE
/
/  written by: John Wise
/  date:       March, 2009
/  modified1:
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
#include "phys_constants.h"

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);

Eint grid::MirrorStarParticles(void) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  Eint i, dim, place = -1;
  Real MassConversion;
  Star *cstar;

  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);

  MassConversion =
      (Real)(double(LengthUnits * CellWidth[0][0]) * double(LengthUnits * CellWidth[0][0]) *
             double(LengthUnits * CellWidth[0][0]) * double(DensityUnits) / SolarMass);

  for (cstar = Stars; cstar; cstar = cstar->NextStar) {
    // Find where this star particle is stored in main arrays
    place = -1;
    for (i = 0; i < NumberOfParticles; i++)
      if (ParticleNumber[i] == cstar->Identifier) {
        place = i;
        break;
      }

    if (place < 0)
      ENZO_FAIL("Cannot find matching particle for this star.");

    // Change all particle data in favor of updated Star particle
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      ParticlePosition[dim][place] = cstar->pos[dim];
      ParticleVelocity[dim][place] = cstar->vel[dim];
    }
    ParticleMass[place] = (Real)(cstar->Mass / MassConversion);
    ParticleType[place] = cstar->type;
    ParticleAttribute[0][place] = cstar->BirthTime;
    ParticleAttribute[1][place] = cstar->LifeTime;

  }  // ENDFOR stars

  return SUCCESS;
}
