/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE GRID FOR A STAR PARTICLE TEST)
/
/  written by: Greg Bryan
/  date:       June, 2012
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "phys_constants.h"

Eint grid::TestStarParticleInitializeGrid(Real TestStarParticleStarMass, Real *Initialdt,
                                          FLOAT TestStarParticleStarVelocity[],
                                          FLOAT TestStarParticleStarPosition[]) {
  /* declarations */

  Real CentralMass = 1.0;
  Eint i, dim;

  /* Keep NumberOfParticleAttributes consistent across all MPI ranks. */

  if (NumberOfParticleAttributes < 4)
    NumberOfParticleAttributes = 4;

  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  /* Get Units. */

  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1;
  double MassUnits = 1;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               &MassUnits, Time) == FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  /* Set Central Mass in simulation units */

  CentralMass = TestStarParticleStarMass * SolarMass * pow(LengthUnits * CellWidth[0][0], -3.0) /
                DensityUnits;

  enzo::print("Central Mass: {:f} \n", CentralMass);

  /* Set number of particles for this grid and allocate space. */

  NumberOfParticles = 1;
  this->AllocateNewParticles(NumberOfParticles);
  for (Eint attr = 0; attr < NumberOfParticleAttributes; attr++)
    ParticleAttribute[attr][0] = 0.0;
  enzo::print("Allocated {} particles\n", NumberOfParticles);

  /* Set particle IDs and types */

  for (i = 0; i < NumberOfParticles; i++) {
    ParticleNumber[i] = i;
    ParticleType[i] = PARTICLE_TYPE_STAR;
  }

  /* Set central particle. */
  for (dim = 0; dim < GridRank; dim++) {
    ParticlePosition[dim][0] =
        TestStarParticleStarPosition[dim] * (DomainLeftEdge[dim] + DomainRightEdge[dim]) +
        0.5 * CellWidth[0][0];
    ParticleVelocity[dim][0] = TestStarParticleStarVelocity[dim] * 1e5 * TimeUnits / LengthUnits;
  }
  ParticleMass[0] = CentralMass;
  ParticleAttribute[0][0] = Time + 1e-7;

  if (STARFEED_METHOD(UNIGRID_STAR))
    ParticleAttribute[1][0] = 10.0 * Myr_s / TimeUnits;
  if (STARFEED_METHOD(MOM_STAR)) {
    if (StarMakerExplosionDelayTime >= 0.0)
      ParticleAttribute[1][0] = 1.0;
    else
      ParticleAttribute[1][0] = 10.0 * Myr_s / TimeUnits;
  }

  ParticleAttribute[2][0] = 0.0;  // Metal fraction
  ParticleAttribute[3][0] = 0.0;  // metalfSNIa

  return SUCCESS;
}
