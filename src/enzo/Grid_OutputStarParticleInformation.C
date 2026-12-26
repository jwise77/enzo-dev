/***********************************************************************
/
/  GRID CLASS (OUTPUT STAR PARTICLE INFORMATION)
/
/  written by: Greg Bryan
/  date:       September, 1999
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
#include "CosmologyParameters.h"
#include "Grid.h"
#include "phys_constants.h"

/*
 * Writes star-particle properties (3D code position, mass, attributes) to
 * StarFile as packed 32-bit floats for particles with ParticleAttribute[0] > 0.
 * Converts mass to solar masses in comoving runs (code cell mass otherwise) and
 * scales creation/lifetime attributes (indices 4, 5) by TimeUnits into CGS/yr.
 * Stages kParticles read-only on host on the owning rank. Returns SUCCESS.
 */
int grid::OutputStarParticleInformation(FILE *StarFile) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
  }
  /* Declarations */

  int i, j, dim;

  /* Compute the volume factor. */

  Real CellVolume = 1.0;
  for (dim = 0; dim < GridRank; dim++)
    CellVolume *= CellWidth[dim][0];

  /* Set the Conversion factors for Density and X-rays.  If using comoving
     coordinates use solar masses and Mpc as the intrinsic units.
     Note: The X-ray units have been multiplied by 1.0e-20 to stop overflow.
     Note: The temperature field already has units of K. */

  Real MassConversion = CellVolume;
  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  if (ComovingCoordinates) {
    MassConversion *= Real(double(DensityUnits) * enzo::pow(double(LengthUnits), 3) / SolarMass);
  }

  /* If using star particles, write out star particle info. */

  float buffer[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES + 4];
  for (i = 0; i < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES + 4; i++)
    buffer[i] = 0;
  if (debug)
    enzo::print("NumberOfParticles = {}\n", NumberOfParticles);
  if (StarParticleCreation > 0 && StarFile != NULL && NumberOfParticleAttributes > 0) {
    for (i = 0; i < NumberOfParticles; i++)
      if (ParticleAttribute[0][i] > 0) {
        for (j = 0; j < GridRank; j++)
          buffer[j] = float(ParticlePosition[j][i]);
        buffer[3] = float(ParticleMass[i] * MassConversion);
        for (j = 0; j < NumberOfParticleAttributes; j++)
          buffer[j + 4] = float(ParticleAttribute[j][i]);
        buffer[4] *= TimeUnits;
        buffer[5] *= TimeUnits;
        if (fwrite((void *)buffer, sizeof(float),

                   NumberOfParticleAttributes + 4,
                   StarFile) != (size_t)(NumberOfParticleAttributes + 4))
          perror("error in fwrite");
      }
  }

  return SUCCESS;
}
