/***********************************************************************
/
/  FINDS THE MINIMUM PARTICLE MASS
/
/  written by: John Wise
/  date:       April, 2009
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

Eint grid::FindMinimumParticleMass(Real &min_mass, Eint level) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
  if (NumberOfParticles == 0)
    return SUCCESS;

  /* Don't consider anything under this mass (most likely for disabled
     particles) */

  const Real threshold = 1e-10;

  Eint i;
  Real MassFactor = pow(8.0, -level);

  if (NumberOfParticleAttributes == 0) {
    for (i = 0; i < NumberOfParticles; i++)
      if (ParticleType[i] == PARTICLE_TYPE_DARK_MATTER && ParticleMass[i] > threshold)
        min_mass = enzo::min(min_mass, MassFactor * ParticleMass[i]);
  } else {
    for (i = 0; i < NumberOfParticles; i++)
      if (ParticleType[i] == PARTICLE_TYPE_DARK_MATTER && ParticleAttribute[0][i] <= 0.0 &&
          ParticleMass[i] > threshold)
        min_mass = enzo::min(min_mass, MassFactor * ParticleMass[i]);
  }

  return SUCCESS;
}
