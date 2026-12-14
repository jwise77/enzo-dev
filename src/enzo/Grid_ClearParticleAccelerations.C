/***********************************************************************
/
/  GRID CLASS (ALLOCATES AND CLEARS THE ACCELERATION FIELD FOR PARTICLESS)
/
/  written by: Greg Bryan
/  date:       March, 1995
/  modified1:
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

Eint grid::ClearParticleAccelerations() {
  Eint i, dim;

  if (NumberOfParticles > 0) {
    const Eint ndim_acc = GridRank + ComputePotential;
    for (dim = 0; dim < ndim_acc; dim++) {
      if (ParticleAcceleration[dim] != NULL)
        enzo::print(stderr, "ClearParticleAccelerations: Field not NULL.\n");
    }
    this->AllocateParticleAccelSlab(NumberOfParticles, ComputePotential != 0, true);
  }

  if (NumberOfActiveParticles > 0)

    /* Loop over active dimension */

    for (dim = 0; dim < GridRank + ComputePotential; dim++) {
      /* Error check. */

      if (ActiveParticleAcceleration[dim] != NULL)
        enzo::print(stderr, "ClearParticleAccelerations: Field not NULL.\n");

      /* Allocate accleration field. */

      ActiveParticleAcceleration[dim] = new Real[NumberOfActiveParticles];

      /* Clear it. */

      for (i = 0; i < NumberOfActiveParticles; i++)
        ActiveParticleAcceleration[dim][i] = 0.0;
    }

  return SUCCESS;
}
