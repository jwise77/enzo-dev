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
    /* Loop over active dimension */
    [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();

    for (dim = 0; dim < GridRank + ComputePotential; dim++) {
      /* Error check. */

      if (ParticleAcceleration[dim] != NULL)
        enzo::print(stderr, "ClearParticleAccelerations: Field not NULL.\n");

      /* Allocate accleration field. */

      ParticleAcceleration[dim] = new Real[NumberOfParticles];

      /* Clear it. */

      Real *acc = ParticleAcceleration[dim];
#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && NumberOfParticles >= 32768) num_threads(inner_nt) \
    schedule(static)
#endif
      for (Eint pidx = 0; pidx < NumberOfParticles; pidx++)
        acc[pidx] = 0.0;
    }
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
