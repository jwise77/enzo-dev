/***********************************************************************
/
/  GRID CLASS (ALLOCATE AND CLEAR THE GRAVITATING MASS FIELD PARTICLES)
/
/  written by: Greg Bryan
/  date:       June, 1995
/  modified1:
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/

#include <stdio.h>
#include "ErrorExceptions.h"
#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

/* function prototypes */

Eint grid::ClearGravitatingMassFieldParticles() {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  /* Error check. */

  if (GravitatingMassFieldParticlesCellSize == FLOAT_UNDEFINED) {
    ENZO_FAIL("GravitatingMassFieldParticles uninitialized.\n");
  }

  /* Compute size of the gravitating mass field. */

  Eint dim, size = 1;
  for (dim = 0; dim < GridRank; dim++)
    size *= GravitatingMassFieldParticlesDimension[dim];

  /* Allocate and clear the field. */

  if (enzo::target::gpu_active()) {
    this->EnsureGravMassParticlesSlab(size, false);
    if (GravitatingMassFieldParticles == NULL) {
      ENZO_FAIL("malloc error (out of memory?)\n");
    }
    this->RequireOnDevice(enzo::target::kGravMassParticles,
                          enzo::target::AccessMode::kWriteOverwrite);
    enzo::device_pool::zero_device_slab(this->GetDeviceGravitatingMassFieldParticles(),
                                        static_cast<std::size_t>(size) * sizeof(Real));
    return SUCCESS;
  }

  this->EnsureGravMassParticlesSlab(size, true);
  if (GravitatingMassFieldParticles == NULL) {
    ENZO_FAIL("malloc error (out of memory?)\n");
  }

  return SUCCESS;
}
