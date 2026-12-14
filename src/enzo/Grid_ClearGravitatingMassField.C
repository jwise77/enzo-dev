/***********************************************************************
/
/  GRID CLASS (ALLOCATE AND CLEAR THE GRAVITATING MASS FIELD)
/
/  written by: Greg Bryan
/  date:       May, 1995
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

Eint grid::ClearGravitatingMassField() {
  /* Return is this is not the right processor. */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  /* Error check. */

  if (GravitatingMassFieldCellSize == FLOAT_UNDEFINED) {
    ENZO_FAIL("GravitatingMassField uninitialized.\n");
  }

  /* compute size of the gravitating mass field */

  Eint dim, size = 1;
  for (dim = 0; dim < GridRank; dim++)
    size *= GravitatingMassFieldDimension[dim];

  /* allocate and clear the field */

  if (enzo::target::gpu_active()) {
    this->EnsureGravMassSlab(size, false);
    if (GravitatingMassField == NULL) {
      ENZO_FAIL("malloc error (out of memory?)\n");
    }
    this->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kWriteOverwrite);
    enzo::device_pool::zero_device_slab(this->GetDeviceGravitatingMassField(),
                                        static_cast<std::size_t>(size) * sizeof(Real));
    return SUCCESS;
  }

  this->EnsureGravMassSlab(size, true);
  if (GravitatingMassField == NULL) {
    ENZO_FAIL("malloc error (out of memory?)\n");
  }

  return SUCCESS;
}
