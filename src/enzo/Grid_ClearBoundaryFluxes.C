/***********************************************************************
/
/  GRID CLASS (CLEAR/ALLOCATE BOUNDARY FLUXES FOR THIS GRID)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

// Clear the boundary fluxes (allocate first if necesary).
//  Note that we assume the left and right flux boundaries are the same size.
//

#include <stdio.h>
#include <stdlib.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

// Lazily create BoundaryFluxes via PrepareBoundaryFluxes() (assuming equal left and right
// face sizes) and allocate/zero-initialize the host or device flux slab for
// NumberOfBaryonFields > 0 when owned by MyProcessorNumber.
void grid::ClearBoundaryFluxes() {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return;

  /* If the BoundaryFluxes structure doesn't exist yet, then create it. */

  if (BoundaryFluxes == NULL)
    this->PrepareBoundaryFluxes();

  /* Allocate pooled host/device flux slab if necessary and clear to zero. */

  if (NumberOfBaryonFields > 0) {
    AllocateFluxesSlab(BoundaryFluxes, GridRank, NumberOfBaryonFields, /*zero_init=*/true,
                       /*prefer_device=*/enzo::target::gpu_active());
  }
}
