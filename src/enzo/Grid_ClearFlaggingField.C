/***********************************************************************
/
/  GRID CLASS (CLEAR THE FLAGGING FIELD)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

// Allocate and clear the flagging field.

#include <stdio.h>
#include "ErrorExceptions.h"
#include "EnzoDevicePool.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

void grid::ClearFlaggingField() {
  /* Return if this grid is not on this processor. */

  if (MyProcessorNumber != ProcessorNumber)
    return;

  /* error check */

  if (FlaggingField != NULL) {
    enzo::print(stderr, "ClearFlaggingField: Warning, field already present.\n");
    this->ReleaseFlaggingSlab();
  }

  /* compute size and allocate */

  Eint size = 1;
  for (Eint dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  if (enzo::target::gpu_active() && !enzo_omp::in_parallel()) {
    this->AllocateFlaggingSlab(size, true);
    this->RequireOnDevice(enzo::target::kFlagging, enzo::target::AccessMode::kWriteOverwrite);
    enzo::device_pool::zero_device_slab(this->GetDeviceFlaggingField(),
                                        static_cast<std::size_t>(size) * sizeof(Eint));
    return;
  }

  this->AllocateFlaggingSlab(size, true);
}
