/***********************************************************************
/
/  GRID CLASS (ADD FLUXES IN ARGUMENT TO THE BOUNDARY FLUXES OF THIS GRID)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

// Solve the hydro equations with the solver, saving the subgrid fluxes
//

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

/* function prototypes */

Eint grid::AddToBoundaryFluxes(fluxes *BoundaryFluxesToBeAdded) {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber || !UseHydro)
    return SUCCESS;

  Eint i, j, dim, field;

  /* Error check */

  if (BoundaryFluxes == NULL) {
    ENZO_FAIL("grid->AddToBoundarFluxes BoundaryFluxes not defined.\n");
  }

  if (BoundaryFluxesToBeAdded == NULL) {
    ENZO_FAIL("grid->AddToBoundarFluxes BoundaryFluxesToBeAdded not defined.\n");
  }

  if (NumberOfBaryonFields <= 0) {
    return SUCCESS;
  }

  if (enzo::target::gpu_active() &&
      (BoundaryFluxes->FluxDeviceValid || BoundaryFluxesToBeAdded->FluxDeviceValid)) {
    RequireFluxesOnDevice(BoundaryFluxes, GridRank, NumberOfBaryonFields,
                          enzo::target::AccessMode::kReadWrite);
    RequireFluxesOnDevice(BoundaryFluxesToBeAdded, GridRank, NumberOfBaryonFields,
                          enzo::target::AccessMode::kReadOnly);
    if (BoundaryFluxes->FluxDeviceSlab != nullptr &&
        BoundaryFluxesToBeAdded->FluxDeviceSlab != nullptr &&
        BoundaryFluxes->FluxTotalElems == BoundaryFluxesToBeAdded->FluxTotalElems &&
        BoundaryFluxes->FluxTotalElems > 0) {
      Real *d_dst = BoundaryFluxes->FluxDeviceSlab;
      const Real *d_src = BoundaryFluxesToBeAdded->FluxDeviceSlab;
      const Eint n_elems = static_cast<Eint>(BoundaryFluxes->FluxTotalElems);
      enzo::exec::ExecPolicy pol;
      pol.allow_gpu = true;
      enzo::exec::parallel_for_1d(n_elems, pol, [=](Eint idx) { d_dst[idx] += d_src[idx]; });
      return SUCCESS;
    }
  }

  RequireFluxesOnHost(BoundaryFluxes, enzo::target::AccessMode::kReadWrite);
  RequireFluxesOnHost(BoundaryFluxesToBeAdded, enzo::target::AccessMode::kReadOnly);

  /* add the fluxes of the structure pointed to by the argument to
     the fluxes of this grid. */

  for (dim = 0; dim < GridRank; dim++) {
    /* compute size (in floats) of flux storage and then copy.  */

    Eint size = 1;
    for (j = 0; j < GridRank; j++)
      size *= BoundaryFluxesToBeAdded->LeftFluxEndGlobalIndex[dim][j] -
              BoundaryFluxesToBeAdded->LeftFluxStartGlobalIndex[dim][j] + 1;

    /* copy */

    for (field = 0; field < NumberOfBaryonFields; field++)
      for (i = 0; i < size; i++) {
        BoundaryFluxes->LeftFluxes[field][dim][i] +=
            BoundaryFluxesToBeAdded->LeftFluxes[field][dim][i];
        BoundaryFluxes->RightFluxes[field][dim][i] +=
            BoundaryFluxesToBeAdded->RightFluxes[field][dim][i];
      }
  }

  return SUCCESS;
}
