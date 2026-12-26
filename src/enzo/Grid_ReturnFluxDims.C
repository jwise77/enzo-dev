/***********************************************************************
/
/  GRID CLASS (RETURN FLUX DIMS IN FLUX STRUCTURE)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include <string.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

/* Populate Flux global start/end indices by scaling BoundaryFluxes bounds by
 * 1 / RefinementFactors[dim] (creating BoundaryFluxes if absent) and null all
 * Flux.LeftFluxes and Flux.RightFluxes pointers for caller cleanup.
 * Operates on host grid metadata on any rank. */
int grid::ReturnFluxDims(fluxes &Flux, int RefinementFactors[]) {
  /* If the BoundaryFluxes structure doesn't exist yet, then create it. */

  if (BoundaryFluxes == NULL)
    this->PrepareBoundaryFluxes();

  for (int i = 0; i < GridRank; i++)
    for (int j = 0; j < GridRank; j++) {
      Flux.LeftFluxStartGlobalIndex[i][j] = enzo::nint<std::int64_t>(
          BoundaryFluxes->LeftFluxStartGlobalIndex[i][j] / RefinementFactors[j]);
      Flux.LeftFluxEndGlobalIndex[i][j] = enzo::nint<std::int64_t>(
          BoundaryFluxes->LeftFluxEndGlobalIndex[i][j] / RefinementFactors[j]);
      Flux.RightFluxStartGlobalIndex[i][j] = enzo::nint<std::int64_t>(
          BoundaryFluxes->RightFluxStartGlobalIndex[i][j] / RefinementFactors[j]);
      Flux.RightFluxEndGlobalIndex[i][j] = enzo::nint<std::int64_t>(
          BoundaryFluxes->RightFluxEndGlobalIndex[i][j] / RefinementFactors[j]);
    }

  /* set all to NULL for easier clean-up. */

  for (int dim = 0; dim < MAX_DIMENSION; dim++)
    for (int field = 0; field < MAX_NUMBER_OF_BARYON_FIELDS; field++) {
      Flux.LeftFluxes[field][dim] = NULL;
      Flux.RightFluxes[field][dim] = NULL;
    }

  return SUCCESS;
}
