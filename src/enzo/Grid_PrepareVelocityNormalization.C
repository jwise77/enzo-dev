/***********************************************************************
/
/  GRID CLASS (PREPARE NORMALIZATION FOR VELOCITY FIELDS)
/            
/
/  written by: Tom Abel
/  date:       September, 2009
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

/* Accumulate active-cell volume-weighted velocity squared (*v_rms) and total
 * active volume (*Volume) in code units for global RMS velocity normalization.
 * Host-only read access on ProcessorNumber == MyProcessorNumber via
 * RequireOnHost; returns immediately on non-owning ranks. */
int grid::PrepareVelocityNormalization(double *v_rms, double *Volume) {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);

  /* Find fields: density, total energy, velocity1-3. */
  int DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum;
  enzo::print(stderr, "GPREPARVN: \n");
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
    enzo::print(stderr, "GPRFN: Error in IdentifyPhysicalQuantities.\n");
    ENZO_FAIL("");
  }

  int i, j, k, index;
  double MassFactor = 1;
  for (int dim = 0; dim < GridRank; dim++)
    MassFactor *= CellWidth[dim][0];

  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++)
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
        index = GRIDINDEX_NOGHOST(i, j, k);
        for (int dim = 0; dim < GridRank; dim++) {
          int vel = Vel1Num + dim;
          (*v_rms) += BaryonField[vel][index] * BaryonField[vel][index] * MassFactor;
        }
        (*Volume) += MassFactor;
      }

  return SUCCESS;
}
