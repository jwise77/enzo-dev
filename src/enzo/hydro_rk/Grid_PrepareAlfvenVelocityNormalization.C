/***********************************************************************
/
/  GRID CLASS (PREPARE NORMALIZATION FOR MAGNETIC FIELDS)
/            
/
/  written by: Tom Abel
/  date:       June, 2011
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

Eint grid::PrepareAlfvenVelocityNormalization(double *v_rms, double *Volume) {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(
      enzo::target::kBaryons,
      enzo::target::AccessMode::kReadOnly); /* Find fields: density, total energy, velocity1-3. */

  Eint DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num, B3Num;
  enzo::print(stderr, "GPREPARVN: \n");
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    enzo::print(stderr, "GPRFN: Error in IdentifyPhysicalQuantities.\n");
    ENZO_FAIL("");
  }

  Eint i, j, k, index;
  double MassFactor = 1;
  for (Eint dim = 0; dim < GridRank; dim++)
    MassFactor *= CellWidth[dim][0];

  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++)
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
        index = GRIDINDEX_NOGHOST(i, j, k);
        for (Eint dim = 0; dim < GridRank; dim++) {
          Eint bf = B1Num + dim;
          (*v_rms) += BaryonField[bf][index] * BaryonField[bf][index] /
                      BaryonField[DensNum][index] * MassFactor;
        }
        (*Volume) += MassFactor;
      }

  return SUCCESS;
}
