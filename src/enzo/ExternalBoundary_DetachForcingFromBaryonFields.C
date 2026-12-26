/***********************************************************************
/
/  EXTERNAL BOUNDARY CLASS (DETACH RANDOM FORCING FIELDS FROM THE LIST OF
/                           BARYON FIELDS)
/
/  written by: Alexei Kritsuk
/  date:       January 2004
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

// Reverses `AppendForcingToBaryonFields()` by resetting the trailing
// `BoundaryRank` entries of `BoundaryFieldType` to `FieldUndefined` and
// decrementing `NumberOfBaryonFields` by `BoundaryRank`.
int ExternalBoundary::DetachForcingFromBaryonFields() {
  for (int dim = 0; dim < BoundaryRank; dim++)
    BoundaryFieldType[NumberOfBaryonFields - 1 - dim] = FieldUndefined;
  NumberOfBaryonFields -= BoundaryRank;

  if (debug)
    enzo::print("ForcingDetachedFromBoundary NBF {}\n", NumberOfBaryonFields);

  return SUCCESS;
}
