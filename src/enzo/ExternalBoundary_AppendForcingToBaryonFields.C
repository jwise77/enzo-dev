/***********************************************************************
/
/  EXTERNAL BOUNDARY CLASS (ADD RANDOM FORCING FIELDS TO THE LIST OF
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

// Temporarily appends `Velocity1..BoundaryRank` slots to `BoundaryFieldType`
// as placeholders for `RandomForcingFields` during boundary/partition exchanges,
// advancing `NumberOfBaryonFields` by `BoundaryRank`. Pair with
// `DetachForcingFromBaryonFields()`.
int ExternalBoundary::AppendForcingToBaryonFields() {
  BoundaryFieldType[NumberOfBaryonFields++] = Velocity1;
  if (BoundaryRank > 1)
    BoundaryFieldType[NumberOfBaryonFields++] = Velocity2;
  if (BoundaryRank > 2)
    BoundaryFieldType[NumberOfBaryonFields++] = Velocity3;

  if (debug)
    enzo::print("ForcingAppendedToBoundary NBF {}\n", NumberOfBaryonFields);

  return SUCCESS;
}
