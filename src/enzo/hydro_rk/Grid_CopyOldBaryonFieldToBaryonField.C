#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

Eint grid::CopyOldBaryonFieldToBaryonField() {
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kOldBaryons | enzo::target::kBaryons,
                      enzo::target::AccessMode::kReadWrite);
  Eint size = 1;
  for (Eint dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  for (Eint field = 0; field < NumberOfBaryonFields; field++) {
    if (OldBaryonField[field] == NULL) {
      enzo::print(stderr, "OldBaryonField missing.\n");
      return FAIL;
    }

    for (Eint i = 0; i < size; i++)
      BaryonField[field][i] = OldBaryonField[field][i];
  }

  return SUCCESS;
}
