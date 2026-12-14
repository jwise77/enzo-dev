/***********************************************************************
/
/  GRID CLASS (ADD FIELD MASS TO MASS FLAGGING FIELD)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

//
/* function prototypes */

Eint FindField(Eint f, Eint farray[], Eint n);

Eint grid::AddFieldMassToMassFlaggingField() {
  Eint i, DensField;
  Real CellVolume;

  if (NumberOfBaryonFields > 0) {
    if (enzo::target::gpu_active()) {
      this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    }
    /* Error check */

    if (MassFlaggingField == NULL) {
      ENZO_FAIL("MassFlaggingField not present.\n");
    }

    /* Find density field */

    if ((DensField = FindField(Density, FieldType, NumberOfBaryonFields)) < 0) {
      ENZO_FAIL("Cannot find density.\n");
    }

    /* calculate grid size */

    Eint dim, size = 1;
    for (dim = 0; dim < GridRank; dim++)
      size *= GridDimension[dim];

    /* Compute cell volume */

    CellVolume = 1.0;
    for (dim = 0; dim < GridRank; dim++)
      CellVolume *= CellWidth[dim][0];

    /* Add mass (method 2). */

    for (i = 0; i < size; i++)
      MassFlaggingField[i] += BaryonField[DensField][i] * CellVolume;
  }

  return SUCCESS;
}
