#define DEBUG 0
/***********************************************************************
/
/  GRID CLASS (DELETE EMISSIVITY FIELDS)
/
/  written by: John Wise
/  date:       July, 2009
/  modified1:
/
/  PURPOSE: 
/
************************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "ExternalBoundary.h"
#include "Fluxes.h"
#include "GridList.h"
#include "Grid.h"

Eint grid::DeleteEmissivity(void) {
  Eint field, FieldNum, FirstField, LastField;

  if (RadiativeTransfer == FALSE || RadiativeTransferFLD == FALSE)
    return SUCCESS;

  FirstField = Emissivity0;
  LastField = Emissivity0;

  for (field = FirstField; field <= LastField; field++) {
    FieldNum = FindField(field, FieldType, NumberOfBaryonFields);
    if (FieldNum < 0)
      continue;
    const Eint old_nbf = NumberOfBaryonFields;
    bool slab_owned = false;
    if (MyProcessorNumber == ProcessorNumber) {
      this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      slab_owned = (BaryonSlab_ != NULL && BaryonFieldStride_ > 0);
    }

    for (Eint i = FieldNum; i < old_nbf - 1; i++) {
      FieldType[i] = FieldType[i + 1];
    }
    FieldType[old_nbf - 1] = FieldUndefined;
    if (MyProcessorNumber == ProcessorNumber) {
      this->FreeBaryonFieldSlot(FieldNum);
      for (Eint i = FieldNum; i < old_nbf - 1; i++) {
        BaryonField[i] = BaryonField[i + 1];
      }
      BaryonField[old_nbf - 1] = NULL;
      if (slab_owned && old_nbf - 1 > 0) {
        Eint grid_size = 1;
        for (Eint dim = 0; dim < GridRank; dim++) {
          grid_size *= GridDimension[dim];
        }
        this->RepackBaryonSlab(old_nbf - 1, grid_size);
      }
    }
    NumberOfBaryonFields--;
  }  // ENDFOR field

  return SUCCESS;
}
