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
#include <cstring>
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
      slab_owned = (BaryonSlab_ != NULL && BaryonFieldStride_ > 0 &&
                    BaryonField[FieldNum] != NULL && IsSlabOwnedBaryonPtr(BaryonField[FieldNum]));
    }

    for (Eint i = FieldNum; i < old_nbf - 1; i++) {
      FieldType[i] = FieldType[i + 1];
    }
    FieldType[old_nbf - 1] = FieldUndefined;
    if (MyProcessorNumber == ProcessorNumber) {
      if (slab_owned) {
        const std::size_t bytes = static_cast<std::size_t>(BaryonFieldStride_) * sizeof(Real);
        for (Eint i = FieldNum; i < old_nbf - 1; i++) {
          if (BaryonField[i + 1] != NULL) {
            std::memmove(BaryonField[i], BaryonField[i + 1], bytes);
          } else {
            std::memset(BaryonField[i], 0, bytes);
          }
        }
        this->FreeBaryonFieldSlot(old_nbf - 1);
      } else {
        this->FreeBaryonFieldSlot(FieldNum);
        for (Eint i = FieldNum; i < old_nbf - 1; i++) {
          BaryonField[i] = BaryonField[i + 1];
        }
      }
      BaryonField[old_nbf - 1] = NULL;
    }
    NumberOfBaryonFields--;
  }  // ENDFOR field

  return SUCCESS;
}
