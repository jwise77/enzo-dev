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
    if (MyProcessorNumber == ProcessorNumber) {
      this->FreeBaryonFieldSlot(FieldNum);
    }

    for (Eint i = FieldNum; i < NumberOfBaryonFields - 1; i++) {
      FieldType[i] = FieldType[i + 1];
      if (MyProcessorNumber == ProcessorNumber) {
        BaryonField[i] = BaryonField[i + 1];
      }
    }
    FieldType[NumberOfBaryonFields - 1] = FieldUndefined;
    if (MyProcessorNumber == ProcessorNumber) {
      BaryonField[NumberOfBaryonFields - 1] = NULL;
    }
    NumberOfBaryonFields--;
  }  // ENDFOR field

  return SUCCESS;
}
