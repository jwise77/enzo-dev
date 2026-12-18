#define DEBUG 0
/***********************************************************************
/
/  GRID CLASS (CELL CENTERED RADIATION FIELD FROM VERTEX-CENTERED)
/
/  written by: John Wise
/  date:       February, 2008
/  modified1:
/
/  PURPOSE: Takes vertex-centered field in InterpolatedField[] and 
/           computes the cell-centered counterpart are puts it in 
/           BaryonField[].  Must divide by cell-centered absorbed 
/           density.
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "fortran.def"
#include "Grid.h"

Eint grid::ConvertToCellCenteredRadiation() {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  if (!HasRadiation)
    return SUCCESS;

  /* Find radiative transfer fields. */

  Eint kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
  IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum,
                                  kdissH2IINum);

  Eint rkph, rgamma, field;

  for (field = 0; field < NumberOfBaryonFields; field++)
    if (FieldsToInterpolate[field] == TRUE) {
      rkph = FieldUndefined;
      rgamma = FieldUndefined;
      switch (FieldType[field]) {
        case HIDensity:
          rkph = kphHINum;
          rgamma = gammaNum;
          break;
        case HeIDensity:
          if (RadiativeTransferHydrogenOnly == FALSE)
            rkph = kphHeINum;
          break;
        case HeIIDensity:
          if (RadiativeTransferHydrogenOnly == FALSE)
            rkph = kphHeIINum;
          break;
      }  // ENDSWITCH field

      if (rkph != FieldUndefined) {
        if (InterpolatedField[rkph] == NULL) {
          ENZO_VFAIL("InterpolatedField[{}] not allocated.\n", rkph)
        }
        this->ComputeCellCenteredField(rkph);
      }

      if (rgamma != FieldUndefined) {
        if (InterpolatedField[rgamma] == NULL) {
          ENZO_VFAIL("InterpolatedField[{}] not allocated.\n", rgamma)
        }
        this->ComputeCellCenteredField(rgamma);
      }

    }  // ENDIF fields to interpolate

  /* Clean up :: these are defined in ComputeCellCenteredField */

  if (BaryonField[NumberOfBaryonFields] != NULL) {
    this->FreeBaryonFieldSlot(NumberOfBaryonFields);
    delete[] InterpolatedField[NumberOfBaryonFields];
    InterpolatedField[NumberOfBaryonFields] = NULL;
  }

  return SUCCESS;
}
