/***********************************************************************
/
/  GRID CLASS (IDENTIFY THE MULTI-SPECIES FIELDS)
/
/  written by: Tom Abel (adopted from Grid_IdentifySpeciesFields)
/  date:       August, 2003
/  modified1:
/
/  PURPOSE: Return indeces of the relevant radiative transfer fields
/
/  NOTE: 
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

/* function prototypes */

int grid::IdentifyRadiativeTransferFields(int &kphHINum, int &gammaNum, int &kphHeINum,
                                          int &kphHeIINum, int &kdissH2INum, int &kphHMNum,
                                          int &kdissH2IINum) {
  kphHINum = gammaNum = kphHeINum = kphHeIINum = kdissH2INum = kphHMNum = kdissH2IINum = 0;

  if ((RadiativeTransfer) || (RadiativeTransferFLD)) {
    kphHINum = FindField(kphHI, FieldType, NumberOfBaryonFields);
    gammaNum = FindField(PhotoGamma, FieldType, NumberOfBaryonFields);
    if (RadiativeTransferHydrogenOnly == FALSE) {
      kphHeINum = FindField(kphHeI, FieldType, NumberOfBaryonFields);
      kphHeIINum = FindField(kphHeII, FieldType, NumberOfBaryonFields);
    }
    const bool need_hm = enzo::rt::NeedsHMRadiationField();
    const bool need_h2ii = enzo::rt::NeedsH2IIRadiationField();
    if (MultiSpecies > 1) {
      kdissH2INum = FindField(kdissH2I, FieldType, NumberOfBaryonFields);
      kphHMNum = FindField(kphHM, FieldType, NumberOfBaryonFields);
      kdissH2IINum = FindField(kdissH2II, FieldType, NumberOfBaryonFields);
    }
    if (kphHINum < 0 || gammaNum < 0 || kphHeINum < 0 || kphHeIINum < 0 || kdissH2INum < 0 ||
        (need_hm && kphHMNum < 0) || (need_h2ii && kdissH2IINum < 0)) {
      ENZO_VFAIL(
          "Could not identify a RadiativeTransferField!  kphHI={}, gamma={}, kphHeI={}, "
          "kphHeII={}, kdissH2I={}, kphHM={}, kdissH2II={}\n",
          kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum);
    }
  }

  return SUCCESS;
}
