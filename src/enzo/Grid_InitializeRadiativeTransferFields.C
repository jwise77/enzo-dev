/***********************************************************************
/
/  GRID CLASS (INITIALIZE RADIATIVE TRANSFER FIELDS)
/
/  written by: Tom Abel
/  date:       June, 2003
/  modified1:
/
/ PURPOSE: we initialize photo and heating rates and the acceleration
/          field from radiation pressure.
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "ExternalBoundary.h"
#include "Fluxes.h"
#include "GridList.h"
#include "Grid.h"

Eint FindField(Eint field, Eint farray[], Eint numfields);

Eint grid::InitializeRadiativeTransferFields() {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  const bool need_ray_zero = (HasRadiation == TRUE || RTFieldsDirty == TRUE);
  const bool fused_lw_allstars = (RadiativeTransferOpticallyThinH2 == TRUE && ProblemType != 50 &&
                                  EnabledActiveParticlesCount == 0);
  const bool need_lw_zero =
      (MultiSpecies > 1 && !RadiativeTransferFLD && (!fused_lw_allstars || kdissH2IDirty == TRUE));

  if (!need_ray_zero && !need_lw_zero) {
    HasRadiation = FALSE;
    MaximumkphIfront = 0;
    return SUCCESS;
  }

  Eint kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kdissH2IINum, kphHMNum;
  IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum,
                                  kdissH2IINum);

  std::size_t size = 1;
  for (Eint dim = 0; dim < GridRank; dim++)
    size *= static_cast<std::size_t>(GridDimension[dim]);
  const std::size_t nbytes = size * sizeof(Real);

  if (need_ray_zero) {
    memset(BaryonField[kphHINum], 0, nbytes);
    memset(BaryonField[gammaNum], 0, nbytes);

    if (RadiativeTransferHydrogenOnly == FALSE) {
      memset(BaryonField[kphHeINum], 0, nbytes);
      memset(BaryonField[kphHeIINum], 0, nbytes);
    }

    if (MultiSpecies > 1 && !RadiativeTransferFLD) {
      memset(BaryonField[kphHMNum], 0, nbytes);
      memset(BaryonField[kdissH2IINum], 0, nbytes);
    }

    if (RadiationPressure) {
      Eint RPresNum1, RPresNum2, RPresNum3;
      IdentifyRadiationPressureFields(RPresNum1, RPresNum2, RPresNum3);
      memset(BaryonField[RPresNum1], 0, nbytes);
      memset(BaryonField[RPresNum2], 0, nbytes);
      memset(BaryonField[RPresNum3], 0, nbytes);
    }

    if (RadiativeTransferLoadBalance) {
      Eint RaySegNum = FindField(RaySegments, FieldType, NumberOfBaryonFields);
      memset(BaryonField[RaySegNum], 0, nbytes);
    }

    RTFieldsDirty = FALSE;
  }

  if (need_lw_zero) {
    memset(BaryonField[kdissH2INum], 0, nbytes);
    if (fused_lw_allstars) {
      kdissH2IDirty = FALSE;
      kdissH2IActiveNonZero = FALSE;
    }
  }

  HasRadiation = FALSE;
  MaximumkphIfront = 0;

  return SUCCESS;
}
