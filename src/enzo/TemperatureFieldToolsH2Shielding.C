/***********************************************************************
/
/  GRID CLASS (CREATE / CLEAN UP TEMPERATURE FIELD FOR H2 SHIELDING)
/
/  written by: John Regan (using Ji-hoon Kim template)
/  date:       April 2014
/  modified1:
/
/  PURPOSE: create or clean up temperature field for the use 
/           in H2 Shielding in Grid_WalkPhotonPackage.C 
/
/  RETURNS: FAIL or SUCCESS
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

Eint grid::InitializeTemperatureFieldForH2Shield() {
  if (RadiativeTransferH2ShieldType != 1)
    return SUCCESS;

  return this->InitializeTemporaryTemperatureField(this->GetTemperatureFieldNumberForH2Shield());
}

Eint grid::FinalizeTemperatureFieldForH2Shield() {
  if (RadiativeTransferH2ShieldType != 1)
    return SUCCESS;

  return this->FinalizeTemporaryTemperatureField(this->GetTemperatureFieldNumberForH2Shield());
}

Eint grid::GetTemperatureFieldNumberForH2Shield() {
  const Eint slot = NumberOfBaryonFields + (RadiationXRayComptonHeating ? 1 : 0);
  return (slot < MAX_NUMBER_OF_BARYON_FIELDS) ? slot : -1;
}

Eint grid::InitializeTemperatureFieldForH2IICrossSection() {
  if (RadiativeTransferH2IIDiss != TRUE)
    return SUCCESS;

  return this->InitializeTemporaryTemperatureField(
      this->GetTemperatureFieldNumberForH2IICrossSection());
}

Eint grid::FinalizeTemperatureFieldForH2IICrossSection() {
  if (RadiativeTransferH2IIDiss != TRUE)
    return SUCCESS;

  return this->FinalizeTemporaryTemperatureField(
      this->GetTemperatureFieldNumberForH2IICrossSection());
}

Eint grid::GetTemperatureFieldNumberForH2IICrossSection() {
  const Eint slot = NumberOfBaryonFields + (RadiationXRayComptonHeating ? 1 : 0) +
                    ((RadiativeTransferH2ShieldType == 1) ? 1 : 0);
  return (slot < MAX_NUMBER_OF_BARYON_FIELDS) ? slot : -1;
}
