/***********************************************************************
/
/  GRID CLASS (DELETES ALL PHOTONS)
/
/  written by: John H. Wise
/  date:       November, 2005
/  modified1:  December, 2026 (PhotonPackageSoA refactor)
/
/  PURPOSE: Clear or release all photon SoA arrays on this grid.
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
#include "PhotonPackage.h"

Eint grid::DeletePhotonPackages(Eint DeleteHeadPointer) {
  if (DeleteHeadPointer) {
    PhotonPackages.free_arrays();
    FinishedPhotonPackages.free_arrays();
    PausedPhotonPackages.free_arrays();
  } else {
    PhotonPackages.clear();
    FinishedPhotonPackages.clear();
    PausedPhotonPackages.clear();
  }

  this->NumberOfPhotonPackages = 0;

  return SUCCESS;
}
