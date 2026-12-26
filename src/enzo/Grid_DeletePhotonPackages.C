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

// Releases or clears all three photon SoA containers on this grid and resets
// NumberOfPhotonPackages to zero. When DeleteHeadPointer is nonzero, backing
// arrays are freed via free_arrays(); otherwise lengths are reset while keeping
// allocated capacity for reuse. Host-only mutator; call only on the owning rank.
int grid::DeletePhotonPackages(int DeleteHeadPointer) {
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
