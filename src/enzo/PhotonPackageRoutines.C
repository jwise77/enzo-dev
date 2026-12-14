/***********************************************************************
/
/  PHOTON PACKAGE ROUTINES (SOA IMPLEMENTATION)
/
/  written by: John Wise
/  date:       February, 2010
/  modified1:  December, 2026 (Pointer-free PhotonPackageSoA refactor)
/
/  PURPOSE: Lifecycle and diagnostic helpers for grid photon SoAs.
/
************************************************************************/
#include <stdlib.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "PhotonPackage.h"

Eint grid::MoveFinishedPhotonsBack(void) {
  if (!FinishedPhotonPackages.empty()) {
    PhotonPackages.append_all(FinishedPhotonPackages);
    FinishedPhotonPackages.clear();
  }
  NumberOfPhotonPackages = static_cast<Eint>(PhotonPackages.size());
  return SUCCESS;
}

Eint grid::CountPhotonNumber(void) {
  if (MyProcessorNumber != ProcessorNumber)
    return 0;
  return static_cast<Eint>(PhotonPackages.size());
}

Eint grid::ErrorCheckPhotonNumber(Eint level) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;
  const Eint count = static_cast<Eint>(PhotonPackages.size());
  const Eint fcount = static_cast<Eint>(FinishedPhotonPackages.size());
  if (count + fcount != NumberOfPhotonPackages) {
    enzo::print("level {}, grid {} ({:p})\n", level, this->ID, static_cast<const void *>(this));
    enzo::print("-> Mismatch between photon count ({}, {}) and NumberOfPhotonPackages ({})\n",
                count, fcount, NumberOfPhotonPackages);
    return FAIL;
  }
  return SUCCESS;
}
