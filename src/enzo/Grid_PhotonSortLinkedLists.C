/***********************************************************************
/
/  GRID CLASS (SORT PHOTON SOA BUFFERS)
/
/  written by: Stephen Skory
/  date:       June, 2011
/  modified1:  December, 2026 (Index-permuted PhotonPackageSoA sort)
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

Eint grid::PhotonSortLinkedLists(void) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  enzo_rt::SortPhotonSoAInPlace(PhotonPackages);
  enzo_rt::SortPhotonSoAInPlace(FinishedPhotonPackages);
  enzo_rt::SortPhotonSoAInPlace(PausedPhotonPackages);

  return SUCCESS;
}
