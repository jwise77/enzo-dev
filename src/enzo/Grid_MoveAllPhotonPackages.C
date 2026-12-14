#define DEBUG 0
/***********************************************************************
/
/  GRID CLASS (MOVE ALL PHOTONPACKAGES FROM SPECIFIED GRIDS TO THIS GRID)
/
/  written by: Tom Abel
/  date:       May, 2005
/  modified1:  December, 2026 (Bulk PhotonPackageSoA migration)
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "ExternalBoundary.h"
#include "Fluxes.h"
#include "GridList.h"
#include "Grid.h"
#include "PhotonPackage.h"

Eint grid::MoveAllPhotonPackages(Eint NumberOfGrids, grid *FromGrid[]) {
  if (NumberOfGrids < 1) {
    ENZO_VFAIL("grid::MoveAllPhotonPackages: NumberOfGrids({}) must be > 0.\n", NumberOfGrids)
  }

  Eint TotalNumberOfPackages = NumberOfPhotonPackages;
  for (Eint gridcount = 0; gridcount < NumberOfGrids; gridcount++)
    TotalNumberOfPackages += FromGrid[gridcount]->NumberOfPhotonPackages;
  if (TotalNumberOfPackages == 0)
    return SUCCESS;

  if (NumberOfPhotonPackages < 0) {
    enzo::print("MoveAllPackages: WARNING. Resetting photons. NumberOfPhotons = {}\n",
                NumberOfPhotonPackages);
    PhotonPackages.clear();
    FinishedPhotonPackages.clear();
    PausedPhotonPackages.clear();
    NumberOfPhotonPackages = 0;
    return SUCCESS;
  }

  for (Eint gridcount = 0; gridcount < NumberOfGrids; gridcount++) {
    grid *fg = FromGrid[gridcount];
    if (fg->NumberOfPhotonPackages == 0)
      continue;

    if (MyProcessorNumber == ProcessorNumber && MyProcessorNumber == fg->ProcessorNumber) {
      if (!fg->PhotonPackages.empty()) {
        PhotonPackages.append_all(fg->PhotonPackages);
        fg->PhotonPackages.clear();
      }
      if (!fg->FinishedPhotonPackages.empty()) {
        FinishedPhotonPackages.append_all(fg->FinishedPhotonPackages);
        fg->FinishedPhotonPackages.clear();
      }
    } else if (MyProcessorNumber == ProcessorNumber || MyProcessorNumber == fg->ProcessorNumber) {
      if (fg->CommunicationSendPhotonPackages(this, ProcessorNumber, NumberOfPhotonPackages,
                                              fg->NumberOfPhotonPackages) == FAIL) {
        ENZO_FAIL("Error in grid->CommunicationSendPhotonPackages.\n");
      }
    }
  }

  NumberOfPhotonPackages = TotalNumberOfPackages;
  for (Eint gridcount = 0; gridcount < NumberOfGrids; gridcount++)
    FromGrid[gridcount]->SetNumberOfPhotonPackages(0);

  return SUCCESS;
}
