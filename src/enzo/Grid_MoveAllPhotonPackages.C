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

// Migrate active and finished PhotonPackageSoA rays from NumberOfGrids source grids to *this.
//
// Inputs/Outputs:
//   NumberOfGrids (>= 1) and FromGrid[]; updates PhotonPackages, FinishedPhotonPackages, and
//   NumberOfPhotonPackages in code units (no coordinate or unit conversion performed).
// MPI / OpenMP / Residency Preconditions:
//   Follows Enzo's three-phase CommunicationDirection protocol (POST_RECEIVE, SEND,
//   SEND_RECEIVE). Host-resident SoA buffers; not thread-safe on the same grid.
int grid::MoveAllPhotonPackages(int NumberOfGrids, grid *FromGrid[]) {
  if (NumberOfGrids < 1) {
    ENZO_VFAIL("grid::MoveAllPhotonPackages: NumberOfGrids({}) must be > 0.\n", NumberOfGrids)
  }

  int TotalNumberOfPackages = NumberOfPhotonPackages;
  for (int gridcount = 0; gridcount < NumberOfGrids; gridcount++)
    TotalNumberOfPackages += FromGrid[gridcount]->NumberOfPhotonPackages;
  if (TotalNumberOfPackages == 0)
    return SUCCESS;

  if (NumberOfPhotonPackages < 0) {
    enzo::print("MoveAllPackages: WARNING. Resetting photons. NumberOfPhotons = {}\n",
                NumberOfPhotonPackages);
    this->DeletePhotonPackages(FALSE);
    return SUCCESS;
  }

  // Post-receive phase registers MPI receives only for remote source grids holding packages.
  if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
    if (MyProcessorNumber == ProcessorNumber) {
      for (int gridcount = 0; gridcount < NumberOfGrids; gridcount++) {
        grid *fg = FromGrid[gridcount];
        if (fg->NumberOfPhotonPackages > 0 && fg->ProcessorNumber != ProcessorNumber) {
          if (fg->CommunicationSendPhotonPackages(this, ProcessorNumber, NumberOfPhotonPackages,
                                                  fg->NumberOfPhotonPackages) == FAIL) {
            ENZO_FAIL("Error in grid->CommunicationSendPhotonPackages.\n");
          }
        }
      }
    }
    return SUCCESS;
  }

  for (int gridcount = 0; gridcount < NumberOfGrids; gridcount++) {
    grid *fg = FromGrid[gridcount];
    if (fg->NumberOfPhotonPackages == 0)
      continue;

    // Local moves preserve active vs. finished pools; remote SEND merges them prior to MPI.
    if (MyProcessorNumber == ProcessorNumber && MyProcessorNumber == fg->ProcessorNumber) {
      if (!fg->PhotonPackages.empty()) {
        PhotonPackages.append_all(fg->PhotonPackages);
        fg->PhotonPackages.clear();
      }
      if (!fg->FinishedPhotonPackages.empty()) {
        FinishedPhotonPackages.append_all(fg->FinishedPhotonPackages);
        fg->FinishedPhotonPackages.clear();
      }
    } else if (fg->ProcessorNumber != ProcessorNumber &&
               (MyProcessorNumber == ProcessorNumber || MyProcessorNumber == fg->ProcessorNumber)) {
      if (CommunicationDirection == COMMUNICATION_SEND) {
        if (MyProcessorNumber == fg->ProcessorNumber) {
          if (!fg->FinishedPhotonPackages.empty()) {
            fg->PhotonPackages.append_all(fg->FinishedPhotonPackages);
            fg->FinishedPhotonPackages.clear();
          }
          if (fg->CommunicationSendPhotonPackages(this, ProcessorNumber, NumberOfPhotonPackages,
                                                  fg->NumberOfPhotonPackages) == FAIL) {
            ENZO_FAIL("Error in grid->CommunicationSendPhotonPackages.\n");
          }
        }
      } else {
        if (fg->CommunicationSendPhotonPackages(this, ProcessorNumber, NumberOfPhotonPackages,
                                                fg->NumberOfPhotonPackages) == FAIL) {
          ENZO_FAIL("Error in grid->CommunicationSendPhotonPackages.\n");
        }
      }
    }
  }

  // Update package counts once in SEND_RECEIVE so post/send phases see original totals.
  if (CommunicationDirection == COMMUNICATION_SEND_RECEIVE) {
    NumberOfPhotonPackages = TotalNumberOfPackages;
    for (int gridcount = 0; gridcount < NumberOfGrids; gridcount++)
      FromGrid[gridcount]->SetNumberOfPhotonPackages(0);
  }

  return SUCCESS;
}
