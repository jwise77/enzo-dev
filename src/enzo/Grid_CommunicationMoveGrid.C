/***********************************************************************
/
/  GRID CLASS (MOVE A GRID FROM ONE PROCESSOR TO ANOTHER)
/
/  written by: Greg Bryan
/  date:       December, 1997
/  modified1:
/
/  PURPOSE:
/
/  INPUTS:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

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
#include "Grid.h"
#include "communication.h"
#include "mpi/EnzoMpiExchange.h"

/* function prototypes */

int grid::CommunicationMoveGrid(int ToProcessor, int MoveParticles, int DeleteAllFields,
                                int MoveSubgridMarker) {
  int Zero[] = {0, 0, 0};

  //CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

  if ((MyProcessorNumber == ProcessorNumber || MyProcessorNumber == ToProcessor) &&
      ProcessorNumber != ToProcessor) {
    /* Copy baryons. */

    if (NumberOfBaryonFields > 0) {
#ifdef USE_MPI
      if (CommunicationDirection == COMMUNICATION_POST_RECEIVE &&
          MyProcessorNumber == ToProcessor) {
        enzo::mpi::stage_move_grid_region(this, GridDimension);
      }
#endif
      this->CommunicationSendRegion(this, ToProcessor, ALL_FIELDS, NEW_ONLY, Zero, GridDimension);
    }

    /* Copy particles (standalone slabs only; store-backed slices migrate in batch via
       MigrateLoadBalancedGridSlices). */

    if (NumberOfParticles > 0 && MoveParticles == TRUE && !this->IsStoreBackedParticleSlice())
      this->CommunicationSendParticles(this, ToProcessor, 0, NumberOfParticles, 0);
    /* Copy active particles (standalone slabs only; store-backed grids migrate in batch via
       MigrateLoadBalancedGridSlices -> RankActiveParticleTable::migrate_load_balanced_slices). */

    if (MoveParticles == TRUE && !this->IsStoreBackedParticleSlice())
      this->CommunicationSendActiveParticles(this, ToProcessor);

    /* Copy photon packages */

#ifdef TRANSFER
    if (NumberOfPhotonPackages > 0)
      this->CommunicationSendPhotonPackages(this, ToProcessor, NumberOfPhotonPackages,
                                            NumberOfPhotonPackages);
    if (MoveSubgridMarker == TRUE)
      this->CommunicationSendSubgridMarker(this, ToProcessor);
#endif /* TRANSFER */

    /* Delete fields on old grid. */

    if (MyProcessorNumber == ProcessorNumber && ProcessorNumber != ToProcessor &&
        (CommunicationDirection == COMMUNICATION_SEND ||
         CommunicationDirection == COMMUNICATION_SEND_RECEIVE)) {
      if (DeleteAllFields == TRUE) {
        if (MoveParticles == TRUE && !this->IsStoreBackedParticleSlice())
          this->DeleteAllFields();
        else
          this->DeleteAllButParticles();
#ifdef UNUSED
        if (MoveSubgridMarker == TRUE)
          delete[] SubgridMarker;
#endif
      } else {
        this->DeleteBaryonFields();
      }
    }

  }  // ENDIF right processor

  /* Update processor number. */

  if (CommunicationDirection == COMMUNICATION_SEND_RECEIVE)
    ProcessorNumber = ToProcessor;

  return SUCCESS;
}
