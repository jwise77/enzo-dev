/***********************************************************************
/
/  GRID CLASS (MOVE A GRID FROM ONE PROCESSOR TO ANOTHER - PARTICLES STAGE)
/
/  written by: Greg Bryan
/  date:       December, 1997
/  modified1:  January, 2012 (John Wise) move fields and particles+
/              separately
/
/  PURPOSE:
/
/  INPUTS:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "communication.h"

// Second stage of grid migration across MPI ranks: transfers standalone particles
// (when MoveParticles == TRUE and !IsStoreBackedParticleSlice()) and radiative-transfer
// photon packages from ProcessorNumber to ToProcessor, frees source storage after send,
// and updates ProcessorNumber = ToProcessor during COMMUNICATION_SEND_RECEIVE. Store-backed
// particle slices and ActiveParticles migrate separately via batch/NBX collectives.
int grid::CommunicationMoveGrid2(int ToProcessor, int MoveParticles) {
  if ((MyProcessorNumber == ProcessorNumber || MyProcessorNumber == ToProcessor) &&
      ProcessorNumber != ToProcessor) {
    /* Copy particles (standalone slabs only; store-backed slices migrate in batch via
       MigrateLoadBalancedGridSlices; ActiveParticles migrate via RankActiveParticleTable NBX). */

    if (NumberOfParticles > 0 && MoveParticles == TRUE && !this->IsStoreBackedParticleSlice())
      this->CommunicationSendParticles(this, ToProcessor, 0, NumberOfParticles, 0);

    /* Copy photon packages */

#ifdef TRANSFER
    if (NumberOfPhotonPackages > 0)
      this->CommunicationSendPhotonPackages(this, ToProcessor, NumberOfPhotonPackages,
                                            NumberOfPhotonPackages);
#endif /* TRANSFER */

    /* Delete fields on old grid. */

    if (MyProcessorNumber == ProcessorNumber && ProcessorNumber != ToProcessor &&
        (CommunicationDirection == COMMUNICATION_SEND ||
         CommunicationDirection == COMMUNICATION_SEND_RECEIVE)) {
      if (MoveParticles == TRUE && !this->IsStoreBackedParticleSlice()) {
        // Preserve ActiveParticles until RankActiveParticleTable NBX migration completes.
        this->DeleteParticles();
        if (EnabledActiveParticlesCount <= 0) {
          this->DeleteActiveParticles();
        }
        this->DeleteAllButParticles();
      } else if (MoveParticles == TRUE) {
        this->DeleteAllButParticles();
      }
    }

  }  // ENDIF right processor

  /* Update processor number. */

  if (CommunicationDirection == COMMUNICATION_SEND_RECEIVE)
    ProcessorNumber = ToProcessor;

  return SUCCESS;
}
