/***********************************************************************
/
/  GRID CLASS (MOVE A GRID FROM ONE PROCESSOR TO ANOTHER - FIELDS STAGE)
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

Eint grid::CommunicationMoveGrid1(Eint ToProcessor) {
#ifdef USE_MPI
  Eint dim;
#endif
  Eint Zero[] = {0, 0, 0};

  if ((MyProcessorNumber == ProcessorNumber || MyProcessorNumber == ToProcessor) &&
      ProcessorNumber != ToProcessor) {
    /* Copy baryons. */

    if (NumberOfBaryonFields > 0) {
#ifdef USE_MPI
      if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
        CommunicationReceiveGridOne[CommunicationReceiveIndex] = this;
        CommunicationReceiveGridTwo[CommunicationReceiveIndex] = this;
        CommunicationReceiveCallType[CommunicationReceiveIndex] = 16;
        for (dim = 0; dim < MAX_DIMENSION; dim++)
          CommunicationReceiveArgumentInt[dim][CommunicationReceiveIndex] = GridDimension[dim];
      }
#endif
      this->CommunicationSendRegion(this, ToProcessor, ALL_FIELDS, NEW_ONLY, Zero, GridDimension);
    }

    /* Delete fields on old grid. */

    if (MyProcessorNumber == ProcessorNumber && ProcessorNumber != ToProcessor &&
        (CommunicationDirection == COMMUNICATION_SEND ||
         CommunicationDirection == COMMUNICATION_SEND_RECEIVE)) {
      this->DeleteAllButParticles();
    }

  }  // ENDIF right processor

  return SUCCESS;
}
