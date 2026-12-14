#define DEBUG 0
/***********************************************************************
/
/  GRID CLASS (SEND PHOTONS FROM REAL GRID TO 'FAKE' (REPLICATED) GRID)
/
/  written by: John H. Wise
/  date:       November, 2005
/  modified1:  December, 2026 (Contiguous PhotonPackageSoA serialization)
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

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
#include "communication.h"
#include "CommunicationUtilities.h"
#include "GroupPhotonList.h"

#ifdef USE_MPI
Eint CommunicationBufferedSend(void *buffer, Eint size, MPI_Datatype Type, Eint Target, Eint Tag,
                               MPI_Comm CommWorld, Eint BufferSize);
static Eint FirstTimeCalled = TRUE;
static MPI_Datatype PhotonBufferType;
#endif /* USE_MPI */

void my_exit(Eint status);

Eint grid::CommunicationSendPhotonPackages(grid *ToGrid, Eint ToProcessor, Eint ToNumber,
                                           Eint FromNumber) {
  if (CommunicationShouldExit(ProcessorNumber, ToProcessor))
    return SUCCESS;

  if (FromNumber == 0)
    return SUCCESS;

  PhotonBuffer *buffer = NULL;
#ifdef USE_MPI
  if (CommunicationDirection == COMMUNICATION_RECEIVE)
    buffer = (PhotonBuffer *)CommunicationReceiveBuffer[CommunicationReceiveIndex];
  else
#endif /* USE_MPI */
    buffer = new PhotonBuffer[FromNumber];

  if (MyProcessorNumber == ProcessorNumber) {
    const PhotonSoAConstView v = PhotonPackages.const_view();
    const Eint n_avail = static_cast<Eint>(PhotonPackages.size());
    const Eint n_pack = enzo::min(n_avail, FromNumber);
    for (Eint idx = 0; idx < n_pack; idx++) {
      buffer[idx].Photons = v.Photons[idx];
      buffer[idx].Type = v.Type[idx];
      buffer[idx].Energy = v.Energy[idx];
      buffer[idx].EmissionTimeInterval = v.EmissionTimeInterval[idx];
      buffer[idx].EmissionTime = v.EmissionTime[idx];
      buffer[idx].CurrentTime = v.CurrentTime[idx];
      buffer[idx].ColumnDensity = v.ColumnDensity[idx];
      buffer[idx].CrossSection = v.CrossSection[idx];
      buffer[idx].Radius = v.Radius[idx];
      buffer[idx].ipix = v.ipix[idx];
      buffer[idx].level = v.level[idx];
      buffer[idx].SourcePosition[0] = v.SourcePositionX[idx];
      buffer[idx].SourcePosition[1] = v.SourcePositionY[idx];
      buffer[idx].SourcePosition[2] = v.SourcePositionZ[idx];
      buffer[idx].SourcePositionDiff = v.SourcePositionDiff[idx];
      buffer[idx].SuperSourceID = v.SuperSourceID[idx];
      if (v.CurrentTime[idx] < 0 || v.CurrentTime[idx] > 1e10) {
        ENZO_VFAIL("CTPhotons[0][P{}->P{}]: ({} of {}) Bad photon time {}\n", ProcessorNumber,
                   ToProcessor, idx, NumberOfPhotonPackages, enzo::full_prec(v.CurrentTime[idx]))
      }
    }
    PhotonPackages.clear();
    if (n_avail != FromNumber) {
      enzo::print(stdout,
                  "CommSendPhotons WARNING: Counted {} photon packages, but FromNumber = {}\n",
                  n_avail, FromNumber);
      FromNumber = n_pack;
      enzo::print(stdout, "CommSendPhotons: Correcting FromNumber to {}\n", FromNumber);
    }
  }

#ifdef USE_MPI
  if (ProcessorNumber != ToProcessor) {
    MPI_Status status;
    MPI_Datatype DataTypeByte = MPI_BYTE;
    int Count = FromNumber;
    int Source = ProcessorNumber;
    int Dest = ToProcessor;

    if (FirstTimeCalled) {
      int PhotonBufferSize = static_cast<int>(sizeof(PhotonBuffer));
      int stat = MPI_Type_contiguous(PhotonBufferSize, DataTypeByte, &PhotonBufferType);
      stat |= MPI_Type_commit(&PhotonBufferType);
      if (stat != MPI_SUCCESS)
        my_exit(EXIT_FAILURE);
      FirstTimeCalled = FALSE;
    }

    if (MyProcessorNumber == ProcessorNumber) {
      CommunicationBufferedSend(buffer, Count, PhotonBufferType, Dest, MPI_PHOTON_TAG,
                                MPI_COMM_WORLD, BUFFER_IN_PLACE);
    }

    if (MyProcessorNumber == ToProcessor) {
      if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
        MPI_Irecv(buffer, Count, PhotonBufferType, Source, MPI_PHOTON_TAG, MPI_COMM_WORLD,
                  CommunicationReceiveMPI_Request + CommunicationReceiveIndex);

        CommunicationReceiveGridOne[CommunicationReceiveIndex] = this;
        CommunicationReceiveGridTwo[CommunicationReceiveIndex] = ToGrid;
        CommunicationReceiveCallType[CommunicationReceiveIndex] = 15;
        CommunicationReceiveArgumentInt[0][CommunicationReceiveIndex] = ToNumber;
        CommunicationReceiveArgumentInt[1][CommunicationReceiveIndex] = FromNumber;
        CommunicationReceiveBuffer[CommunicationReceiveIndex] = (Real *)buffer;
        CommunicationReceiveDependsOn[CommunicationReceiveIndex] =
            CommunicationReceiveCurrentDependsOn;
        CommunicationReceiveIndex++;
      }

      if (CommunicationDirection == COMMUNICATION_SEND_RECEIVE) {
        if (MPI_Recv(buffer, Count, PhotonBufferType, Source, MPI_PHOTON_TAG, MPI_COMM_WORLD,
                     &status) != MPI_SUCCESS) {
          char errstr[MPI_MAX_ERROR_STRING];
          std::int32_t errlen;
          MPI_Error_string(status.MPI_ERROR, errstr, &errlen);
          ENZO_VFAIL("MPI Error {}\n", errstr)
        }
      }
    }
  }
#endif /* USE_MPI */

  if (MyProcessorNumber == ToProcessor && (CommunicationDirection == COMMUNICATION_SEND_RECEIVE ||
                                           CommunicationDirection == COMMUNICATION_RECEIVE)) {
    PhotonPackageSoA &dst_soa = ToGrid->ReturnPhotonPackages();
    const std::size_t base_off = dst_soa.size();
    dst_soa.resize_uninit(base_off + static_cast<std::size_t>(FromNumber));
    PhotonSoAView dv = dst_soa.view();
    for (Eint idx = 0; idx < FromNumber; idx++) {
      const std::size_t out = base_off + static_cast<std::size_t>(idx);
      dv.Photons[out] = buffer[idx].Photons;
      dv.Type[out] = static_cast<std::int32_t>(buffer[idx].Type);
      dv.Energy[out] = buffer[idx].Energy;
      dv.EmissionTimeInterval[out] = buffer[idx].EmissionTimeInterval;
      dv.EmissionTime[out] = buffer[idx].EmissionTime;
      dv.CurrentTime[out] = buffer[idx].CurrentTime;
      dv.ColumnDensity[out] = buffer[idx].ColumnDensity;
      dv.CrossSection[out] = buffer[idx].CrossSection;
      dv.Radius[out] = buffer[idx].Radius;
      dv.ipix[out] = buffer[idx].ipix;
      dv.level[out] = buffer[idx].level;
      dv.SourcePositionX[out] = buffer[idx].SourcePosition[0];
      dv.SourcePositionY[out] = buffer[idx].SourcePosition[1];
      dv.SourcePositionZ[out] = buffer[idx].SourcePosition[2];
      dv.SourcePositionDiff[out] = buffer[idx].SourcePositionDiff;
      dv.SuperSourceID[out] = RadiativeTransferSourceClustering ? buffer[idx].SuperSourceID : -1;
      dv.GridFlatID[out] = -1;
      if (dv.CurrentTime[out] < 0 || dv.CurrentTime[out] > 1e10) {
        ENZO_VFAIL("CTPhotons[1][P{}->P{}]: ({} of {}) Bad photon time {}\n", ProcessorNumber,
                   ToProcessor, idx, FromNumber, enzo::full_prec(dv.CurrentTime[out]))
      }
    }
    delete[] buffer;
  }

  return SUCCESS;
}
