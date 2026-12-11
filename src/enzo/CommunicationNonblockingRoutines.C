#define DEBUG 0
/***********************************************************************
/
/  NON-BLOCKING COMMUNICATION ROUTINES FOR PHOTONS
/
/  written by: John H. Wise
/  date:       December, 2007
/  modified1:  
/
/  PURPOSE:
/
/  TODO: Stop using MPI_BYTE for communication, and create an MPI
/        structure
/
************************************************************************/
#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "GroupPhotonList.h"
#include "CommunicationUtilities.h"
#include "PhotonCommunication.h"

#ifdef USE_MPI
Eint CommunicationBufferedSendCancel(Eint Tag);
Eint CommunicationBufferedSend(void *buffer, Eint size, MPI_Datatype Type, Eint Target, Eint Tag,
                               MPI_Comm CommWorld, Eint BufferSize);
Eint CommunicationFindOpenRequest(MPI_Request *requests, std::int32_t last_free,
                                  std::int32_t nrequests, std::int32_t index,
                                  std::int32_t &max_index);
Eint KeepTransportingSend(Eint keep_transporting);
Eint KeepTransportingCheck(char *&kt_global, Eint &keep_transporting);
Eint InitializePhotonMessages(void);
static std::int32_t PH_ListOfIndices[MAX_PH_RECEIVE_BUFFERS];
static MPI_Status PH_ListOfStatuses[MAX_PH_RECEIVE_BUFFERS];
#endif /* USE_MPI */

/******************************************************************/

Eint InitializePhotonCommunication(void) {
#ifdef USE_MPI
  Eint i;

  /* Receive any orphaned messages from the last RT call, so they
     don't interfere with this cycle. */

#ifdef NONBLOCKING_RT
  char *dummy = new char[NumberOfProcessors];
  KeepTransportingCheck(dummy, i);
  delete[] dummy;
  CommunicationBarrier();
#endif /* NONBLOCKING_RT */

  /* Initialize */

  PhotonMessageIndex = 0;
  PhotonMessageMaxIndex = 0;
  KeepTransMessageIndex = 0;
  KeepTransMessageMaxIndex = 0;
  PH_CommunicationReceiveIndex = 0;
  PH_CommunicationReceiveMaxIndex = 0;

  for (i = 0; i < MAX_PH_RECEIVE_BUFFERS; i++)
    PH_CommunicationReceiveMPI_Request[i] = NULL;

  /* Anticipate the first call for the number of messages to receive */

#ifdef NONBLOCKING_RT
  InitializePhotonMessages();
#endif

#endif /* USE_MPI */
  return SUCCESS;
}

/**********************************************************************/
Eint InitializePhotonMessages(void) {
#ifdef USE_MPI
  Eint proc;
  PhotonMessageIndex = 0;
  PhotonMessageMaxIndex = 0;
  for (proc = 0; proc < NumberOfProcessors; proc++)
    if (proc != MyProcessorNumber) {
      MPI_Irecv(PhotonMessageBuffer + PhotonMessageIndex, 1, MPI_INT, proc, MPI_NPHOTON_TAG,
                MPI_COMM_WORLD, PhotonMessageRequest + PhotonMessageIndex);
      PhotonMessageIndex++;
      PhotonMessageMaxIndex++;
    }  // ENDIF other processor
#endif /* USE_MPI */
  return SUCCESS;
}
/**********************************************************************/

Eint KeepTransportingInitialize(char *&kt_global, bool initial_call) {
#ifdef USE_MPI
  Eint proc;
  kt_global = new char[NumberOfProcessors];
  for (proc = 0; proc < NumberOfProcessors; proc++)
    kt_global[proc] = 1;
  for (proc = 0; proc < NumberOfProcessors; proc++)
    if (proc != MyProcessorNumber) {
      MPI_Irecv(KeepTransMessageBuffer + KeepTransMessageIndex, 1, MPI_CHAR, proc,
                MPI_KEEPTRANSPORTING_TAG, MPI_COMM_WORLD,
                KeepTransMessageRequest + KeepTransMessageIndex);
      if (initial_call) {
        KeepTransMessageIndex++;
        KeepTransMessageMaxIndex++;
      } else {
        KeepTransMessageIndex = CommunicationFindOpenRequest(
            KeepTransMessageRequest, NO_HINT, 10 * MAX_PH_RECEIVE_BUFFERS, KeepTransMessageIndex,
            KeepTransMessageMaxIndex);
      }
      if (DEBUG)
        enzo::print("P{}: Sending KT={} to P{}\n", MyProcessorNumber, kt_global[MyProcessorNumber],
                    proc);
      CommunicationBufferedSend(kt_global + MyProcessorNumber, 1, MPI_CHAR, proc,
                                MPI_KEEPTRANSPORTING_TAG, MPI_COMM_WORLD, 1);

    }  // ENDIF other processor
#endif /* USE_MPI */
  return SUCCESS;
}

Eint KeepTransportingFinalize(char *&kt_global, Eint keep_transporting) {
#ifdef USE_MPI
  /* Send a halt message to all other processes to ensure that they
     exit the keep_transporting loop, only if this process exited the
     loop not from a halt signal. */

  if (keep_transporting != 2)
    KeepTransportingSend(HALT_TRANSPORT);

  CommunicationBarrier();
  KeepTransportingCheck(kt_global, keep_transporting);

  delete[] kt_global;

#endif /* USE_MPI */
  return SUCCESS;
}

Eint FinalizePhotonCommunication(void) {
#ifdef USE_MPI
  Eint i;

  /* If there are any leftover MPI_Irecv calls from the photon
     "nPhoton" and keep_transporting calls, cancel them. */

#ifdef NONBLOCKING_RT
  for (i = 0; i < PhotonMessageMaxIndex; i++)
    if (PhotonMessageRequest[i] != MPI_REQUEST_NULL)
      MPI_Cancel(PhotonMessageRequest + i);

  for (i = 0; i < KeepTransMessageMaxIndex; i++)
    if (KeepTransMessageRequest[i] != MPI_REQUEST_NULL)
      MPI_Cancel(KeepTransMessageRequest + i);
#endif /* NONBLOCKING_RT */

  for (i = 0; i < PH_CommunicationReceiveMaxIndex; i++)
    if (PH_CommunicationReceiveMPI_Request[i] != MPI_REQUEST_NULL)
      MPI_Cancel(PH_CommunicationReceiveMPI_Request + i);

  /* Wait until all of the requests are cancelled */

#ifdef NONBLOCKING_RT
  MPI_Waitall(PhotonMessageMaxIndex, PhotonMessageRequest, PH_ListOfStatuses);
  MPI_Waitall(KeepTransMessageMaxIndex, KeepTransMessageRequest, PH_ListOfStatuses);
#endif /* NONBLOCKING_RT */

  MPI_Waitall(PH_CommunicationReceiveMaxIndex, PH_CommunicationReceiveMPI_Request,
              PH_ListOfStatuses);

  /* Cancel all buffered header sends */

  //  CommunicationBufferedSendCancel(MPI_KEEPTRANSPORTING_TAG);
  //  CommunicationBufferedSendCancel(MPI_NPHOTON_TAG);

#endif /* USE_MPI */
  return SUCCESS;
}

/**********************************************************************/

Eint CommunicationNumberOfPhotonSends(Eint *nPhoton, Eint size) {
#ifdef USE_MPI

  /* Send the number of messages that we're going to send, so the
     client can post the receives. */

  std::int32_t NumberOfMessages, proc;

  for (proc = 0; proc < NumberOfProcessors; proc++)
#ifdef NONBLOCKING_RT
    if (proc != MyProcessorNumber && nPhoton[proc] > 0) {
#else
    if (proc != MyProcessorNumber) {
#endif
      NumberOfMessages = nPhoton[proc] / size;
      if (nPhoton[proc] % size > 0)
        NumberOfMessages++;
      if (DEBUG)
        enzo::print("CRP[{}]: Sending {} messages, {} photons to P{}\n", MyProcessorNumber,
                    NumberOfMessages, nPhoton[proc], proc);
      CommunicationBufferedSend(&NumberOfMessages, 1, MPI_INT, proc, MPI_NPHOTON_TAG,
                                MPI_COMM_WORLD, sizeof(std::int32_t));
    }
#endif
  return SUCCESS;
}

/**********************************************************************/

#ifdef USE_MPI
Eint PostPhotonReceives(std::int32_t index, std::int32_t proc, Eint size, MPI_Datatype type) {
  Eint i;
  std::int32_t NumberOfMessages;
  GroupPhotonList *ReceiveBuffer;

  NumberOfMessages = PhotonMessageBuffer[index];
  for (i = 0; i < NumberOfMessages; i++) {
    if (DEBUG)
      enzo::print("CTPh[P{}]: Receiving photons from P{} (message {}, {}/{}, index {})\n",
                  MyProcessorNumber, proc, i, i + 1, NumberOfMessages,
                  PH_CommunicationReceiveIndex);
    ReceiveBuffer = new GroupPhotonList[size];

    MPI_Irecv(ReceiveBuffer, size, type, proc, MPI_PHOTONGROUP_TAG, MPI_COMM_WORLD,
              PH_CommunicationReceiveMPI_Request + PH_CommunicationReceiveIndex);

    PH_CommunicationReceiveBuffer[PH_CommunicationReceiveIndex] = (char *)ReceiveBuffer;

#ifdef NONBLOCKING_RT
    PH_CommunicationReceiveIndex = CommunicationFindOpenRequest(
        PH_CommunicationReceiveMPI_Request, NO_HINT, MAX_PH_RECEIVE_BUFFERS,
        PH_CommunicationReceiveIndex, PH_CommunicationReceiveMaxIndex);
#else
    PH_CommunicationReceiveIndex++;
    PH_CommunicationReceiveMaxIndex++;
#endif

    if (DEBUG)
      enzo::print("P{}: PHCRIndex/Max = {}/{}\n", MyProcessorNumber, PH_CommunicationReceiveIndex,
                  PH_CommunicationReceiveMaxIndex);

  }  // ENDFOR i (messages)

  return SUCCESS;
}
#endif /* USE_MPI */

/**********************************************************************/
#ifdef USE_MPI
Eint CommunicationFindOpenRequest(MPI_Request *requests, std::int32_t last_free,
                                  std::int32_t nrequests, std::int32_t index,
                                  std::int32_t &max_index) {
  Eint i, count;
  bool FoundOpenRequest = false;

  max_index = enzo::max(max_index, index);
  i = (last_free != NO_HINT) ? last_free : 0;
  i = i % nrequests;
  count = 0;

  while (!FoundOpenRequest) {
    if (requests[i] == NULL || requests[i] == MPI_REQUEST_NULL)
      FoundOpenRequest = true;
    else {
      i++;
      i = i % nrequests;
      if (count++ > MAX_PH_RECEIVE_BUFFERS)
        ENZO_VFAIL("Exceeded number ({}) of comm. buffers MAX_PH_RECEIVE_BUFFERS :: {} {} {} {:p}",
                   count, last_free, i, nrequests, static_cast<const void *>((void *)requests[i]));
    }
  }  // ENDWHILE

  max_index = enzo::max(max_index, i);
  return i;
}
#endif /* USE_MPI */
/**********************************************************************/

#ifdef USE_MPI
Eint InitializePhotonReceive(Eint max_size, bool local_transport, MPI_Datatype MPI_PhotonType) {
  std::int32_t NumberOfReceives;
  Eint i, index, RecvProc;

  /* Receive MPI messages that contain how many messages with the
     actual photon data that we'll be receiving from each process. */

  if (local_transport)
    MPI_Testsome(PhotonMessageMaxIndex, PhotonMessageRequest, &NumberOfReceives, PH_ListOfIndices,
                 PH_ListOfStatuses);
  else {
    MPI_Waitall(PhotonMessageMaxIndex, PhotonMessageRequest, PH_ListOfStatuses);
    NumberOfReceives = PhotonMessageMaxIndex;
  }

  if (DEBUG && NumberOfReceives > 0)
    enzo::print("P{}: Received {} header messages, Index/MaxIndex = {}/{}.\n", MyProcessorNumber,
                NumberOfReceives, PhotonMessageIndex, PhotonMessageMaxIndex);

  for (i = 0; i < NumberOfReceives; i++) {
#ifdef NONBLOCKING_RT
    index = PH_ListOfIndices[i];
#else
    index = i;
#endif
    RecvProc = PH_ListOfStatuses[i].MPI_SOURCE;

    if (DEBUG)
      enzo::print("P{}: Processing header message {} (null={}) from P{}.\n", MyProcessorNumber,
                  index, (PhotonMessageRequest[index] == MPI_REQUEST_NULL), RecvProc);

    PostPhotonReceives(index, RecvProc, max_size, MPI_PhotonType);

    /* Post another receive for the next loop.  Immediately test if
       there's already a message waiting.  If so, post another
       receive.  Repeat until no more messages. */

#ifdef NONBLOCKING_RT
    do {
      PhotonMessageIndex =
          CommunicationFindOpenRequest(PhotonMessageRequest, index, MAX_PH_RECEIVE_BUFFERS,
                                       PhotonMessageIndex, PhotonMessageMaxIndex);
      MPI_Irecv(PhotonMessageBuffer + PhotonMessageIndex, 1, MPI_INT, RecvProc, MPI_NPHOTON_TAG,
                MPI_COMM_WORLD, PhotonMessageRequest + PhotonMessageIndex);
      MPI_Test(PhotonMessageRequest + PhotonMessageIndex, &MessageReceived, MPI_STATUS_IGNORE);

      if (MessageReceived) {
        PostPhotonReceives(PhotonMessageIndex, RecvProc, max_size, MPI_PhotonType);
      }

    } while (MessageReceived);
#endif /* NONBLOCKING_RT */

  }  // ENDFOR i (receives)

  return SUCCESS;
}
#endif

/************************************************************************/
Eint KeepTransportingSend(Eint keep_transporting) {
#ifdef USE_MPI
  Eint proc;
  char value = keep_transporting;
  for (proc = 0; proc < NumberOfProcessors; proc++)
    if (proc != MyProcessorNumber) {
      if (DEBUG)
        enzo::print("P{}: Sending KT={} to P{}\n", MyProcessorNumber, value, proc);
      CommunicationBufferedSend(&value, 1, MPI_CHAR, proc, MPI_KEEPTRANSPORTING_TAG, MPI_COMM_WORLD,
                                1);
    }  // ENDIF other processor
#endif /* USE_MPI */
  return SUCCESS;
}

/************************************************************************/
Eint KeepTransportingCheck(char *&kt_global, Eint &keep_transporting) {
#ifdef USE_MPI
  Eint i, index, RecvProc;
  char value = keep_transporting;
  char received = RECV_DATA;
  bool PingRequired, AcceptMessage;
  int proc, NumberOfReceives, MessageReceived;

  //  if (DEBUG)
  //    printf("P%" ISYM": keep_transporting(before) = %" ISYM", KTMaxIndex = %" ISYM"\n",
  //	   MyProcessorNumber, keep_transporting, KeepTransMessageMaxIndex);

  MPI_Testsome(KeepTransMessageMaxIndex, KeepTransMessageRequest, &NumberOfReceives,
               PH_ListOfIndices, PH_ListOfStatuses);

  if (DEBUG && NumberOfReceives > 0)
    enzo::print("P{}: Received {} KT messages, Index/MaxIndex = {}/{}.\n", MyProcessorNumber,
                NumberOfReceives, KeepTransMessageIndex, KeepTransMessageMaxIndex);

  Eint second_recv, next_kt;
  for (i = 0; i < NumberOfReceives; i++) {
    AcceptMessage = true;
    index = PH_ListOfIndices[i];
    RecvProc = PH_ListOfStatuses[i].MPI_SOURCE;
    //if (RecvProc < 0) continue;   // Undefined rank
    PingRequired = (kt_global[RecvProc] == SENT_DATA);
    if (PingRequired) {
      AcceptMessage = (KeepTransMessageBuffer[index] == RECV_DATA);
      if (AcceptMessage)
        PingRequired = false;
      next_kt = -1;
    } else {
      if (KeepTransMessageBuffer[index] != RECV_DATA)
        next_kt = KeepTransMessageBuffer[index];
      else
        next_kt = -1;
    }  // ENDELSE

    // Halt message overrides everything
    if (KeepTransMessageBuffer[KeepTransMessageIndex] == HALT_TRANSPORT)
      next_kt = 2;

    if (DEBUG)
      enzo::print("P{}: Primary KT receive, P{}, = {}\n", MyProcessorNumber, RecvProc,
                  KeepTransMessageBuffer[KeepTransMessageIndex]);

    /* Post another receive for the next loop.  Immediately test if
       there's already a message waiting.  If so, post another
       receive.  Repeat until no more messages. */

    second_recv = 0;
    do {
      KeepTransMessageIndex = CommunicationFindOpenRequest(
          KeepTransMessageRequest, NO_HINT, 10 * MAX_PH_RECEIVE_BUFFERS, KeepTransMessageIndex,
          KeepTransMessageMaxIndex);
      MPI_Irecv(KeepTransMessageBuffer + KeepTransMessageIndex, 1, MPI_CHAR, RecvProc,
                MPI_KEEPTRANSPORTING_TAG, MPI_COMM_WORLD,
                KeepTransMessageRequest + KeepTransMessageIndex);
      MPI_Test(KeepTransMessageRequest + KeepTransMessageIndex, &MessageReceived,
               MPI_STATUS_IGNORE);
      if (MessageReceived) {
        if (PingRequired) {
          AcceptMessage = (KeepTransMessageBuffer[KeepTransMessageIndex] == RECV_DATA);
          if (AcceptMessage)
            PingRequired = false;
        } else if (AcceptMessage) {
          if (KeepTransMessageBuffer[KeepTransMessageIndex] != RECV_DATA)
            next_kt = KeepTransMessageBuffer[KeepTransMessageIndex];
          //next_kt = max(next_kt, KeepTransMessageBuffer[KeepTransMessageIndex]);
          else
            next_kt = -1;  // Forget any older messages
        }

        // Halt message overrides everything
        if (KeepTransMessageBuffer[KeepTransMessageIndex] == HALT_TRANSPORT)
          next_kt = 2;

        if (DEBUG)
          enzo::print("P{}: Secondary KT receive, P{}, Recv {}, = {}\n", MyProcessorNumber,
                      RecvProc, second_recv, KeepTransMessageBuffer[KeepTransMessageIndex]);
        second_recv++;
      }
    } while (MessageReceived);

    // Ping back the processor, saying that we've received this flag
    if (kt_global[RecvProc] == SENT_DATA) {
      CommunicationBufferedSend(&received, 1, MPI_CHAR, RecvProc, MPI_KEEPTRANSPORTING_TAG,
                                MPI_COMM_WORLD, 1);
      CommunicationBufferedSend(&value, 1, MPI_CHAR, RecvProc, MPI_KEEPTRANSPORTING_TAG,
                                MPI_COMM_WORLD, 1);
    }

    if (next_kt >= 0)
      kt_global[RecvProc] = next_kt;
    else
      kt_global[RecvProc] = TRANSPORT;

    if (DEBUG)
      enzo::print("P{}: Setting kt_global[{}] = {}.  {} secondary receives\n", MyProcessorNumber,
                  RecvProc, kt_global[RecvProc], second_recv);

  }  // ENDFOR i (receives)

  // Find max in the global keep_transporting array
  kt_global[MyProcessorNumber] = keep_transporting;
  keep_transporting = 0;

  for (proc = 0; proc < NumberOfProcessors; proc++) {
    if (kt_global[proc] == SENT_DATA)
      keep_transporting = enzo::max(keep_transporting, 1);
    else
      keep_transporting = enzo::max(keep_transporting, kt_global[proc]);
  }

  // Only exit if we're finished with all of our local work.
  if (keep_transporting == HALT_TRANSPORT && kt_global[MyProcessorNumber] == 1)
    keep_transporting = 1;

  if (DEBUG && NumberOfReceives > 0)
    enzo::print("P{}: keep_transporting = {}/{}, kt_global = {} {} {} {} {} {} {} {}\n",
                MyProcessorNumber, value, keep_transporting, kt_global[0], kt_global[1],
                kt_global[2], kt_global[3], kt_global[4], kt_global[5], kt_global[6], kt_global[7]);
#endif /* USE_MPI */
  return SUCCESS;
}
