/***********************************************************************
/
/  COMMUNICATION ROUTINE: BUFFERED SEND WITH SELF-BUFFERING
/
/  written by: Greg Bryan
/  date:       January, 2001
/  modified1:
/
/  PURPOSE:
/    A replacement for MPI_Bsend, this routine allocates a buffer if
/     the BufferSize is non-negative and copies the data into that
/     buffer (otherwise the inbuffer is used directly).
/
************************************************************************/

#ifdef USE_MPI

#include "mpi.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
void my_exit(Eint status);
/* Records the number of times we've been called. */

static Eint CallCount = 0;

/* Defines the number of calls to wait before scanning. */

#define NUMBER_OF_CALLS_BETWEEN_SCANS 30

/* The MPI Handle and buffer storage area. */

#define MAX_NUMBER_OF_MPI_BUFFERS 200000

static MPI_Request RequestHandle[MAX_NUMBER_OF_MPI_BUFFERS];
static void *RequestBuffer[MAX_NUMBER_OF_MPI_BUFFERS];
static void (*RequestDeleter[MAX_NUMBER_OF_MPI_BUFFERS])(void *);
static Eint LastActiveIndex = -1;

namespace {
inline void release_request_slot(Eint i) noexcept {
  if (RequestBuffer[i] != nullptr) {
    if (RequestDeleter[i] != nullptr) {
      RequestDeleter[i](RequestBuffer[i]);
    } else {
      delete[] static_cast<char *>(RequestBuffer[i]);
    }
    RequestBuffer[i] = nullptr;
    RequestDeleter[i] = nullptr;
  }
}
}  // namespace

/* function prototypes */

Eint CommunicationBufferPurge(void) {
  //fprintf(stderr,"CCO p%" ISYM" LastActive %" ISYM"!\n", MyProcessorNumber, LastActiveIndex);

  Eint i;
  int RequestDone;
  int stat;
  MPI_Status Status;

  Eint NewLastActiveIndex = -1;

  for (i = 0; i < LastActiveIndex + 1; i++) {
    if (RequestBuffer[i] != NULL) {
      stat = MPI_Test(RequestHandle + i, &RequestDone, &Status);
      if (stat != MPI_SUCCESS) {
        ENZO_FAIL("");
      }
      if (RequestDone) {
        /* If the request is done, deallocate associated buffer. */

        //fprintf(stderr,"CCO p%" ISYM": mem- thread %" ISYM" finished\n",MyProcessorNumber, i);

        release_request_slot(i);
        //fprintf(stderr, "CBP buffer %" ISYM" released\n", i);

      } else {
        //fprintf(stderr,"CCO p%" ISYM": mem- thread %" ISYM" active\n",MyProcessorNumber, i);

        NewLastActiveIndex = enzo::max(i, NewLastActiveIndex);
        //fprintf(stderr, "CBP buffer %" ISYM" remains active\n", i);
      }
    }
  }  // end: loop over request handles

  LastActiveIndex = NewLastActiveIndex;

  // if (BuffersPurged != 0)
  // fprintf(stderr, "CBP %" ISYM": %" ISYM" buffers purged, %" ISYM" buffers remain active\n",
  //                  MyProcessorNumber, BuffersPurged, BuffersActive);

  return SUCCESS;
}

Eint CommunicationBufferedSendCancel(Eint Tag) {
  /* Cancels all buffered sends with Tag */

  Eint i;
  int RequestDone, stat;
  MPI_Status Status;
  Eint NewLastActiveIndex = -1;

  for (i = 0; i < LastActiveIndex + 1; i++) {
    if (RequestBuffer[i] != NULL) {
      stat = MPI_Test(RequestHandle + i, &RequestDone, &Status);
      if (stat != MPI_SUCCESS)
        ENZO_FAIL("Error in MPI_Test");
      if (Status.MPI_TAG == Tag && !RequestDone) {
        MPI_Cancel(RequestHandle + i);
        MPI_Wait(RequestHandle + i, MPI_STATUS_IGNORE);
        release_request_slot(i);
      }  // ENDIF matching tag
      else {
        NewLastActiveIndex = enzo::max(i, NewLastActiveIndex);
      }
    }  // ENDIF RequestBuffer[i] != NULL
  }  // ENDFOR requests

  LastActiveIndex = NewLastActiveIndex;

  return SUCCESS;
}

Eint CommunicationBufferedSendWithDeleter(void *buffer, Eint size, MPI_Datatype Type, Eint Target,
                                          Eint Tag, MPI_Comm CommWorld, Eint BufferSize,
                                          void (*deleter)(void *)) {
  Eint i;
  int RequestDone;
  int stat;
  MPI_Status Status;
  void *buffer_send;

  /* First, check to see if we should do a scan. */

  if (++CallCount % NUMBER_OF_CALLS_BETWEEN_SCANS == 0) {
    Eint NewLastActiveIndex = -1;
    for (i = 0; i < LastActiveIndex + 1; i++) {
      if (RequestBuffer[i] != NULL) {
        stat = MPI_Test(RequestHandle + i, &RequestDone, &Status);
        if (stat != MPI_SUCCESS) {
          ENZO_FAIL("");
        }
        if (RequestDone) {
          /* If the request is done, deallocate associated buffer. */

          release_request_slot(i);

        } else
          NewLastActiveIndex = enzo::max(i, NewLastActiveIndex);
      }
    }  // end: loop over request handles
  }

  /* If necessary, allocate buffer. */

  if (BufferSize != BUFFER_IN_PLACE) {
    buffer_send = new char[BufferSize];
    memcpy(buffer_send, buffer, BufferSize);
  } else
    buffer_send = (void *)buffer;

  /* Find open spot. */

  Eint index = LastActiveIndex + 1;
  for (i = 0; i < LastActiveIndex + 1; i++)
    if (RequestBuffer[i] == NULL)
      index = i;

  /* Error check. */

  if (index >= MAX_NUMBER_OF_MPI_BUFFERS - 1) {
    enzo::print(stderr, "CommunicationBufferedSend: increase MAX_NUMBER_OF_MPI_BUFFERs\n");
    exit(EXIT_FAILURE);
  }

  /* call MPI send and store handle. */

  int Count = size;
  int Dest = Target;
  int Mtag = Tag;

  stat = MPI_Isend(buffer_send, Count, Type, Dest, Mtag, CommWorld, RequestHandle + index);
  if (stat != MPI_SUCCESS) {
    ENZO_FAIL("");
  }
  // Uncommenting the next line can improve performance in some cases.
  // MPI_Wait(RequestHandle+index, &Status);

  /* Store buffer info. */

  RequestBuffer[index] = buffer_send;
  RequestDeleter[index] = (BufferSize == BUFFER_IN_PLACE) ? deleter : nullptr;
  LastActiveIndex = enzo::max(LastActiveIndex, index);

  return SUCCESS;
}

Eint CommunicationBufferedSend(void *buffer, Eint size, MPI_Datatype Type, Eint Target, Eint Tag,
                               MPI_Comm CommWorld, Eint BufferSize) {
  return CommunicationBufferedSendWithDeleter(buffer, size, Type, Target, Tag, CommWorld,
                                              BufferSize, nullptr);
}

#else

#include "macros_and_parameters.h"
#include "typedefs.h"

Eint CommunicationBufferPurge(void) {
  return SUCCESS;
}

Eint CommunicationBufferedSendCancel(Eint Tag) {
  return SUCCESS;
}

#endif /* USE_MPI */
