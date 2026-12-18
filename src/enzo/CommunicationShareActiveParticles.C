/***********************************************************************
/
/  COMMUNICATION ROUTINE: DISTRIBUTE ACTIVE PARTICLES TO PROCESSORS
/
/  written by: John Wise
/  date:       May, 2009
/  modified1   July, 2009 by John Wise: adapted for stars
/  modified2:  December, 2011 by John Wise: adapted for active particles
/  modified3:  November, 2012 by Nathan Goldbaum: Rewriting to use an Allgatherv
/
/  PURPOSE: Takes a list of active particles moves and sends/receives
/           them to all processors
/
************************************************************************/

#ifdef USE_MPI
#endif /* USE_MPI */

#include "preincludes.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ActiveParticle.h"
#include "CommunicationUtilities.h"
#include "SortCompareFunctions.h"

void my_exit(Eint status);

Eint CommunicationShareActiveParticles(Eint *NumberToMove,
                                       ActiveParticleList<ActiveParticleType> &SendList,
                                       Eint &NumberOfReceives,
                                       ActiveParticleList<ActiveParticleType> &SharedList) {
  Eint proc;

  Eint TotalNumberToMove = 0, GlobalNumberToMove;
  for (proc = 0; proc < NumberOfProcessors; proc++)
    TotalNumberToMove += NumberToMove[proc];
  GlobalNumberToMove = TotalNumberToMove;
#ifdef USE_MPI
  CommunicationAllReduceValues(&GlobalNumberToMove, 1, MPI_SUM);
#endif
  if (GlobalNumberToMove == 0) {
    NumberOfReceives = 0;
    return SUCCESS;
  }

#ifdef USE_MPI
#endif /* USE_MPI */

  if (NumberOfProcessors > 1) {
#ifdef USE_MPI

    Eint i, type;
    Eint NumberOfNewParticles;
    ActiveParticleType_info *ap_info;

    /* We will have one collective communication per particle type.
       In the future, there might be a way to consolidate all of the
       buffers into one buffer and communicate it as a whole. */

    NumberOfReceives = 0;
    for (type = 0; type < EnabledActiveParticlesCount; type++) {
      ap_info = EnabledActiveParticles[type];
      ap_info->GetEnabledParticleID();

      /* Filter local particles of this type and compute exact packed byte size. */

      ActiveParticleList<ActiveParticleType> SendOfType;
      for (i = 0; i < TotalNumberToMove; i++) {
        if (SendList[i]->ReturnType() == type) {
          SendOfType.copy_and_insert(*SendList[i]);
        }
      }
      Eint NumberToSend = SendOfType.size();

      Eint *nCount = new Eint[NumberOfProcessors];

      MPI_Datatype DataTypeInt = enzo::mpi_type<Eint>();

      MPI_Allgather(&NumberToSend, 1, DataTypeInt, nCount, 1, DataTypeInt, MPI_COMM_WORLD);

      NumberOfNewParticles = 0;
      for (i = 0; i < NumberOfProcessors; i++) {
        NumberOfNewParticles += nCount[i];
      }

      std::int64_t local_buffer_size_64 = 0;
      if (NumberToSend > 0) {
        local_buffer_size_64 =
            static_cast<std::int64_t>(ap_info->ReturnListBufferSize(SendOfType, NumberToSend));
      }
      if (local_buffer_size_64 < 0 || local_buffer_size_64 > INT32_MAX) {
        ENZO_VFAIL("CommunicationShareActiveParticles: local buffer size {} exceeds MPI int32 max",
                   local_buffer_size_64)
      }
      std::int32_t local_buffer_size = static_cast<std::int32_t>(local_buffer_size_64);

      char *send_buffer = new char[(local_buffer_size > 0) ? local_buffer_size : 1];
      if (NumberToSend > 0) {
        ap_info->FillBuffer(SendOfType, NumberToSend, send_buffer);
      }

      /* Gather exact per-rank buffer sizes and build displacements. */

      std::int32_t *displace = new std::int32_t[NumberOfProcessors];
      std::int32_t *all_buffer_sizes = new std::int32_t[NumberOfProcessors];
      std::int64_t total_buffer_size_64 = 0;
      std::int64_t position_64 = 0;

      MPI_Allgather(&local_buffer_size, 1, MPI_INT32_T, all_buffer_sizes, 1, MPI_INT32_T,
                    MPI_COMM_WORLD);

      for (i = 0; i < NumberOfProcessors; i++) {
        total_buffer_size_64 += static_cast<std::int64_t>(all_buffer_sizes[i]);
      }
      if (total_buffer_size_64 > INT32_MAX) {
        ENZO_VFAIL("CommunicationShareActiveParticles: total buffer size {} exceeds MPI int32 max",
                   total_buffer_size_64)
      }

      displace[0] = 0;
      for (i = 1; i < NumberOfProcessors; i++) {
        position_64 += static_cast<std::int64_t>(all_buffer_sizes[i - 1]);
        displace[i] = static_cast<std::int32_t>(position_64);
      }

      /* Allocate the receive buffer and gather the particle buffers */

      char *recv_buffer = new char[(total_buffer_size_64 > 0) ? total_buffer_size_64 : 1];

      MPI_Allgatherv(send_buffer, local_buffer_size, MPI_PACKED, recv_buffer, all_buffer_sizes,
                     displace, MPI_PACKED, MPI_COMM_WORLD);

      /* Unpack the particle buffers, generate global shared active particle list */

      Eint count = 0;
      for (proc = 0; proc < NumberOfProcessors; proc++) {
        if (nCount[proc] > 0) {
          ap_info->UnpackBuffer(recv_buffer + displace[proc], count, SharedList, nCount[proc]);
          count += nCount[proc];
        }
      }

      /* clean up */

      delete[] nCount;
      delete[] displace;
      delete[] send_buffer;
      delete[] recv_buffer;
      delete[] all_buffer_sizes;
      nCount = NULL;
      displace = NULL;
      send_buffer = NULL;
      recv_buffer = NULL;

      NumberOfReceives += NumberOfNewParticles;

#ifdef MPI_INSTRUMENTATION
      endtime = MPI_Wtime();
      timer[9] += endtime - starttime;
      counter[9]++;
      timer[10] += double(NumberOfReceives);
      GlobalCommunication += endtime - starttime;
      CommunicationTime += endtime - starttime;
#endif /* MPI_INSTRUMENTATION */

    }  // ENDFOR types

#endif /* USE_MPI */

  }  // ENDIF multi-processor
  else {
    NumberOfReceives = TotalNumberToMove;
    SharedList = SendList;
  }

  // First sort the list by destination grid, so the searching for
  // grids is more efficient.

  SharedList.sort_grid(0, NumberOfReceives);

  return SUCCESS;
}
