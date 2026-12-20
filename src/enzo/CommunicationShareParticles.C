/***********************************************************************
/
/  COMMUNICATION ROUTINE: SHARE PARTICLES (BACKED BY MPI-3 NBX)
/
/  written by: John Wise
/  date:       December, 2009
/  modified:   December, 2026 (MPI-3 SparseExchangeNBX, zero O(P) Alltoall)
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <algorithm>
#include <map>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "SortCompareFunctions.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiSparseNBX.h"

int CommunicationShareParticles(int *NumberToMove, particle_data *&SendList, int &NumberOfReceives,
                                particle_data *&SharedList) {
#ifdef USE_MPI
#ifdef MPI_INSTRUMENTATION
  starttime = MPI_Wtime();
#endif /* MPI_INSTRUMENTATION */
  [[maybe_unused]] const std::size_t nrecv = enzo::mpi::share_items_by_proc(
      NumberToMove, NumberOfProcessors, MyProcessorNumber, SendList, NumberOfReceives, SharedList,
      enzo::mpi::Tag::kShareParticlesNbx, MPI_COMM_WORLD, cmp_grid());
#ifdef MPI_INSTRUMENTATION
  if (NumberOfProcessors > 1) {
    endtime = MPI_Wtime();
    timer[9] += endtime - starttime;
    counter[9]++;
    timer[10] += double(nrecv);
    GlobalCommunication += endtime - starttime;
    CommunicationTime += endtime - starttime;
  }
#endif /* MPI_INSTRUMENTATION */
#else
  int TotalNumberToMove = 0;
  for (int proc = 0; proc < NumberOfProcessors; proc++) {
    TotalNumberToMove += NumberToMove[proc];
  }
  NumberOfReceives = TotalNumberToMove;
  SharedList = SendList;
  std::sort(SharedList, SharedList + NumberOfReceives, cmp_grid());
#endif /* USE_MPI */
  return SUCCESS;
}
