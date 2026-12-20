/***********************************************************************
/
/  COMMUNICATION RECEIVE HANDLER
/
/  Delegates dynamic non-blocking receive completion and deterministic
/  conflict-free OpenMP unpack waves to enzo::mpi::ExchangeContext.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "TopGridData.h"
#include "mpi/EnzoMpiExchange.h"

int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[], int NumberOfSubgrids[],
                                [[maybe_unused]] int FluxFlag, TopGridData *MetaData) {
  return enzo::mpi::ExchangeContext::global().wait_and_process_all(SubgridFluxesEstimate,
                                                                   NumberOfSubgrids, MetaData);
}
