/***********************************************************************
/
/  COMMUNICATION ROUTINE: DETERMINE NUMBER OF NODES
/
/  written by: John Wise
/  date:       July, 2009
/  modified1:  December, 2026 (MPI-3 Topology::node_comm / node_leader_comm)
/
/  PURPOSE:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "mpi/EnzoMpi.h"

int DetermineNumberOfNodes(void) {
  auto &topo = enzo::mpi::Topology::ensure_initialized();
  const int NumberOfNodes = topo.num_nodes();
  CoresPerNode = topo.node_size();

  if (debug) {
    enzo::print("DetermineNumberOfNodes: {} nodes, {} MPI processes per node\n", NumberOfNodes,
                CoresPerNode);
  }

  return NumberOfNodes;
}
