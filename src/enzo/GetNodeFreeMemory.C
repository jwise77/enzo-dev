#ifdef ENABLE_TASKMAP
#ifdef USE_MPI

/***********************************************************************
/
/  DETERMINE NODE FREE MEMORY
/
/  written by: Robert Harkness
/  date:       February, 2006
/
/  PURPOSE:
/
************************************************************************/

#include <mpi.h>
#include <unistd.h>
#include <stdlib.h>
#include <stdio.h>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "mpi/EnzoMpi.h"
void my_exit(int status);

extern "C" std::int64_t FreeRealMem(char *name);

// Gather free physical memory per node across MPI_COMM_WORLD for TASKMAP load
// balancing, populating global NodeMap[] (parsed node IDs) and NodeMem[]
// (free memory in GiB, converted from FreeRealMem's MiB output). Must be
// called collectively by all ranks in MPI_COMM_WORLD.
int GetNodeFreeMemory(void) {
  int i;
  std::int64_t free = 0;
  char node_name[80];

  int nt = 0;
  int id = 0;
  int lname = 0;
  int node_number = 0;
  MPI_Comm_size(MPI_COMM_WORLD, &nt);
  MPI_Comm_rank(MPI_COMM_WORLD, &id);
  MPI_Get_processor_name(node_name, &lname);
  free = FreeRealMem(node_name);

#ifdef DATASTAR
  sscanf(node_name, "ds%3d", &node_number);
#endif
#ifdef TERAGRID
  sscanf(node_name, "tg-c%3d", &node_number);
#endif
#ifdef SEABORG
  sscanf(node_name, "s%5d", &node_number);
#endif

  enzo::print(stderr, "Proc {} of {} is on node {} [{}] with {} MBytes free\n", id, nt, node_name,
              node_number, free);

  MPI_Barrier(MPI_COMM_WORLD);

  // Gather distinct physical nodes across MPI_COMM_WORLD and store NodeMem in GiB.
  std::vector<int> actual_node(MAX_NUMBER_OF_NODES, 0);
  std::vector<std::int64_t> actual_free(MAX_NUMBER_OF_NODES, 0);
  for (i = 0; i < MAX_NUMBER_OF_NODES; i++) {
    NodeMem[i] = 0.0;
    NodeMap[i] = 0;
  }

  const int nn =
      enzo::mpi::gather_node_info(node_number, free, actual_node.data(), actual_free.data(),
                                  MAX_NUMBER_OF_NODES, MPI_COMM_WORLD);

  if (id == 0)
    enzo::print(stderr, "Number of nodes {}\n", nn);

  for (i = 0; i < nn; i++) {
    NodeMem[i] = ((double)actual_free[i]) / 1024.0;
    NodeMap[i] = actual_node[i];
  }

  if (id == 0)
    for (i = 0; i < nn; i++) {
      enzo::print(stderr, "Logical Node {:3d}  NodeMap {:5d}  NodeMem {:6.2f}\n", i, NodeMap[i],
                  NodeMem[i]);
    }

  MPI_Barrier(MPI_COMM_WORLD);

  return SUCCESS;
}
#endif /* USE_MPI */
#endif /* ENABLE_TASKMAP */
