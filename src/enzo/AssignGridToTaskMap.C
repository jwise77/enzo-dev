#ifdef ENABLE_TASKMAP
#ifdef USE_MPI

/***********************************************************************
/
/  GENERATE GRID TO MPI TASK MAP
/
/  written by: Robert Harkness
/  date:       February, 2006
/  modified:   May 31st, 2007
/
/  PURPOSE:
/
************************************************************************/

#include <mpi.h>
#include <unistd.h>
#include <stdlib.h>
#include <stdio.h>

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

// Purpose: Generate an initial MPI task-to-grid map (`TaskMap`) that balances
// memory load across physical compute nodes when `ENABLE_TASKMAP` is enabled.
//
// Algorithm & Units: Queries free node memory (`FreeRealMem`, MB) and initial
// `NodeMem` (GB), converts per-grid `Memory` from bytes to GB (1024^3), sorts
// grids by decreasing memory footprint, and greedily assigns each grid to the
// node with the most remaining memory and available task slots (`freecpu`).
//
// Steps:
//   1. Allocate node/task scratch tables and zero-initialize arrays.
//   2. Query MPI world size/rank, processor name, and node free memory (MB).
//   3. Gather MPI-3 shared-memory node topology and map ranks to nodes.
//   4. Populate initial `NodeMem` (GB) and per-node task slot counts.
//   5. Convert grid sizes to GB and sort grids in decreasing size order.
//   6. Greedily assign largest grids to nodes with max free memory and CPUs.
//   7. Convert node assignments to sequential global task IDs per node.
//   8. Re-sort assignments back to ascending grid index and populate `TaskMap`.
//   9. Accumulate per-node memory totals (GB), log on root, and free scratch.
//
// MPI & Consistency Invariants: All ranks execute the same deterministic sort
// and greedy assignment over shared global inputs, bounded by barriers.
int AssignGridToTaskMap(std::int64_t GridIndex[], std::int64_t Memory[], int Ntask) {
  int i, j, k, l, m, n;
  int err;
  int node;
  int gtemp;
  int mnode;
  double maxmem;

  std::int64_t free;

  double *grid_size;
  int *grid;
  int *task_node;
  int *task;

  double *freemem;
  int *freecpu;
  int *actual_node;
  std::int64_t *actual_free;
  int *tasks_per_node;
  double *nodemem;

  char node_name[80];

  // Step 1: Allocate node/task scratch tables and zero-initialize arrays.
  grid_size = new double[MAX_NUMBER_OF_TASKS];
  grid = new int[MAX_NUMBER_OF_TASKS];
  task_node = new int[MAX_NUMBER_OF_TASKS];
  task = new int[MAX_NUMBER_OF_TASKS];

  freemem = new double[MAX_NUMBER_OF_NODES];
  freecpu = new int[MAX_NUMBER_OF_NODES];
  actual_node = new int[MAX_NUMBER_OF_NODES];
  actual_free = new std::int64_t[MAX_NUMBER_OF_NODES];
  tasks_per_node = new int[MAX_NUMBER_OF_NODES];
  nodemem = new double[MAX_NUMBER_OF_NODES];

  int task_table[MAX_NUMBER_OF_NODES][MAX_TASKS_PER_NODE];
  int task_counter[MAX_NUMBER_OF_NODES];

  for (i = 0; i < MAX_NUMBER_OF_TASKS; i++) {
    grid_size[i] = 0.0;
    task_node[i] = -1;
  }

  for (n = 0; n < MAX_NUMBER_OF_NODES; n++) {
    actual_node[n] = 0;
    actual_free[n] = 0;
    freemem[n] = 0.0;
    freecpu[n] = 0;
    nodemem[n] = 0.0;

    task_counter[n] = 0;
  }

  for (n = 0; n < MAX_NUMBER_OF_NODES; n++) {
    for (i = 0; i < MAX_TASKS_PER_NODE; i++) {
      task_table[n][i] = 0;
    }
  }

  // Step 2: Query MPI world size/rank, host name, and free node memory (MB).
  int nt;
  int id;
  int nn;
  int lname;
  int node_number;
  MPI_Datatype DataTypeEint = enzo::mpi_type<int>();

  err = MPI_Comm_size(MPI_COMM_WORLD, &nt);
  if (err != 0) {
    my_exit(EXIT_FAILURE);
  }
  err = MPI_Comm_rank(MPI_COMM_WORLD, &id);
  if (err != 0) {
    my_exit(EXIT_FAILURE);
  }
  err = MPI_Get_processor_name(node_name, &lname);
  if (err != 0) {
    my_exit(EXIT_FAILURE);
  }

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

  enzo::print(stderr, "MPI Task {} of {} is on node {} [{}] with {} MBytes free\n", id, nt,
              node_name, node_number, free);

  MPI_Barrier(MPI_COMM_WORLD);

  // Step 3: Gather MPI-3 shared-memory node topology and map ranks to nodes.
  nn = enzo::mpi::gather_node_info(node_number, free, actual_node, actual_free, MAX_NUMBER_OF_NODES,
                                   MPI_COMM_WORLD);
  const auto &topo = enzo::mpi::Topology::ensure_initialized();

  const int max_tpn = enzo::max(topo.node_size(), 1);
  const int task_end = enzo::min((nn + 1) * max_tpn, int(MAX_NUMBER_OF_TASKS));
  for (i = nn * max_tpn; i < task_end; i++) {
    task_node[i] = nn;
  }

  if (id == 0)
    enzo::print(stderr, "Number of nodes {}\n", nn);

  // Define node properties from actual MPI-3 node communicator membership
  std::vector<int> rank_node_id(static_cast<std::size_t>(nt), 0);
  const int my_node_id = topo.node_id();
  MPI_Allgather(&my_node_id, 1, DataTypeEint, rank_node_id.data(), 1, DataTypeEint, MPI_COMM_WORLD);

  for (n = 0; n < nn; n++) {
    tasks_per_node[n] = 0;
    freemem[n] = ((double)actual_free[n]) / 1024.0;
  }
  for (j = 0; j < nt; j++) {
    const int nid = rank_node_id[static_cast<std::size_t>(j)];
    if (nid >= 0 && nid < nn && tasks_per_node[nid] < MAX_TASKS_PER_NODE) {
      task_table[nid][tasks_per_node[nid]++] = j;
    }
  }
  for (n = 0; n < nn; n++) {
    freecpu[n] = tasks_per_node[n];
  }

  if (id == 0)
    for (n = 0; n < nn; n++) {
      enzo::print(stderr,
                  "Logical Node {:3d}  Actual Node {:5d}  Initial Memory {:6.2f}  Present Memory "
                  "{:6.2f} : ",
                  n, actual_node[n], NodeMem[n], freemem[n]);
      for (j = 0; j < tasks_per_node[n]; j++) {
        enzo::print(stderr, " {:4d}", task_table[n][j]);
      }
      enzo::print(stderr, "\n");
    }

  // Step 4: Validate node IDs and seed node capacities with initial `NodeMem`.
  for (n = 0; n < nn; n++) {
    if (actual_node[n] != NodeMap[n]) {
      my_exit(EXIT_FAILURE);
    }
    freemem[n] = NodeMem[n];
    freecpu[n] = tasks_per_node[n];
  }

  // Step 5: Convert grid memory from bytes to GB and sort decreasing by size.
  for (i = 0; i < nt; i++) {
    grid[i] = GridIndex[i];
    gtemp = Memory[i];
    grid_size[i] = ((double)gtemp) / 1073741824.0;  // in GBytes
  }

  if (id == 0) {
    for (i = 0; i < nt; i++) {
      enzo::print(stderr, "{}  {}  {:6.2f}\n", i, grid[i], grid_size[i]);
    }
  }

  // Sort grid[] and grid_size[] to monotonically decreasing grid_size

  int last1, save;
  double dsave;

  // Step 8: Re-sort assignments back to ascending `grid[]` order and fill `TaskMap`.
  for (m = 1; m < nt; m++) {
    last1 = nt - m + 1;
    for (l = 1; l < last1; l++) {
      if (grid_size[l] > grid_size[l - 1]) {
        dsave = grid_size[l - 1];
        grid_size[l - 1] = grid_size[l];
        grid_size[l] = dsave;
        save = grid[l - 1];
        grid[l - 1] = grid[l];
        grid[l] = save;
      }
    }
  }

  if (id == 0) {
    enzo::print(stderr, "+++++++++++++++++++++++++++++++++++\n");
    for (i = 0; i < nt; i++) {
      enzo::print(stderr, "{}  {}  {:6.2f}\n", i, grid[i], grid_size[i]);
    }
    enzo::print(stderr, "+++++++++++++++++++++++++++++++++++\n");
  }

  MPI_Barrier(MPI_COMM_WORLD);

  // Step 6: Greedily assign each grid (sorted largest first) to the node
  // with maximum remaining `freemem` (GB) and at least one free `freecpu`.
  for (i = 0; i < nt; i++) {
    maxmem = -1.0e30;
    mnode = -1;

    for (n = 0; n < nn; n++) {
      if (freecpu[n] > 0) {
        if (freemem[n] > maxmem) {
          maxmem = freemem[n];
          mnode = n;
        }
      }
    }
    if (mnode < 0) {
      for (n = 0; n < nn; n++) {
        if (freecpu[n] > 0) {
          mnode = n;
          break;
        }
      }
      if (mnode < 0) {
        mnode = 0;
      }
    }

    freecpu[mnode] = freecpu[mnode] - 1;
    freemem[mnode] = freemem[mnode] - grid_size[i];
    task_node[i] = mnode;

    if (id == 0)
      if (freemem[mnode] < 0.0)
        enzo::print(stderr, "memory < 0 task {} mnode {} freemem {:6.2f}\n", i, mnode,
                    freemem[mnode]);
  }

  MPI_Barrier(MPI_COMM_WORLD);

  // Step 7: Map assigned node indices to global task slots on each node.
  for (i = 0; i < nt; i++) {
    task[i] = task_node[i] * MAX_TASKS_PER_NODE + task_counter[task_node[i]];
    task_counter[task_node[i]]++;

    if (id == 0)
      enzo::print(stderr, "Task {}  Grid {}  Node {}  Size {:6.2f}\n", task[i], grid[i],
                  task_node[i], grid_size[i]);
  }
  if (id == 0)
    enzo::print(stderr, "+++++++++++++++++++++++++++++++++++\n");

  MPI_Barrier(MPI_COMM_WORLD);

  // Step 8: Re-sort assignments back to ascending `grid[]` order and fill `TaskMap`.
  for (m = 1; m < nt; m++) {
    last1 = nt - m + 1;
    for (l = 1; l < last1; l++) {
      if (grid[l] < grid[l - 1]) {
        save = grid[l - 1];
        grid[l - 1] = grid[l];
        grid[l] = save;
        save = task_node[l - 1];
        task_node[l - 1] = task_node[l];
        task_node[l] = save;
        save = task[l - 1];
        task[l - 1] = task[l];
        task[l] = save;
        dsave = grid_size[l - 1];
        grid_size[l - 1] = grid_size[l];
        grid_size[l] = dsave;
      }
    }
  }

  for (i = 0; i < nt; i++) {
    TaskMap[i] = task[i];
    TaskMemory[i] = 0;
  }

  if (id == 0) {
    for (i = 0; i < nt; i++) {
      enzo::print(stderr, "Grid {}  Task {}  Node {}  Size {:6.2f}\n", grid[i], task[i],
                  task_node[i], grid_size[i]);
    }
    enzo::print(stderr, "+++++++++++++++++++++++++++++++++++\n");
  }

  MPI_Barrier(MPI_COMM_WORLD);

  // Step 9: Sum per-node memory footprint (GB), log summary on root, and clean up.
  for (i = 0; i < nt; i++) {
    nodemem[task_node[i]] = nodemem[task_node[i]] + grid_size[i];
  }

  if (id == 0)
    for (n = 0; n < nn; n++) {
      enzo::print(stderr, "Node {}  Memory {:8.2f} GBytes\n", n, nodemem[n]);
    }
  if (id == 0)
    enzo::print(stderr, "+++++++++++++++++++++++++++++++++++\n");

  MPI_Barrier(MPI_COMM_WORLD);

  delete[] grid_size;
  delete[] grid;
  delete[] task_node;
  delete[] task;
  delete[] freemem;
  delete[] freecpu;
  delete[] actual_node;
  delete[] actual_free;
  delete[] tasks_per_node;
  delete[] nodemem;

  return SUCCESS;
}

#endif /* USE_MPI */
#endif /* ENABLE_TASKMAP */
