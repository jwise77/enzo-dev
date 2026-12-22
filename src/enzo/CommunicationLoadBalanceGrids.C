/***********************************************************************
/
/  COMMUNICATION ROUTINE: LOAD BALANCE GRIDS
/
/  written by: Greg Bryan
/  date:       December, 1997
/  modified1:  John Wise (July, 2009): Mode 2/3 -- load balance only
/              within a node.
/
/  PURPOSE:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif
#include <stdio.h>
#include <string.h>
#include <cstdint>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiNeighborhood.h"

// Function prototypes

int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);
void WriteListOfFloats(FILE *fptr, int N, Real floats[]);
void fpcol(Real *x, int n, int m, FILE *fptr);
double ReturnWallTime(void);

#define LOAD_BALANCE_RATIO 1.05
#define NO_SYNC_TIMING

int CommunicationLoadBalanceGrids(HierarchyEntry *GridHierarchyPointer[], int NumberOfGrids,
                                  int MoveParticles) {
  if (NumberOfProcessors == 1 || NumberOfGrids <= 1)
    return SUCCESS;

  /* Initialize */

  int i, GridMemory, NumberOfCells, CellsTotal, Particles, GridsMoved, proc;
  Real AxialRatio, GridVolume;
  Real *ComputeTime = new Real[NumberOfGrids];
  Real *ProcessorComputeTime = new Real[NumberOfProcessors];
  int *NewProcessorNumber = new int[NumberOfGrids];

#ifdef MPI_INSTRUMENTATION
  starttime = MPI_Wtime();
  moving_count++;
  out_count++;
#endif

  double tt0, tt1;
#ifdef SYNC_TIMING
  CommunicationBarrier();
#endif
  tt0 = ReturnWallTime();

  GridsMoved = 0;
  for (i = 0; i < NumberOfProcessors; i++)
    ProcessorComputeTime[i] = 0;

  /* Compute work for each grid. */

  for (i = 0; i < NumberOfGrids; i++) {
    proc = GridHierarchyPointer[i]->GridData->ReturnProcessorNumber();
    GridHierarchyPointer[i]->GridData->CollectGridInformation(GridMemory, GridVolume, NumberOfCells,
                                                              AxialRatio, CellsTotal, Particles);
    //    ComputeTime[i] = GridMemory; // roughly speaking
    ComputeTime[i] =
        Real(NumberOfCells) * (HPParams.enabled
                                   ? GridHierarchyPointer[i]->GridData->ComputeHPGridWorkFactor()
                                   : Real(1.0));
    ProcessorComputeTime[proc] += ComputeTime[i];
    NewProcessorNumber[i] = proc;
  }

  // Mode 1: Load balance over all processors.  Mode 2/3: Load balance
  // only within this MPI-3 shared-memory node communicator.
  std::vector<int> local_ranks;
  std::vector<std::uint8_t> is_local_rank(static_cast<std::size_t>(NumberOfProcessors), 0);
  switch (LoadBalancing) {
    case 2:
    case 3: {
      const auto &topo = enzo::mpi::Topology::ensure_initialized();
      local_ranks = topo.node_global_ranks();
      if (local_ranks.empty()) {
        local_ranks.push_back(MyProcessorNumber);
      }
      for (int r : local_ranks) {
        if (r >= 0 && r < NumberOfProcessors) {
          is_local_rank[static_cast<std::size_t>(r)] = 1;
        }
      }
      break;
    }
    default:
      if (LoadBalancing != 1) {
        if (debug)
          enzo::print("Warning: unknown value for LoadBalancing.  Setting to 1.\n");
        LoadBalancing = 1;
      }
      local_ranks.reserve(static_cast<std::size_t>(NumberOfProcessors));
      for (i = 0; i < NumberOfProcessors; i++) {
        local_ranks.push_back(i);
        is_local_rank[static_cast<std::size_t>(i)] = 1;
      }
      break;
  }  // ENDSWITCH LoadBalancing

  /* Transfer grids from heavily-loaded processors. */

  int Done = FALSE, MinProc = 0, MaxProc = 0;
  while (!Done) {
    /* Find min and max */

    Real MaxVal = 0, MinVal = huge_number;

    MaxProc = -1;
    MinProc = -1;

    for (int r : local_ranks) {
      if (ProcessorComputeTime[r] > MaxVal) {
        MaxVal = ProcessorComputeTime[r];
        MaxProc = r;
      }
    }
    MinVal = 1.001 * MaxVal;
    for (int r : local_ranks) {
      if (ProcessorComputeTime[r] < MinVal) {
        MinVal = ProcessorComputeTime[r];
        MinProc = r;
      }
    }

    if ((MinProc == -1 || MaxProc == -1) && LoadBalancing == 1)
      enzo::print(stderr,
                  "TERRIBLE ERROR [P{}]: CommunicationLoadBalance unable to find processors.\n",
                  MyProcessorNumber);

    /* Mark a grid transfer if the ratio is large enough. */

    if (MaxVal > LOAD_BALANCE_RATIO * MinVal) {
      /* Find a grid to transfer. */

      for (i = 0; i < NumberOfGrids; i++) {
        //proc = GridHierarchyPointer[i]->GridData->ReturnProcessorNumber();
        proc = NewProcessorNumber[i];
        //	if (proc == MaxProc)
        //	  printf("P%" ISYM " / N%" ISYM " :: grid %" ISYM " - work = %g, min = %g, max = %g\n",
        //		 MyProcessorNumber, MyProcessorNumber/CoresPerNode,
        //		 i, ComputeTime[i], MinVal, MaxVal);
        if (proc == MaxProc && ComputeTime[i] < 0.5 * (MaxVal - MinVal)) {
          //	  printf("\t P%" ISYM " / N%" ISYM " :: moving grid %" ISYM " from %" ISYM " => %" ISYM "\n",
          //		 MyProcessorNumber, MyProcessorNumber/CoresPerNode,
          //		 i, MaxProc, MinProc);

          NewProcessorNumber[i] = MinProc;
          GridsMoved++;

          /* Update processor compute times. */

          ProcessorComputeTime[MaxProc] -= ComputeTime[i];
          ProcessorComputeTime[MinProc] += ComputeTime[i];

          break;
        }
      }

      /* If we didn't find an appropriate transfer then quit. */

      if (i == NumberOfGrids) {
        Done = TRUE;
#ifdef MPI_INSTRUMENTATION
        if (MinVal == 0)
          timer[3] = MaxVal;
        else
          timer[3] = MaxVal / MinVal;
#endif /* MPI_INSTRUMENTATION */
      }
    } else {
      Done = TRUE;
#ifdef MPI_INSTRUMENTATION
      counter[3]++;
      if (MinVal == 0)
        timer[3] = MaxVal;
      else
        timer[3] = MaxVal / MinVal;
#endif /* MPI_INSTRUMENTATION */
    }
  }

#ifdef MPI_INSTRUMENTATION
  moving_pct += Real(GridsMoved) / NumberOfGrids;
#endif /* MPI_INSTRUMENTATION */

  /* If mode 2 or 3, gather all moves from other nodes.  Processor
     numbers are only valid on the node.  Zero out other values and
     collect from remote nodes. */

  for (i = 0; i < NumberOfProcessors; i++) {
    if ((LoadBalancing == 2 || LoadBalancing == 3) && !is_local_rank[static_cast<std::size_t>(i)]) {
      ProcessorComputeTime[i] = 0;
    }
  }

  if (LoadBalancing == 2 || LoadBalancing == 3) {
    for (i = 0; i < NumberOfGrids; i++) {
      const int np = NewProcessorNumber[i];
      if (np < 0 || np >= NumberOfProcessors || !is_local_rank[static_cast<std::size_t>(np)]) {
        NewProcessorNumber[i] = -1;
      }
    }  // ENDFOR

#ifdef USE_MPI
    // Mode 2/3 decisions are node-local (remote-node entries are -1).
    // On a single node, zero MPI communication is needed; across multiple
    // nodes, reduce only across node leaders and broadcast inside each node.
    const auto &topo = enzo::mpi::Topology::ensure_initialized();
    if (topo.num_nodes() > 1) {
      if (topo.node_rank() == 0 && topo.node_leader_comm() != MPI_COMM_NULL) {
        MPI_Allreduce(MPI_IN_PLACE, NewProcessorNumber, NumberOfGrids, MPI_INT, MPI_MAX,
                      topo.node_leader_comm());
      }
      if (topo.node_comm() != MPI_COMM_NULL && topo.node_size() > 1) {
        MPI_Bcast(NewProcessorNumber, NumberOfGrids, MPI_INT, 0, topo.node_comm());
      }
    }
#endif /* USE_MPI */

  }  // ENDIF LoadBalancing == 2 || 3

  /* Now we know where the grids are going, transfer them. */

  /* Post receives */

  std::vector<std::uint8_t> appended_forcing(static_cast<std::size_t>(NumberOfGrids), 0);
  if (RandomForcing) {  //AK
    for (i = 0; i < NumberOfGrids; i++) {
      if (GridHierarchyPointer[i]->GridData->ReturnProcessorNumber() != NewProcessorNumber[i]) {
        GridHierarchyPointer[i]->GridData->AppendForcingToBaryonFields();
        appended_forcing[static_cast<std::size_t>(i)] = 1;
      }
    }
  }

  CommunicationReceiveIndex = 0;
  CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
  CommunicationDirection = COMMUNICATION_POST_RECEIVE;

  for (i = 0; i < NumberOfGrids; i++)
    if (GridHierarchyPointer[i]->GridData->ReturnProcessorNumber() != NewProcessorNumber[i])
      GridHierarchyPointer[i]->GridData->CommunicationMoveGrid(NewProcessorNumber[i],
                                                               MoveParticles);

  /* Send grids */

  CommunicationDirection = COMMUNICATION_SEND;

  for (i = 0; i < NumberOfGrids; i++)
    if (GridHierarchyPointer[i]->GridData->ReturnProcessorNumber() != NewProcessorNumber[i]) {
      GridHierarchyPointer[i]->GridData->CommunicationMoveGrid(NewProcessorNumber[i],
                                                               MoveParticles);
    }

  /* Receive grids */

  if (CommunicationReceiveHandler() == FAIL)
    ENZO_FAIL("CommunicationReceiveHandler() failed!\n");

  /* Check globally whether ANY grid across all ranks moved (before SetProcessorNumber). */
  bool any_grid_moved = (GridsMoved > 0);
  if (!any_grid_moved) {
    for (i = 0; i < NumberOfGrids; i++) {
      if (GridHierarchyPointer[i]->GridData->ReturnProcessorNumber() != NewProcessorNumber[i]) {
        any_grid_moved = true;
        break;
      }
    }
  }

  /* Update processor numbers */

  for (i = 0; i < NumberOfGrids; i++) {
    GridHierarchyPointer[i]->GridData->SetProcessorNumber(NewProcessorNumber[i]);
    if (appended_forcing[static_cast<std::size_t>(i)])  //AK
      GridHierarchyPointer[i]->GridData->RemoveForcingFromBaryonFields();
  }

#ifdef SYNC_TIMING
  CommunicationBarrier();
#endif
  if (MyProcessorNumber == ROOT_PROCESSOR && GridsMoved > 0) {
    tt1 = ReturnWallTime();
    enzo::print("LoadBalance: Number of grids moved = {} out of {} ({:g} seconds elapsed)\n",
                GridsMoved, NumberOfGrids, tt1 - tt0);
  }
#ifdef UNUSED
  CommunicationSumValues(ProcessorComputeTime, NumberOfProcessors);
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print("LoadBalance (grids={}): \n", NumberOfGrids);
    Real norm = ProcessorComputeTime[0];
    for (i = 1; i < NumberOfProcessors; i++)
      norm = enzo::max(norm, ProcessorComputeTime[i]);
    for (i = 0; i < NumberOfProcessors; i++)
      ProcessorComputeTime[i] /= enzo::max(norm, 1.0e-10);
    // WriteListOfFloats(stdout, NumberOfProcessors, ProcessorComputeTime);
    fpcol(ProcessorComputeTime, NumberOfProcessors, 16, stdout);
  }
#endif

  delete[] NewProcessorNumber;
  delete[] ComputeTime;
  delete[] ProcessorComputeTime;

  if (any_grid_moved) {
    enzo::mpi::invalidate_level_neighborhood_plans();
  }

#ifdef MPI_INSTRUMENTATION
  endtime = MPI_Wtime();
  timer[2] += endtime - starttime;
  counter[2]++;
#endif /* MPI_INSTRUMENTATION */

  return SUCCESS;
}
