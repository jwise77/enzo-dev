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
#include "HPRefinementParameters.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "particles/RankParticleRebin.h"

// Function prototypes

int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);
void WriteListOfFloats(FILE *fptr, int N, Real floats[]);
void fpcol(Real *x, int n, int m, FILE *fptr);
double ReturnWallTime(void);

#define LOAD_BALANCE_RATIO 1.05
#define NO_SYNC_TIMING

/*
 * CommunicationLoadBalanceGrids
 *
 * Purpose: Redistribute grids on a hierarchy level across MPI ranks to balance
 * computational work (cell count weighted by optional HP grid work factor)
 * whenever the max-to-min rank work ratio exceeds LOAD_BALANCE_RATIO (1.05).
 *
 * Algorithm Steps:
 *   Step 1: Compute per-grid work estimates and accumulate per-rank totals.
 *   Step 2: Greedily reassign grids from the highest-load rank to the
 *           lowest-load rank while max/min > LOAD_BALANCE_RATIO.
 *   Step 3: Stage non-blocking grid moves (appending RandomForcing fields when
 *           active), complete receives, and migrate particle slices.
 *   Step 4: Commit updated processor ownership, strip temporary forcing fields,
 *           and invalidate cached MPI neighborhood plans if any grid moved.
 *
 * MPI / Memory Residency: Collective across all ranks owning grids in
 * GridHierarchyPointer[0..NumberOfGrids-1]; requires LoadBalancing == 1.
 */
int CommunicationLoadBalanceGrids(HierarchyEntry *GridHierarchyPointer[], int NumberOfGrids,
                                  int MoveParticles, int level) {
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

  /* Step 1: Compute work for each grid and accumulate rank totals. */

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

  /* Balance work across all processors (LoadBalancing == 1). */
  if (LoadBalancing != 1) {
    ENZO_VFAIL("CommunicationLoadBalanceGrids requires LoadBalancing == 1 (got {}).\n",
               LoadBalancing);
  }

  /* Step 2: Greedily transfer grids from highest- to lowest-loaded rank. */

  int Done = FALSE, MinProc = 0, MaxProc = 0;
  while (!Done) {
    /* Find min and max */

    Real MaxVal = 0, MinVal = huge_number;

    MaxProc = -1;
    MinProc = -1;

    for (i = 0; i < NumberOfProcessors; i++) {
      if (ProcessorComputeTime[i] > MaxVal) {
        MaxVal = ProcessorComputeTime[i];
        MaxProc = i;
      }
    }
    MinVal = 1.001 * MaxVal;
    for (i = 0; i < NumberOfProcessors; i++) {
      if (ProcessorComputeTime[i] < MinVal) {
        MinVal = ProcessorComputeTime[i];
        MinProc = i;
      }
    }

    if (MinProc == -1 || MaxProc == -1)
      enzo::print(stderr,
                  "TERRIBLE ERROR [P{}]: CommunicationLoadBalance unable to find processors.\n",
                  MyProcessorNumber);

    /* Mark a grid transfer if the ratio is large enough. */

    if (MaxVal > LOAD_BALANCE_RATIO * MinVal) {
      /* Find a grid to transfer. */

      for (i = 0; i < NumberOfGrids; i++) {
        proc = NewProcessorNumber[i];
        if (proc == MaxProc && ComputeTime[i] < 0.5 * (MaxVal - MinVal)) {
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

  /* Step 3: Post receives, send moved grids, and migrate particle slices. */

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

  if (MoveParticles == TRUE) {
    if (enzo::particles::MigrateLoadBalancedGridSlices(GridHierarchyPointer, NewProcessorNumber,
                                                       NumberOfGrids) == FAIL) {
      ENZO_FAIL("Error in MigrateLoadBalancedGridSlices.\n");
    }
  }

  /* Check globally whether ANY grid across all ranks had a net move (before SetProcessorNumber). */
  bool any_grid_moved = false;
  for (i = 0; i < NumberOfGrids; i++) {
    if (GridHierarchyPointer[i]->GridData->ReturnProcessorNumber() != NewProcessorNumber[i]) {
      any_grid_moved = true;
      break;
    }
  }

  /* Step 4: Update processor ownership, remove temporary forcing, and
     invalidate stale level neighborhood plans when any grid moved. */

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

  delete[] NewProcessorNumber;
  delete[] ComputeTime;
  delete[] ProcessorComputeTime;

  if (any_grid_moved) {
    enzo::mpi::invalidate_level_neighborhood_plans(level);
  }

#ifdef MPI_INSTRUMENTATION
  endtime = MPI_Wtime();
  timer[2] += endtime - starttime;
  counter[2]++;
#endif /* MPI_INSTRUMENTATION */

  return SUCCESS;
}
