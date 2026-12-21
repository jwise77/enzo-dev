/***********************************************************************
/
/  COMMUNICATION ROUTINE: LOAD BALANCE GRIDS BY RAY TRACING WORK
/
/  written by: John Wise
/  date:       September, 2010
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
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
#include "RadiativeTransferRayTables.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "mpi/EnzoMpiNeighborhood.h"

#define LOAD_BALANCE_RATIO 1.05
#define MIN_LEVEL 1

/* function prototypes */

int LoadBalanceHilbertCurve(grid *GridPointers[], int NumberOfGrids, Real *InputGridWork,
                            int *NewProcessorNumber);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);
double ReturnWallTime(void);
void fpcol(float *x, int n, int m, FILE *log_fptr);
void icol(int *x, int n, int m, FILE *log_fptr);

std::int32_t _compare(const void *a, const void *b) {
  return (*(Real *)a - *(Real *)b);
}

int CommunicationLoadBalancePhotonGrids(HierarchyEntry **Grids[], int *NumberOfGrids,
                                        int FirstTimeAfterRestart) {
  if (NumberOfProcessors == 1)
    return SUCCESS;

#ifdef TRANSFER  // nee TRANSFER

  if (RadiativeTransfer == FALSE)
    return SUCCESS;

  if (RadiativeTransferLoadBalance == FALSE)
    return SUCCESS;

  double tt0, tt1;

  /* Initialize */

  Real *NonZeroComputeTime, *ComputeTime;
  int *NewProcessorNumber, *NonZeroList;
  grid **NonZeroGrids;

  int i, index, index2, lvl, proc, GridsMoved, TotalNumberOfGrids;
  int NumberOfBaryonFields, Nonzero;
  int FieldTypes[MAX_NUMBER_OF_BARYON_FIELDS];

  GridsMoved = 0;

  TotalNumberOfGrids = 0;
  for (lvl = MIN_LEVEL; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++)
    TotalNumberOfGrids += NumberOfGrids[lvl];

  /* Allocate memory */

  ComputeTime = new Real[TotalNumberOfGrids];
  NewProcessorNumber = new int[TotalNumberOfGrids];

  for (i = 0; i < TotalNumberOfGrids; i++)
    ComputeTime[i] = 0.0;

  /* Compute work for each grid. */

  NumberOfBaryonFields = Grids[0][0]->GridData->ReturnNumberOfBaryonFields();
  Grids[0][0]->GridData->ReturnFieldType(FieldTypes);
  int RaySegNum = FindField(RaySegments, FieldTypes, NumberOfBaryonFields);

  index = 0;
  Nonzero = 0;
  for (lvl = MIN_LEVEL; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++)
    for (i = 0; i < NumberOfGrids[lvl]; i++, index++) {
      proc = Grids[lvl][i]->GridData->ReturnProcessorNumber();
      Grids[lvl][i]->GridData->SetOriginalProcessorNumber(proc);
      if (MyProcessorNumber == proc) {
        //	if (FirstTimeAfterRestart)  // Possible to have no ray segment data
        //	  ComputeTime[index] = Grids[lvl][i]->GridData->
        //	    CountRadiationCells();
        //	else
        ComputeTime[index] = Grids[lvl][i]->GridData->ReturnTotalNumberOfRaySegments(RaySegNum);
      } else
        ComputeTime[index] = 0.0;

      NewProcessorNumber[index] = proc;

    }  // ENDFOR grids

  /* Get total compute time over all processors and count non-zero grids locally */

  CommunicationAllSumValues(ComputeTime, TotalNumberOfGrids);
  Nonzero = 0;
  for (i = 0; i < TotalNumberOfGrids; i++) {
    if (ComputeTime[i] > 0)
      Nonzero++;
  }

  /* Don't load balance if there are 0/1 grids with radiation */

  if (Nonzero <= 1) {
    delete[] ComputeTime;
    delete[] NewProcessorNumber;
    return SUCCESS;
  }

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    /* Find grids with non-zero amount of work and only load balance
     those grids.  Construct a contiguous grid list with work. */

    NonZeroComputeTime = new Real[Nonzero];
    NonZeroList = new int[Nonzero];
    for (i = 0, index = 0; i < TotalNumberOfGrids; i++)
      if (ComputeTime[i] > 0) {
        NonZeroComputeTime[index] = ComputeTime[i];
        NonZeroList[index++] = i;
      }  // ENDIF

    NonZeroGrids = new grid *[Nonzero];
    index = 0;
    index2 = 0;
    for (lvl = MIN_LEVEL; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++)
      for (i = 0; i < NumberOfGrids[lvl]; i++, index++)
        if (ComputeTime[index] > 0)
          NonZeroGrids[index2++] = Grids[lvl][i]->GridData;

    /* Transfer grids from heavily-loaded processors. */

    int *NonZeroProcs = new int[Nonzero];
    LoadBalanceHilbertCurve(NonZeroGrids, Nonzero, NonZeroComputeTime, NonZeroProcs);

    // Change processor number in list.
    for (i = 0; i < Nonzero; i++)
      NewProcessorNumber[NonZeroList[i]] = NonZeroProcs[i];

    delete[] NonZeroComputeTime;
    delete[] NonZeroList;
    delete[] NonZeroGrids;
    delete[] NonZeroProcs;

  }  // ENDIF ROOT_PROCESSOR

#ifdef USE_MPI
  int Root = ROOT_PROCESSOR;
  int Count = TotalNumberOfGrids;
  MPI_Bcast((void *)NewProcessorNumber, Count, enzo::mpi_type<int>(), Root, MPI_COMM_WORLD);
#endif

  /* Now we know where the grids are going, transfer them. */

  index2 = 0;
  if (Nonzero > 1)
    for (lvl = MIN_LEVEL; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++) {
      GridsMoved = 0;
      tt0 = ReturnWallTime();

      /* Post receives */

      CommunicationReceiveIndex = 0;
      std::vector<std::uint8_t> appended_forcing(static_cast<std::size_t>(NumberOfGrids[lvl]), 0);
      if (RandomForcing) {  //AK
        index = index2;
        for (i = 0; i < NumberOfGrids[lvl]; i++, index++) {
          if (Grids[lvl][i]->GridData->ReturnProcessorNumber() != NewProcessorNumber[index]) {
            Grids[lvl][i]->GridData->AppendForcingToBaryonFields();
            appended_forcing[static_cast<std::size_t>(i)] = 1;
          }
        }
      }

      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;

      index = index2;
      for (i = 0; i < NumberOfGrids[lvl]; i++, index++)
        if (Grids[lvl][i]->GridData->ReturnProcessorNumber() != NewProcessorNumber[index]) {
          Grids[lvl][i]->GridData->CommunicationMoveGrid(NewProcessorNumber[index], FALSE, FALSE,
                                                         TRUE);
          GridsMoved++;
        }

      /* Send grids */

      CommunicationDirection = COMMUNICATION_SEND;

      index = index2;
      for (i = 0; i < NumberOfGrids[lvl]; i++, index++)
        if (Grids[lvl][i]->GridData->ReturnProcessorNumber() != NewProcessorNumber[index]) {
          Grids[lvl][i]->GridData->CommunicationMoveGrid(NewProcessorNumber[index], FALSE, FALSE,
                                                         TRUE);
        }

      /* Receive grids */

      if (CommunicationReceiveHandler() == FAIL)
        ENZO_FAIL("CommunicationReceiveHandler() failed!\n");

      /* Update processor numbers */

      index = index2;
      for (i = 0; i < NumberOfGrids[lvl]; i++, index++) {
        Grids[lvl][i]->GridData->SetProcessorNumber(NewProcessorNumber[index]);
        if (appended_forcing[static_cast<std::size_t>(i)])  //AK
          Grids[lvl][i]->GridData->RemoveForcingFromBaryonFields();
      }

      /* Post-process SubgridMarker to obtain grid pointers */

      index = index2;
      for (i = 0; i < NumberOfGrids[lvl]; i++, index++)
        Grids[lvl][i]->GridData->SubgridMarkerPostParallel(Grids, NumberOfGrids);

      index2 += NumberOfGrids[lvl];
      CommunicationBarrier();

      if (MyProcessorNumber == ROOT_PROCESSOR && GridsMoved > 0) {
        tt1 = ReturnWallTime();
        enzo::print(
            "PhotonLoadBalance[{}]: Number of grids moved = {} out of {} ({:g} seconds elapsed)\n",
            lvl, GridsMoved, NumberOfGrids[lvl], tt1 - tt0);
      }
      if (GridsMoved > 0) {
        enzo::mpi::invalidate_level_neighborhood_plans();
      }

    }  // ENDFOR level

  /* Cleanup */

  delete[] ComputeTime;
  delete[] NewProcessorNumber;

  enzo_rt::InvalidateSubgridMarkerDeviceCache();

#endif /* TRANSFER */

  return SUCCESS;
}
