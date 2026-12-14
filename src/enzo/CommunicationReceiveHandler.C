/***********************************************************************
/
/  EVOLVE LEVEL ROUTINES (CALLED BY EVOLVE LEVEL)
/
/  written by: Greg Bryan
/  date:       August, 2003
/  modified1:
/
/  PURPOSE: This routine processes the receives stored in the 
/           CommunicationReceive stack.  Each receive is tagged with a 
/           type which indicates which method to call 
/           (and a record of the arguments).
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */
#include <stdlib.h>
#include <stdio.h>
#include <unordered_set>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "TopGridData.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "communication.h"

#ifdef USE_MPI
static int ListOfIndices[MAX_RECEIVE_BUFFERS];
static MPI_Status ListOfStatuses[MAX_RECEIVE_BUFFERS];

namespace {

bool IsParallelSafeReceiveType(Eint call_type) {
  return (call_type >= 1 && call_type <= 13) || call_type == 16 || call_type == 21;
}

Eint ProcessSingleReceive(Eint index, fluxes **SubgridFluxesEstimate[], Eint NumberOfSubgrids[],
                          TopGridData *MetaData) {
  const Eint Zero[] = {0, 0, 0};
  Eint GridDimension[MAX_DIMENSION];
  FLOAT EdgeOffset[MAX_DIMENSION];
  grid *grid_one = CommunicationReceiveGridOne[index];
  grid *grid_two = CommunicationReceiveGridTwo[index];
  CommunicationReceiveIndex = index;

  for (Eint dim = 0; dim < MAX_DIMENSION; dim++) {
    EdgeOffset[dim] = CommunicationReceiveArgument[dim][index];
  }

  Eint errcode = SUCCESS;
  const Eint call_type = CommunicationReceiveCallType[index];
  switch (call_type) {
    case 1:
      errcode = grid_one->InterpolateBoundaryFromParent(grid_two);
      break;

    case 2:
      errcode = grid_one->CopyZonesFromGrid(grid_two, EdgeOffset);
      break;

    case 3:
      errcode = grid_one->DepositParticlePositions(grid_two, CommunicationReceiveArgument[0][index],
                                                   CommunicationReceiveArgumentInt[0][index]);
      break;

    case 4:
      errcode = grid_one->CopyParentToGravitatingFieldBoundary(grid_two);
      break;

    case 5:
      errcode = grid_one->DepositBaryons(grid_two, CommunicationReceiveArgument[0][index]);
      break;

    case 6:
      errcode = grid_one->AddOverlappingParticleMassField(grid_two, EdgeOffset);
      break;

    case 7:
      errcode = grid_one->PreparePotentialField(grid_two);
      break;

    case 8:
      errcode = grid_one->CopyOverlappingMassField(grid_two, EdgeOffset);
      break;

    case 9:
      errcode = grid_one->CopyPotentialField(grid_two, EdgeOffset);
      break;

    case 10:
      errcode = grid_one->InterpolateAccelerations(grid_two);
      break;

    case 11: {
      fluxes LocalFluxRefined;
      InitializeFluxes(&LocalFluxRefined);
      if (grid_one->GetProjectedBoundaryFluxes(grid_two, LocalFluxRefined) == FAIL) {
        DeleteFluxes(&LocalFluxRefined);
        return FAIL;
      }
      const Eint igrid = CommunicationReceiveArgumentInt[0][index];
      const Eint isubgrid = CommunicationReceiveArgumentInt[1][index];
      const Eint subling = CommunicationReceiveArgumentInt[2][index];
      errcode = grid_two->CorrectForRefinedFluxes(
          SubgridFluxesEstimate[igrid][isubgrid], &LocalFluxRefined,
          SubgridFluxesEstimate[igrid][NumberOfSubgrids[igrid] - 1], subling, MetaData);
      DeleteFluxes(&LocalFluxRefined);
      break;
    }

    case 12:
      errcode = grid_one->ProjectSolutionToParentGrid(*grid_two);
      break;

    case 13:
      errcode = grid_one->SetParticleMassFlaggingField();
      break;

    case 14: {
      const Eint FromStart = CommunicationReceiveArgumentInt[0][index];
      const Eint FromNumber = CommunicationReceiveArgumentInt[1][index];
      const Eint ToStart = CommunicationReceiveArgumentInt[2][index];
      errcode = grid_one->CommunicationSendParticles(grid_two, MyProcessorNumber, FromStart,
                                                     FromNumber, ToStart);
      break;
    }

#ifdef TRANSFER
    case 15: {
      const Eint ToNumber = CommunicationReceiveArgumentInt[0][index];
      const Eint FromNumber = CommunicationReceiveArgumentInt[1][index];
      errcode = grid_one->CommunicationSendPhotonPackages(grid_two, MyProcessorNumber, ToNumber,
                                                          FromNumber);
      break;
    }
#endif /* TRANSFER */

    case 16:
      for (Eint dim = 0; dim < MAX_DIMENSION; dim++) {
        GridDimension[dim] = CommunicationReceiveArgumentInt[dim][index];
      }
      errcode = grid_one->CommunicationSendRegion(grid_two, MyProcessorNumber, ALL_FIELDS, NEW_ONLY,
                                                  const_cast<Eint *>(Zero), GridDimension);
      break;

    case 17:
      errcode = grid_one->InterpolateParticlesToGrid(NULL);
      break;

    case 18:
      errcode = grid_one->CommunicationSendStars(grid_two, MyProcessorNumber);
      break;

#ifdef TRANSFER
    case 19: {
      const Eint level = CommunicationReceiveArgumentInt[0][index];
      errcode = grid_one->SetSubgridMarkerFromParent(grid_two, level);
      break;
    }

    case 20:
      errcode = grid_one->CommunicationSendSubgridMarker(grid_two, MyProcessorNumber);
      break;
#endif

    case 21: {
      const Eint SendField = CommunicationReceiveArgumentInt[0][index];
      errcode = grid_one->CopyActiveZonesFromGrid(grid_two, EdgeOffset, SendField);
      break;
    }

    case 22:
      errcode = grid_one->CommunicationSendActiveParticles(grid_two, MyProcessorNumber);
      break;

    default:
      return FAIL;
  }

  return errcode;
}

}  // namespace
#endif /* USE_MPI */

double ReturnWallTime(void);

Eint CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[], Eint NumberOfSubgrids[],
                                 [[maybe_unused]] Eint FluxFlag, TopGridData *MetaData) {
#ifdef USE_MPI

  Eint NoErrorSoFar = TRUE;

  /* Set the communication mode. */

  CommunicationDirection = COMMUNICATION_RECEIVE;

  int NumberOfCompleteRequests, TotalReceives;
  Eint ReceivesCompletedToDate = 0, index, index2;
  grid *temp_grid;
  TotalReceives = CommunicationReceiveIndex;
  Eint gCSAPs_count, gCSAPs_done;

  std::vector<Eint> ready_parallel;
  std::vector<Eint> wave;
  std::vector<Eint> next_ready;
  std::unordered_set<const void *> locked_targets;

  while (ReceivesCompletedToDate < TotalReceives) {
    /* Call the MPI wait handler. */

    Real time1 = ReturnWallTime();

    MPI_Waitsome(TotalReceives, CommunicationReceiveMPI_Request, &NumberOfCompleteRequests,
                 ListOfIndices, ListOfStatuses);

    CommunicationTime += ReturnWallTime() - time1;

    /* Should loop over newly received completions and check error msgs now. */
    for (index = 0; index < NumberOfCompleteRequests; index++) {
      if (ListOfStatuses[index].MPI_ERROR != 0) {
        if (NoErrorSoFar) {
          enzo::print(stderr, "MPI Error on processor {}. Error number {} on request {}\n",
                      MyProcessorNumber, ListOfStatuses[index].MPI_ERROR, index);
          NoErrorSoFar = FALSE;
        }
        enzo::print(stdout, "P({}) index {} -- mpi error {}\n", MyProcessorNumber, index,
                    ListOfStatuses[index].MPI_ERROR);
        enzo::print(stdout, "{}: Type = {}, Grid1 = {:p}, Request = {:p}, DependsOn = {}\n", index,
                    CommunicationReceiveCallType[index],
                    static_cast<const void *>(CommunicationReceiveGridOne[index]),
                    static_cast<const void *>((void *)CommunicationReceiveMPI_Request[index]),
                    CommunicationReceiveDependsOn[index]);
      }
    }

    /* Count g:CSAP receives and check whether all have arrived. */
    gCSAPs_count = 0;
    gCSAPs_done = 0;
    for (index = 0; index < TotalReceives; index++) {
      if (CommunicationReceiveCallType[index] == 22) {
        gCSAPs_count++;
        if (CommunicationReceiveGridOne[index] != NULL &&
            CommunicationReceiveMPI_Request[index] == MPI_REQUEST_NULL) {
          gCSAPs_done++;
        }
      }
    }

    /* Collect ready receives and process parallel-safe receives in deterministic
       conflict-free OpenMP waves (preserving original serial relative order for
       any two receives that share grid_one, grid_two, or flux parent igrid). */
    bool made_progress = true;
    while (made_progress) {
      made_progress = false;
      ready_parallel.clear();

      for (index = 0; index < TotalReceives; index++) {
        if ((CommunicationReceiveCallType[index] == 22) && (gCSAPs_count != gCSAPs_done)) {
          continue;
        }
        if (CommunicationReceiveGridOne[index] == NULL ||
            CommunicationReceiveMPI_Request[index] != MPI_REQUEST_NULL) {
          continue;
        }
        if (CommunicationReceiveDependsOn[index] != COMMUNICATION_NO_DEPENDENCE &&
            CommunicationReceiveGridOne[CommunicationReceiveDependsOn[index]] != NULL) {
          continue;
        }

        const Eint call_type = CommunicationReceiveCallType[index];
        if (!IsParallelSafeReceiveType(call_type) || enzo_omp::max_threads() <= 1 ||
            enzo::target::gpu_active()) {
          /* Flush any queued parallel receives before executing a serial receive. */
          if (!ready_parallel.empty()) {
            break;
          }
          if (call_type < 1 || call_type > 22) {
            ENZO_VFAIL("Unrecognized call type {}\n", call_type)
          }
          if (ProcessSingleReceive(index, SubgridFluxesEstimate, NumberOfSubgrids, MetaData) ==
              FAIL) {
            ENZO_VFAIL("Error in CommunicationReceiveHandler, method {}\n", call_type)
          }
          if (call_type == 22) {
            temp_grid = CommunicationReceiveGridOne[index];
            for (index2 = 0; index2 < TotalReceives; index2++) {
              if (CommunicationReceiveCallType[index2] == 22 &&
                  CommunicationReceiveGridOne[index2] == temp_grid) {
                CommunicationReceiveGridOne[index2] = NULL;
                ReceivesCompletedToDate++;
              }
            }
          } else {
            CommunicationReceiveGridOne[index] = NULL;
            ReceivesCompletedToDate++;
          }
          made_progress = true;
        } else {
          ready_parallel.push_back(index);
        }
      }

      /* Drain ready_parallel in conflict-free waves. */
      while (!ready_parallel.empty()) {
        wave.clear();
        next_ready.clear();
        locked_targets.clear();

        for (Eint ridx : ready_parallel) {
          const Eint rtype = CommunicationReceiveCallType[ridx];
          const void *g1 = static_cast<const void *>(CommunicationReceiveGridOne[ridx]);
          /* For receives that unpack directly from their own receive buffer without
             mutating grid_two (cases 1 [!UseMHDCT], 2 [!UseMHDCT && non-shearing], 4, and 7),
             grid_two is read-only metadata and does not conflict across concurrent targets. */
          const bool g2_readonly = (rtype == 1 && !UseMHDCT) ||
                                   (rtype == 2 && !UseMHDCT && ShearingBoundaryDirection == -1) ||
                                   rtype == 4 || rtype == 7;
          const void *g2 =
              g2_readonly ? NULL : static_cast<const void *>(CommunicationReceiveGridTwo[ridx]);
          const void *flux_key =
              (CommunicationReceiveCallType[ridx] == 11 && SubgridFluxesEstimate != NULL)
                  ? static_cast<const void *>(
                        &SubgridFluxesEstimate[CommunicationReceiveArgumentInt[0][ridx]])
                  : NULL;
          const bool conflict =
              (locked_targets.find(g1) != locked_targets.end()) ||
              (g2 != NULL && locked_targets.find(g2) != locked_targets.end()) ||
              (flux_key != NULL && locked_targets.find(flux_key) != locked_targets.end());
          /* Lock any grid touched by an earlier ready receive even if that earlier
             receive was deferred to next_ready, strictly preserving serial write order! */
          locked_targets.insert(g1);
          if (g2 != NULL) {
            locked_targets.insert(g2);
          }
          if (flux_key != NULL) {
            locked_targets.insert(flux_key);
          }
          if (!conflict) {
            wave.push_back(ridx);
          } else {
            next_ready.push_back(ridx);
          }
        }

        const Eint nwave = static_cast<Eint>(wave.size());
        if (nwave == 1) {
          const Eint ridx = wave[0];
          if (ProcessSingleReceive(ridx, SubgridFluxesEstimate, NumberOfSubgrids, MetaData) ==
              FAIL) {
            ENZO_VFAIL("Error in CommunicationReceiveHandler, method {}\n",
                       CommunicationReceiveCallType[ridx])
          }
          CommunicationReceiveGridOne[ridx] = NULL;
          ReceivesCompletedToDate++;
        } else if (nwave > 1) {
          Eint failed_idx = -1;
          enzo_omp::ScopedNestedGuard recv_guard(nwave, 1);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
          for (Eint wi = 0; wi < nwave; wi++) {
            const Eint ridx = wave[wi];
            if (ProcessSingleReceive(ridx, SubgridFluxesEstimate, NumberOfSubgrids, MetaData) ==
                FAIL) {
#ifdef _OPENMP
#pragma omp critical
#endif
              {
                if (failed_idx < 0 || ridx < failed_idx) {
                  failed_idx = ridx;
                }
              }
            }
          }
          if (failed_idx >= 0) {
            ENZO_VFAIL("Error in CommunicationReceiveHandler, method {}\n",
                       CommunicationReceiveCallType[failed_idx])
          }
          for (Eint wi = 0; wi < nwave; wi++) {
            CommunicationReceiveGridOne[wave[wi]] = NULL;
          }
          ReceivesCompletedToDate += nwave;
        }

        ready_parallel.swap(next_ready);
        made_progress = true;
      }
    }
  }  // end: while loop waiting for all receives to be processed

  CommunicationReceiveIndex = 0;

  /* Reset the communication mode. */

  CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

#endif /* USE_MPI */

  return SUCCESS;
}
