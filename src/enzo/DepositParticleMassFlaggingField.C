/***********************************************************************
/
/  COMMUNICATION ROUTINE: SUM PARTICLE MASS FLAGGING FIELD
/
/  written by: John Wise
/  date:       May, 2009
/  modified:   
/
/  PURPOSE:
/
************************************************************************/
#define NO_TIMING

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <algorithm>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoLevelPipeline.h"
#include "EnzoOpenMP.h"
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
#include "SortCompareFunctions.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiSparseNBX.h"
#include "particles/RankParticleKernels.h"

void my_exit(int status);
double ReturnWallTime(void);
int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);
int CommunicationBufferPurge(void);
std::int32_t compare_proc1(const void *a, const void *b);
std::int32_t compare_grid1(const void *a, const void *b);

int DepositParticleMassFlaggingField(LevelHierarchyEntry *LevelArray[], int level, bool AllLocal) {
  /* Check if there are any grids on this level, and if we're already
     at the maximum refinement level. */

  if (LevelArray[level] == NULL)
    return SUCCESS;

  if (level >= MaximumRefinementLevel)
    return SUCCESS;

  /* Check if there's we're refining by particle mass or must-refine
     particles. */

  int method, ParticleMassMethod = INT_UNDEFINED, MustRefineMethod = INT_UNDEFINED;
  bool ParticleFlaggingOn = false;

  for (method = 0; method < MAX_FLAGGING_METHODS; method++) {
    ParticleFlaggingOn |= (CellFlaggingMethod[method] == 4 || CellFlaggingMethod[method] == 8);
    if (CellFlaggingMethod[method] == 4)
      ParticleMassMethod = method;
    if (CellFlaggingMethod[method] == 8)
      MustRefineMethod = method;
  }

  if (!ParticleFlaggingOn) {
    //fprintf(stdout, "DepositParticleMassFlaggingField not needed!\n");
    return SUCCESS;
  }

  if (enzo::particles::DepositRankParticleFlaggingLevel(LevelArray, level, ParticleMassMethod,
                                                        MustRefineMethod,
                                                        AllLocal || NumberOfProcessors == 1)) {
    return SUCCESS;
  }

  LevelHierarchyEntry *Temp;

  if (NumberOfProcessors == 1 || AllLocal) {
    CommunicationDirection = COMMUNICATION_SEND;
    std::vector<grid *> local_grids;
    for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel) {
      if (MyProcessorNumber == Temp->GridData->ReturnProcessorNumber())
        local_grids.push_back(Temp->GridData);
    }
    const int nloc = static_cast<int>(local_grids.size());
    const int max_t = static_cast<int>(enzo_omp::max_threads());
    int total_p = 0;
    for (int gi = 0; gi < nloc; gi++)
      total_p += local_grids[gi]->ReturnNumberOfParticles();
    std::vector<grid *> heavy_grids;
    std::vector<grid *> light_grids;
    heavy_grids.reserve(nloc);
    light_grids.reserve(nloc);
    for (int gi = 0; gi < nloc; gi++) {
      const int np = local_grids[gi]->ReturnNumberOfParticles();
      if (max_t > 1 && (nloc == 1 || (np >= 4096 && np * 2 >= total_p))) {
        heavy_grids.push_back(local_grids[gi]);
      } else {
        light_grids.push_back(local_grids[gi]);
      }
    }
    int failed = FALSE;
    if (!heavy_grids.empty()) {
      enzo_omp::ScopedNestedGuard heavy_guard(1, max_t);
      for (grid *g : heavy_grids) {
        if (g->SetParticleMassFlaggingField(level, ParticleMassMethod, MustRefineMethod) == FAIL) {
          failed = TRUE;
        }
      }
    }
    if (!light_grids.empty() && !failed) {
      const int nlight = static_cast<int>(light_grids.size());
      const int light_outer = (nlight < max_t) ? nlight : max_t;
      enzo_omp::ScopedNestedGuard light_guard(light_outer, 1);
      enzo_omp::ParallelExceptionGuard light_exc;
#ifdef _OPENMP
#pragma omp parallel for if (light_outer > 1) schedule(dynamic, 1)
#endif
      for (int gi = 0; gi < nlight; gi++) {
        if (light_exc.run([&]() {
              return light_grids[gi]->SetParticleMassFlaggingField(level, ParticleMassMethod,
                                                                   MustRefineMethod);
            }) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
          failed = TRUE;
        }
      }
      if (light_exc.check_or_rethrow() == FAIL) {
        failed = TRUE;
      }
    }
    if (failed) {
      ENZO_FAIL("Error in grid->SetParticleMassFlaggingField(send).\n");
    }

    CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

  }  // ENDIF serial

  else {
#ifdef USE_MPI

    HierarchyEntry **Grids;
    int i, proc, grid1, NumberOfGrids;
    int TotalNumberOfRecv;
#ifdef TIMING
    int TotalNumberOfSends = 0;
#endif
    two_int *SendList = NULL;
    two_int *SharedList = NULL;

    /* Make a grid array */

    NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);

    /* Determine which processors will be sending flagging fields to
       this processor, bucketed per destination rank for MPI-3 NBX. */

    std::map<int, std::vector<two_int>> peer_sends;
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      proc = Grids[grid1]->GridData->ReturnProcessorNumber();
      if (Grids[grid1]->GridData->ReturnNumberOfParticles() > 0 && proc != MyProcessorNumber) {
        // Destination processor needs the sending processor number.
        peer_sends[proc].push_back({grid1, MyProcessorNumber});
#ifdef TIMING
        TotalNumberOfSends++;
#endif
      }
    }

#ifdef TIMING
    double t0 = ReturnWallTime();
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("--> DPMFF: Before NBX, TotalNumberOfSends = {}\n", TotalNumberOfSends);
#endif

    std::vector<two_int> recv_vec;
    enzo::mpi::SparseExchangeNBXCollect<two_int>(peer_sends, enzo::mpi::Tag::kDepositPmFlagNbx,
                                                 MPI_COMM_WORLD, recv_vec);

    TotalNumberOfRecv = static_cast<int>(recv_vec.size());
    SharedList = new two_int[TotalNumberOfRecv];
    if (TotalNumberOfRecv > 0) {
      std::copy(recv_vec.begin(), recv_vec.end(), SharedList);
    }

#ifdef TIMING
    double t1 = ReturnWallTime();
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("--> DPMFF: After NBX, TotalNumberOfRecv = {} :: {:g} seconds\n",
                  TotalNumberOfRecv, t1 - t0);
#endif

    std::sort(SharedList, SharedList + TotalNumberOfRecv, cmp_grid1());

    int *SendProcs;
    int nSends;
    int count = 0;

#ifdef TIMING
    tt0 = ReturnWallTime();
#endif

    /* Post receives across all grids in one pass */

    CommunicationReceiveIndex = 0;
    CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
    CommunicationDirection = COMMUNICATION_POST_RECEIVE;

    if (TotalNumberOfRecv > 0) {
      for (grid1 = 0; grid1 < NumberOfGrids && count < TotalNumberOfRecv; grid1++) {
        nSends = 0;
        while (SharedList[count].grid <= grid1) {
          count++;
          nSends++;
          if (count == TotalNumberOfRecv)
            break;
        }

        if (nSends > 0) {
          SendProcs = new int[nSends];
          for (i = 0; i < nSends; i++)
            SendProcs[i] = SharedList[count - i - 1].proc;
          if (Grids[grid1]->GridData->SetParticleMassFlaggingField(
                  level, ParticleMassMethod, MustRefineMethod, SendProcs, nSends) == FAIL) {
            ENZO_FAIL("Error in grid->SetParticleMassFlaggingField(receive).\n");
          }
          delete[] SendProcs;
        }  // ENDIF nSends > 0
      }  // ENDFOR grids
    }  // ENDIF TotalNumberOfRecv > 0

    /* Calculate and send field: issue remote MPI sends on master thread,
       then process local grids concurrently with OpenMP. */

    CommunicationDirection = COMMUNICATION_SEND;
    std::vector<int> local_pmf_grids;
    local_pmf_grids.reserve(NumberOfGrids);
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        local_pmf_grids.push_back(grid1);
      } else {
        if (Grids[grid1]->GridData->SetParticleMassFlaggingField(level, ParticleMassMethod,
                                                                 MustRefineMethod) == FAIL) {
          ENZO_FAIL("Error in grid->SetParticleMassFlaggingField(send).\n");
        }
      }
    }
    const int nloc_pmf = static_cast<int>(local_pmf_grids.size());
    int pmf_failed = FALSE;
    enzo_omp::ParallelExceptionGuard pmf_exc;
#ifdef _OPENMP
#pragma omp parallel for if (nloc_pmf > 1) schedule(dynamic, 1)
#endif
    for (int idx = 0; idx < nloc_pmf; idx++) {
      if (pmf_exc.run([&]() {
            return Grids[local_pmf_grids[idx]]->GridData->SetParticleMassFlaggingField(
                level, ParticleMassMethod, MustRefineMethod);
          }) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
        pmf_failed = TRUE;
      }
    }
    if (pmf_exc.check_or_rethrow() == FAIL || pmf_failed) {
      ENZO_FAIL("Error in grid->SetParticleMassFlaggingField(local send).\n");
    }

    /* Wait for the receives and sum field */

    if (CommunicationReceiveHandler() == FAIL)
      ENZO_FAIL("CommunicationReceiveHandler() failed!\n");

#ifdef TIMING
    tt1 = ReturnWallTime();
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("DPMFlag: Finished comm. pass over {} grids in {:g} seconds.\n", NumberOfGrids,
                  tt1 - tt0);
#endif

    CommunicationBufferPurge();

    // Set communication direction back to its default
    CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

    delete[] SendList;
    delete[] SharedList;
    delete[] Grids;

#endif /* USE_MPI */

  }  // ENDELSE serial

  return SUCCESS;
}

/***********************************************************************/

std::int32_t compare_grid1(const void *a, const void *b) {
  struct two_int *ia = (struct two_int *)a;
  struct two_int *ib = (struct two_int *)b;
  if (ia->grid - ib->grid < 0)
    return -1;
  else if (ia->grid - ib->grid > 0)
    return 1;
  return 0;
}
/***********************************************************************/

std::int32_t compare_proc1(const void *a, const void *b) {
  struct two_int *ia = (struct two_int *)a;
  struct two_int *ib = (struct two_int *)b;
  if (ia->proc - ib->proc < 0)
    return -1;
  else if (ia->proc - ib->proc > 0)

    return 1;
  return 0;
}
