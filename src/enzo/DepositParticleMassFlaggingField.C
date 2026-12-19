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

/* Because we're basically doing a non-blocking MPI_Reduce(MPI_SUM),
   we need to allocate buffers for each on all processors.  Split up
   the work by summing over batches of processors, determined by the
   total number of cells on the level. */

#define CELLS_PER_LOOP 3e8
#define GRIDS_PER_LOOP 100000

void my_exit(Eint status);
double ReturnWallTime(void);
Eint GenerateGridArray(LevelHierarchyEntry *LevelArray[], Eint level, HierarchyEntry **Grids[]);
Eint CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                 Eint NumberOfSubgrids[] = NULL, Eint FluxFlag = FALSE,
                                 TopGridData *MetaData = NULL);
Eint CommunicationBufferPurge(void);
std::int32_t compare_proc1(const void *a, const void *b);
std::int32_t compare_grid1(const void *a, const void *b);

#ifdef USE_MPI
static Eint FirstTimeCalled = TRUE;
static MPI_Datatype MPI_TwoInt;
#endif

Eint DepositParticleMassFlaggingField(LevelHierarchyEntry *LevelArray[], Eint level,
                                      bool AllLocal) {
  /* Check if there are any grids on this level, and if we're already
     at the maximum refinement level. */

  if (LevelArray[level] == NULL)
    return SUCCESS;

  if (level >= MaximumRefinementLevel)
    return SUCCESS;

  /* Check if there's we're refining by particle mass or must-refine
     particles. */

  Eint method, ParticleMassMethod = INT_UNDEFINED, MustRefineMethod = INT_UNDEFINED;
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

  LevelHierarchyEntry *Temp;

  if (NumberOfProcessors == 1 || AllLocal) {
    if (enzo::level::LevelPipeline::DepositParticleMassFlaggingFieldLevelDevice(
            LevelArray, level, ParticleMassMethod, MustRefineMethod)) {
      return SUCCESS;
    }
    CommunicationDirection = COMMUNICATION_SEND;
    std::vector<grid *> local_grids;
    for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel) {
      if (MyProcessorNumber == Temp->GridData->ReturnProcessorNumber())
        local_grids.push_back(Temp->GridData);
    }
    const Eint nloc = static_cast<Eint>(local_grids.size());
    const Eint max_t = static_cast<Eint>(enzo_omp::max_threads());
    Eint total_p = 0;
    for (Eint gi = 0; gi < nloc; gi++)
      total_p += local_grids[gi]->ReturnNumberOfParticles();
    std::vector<grid *> heavy_grids;
    std::vector<grid *> light_grids;
    heavy_grids.reserve(nloc);
    light_grids.reserve(nloc);
    for (Eint gi = 0; gi < nloc; gi++) {
      const Eint np = local_grids[gi]->ReturnNumberOfParticles();
      if (max_t > 1 && (nloc == 1 || (np >= 4096 && np * 2 >= total_p))) {
        heavy_grids.push_back(local_grids[gi]);
      } else {
        light_grids.push_back(local_grids[gi]);
      }
    }
    Eint failed = FALSE;
    if (!heavy_grids.empty()) {
      enzo_omp::ScopedNestedGuard heavy_guard(1, max_t);
      for (grid *g : heavy_grids) {
        Eint Zero = 0;
        if (g->SetParticleMassFlaggingField(Zero, Zero, level, ParticleMassMethod,
                                            MustRefineMethod) == FAIL) {
          failed = TRUE;
        }
      }
    }
    if (!light_grids.empty() && !failed) {
      const Eint nlight = static_cast<Eint>(light_grids.size());
      const Eint light_outer = (nlight < max_t) ? nlight : max_t;
      enzo_omp::ScopedNestedGuard light_guard(light_outer, 1);
      enzo_omp::ParallelExceptionGuard light_exc;
#ifdef _OPENMP
#pragma omp parallel for if (light_outer > 1) schedule(dynamic, 1)
#endif
      for (Eint gi = 0; gi < nlight; gi++) {
        Eint Zero = 0;
        if (light_exc.run([&]() {
              return light_grids[gi]->SetParticleMassFlaggingField(
                  Zero, Zero, level, ParticleMassMethod, MustRefineMethod);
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

    int Count;
    int stat;
    MPI_Datatype DataTypeInt = enzo::mpi_type<Eint>();
    MPI_Datatype DataTypeByte = MPI_BYTE;
    Eint sizeof_twoint = sizeof(two_int);

    Eint *NumberOfSends = new Eint[NumberOfProcessors];
    Eint *RecvListCount = new Eint[NumberOfProcessors];
    int *MPI_SendListCount = new int[NumberOfProcessors];
    int *MPI_SendListDisplacements = new int[NumberOfProcessors];
    int *MPI_RecvListCount = new int[NumberOfProcessors];
    int *MPI_RecvListDisplacements = new int[NumberOfProcessors];

    /* Create a new MPI type corresponding to the structure, two_int */

    if (FirstTimeCalled) {
      Count = sizeof_twoint;
      stat = MPI_Type_contiguous(Count, DataTypeByte, &MPI_TwoInt);
      stat |= MPI_Type_commit(&MPI_TwoInt);
      if (stat != MPI_SUCCESS)
        ENZO_FAIL("");
      FirstTimeCalled = FALSE;
    }

    HierarchyEntry **Grids;
    Eint i, count, proc, grid1, StartGrid, EndGrid, NumberOfGrids;
    Eint TotalNumberOfRecv, TotalNumberOfSends;
    two_int *SendList = NULL;
    two_int *SharedList = NULL;

    /* Make a grid array */

    NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);

    /* Determine which processors will be sending flagging fields to
       this processor. */

    TotalNumberOfSends = 0;
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
      if (Grids[grid1]->GridData->ReturnNumberOfParticles() > 0 &&
          Grids[grid1]->GridData->ReturnProcessorNumber() != MyProcessorNumber)
        TotalNumberOfSends++;

    for (proc = 0; proc < NumberOfProcessors; proc++)
      NumberOfSends[proc] = 0;

    count = 0;
    SendList = new two_int[TotalNumberOfSends];
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      proc = Grids[grid1]->GridData->ReturnProcessorNumber();
      if (Grids[grid1]->GridData->ReturnNumberOfParticles() > 0 && MyProcessorNumber != proc) {
        SendList[count].grid = grid1;
        SendList[count].proc = proc;
        NumberOfSends[proc]++;
        count++;
      }
    }

    // Fill out displacement lists for MPI_Alltoallv
    for (proc = 0; proc < NumberOfProcessors; proc++) {
      RecvListCount[proc] = 0;
      MPI_RecvListCount[proc] = 0;
      MPI_RecvListDisplacements[proc] = 0;
    }

    TotalNumberOfSends = 0;
    for (proc = 0; proc < NumberOfProcessors; proc++) {
      MPI_SendListDisplacements[proc] = TotalNumberOfSends;
      TotalNumberOfSends += NumberOfSends[proc];
      MPI_SendListCount[proc] = NumberOfSends[proc];
    }

    //    for (i = 0; i < TotalNumberOfSends; i++)
    //      printf("P%" ISYM" -- BB -- SendList[%" ISYM"]: %" ISYM" %" ISYM"\n",
    //	     MyProcessorNumber, i, SendList[i].grid, SendList[i].proc);

    // Sort by grid (destination) processor, then replace the
    // processor number with this processor number because the grid
    // processor needs it to post the receives.

#ifdef TIMING
    double t0, t1;
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("--> DPMFF: Before Alltoall, TotalNumberOfSends = {}\n", TotalNumberOfSends);
    t0 = ReturnWallTime();
#endif

    //qsort(SendList, TotalNumberOfSends, sizeof_twoint, compare_proc1);
    std::sort(SendList, SendList + TotalNumberOfSends, cmp_proc1());

#ifdef TIMING
    t1 = ReturnWallTime();
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("--> DPMFF: Sorted list by processor in {:g} seconds.\n", t1 - t0);
    t0 = ReturnWallTime();
#endif

    stat =
        MPI_Alltoall(NumberOfSends, 1, DataTypeInt, RecvListCount, 1, DataTypeInt, MPI_COMM_WORLD);
    if (stat != MPI_SUCCESS)
      ENZO_FAIL("");

    TotalNumberOfRecv = 0;
    for (proc = 0; proc < NumberOfProcessors; proc++) {
      MPI_RecvListDisplacements[proc] = TotalNumberOfRecv;
      TotalNumberOfRecv += RecvListCount[proc];
      MPI_RecvListCount[proc] = RecvListCount[proc];
    }

#ifdef TIMING
    t1 = ReturnWallTime();
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("--> DPMFF: After Alltoall, TotalNumberOfRecv = {} :: {:g} seconds\n",
                  TotalNumberOfRecv, t1 - t0);
#endif

    SharedList = new two_int[TotalNumberOfRecv];

    /* Perform sharing operation */

    // Since the destination processor really needs the sending
    // processor, replace all of the processor numbers with
    // MyProcessorNumber before sending.

    for (i = 0; i < TotalNumberOfSends; i++)
      SendList[i].proc = MyProcessorNumber;

    //    for (i = 0; i < TotalNumberOfSends; i++)
    //      printf("P%" ISYM" -- SendList[%" ISYM"]: %" ISYM" %" ISYM"\n",
    //	     MyProcessorNumber, i, SendList[i].grid, SendList[i].proc);

#ifdef TIMING
    t0 = ReturnWallTime();
#endif
    stat = MPI_Alltoallv(SendList, MPI_SendListCount, MPI_SendListDisplacements, MPI_TwoInt,
                         SharedList, MPI_RecvListCount, MPI_RecvListDisplacements, MPI_TwoInt,
                         MPI_COMM_WORLD);
    if (stat != MPI_SUCCESS)
      ENZO_FAIL("");

#ifdef TIMING
    t1 = ReturnWallTime();
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("--> DPMFF: After Alltoallv :: {:g} seconds\n", t1 - t0);
#endif

    //    for (i = 0; i < TotalNumberOfRecv; i++)
    //      printf("P%" ISYM" -- SharedList[%" ISYM"]: %" ISYM" %" ISYM"\n",
    //	     MyProcessorNumber, i, SharedList[i].grid, SharedList[i].proc);

    delete[] NumberOfSends;
    delete[] MPI_SendListCount;
    delete[] MPI_SendListDisplacements;

    delete[] RecvListCount;
    delete[] MPI_RecvListCount;
    delete[] MPI_RecvListDisplacements;

    // For easier searching for the sending processors for each grid,
    // sort by grid number
    //qsort(SharedList, TotalNumberOfRecv, sizeof_twoint, compare_grid1);
    std::sort(SharedList, SharedList + TotalNumberOfRecv, cmp_grid1());

    /* Determine how many processors will participate in each
       communication loop to reduce memory usage (see note at the top
       of this file) */

    Eint dim, size, ProcessorsPerLoop, TotalNumberOfCells;
    Eint Rank, ThisDims[MAX_DIMENSION];
    FLOAT Left[MAX_DIMENSION], Right[MAX_DIMENSION];

    TotalNumberOfCells = 0;
    for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel) {
      Temp->GridData->ReturnGridInfo(&Rank, ThisDims, Left, Right);
      size = 1;
      for (dim = 0; dim < Rank; dim++)
        size *= ThisDims[dim];
      TotalNumberOfCells += size;
    }  // ENDFOR grids

    const Eint cells_per_proc = enzo::max<Eint>(TotalNumberOfCells / NumberOfProcessors, 1);
    ProcessorsPerLoop = Eint(CELLS_PER_LOOP / cells_per_proc);
    ProcessorsPerLoop = enzo::min(enzo::max(ProcessorsPerLoop, 1), NumberOfProcessors);
    //    ProcessorsPerLoop = NumberOfProcessors;

    Eint *SendProcs;
    Eint StartProc, EndProc, nSends;

    for (StartProc = 0; StartProc < NumberOfProcessors; StartProc += ProcessorsPerLoop) {
      count = 0;
      EndProc = enzo::min(StartProc + ProcessorsPerLoop, NumberOfProcessors);

      for (StartGrid = 0; StartGrid < NumberOfGrids; StartGrid += GRIDS_PER_LOOP) {
#ifdef TIMING
        tt0 = ReturnWallTime();
#endif
        EndGrid = enzo::min(StartGrid + GRIDS_PER_LOOP, NumberOfGrids);

        /* Post receives */

        CommunicationReceiveIndex = 0;
        CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
        CommunicationDirection = COMMUNICATION_POST_RECEIVE;

        if (TotalNumberOfRecv > 0) {
          for (grid1 = StartGrid; grid1 < EndGrid && count < TotalNumberOfRecv; grid1++) {
            // Create a list of processors from which we're expecting messages.
            nSends = 0;
            while (SharedList[count].grid <= grid1) {
              count++;
              nSends++;
              if (count == TotalNumberOfRecv)
                break;
            }

            if (nSends > 0) {
              SendProcs = new Eint[nSends];
              for (i = 0; i < nSends; i++)
                SendProcs[i] = SharedList[count - i - 1].proc;
              if (Grids[grid1]->GridData->SetParticleMassFlaggingField(
                      StartProc, EndProc, level, ParticleMassMethod, MustRefineMethod, SendProcs,
                      nSends) == FAIL) {
                ENZO_FAIL(
                    "Error in grid->SetParticleMassFlaggingField"
                    "(receive).\n");
              }
              delete[] SendProcs;
            }  // ENDIF nSends > 0
          }  // ENDFOR grids
        }  // ENDIF TotalNumberOfRecv > 0

        /* Calculate and send field: issue remote MPI sends on master thread,
           then process local grids concurrently with OpenMP. */

        CommunicationDirection = COMMUNICATION_SEND;
        std::vector<Eint> local_pmf_grids;
        local_pmf_grids.reserve(EndGrid - StartGrid);
        for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
          if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
            local_pmf_grids.push_back(grid1);
          } else {
            if (Grids[grid1]->GridData->SetParticleMassFlaggingField(
                    StartProc, EndProc, level, ParticleMassMethod, MustRefineMethod) == FAIL) {
              ENZO_FAIL("Error in grid->SetParticleMassFlaggingField(send).\n");
            }
          }
        }
        const Eint nloc_pmf = static_cast<Eint>(local_pmf_grids.size());
        Eint pmf_failed = FALSE;
        enzo_omp::ParallelExceptionGuard pmf_exc;
#ifdef _OPENMP
#pragma omp parallel for if (nloc_pmf > 1) schedule(dynamic, 1)
#endif
        for (Eint idx = 0; idx < nloc_pmf; idx++) {
          if (pmf_exc.run([&]() {
                return Grids[local_pmf_grids[idx]]->GridData->SetParticleMassFlaggingField(
                    StartProc, EndProc, level, ParticleMassMethod, MustRefineMethod);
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
          enzo::print(
              "DPMFlag: Finished comm. loop from procs {} to {}, grids {} to {} in {:g} seconds.\n",
              StartProc, EndProc - 1, StartGrid, EndGrid - 1, tt1 - tt0);
#endif

        CommunicationBufferPurge();

      }  // ENDFOR grid batches

    }  // ENDFOR processor batches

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
