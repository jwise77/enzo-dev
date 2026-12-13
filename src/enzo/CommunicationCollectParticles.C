/***********************************************************************
/
/  COMMUNICATION ROUTINE: COLLECT PARTICLES AFTER REBUILDING HIERARCHY
/
/  written by: John Wise
/  date:       May, 2009
/  modified:   July, 2009 by John Wise to collect stars as well
/  modified2:  December, 2011 by John Wise -- modified for active 
/              particles
/  PURPOSE:
/
/  NOTE: communication modeled after the optimized version of 
/        CommunicationTransferParticles.
/  NOTE1: If MoveStars is false, the temp. memory is still allocated
/         and deallocated but nothing is moved.  This is a bit
/         inefficient but reduced the number of if-statements.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#ifdef _OPENMP
#include <omp.h>
#endif

#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <algorithm>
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
#include "ActiveParticle.h"
#include "CommunicationUtilities.h"
#include "SortCompareFunctions.h"
void my_exit(Eint status);

#define NO_DEBUG_AP

// function prototypes

std::int32_t compare_grid(const void *a, const void *b);
std::int32_t compare_star_grid(const void *a, const void *b);
Eint CommunicationSyncNumberOfParticles(HierarchyEntry *GridHierarchyPointer[], Eint NumberOfGrids);
Eint CommunicationShareParticles(Eint *NumberToMove, particle_data *&SendList,
                                 Eint &NumberOfReceives, particle_data *&SharedList);
Eint CommunicationShareStars(Eint *NumberToMove, star_data *&SendList, Eint &NumberOfReceives,
                             star_data *&SharedList);
Eint CommunicationShareActiveParticles(Eint *NumberToMove,
                                       ActiveParticleList<ActiveParticleType> &SendList,
                                       Eint &NumberOfReceives,
                                       ActiveParticleList<ActiveParticleType> &SharedList);

#define NO_DEBUG_CCP
#define GRIDS_PER_LOOP 100000
#define PARTICLES_PER_LOOP 100000000

Eint CommunicationCollectParticles(LevelHierarchyEntry *LevelArray[], Eint level,
                                   bool ParticlesAreLocal, bool SyncNumberOfParticles,
                                   bool MoveStars, Eint CollectMode) {
  /* Create pointer arrays and count grids */

  Eint NumberOfGrids = 0, NumberOfSubgrids = 0;
  std::vector<HierarchyEntry *> SubgridHierarchyPointer_vec;
  std::vector<HierarchyEntry *> GridHierarchyPointer_vec;
  GridHierarchyPointer_vec.reserve(64);
  SubgridHierarchyPointer_vec.reserve(64);
  HierarchyEntry *Subgrid;
  LevelHierarchyEntry *Temp;

  Temp = LevelArray[level];
  while (Temp != NULL) {
    if (level == 0)
      Temp->GridHierarchyEntry->GridData->SetGridID(NumberOfGrids);
    GridHierarchyPointer_vec.push_back(Temp->GridHierarchyEntry);
    NumberOfGrids++;
    Temp = Temp->NextGridThisLevel;
  }

  if (level < MAX_DEPTH_OF_HIERARCHY - 1) {
    Temp = LevelArray[level + 1];
    while (Temp != NULL) {
      Temp->GridData->SetGridID(NumberOfSubgrids);
      SubgridHierarchyPointer_vec.push_back(Temp->GridHierarchyEntry);
      NumberOfSubgrids++;
      Temp = Temp->NextGridThisLevel;
    }
  }
  HierarchyEntry **SubgridHierarchyPointer = SubgridHierarchyPointer_vec.data();
  HierarchyEntry **GridHierarchyPointer = GridHierarchyPointer_vec.data();

  /* 
     TWO MODES: 
     1) Move particles to subgrids by either keeping them local or sending 
        them to the home processor.
     2) Move the rest from their "local" processor (i.e. the processor 
        of the previous grid it existed on) to their "home" processor 
	(grid->ProcessorNumber).
  */

  particle_data *SendList = NULL;
  particle_data *SharedList = NULL;
  star_data *StarSendList = NULL;
  star_data *StarSharedList = NULL;
  ActiveParticleList<ActiveParticleType> APSendList;
  ActiveParticleList<ActiveParticleType> APSharedList;

  Eint NumberOfReceives, APNumberOfReceives, StarNumberOfReceives, TotalNumber, TotalStars;
  Eint *NumberToMove = new Eint[NumberOfProcessors];
  Eint *StarsToMove = new Eint[NumberOfProcessors];
  Eint *APNumberToMove = new Eint[NumberOfProcessors];

  Eint i, j, jstart, jend, ThisID;
  Eint Zero = 0;

  /*********************************************************************/
  // First move all particles that exist in new subgrids

  if (CollectMode == SUBGRIDS_LOCAL || CollectMode == SUBGRIDS_GLOBAL || CollectMode == ALLGRIDS) {
    // Nothing to do, but still sync number of particles in grids.
    if (NumberOfSubgrids == 0) {
      CommunicationSyncNumberOfParticles(GridHierarchyPointer, NumberOfGrids);
      delete[] NumberToMove;
      delete[] StarsToMove;
      delete[] APNumberToMove;
      return SUCCESS;
    }

    grid **SubgridPointers = new grid *[NumberOfSubgrids];
    bool KeepLocal = (CollectMode == SUBGRIDS_LOCAL);

#ifdef DEBUG_CCP
    for (i = 0; i < NumberOfGrids; i++)
      enzo::print("CCP[P{}B]: grid {}, {} proc, {} particles, {} stars, {} active particles\n",
                  MyProcessorNumber, i, GridHierarchyPointer[i]->GridData->ReturnProcessorNumber(),
                  GridHierarchyPointer[i]->GridData->ReturnNumberOfParticles(),
                  GridHierarchyPointer[i]->GridData->ReturnNumberOfStars(),
                  GridHierarchyPointer[i]->GridData->ReturnNumberOfActiveParticles());
    for (i = 0; i < NumberOfSubgrids; i++)
      enzo::print("CCP[P{}B]: subgrid {}, {} proc, {} particles, {} stars, {} active particles\n",
                  MyProcessorNumber, i,
                  SubgridHierarchyPointer[i]->GridData->ReturnProcessorNumber(),
                  SubgridHierarchyPointer[i]->GridData->ReturnNumberOfParticles(),
                  SubgridHierarchyPointer[i]->GridData->ReturnNumberOfStars(),
                  SubgridHierarchyPointer[i]->GridData->ReturnNumberOfActiveParticles());
#endif /* DEBUG_CCP */

    for (i = 0; i < NumberOfProcessors; i++) {
      NumberToMove[i] = 0;
      StarsToMove[i] = 0;
      APNumberToMove[i] = 0;
    }

    for (j = 0; j < NumberOfSubgrids; j++)
      SubgridPointers[j] = SubgridHierarchyPointer[j]->GridData;

    /* In each grid, mark subgrid field and copy out particles in those
       subgrids. */

    Eint ZeroOnAllProcs = (ParticlesAreLocal) ? FALSE : TRUE;

    /* Count number of particles to move first to allocate memory */

#ifdef _OPENMP
#pragma omp parallel for default(shared) private(Subgrid, ThisID)                          \
    reduction(+ : NumberToMove[ : NumberOfProcessors], StarsToMove[ : NumberOfProcessors], \
                  APNumberToMove[ : NumberOfProcessors])
#endif
    for (j = 0; j < NumberOfGrids; j++)
      if (GridHierarchyPointer[j]->NextGridNextLevel != NULL) {
        if (GridHierarchyPointer[j]->GridData->ReturnNumberOfParticles() == 0 &&
            GridHierarchyPointer[j]->GridData->ReturnNumberOfStars() == 0 &&
            GridHierarchyPointer[j]->GridData->ReturnNumberOfActiveParticles() == 0)
          continue;

        GridHierarchyPointer[j]->GridData->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD,
                                                                    1.0, ZeroOnAllProcs);

        for (Subgrid = GridHierarchyPointer[j]->NextGridNextLevel; Subgrid;
             Subgrid = Subgrid->NextGridThisLevel) {
          ThisID = Subgrid->GridData->GetGridID();
          GridHierarchyPointer[j]->GridData->ZeroSolutionUnderSubgrid(
              Subgrid->GridData, ZERO_UNDER_SUBGRID_FIELD, Real(ThisID + 1), ZeroOnAllProcs);
        }

        if (MoveStars)
          GridHierarchyPointer[j]->GridData->TransferSubgridStars(
              SubgridPointers, NumberOfSubgrids, StarsToMove, Zero, Zero, StarSendList, KeepLocal,
              ParticlesAreLocal, COPY_OUT, FALSE, TRUE);

        GridHierarchyPointer[j]->GridData->TransferSubgridActiveParticles(
            SubgridPointers, NumberOfSubgrids, APNumberToMove, Zero, Zero, APSendList, KeepLocal,
            ParticlesAreLocal, COPY_OUT, FALSE, TRUE);

        // SendList is NULL at this point, but this is ok because it will not be
        // manipulated in this function since CountOnly (the last argument) is
        // unconditionally TRUE

        GridHierarchyPointer[j]->GridData->TransferSubgridParticles(
            SubgridPointers, NumberOfSubgrids, NumberToMove, Zero, Zero, SendList, KeepLocal,
            ParticlesAreLocal, COPY_OUT, FALSE, TRUE);

      }  // ENDIF subgrids exist

    /* Now allocate the memory once and store the particles to move */

    TotalNumber = 0;
    TotalStars = 0;
    for (j = 0; j < NumberOfProcessors; j++) {
      TotalNumber += NumberToMove[j];
      TotalStars += StarsToMove[j];
      NumberToMove[j] = 0;  // Zero-out to use in the next step
      StarsToMove[j] = 0;   // Zero-out to use in the next step
      APNumberToMove[j] = 0;
    }
    SendList = new particle_data[TotalNumber];
    StarSendList = new star_data[TotalStars];

    Eint ParticleCounter = 0;
    Eint StarCounter = 0;
    Eint APCounter = 0;
#ifdef _OPENMP
#pragma omp parallel for default(shared)                                                   \
    reduction(+ : NumberToMove[ : NumberOfProcessors], StarsToMove[ : NumberOfProcessors], \
                  APNumberToMove[ : NumberOfProcessors])
#endif
    for (j = 0; j < NumberOfGrids; j++)
      if (GridHierarchyPointer[j]->NextGridNextLevel != NULL) {
        if (GridHierarchyPointer[j]->GridData->ReturnNumberOfParticles() == 0 &&
            GridHierarchyPointer[j]->GridData->ReturnNumberOfStars() == 0 &&
            GridHierarchyPointer[j]->GridData->ReturnNumberOfActiveParticles() == 0)
          continue;

        GridHierarchyPointer[j]->GridData->TransferSubgridStars(
            SubgridPointers, NumberOfSubgrids, StarsToMove, StarCounter, Zero, Zero, StarSendList,
            KeepLocal, ParticlesAreLocal, COPY_OUT, FALSE, FALSE);

        GridHierarchyPointer[j]->GridData->TransferSubgridActiveParticles(
            SubgridPointers, NumberOfSubgrids, APNumberToMove, APCounter, Zero, Zero, APSendList,
            KeepLocal, ParticlesAreLocal, COPY_OUT, FALSE, FALSE);

        GridHierarchyPointer[j]->GridData->TransferSubgridParticles(
            SubgridPointers, NumberOfSubgrids, NumberToMove, ParticleCounter, Zero, Zero, SendList,
            KeepLocal, ParticlesAreLocal, COPY_OUT, FALSE, FALSE);

      }  // ENDIF subgrids exist

    /* Now we have a list of particles to move to subgrids.  If
       specified, we communicate them with all processors.  If not,
       just sort them by subgrid number. */

    if (KeepLocal) {
      /* particles first */

      NumberOfReceives = NumberToMove[MyProcessorNumber];
      if (NumberOfReceives >= 1024 && NumberOfSubgrids > 1) {
        /* O(N) counting sort by destination subgrid ID */
        std::vector<Eint> counts(NumberOfSubgrids, 0);
        for (i = 0; i < NumberOfReceives; i++) {
          counts[SendList[i].grid]++;
        }
        std::vector<Eint> offsets(NumberOfSubgrids, 0);
        Eint running = 0;
        for (j = 0; j < NumberOfSubgrids; j++) {
          offsets[j] = running;
          running += counts[j];
        }
        SharedList = new particle_data[NumberOfReceives];
        for (i = 0; i < NumberOfReceives; i++) {
          Eint g = SendList[i].grid;
          SharedList[offsets[g]++] = SendList[i];
        }
      } else {
        SharedList = SendList;
        std::sort(SharedList, SharedList + NumberOfReceives, cmp_grid());
      }

      /* stars second */

      if (MoveStars) {
        StarSharedList = StarSendList;
        StarNumberOfReceives = StarsToMove[MyProcessorNumber];
        //star_data_size = sizeof(star_data);
        //qsort(StarSharedList, StarNumberOfReceives, star_data_size,
        //      compare_star_grid);
        std::sort(StarSharedList, StarSharedList + StarNumberOfReceives, cmp_star_grid());
      }

      /* Active particles third */

      APSharedList = APSendList;
      APNumberOfReceives = APNumberToMove[MyProcessorNumber];
      APSharedList.sort_grid(0, APNumberOfReceives);

    }  // ENDIF local
    else {
      CommunicationShareParticles(NumberToMove, SendList, NumberOfReceives, SharedList);
      if (MoveStars)
        CommunicationShareStars(StarsToMove, StarSendList, StarNumberOfReceives, StarSharedList);
      CommunicationShareActiveParticles(APNumberToMove, APSendList, APNumberOfReceives,
                                        APSharedList);

    }  // ENDELSE local

    /*******************************************************************/
    /****************** Copy particles back to grids. ******************/
    /*******************************************************************/

    jstart = 0;
    jend = 0;

    // Copy shared particles to grids, if any

    if (NumberOfReceives > 0) {
      std::vector<Eint> p_jstart(NumberOfSubgrids, 0);
      std::vector<Eint> p_jend(NumberOfSubgrids, 0);
      for (j = 0; j < NumberOfSubgrids && jend < NumberOfReceives; j++) {
        while (SharedList[jend].grid <= j) {
          jend++;
          if (jend == NumberOfReceives)
            break;
        }
        p_jstart[j] = jstart;
        p_jend[j] = jend;
        jstart = jend;
      }
#ifdef _OPENMP
#pragma omp parallel for if (NumberOfSubgrids > 1) schedule(dynamic, 1)
#endif
      for (Eint sj = 0; sj < NumberOfSubgrids; sj++) {
        if (p_jend[sj] > p_jstart[sj]) {
          SubgridPointers[sj]->TransferSubgridParticles(
              SubgridPointers, NumberOfSubgrids, NumberToMove, p_jstart[sj], p_jend[sj], SharedList,
              KeepLocal, ParticlesAreLocal, COPY_IN);
        }
      }
    }

    /*******************************************************************/
    /******************** Copy stars back to grids. ********************/
    /*******************************************************************/

    jstart = 0;
    jend = 0;

    // Copy shared stars to grids, if any

    if (MoveStars) {
      if (StarNumberOfReceives > 0)
        for (j = 0; j < NumberOfSubgrids && jend < StarNumberOfReceives; j++) {
          while (StarSharedList[jend].grid <= j) {
            jend++;
            if (jend == StarNumberOfReceives)
              break;
          }

          SubgridPointers[j]->TransferSubgridStars(SubgridPointers, NumberOfSubgrids, StarsToMove,
                                                   jstart, jend, StarSharedList, KeepLocal,
                                                   ParticlesAreLocal, COPY_IN);

          jstart = jend;
        }  // ENDFOR grids

    }  // ENDIF MoveStars

    /*******************************************************************/
    /************** Copy active particles back to grids. ***************/
    /*******************************************************************/

    jstart = 0;
    jend = 0;

    // Copy shared stars to grids, if any

    if (APNumberOfReceives > 0)
      for (j = 0; j < NumberOfSubgrids && jend < APNumberOfReceives; j++) {
        while (APSharedList[jend]->ReturnGridID() <= j) {
          jend++;
          if (jend == APNumberOfReceives)
            break;
        }

        if (jstart == jend) {
          continue;
        }

        SubgridPointers[j]->TransferSubgridActiveParticles(
            SubgridPointers, NumberOfSubgrids, APNumberToMove, jstart, jend, APSharedList,
            KeepLocal, ParticlesAreLocal, COPY_IN);

        jstart = jend;
      }  // ENDFOR grids

    /************************************************************************
       If the particles and stars are only on the grid's host
       processor, set number of particles so everybody agrees. 
    ************************************************************************/

    if ((!KeepLocal && NumberOfProcessors > 1) || (ParticlesAreLocal && SyncNumberOfParticles)) {
      CommunicationSyncNumberOfParticles(GridHierarchyPointer, NumberOfGrids);
      CommunicationSyncNumberOfParticles(SubgridHierarchyPointer, NumberOfSubgrids);

    }  // ENDIF synchronize particle counts

#ifdef DEBUG_CCP
    for (i = 0; i < NumberOfGrids; i++)
      enzo::print("CCP[P{}A]: grid {}, {} proc, {} particles, {} stars, {} active particles\n",
                  MyProcessorNumber, i, GridHierarchyPointer[i]->GridData->ReturnProcessorNumber(),
                  GridHierarchyPointer[i]->GridData->ReturnNumberOfParticles(),
                  GridHierarchyPointer[i]->GridData->ReturnNumberOfStars(),
                  GridHierarchyPointer[i]->GridData->ReturnNumberOfActiveParticles());
    for (i = 0; i < NumberOfSubgrids; i++)
      enzo::print("CCP[P{}A]: subgrid {}, {} proc, {} particles, {} stars, {} active particles\n",
                  MyProcessorNumber, i,
                  SubgridHierarchyPointer[i]->GridData->ReturnProcessorNumber(),
                  SubgridHierarchyPointer[i]->GridData->ReturnNumberOfParticles(),
                  SubgridHierarchyPointer[i]->GridData->ReturnNumberOfStars(),
                  SubgridHierarchyPointer[i]->GridData->ReturnNumberOfActiveParticles());
#endif /* DEBUG_CCP */

#ifdef DEBUG_AP
    for (i = 0; i < NumberOfGrids; i++)
      GridHierarchyPointer[i]->GridData->DebugActiveParticles(level);
    for (i = 0; i < NumberOfSubgrids; i++)
      SubgridHierarchyPointer[i]->GridData->DebugActiveParticles(level + 1);
#endif /* DEBUG_AP */

    /* Cleanup. */

    if (SendList != SharedList)
      delete[] SharedList;
    delete[] SendList;
    if (StarSendList != StarSharedList)
      delete[] StarSendList;
    delete[] StarSharedList;
    delete[] SubgridPointers;

    SendList = NULL;
    SharedList = NULL;
    StarSendList = NULL;
    StarSharedList = NULL;

  }  // ENDIF subgrid mode

  /*********************************************************************/
  //  Send all leftover particles and stars on the grids to their home
  //  processors.

  /* Create a list of particle moves and delete the particles not on
     the right processor. */

  if ((CollectMode == SIBLINGS_ONLY || CollectMode == ALLGRIDS) && NumberOfProcessors > 1) {
    Eint StartGrid, EndGrid, StartNum, TotalNumberToMove;
    Eint TotalStarsToMove;
#if defined(USE_MPI) || defined(DEBUG_CCP)
    Eint TotalActiveParticlesToMove, AllMovedParticles;
#endif
#ifdef USE_MPI
    Eint AllMovedStars, AllMovedActiveParticles;
#endif
    StartGrid = 0;
    EndGrid = 0;
    //for (StartGrid = 0; StartGrid < NumberOfGrids; StartGrid += GRIDS_PER_LOOP) {
    while (EndGrid < NumberOfGrids) {
      // Make a cumulative sum of particles until we're above
      // PARTICLES_PER_LOOP, then the EndGrid will be the minimum grid
      // number on all processors.  Remember that NumberOfParticles is
      // still the number of particles stored on this processor
      // because we're going to collect all of the particles onto the
      // host processor in this routine.

      StartGrid = EndGrid;
      TotalNumberToMove = 0;
      while (TotalNumberToMove < PARTICLES_PER_LOOP && EndGrid < NumberOfGrids) {
        if (GridHierarchyPointer[EndGrid]->GridData->ReturnProcessorNumber() != MyProcessorNumber)
          TotalNumberToMove += GridHierarchyPointer[EndGrid]->GridData->ReturnNumberOfParticles();
        EndGrid++;
      }

#ifdef USE_MPI
      CommunicationAllReduceValues(&EndGrid, 1, MPI_MIN);
#endif

      /* Count particles and stars to move */

      TotalNumberToMove = 0;
      TotalStarsToMove = 0;
#if defined(USE_MPI) || defined(DEBUG_CCP)
      TotalActiveParticlesToMove = 0;
#endif
      for (i = StartGrid; i < EndGrid; i++)
        if (GridHierarchyPointer[i]->GridData->ReturnProcessorNumber() != MyProcessorNumber) {
          TotalNumberToMove += GridHierarchyPointer[i]->GridData->ReturnNumberOfParticles();
          TotalStarsToMove += GridHierarchyPointer[i]->GridData->ReturnNumberOfStars();
#if defined(USE_MPI) || defined(DEBUG_CCP)
          TotalActiveParticlesToMove +=
              GridHierarchyPointer[i]->GridData->ReturnNumberOfActiveParticles();
#endif
        }

#if defined(USE_MPI) || defined(DEBUG_CCP)
      AllMovedParticles = TotalNumberToMove;
#endif
#ifdef USE_MPI
      AllMovedStars = TotalStarsToMove;
      AllMovedActiveParticles = TotalActiveParticlesToMove;
      Eint ibuffer[3];
      if (NumberOfProcessors > 1) {
        ibuffer[0] = AllMovedParticles;
        ibuffer[1] = AllMovedStars;
        ibuffer[2] = AllMovedActiveParticles;
        CommunicationAllReduceValues(ibuffer, 3, MPI_SUM);
        AllMovedParticles = ibuffer[0];
        AllMovedStars = ibuffer[1];
        AllMovedActiveParticles = ibuffer[2];
      }
#endif

#ifdef DEBUG_CCP
      enzo::print(
          "CCP[{}]: Collecting a total of {} ({} local) particles and {} active particles over "
          "grids {}->{}.\n",
          MyProcessorNumber, AllMovedParticles, TotalNumberToMove, TotalActiveParticlesToMove,
          StartGrid, EndGrid - 1);

      for (i = StartGrid; i < EndGrid; i++)
        enzo::print("CCP[P{}BB]: grid {}, {} proc, {} particles, {} active particles\n",
                    MyProcessorNumber, i,
                    GridHierarchyPointer[i]->GridData->ReturnProcessorNumber(),
                    GridHierarchyPointer[i]->GridData->ReturnNumberOfParticles(),
                    GridHierarchyPointer[i]->GridData->ReturnNumberOfActiveParticles());
#endif /* DEBUG_CCP */

      /* Count the number of particles needed to move */

      SendList = new particle_data[TotalNumberToMove];
      StarSendList = new star_data[TotalStarsToMove];

      for (i = 0; i < NumberOfProcessors; i++) {
        NumberToMove[i] = 0;
        StarsToMove[i] = 0;
        APNumberToMove[i] = 0;
      }

      StartNum = 0;
      for (j = StartGrid; j < EndGrid; j++)
        GridHierarchyPointer[j]->GridData->CollectParticles(j, NumberToMove, StartNum, Zero,
                                                            SendList, COPY_OUT);

      if (MoveStars) {
        StartNum = 0;
        for (j = StartGrid; j < EndGrid; j++)
          GridHierarchyPointer[j]->GridData->CollectStars(j, StarsToMove, StartNum, Zero,
                                                          StarSendList, COPY_OUT);
      }  // ENDIF MoveStars

      StartNum = 0;
      for (j = StartGrid; j < EndGrid; j++)
        GridHierarchyPointer[j]->GridData->CollectActiveParticles(j, APNumberToMove, StartNum, Zero,
                                                                  APSendList, COPY_OUT);

      /* Share the particle move list */

      NumberOfReceives = 0;
      StarNumberOfReceives = 0;
      APNumberOfReceives = 0;
      CommunicationShareParticles(NumberToMove, SendList, NumberOfReceives, SharedList);
      if (MoveStars)
        CommunicationShareStars(StarsToMove, StarSendList, StarNumberOfReceives, StarSharedList);
      CommunicationShareActiveParticles(APNumberToMove, APSendList, APNumberOfReceives,
                                        APSharedList);
      /*******************************************************************/
      /****************** Copy particles back to grids. ******************/
      /*******************************************************************/

      jstart = 0;
      jend = 0;

      // Copy shared particles to grids, if any
      if (NumberOfReceives > 0)
        for (j = StartGrid; j < EndGrid && jend < NumberOfReceives; j++) {
          while (SharedList[jend].grid <= j) {
            jend++;
            if (jend == NumberOfReceives)
              break;
          }

          GridHierarchyPointer[j]->GridData->CollectParticles(j, NumberToMove, jstart, jend,
                                                              SharedList, COPY_IN);

          jstart = jend;
        }  // ENDFOR grids

#ifdef DEBUG_CCP
      for (i = StartGrid; i < EndGrid; i++)
        enzo::print("CCP[P{}CC]: grid {}, {} proc, {} particles, {} active particles\n",
                    MyProcessorNumber, i,
                    GridHierarchyPointer[i]->GridData->ReturnProcessorNumber(),
                    GridHierarchyPointer[i]->GridData->ReturnNumberOfParticles(),
                    GridHierarchyPointer[i]->GridData->ReturnNumberOfActiveParticles());
#endif /* DEBUG_CCP */

      /*******************************************************************/
      /******************** Copy stars back to grids. ********************/
      /*******************************************************************/

      jstart = 0;
      jend = 0;

      if (MoveStars) {
        // Copy shared stars to grids, if any
        if (StarNumberOfReceives > 0)
          for (j = StartGrid; j < EndGrid && jend < StarNumberOfReceives; j++) {
            while (StarSharedList[jend].grid <= j) {
              jend++;
              if (jend == StarNumberOfReceives)
                break;
            }

            GridHierarchyPointer[j]->GridData->CollectStars(j, StarsToMove, jstart, jend,
                                                            StarSharedList, COPY_IN);

            jstart = jend;
          }  // ENDFOR grids

      }  // ENDIF MoveStars

      /*******************************************************************/
      /************* Copy active particles back to grids. ****************/
      /*******************************************************************/

      jstart = 0;
      jend = 0;

      // Copy shared stars to grids, if any
      if (APNumberOfReceives > 0)
        for (j = StartGrid; j < EndGrid && jend < APNumberOfReceives; j++) {
          while (APSharedList[jend]->ReturnGridID() <= j) {
            jend++;
            if (jend == APNumberOfReceives)
              break;
          }

          GridHierarchyPointer[j]->GridData->CollectActiveParticles(j, APNumberToMove, jstart, jend,
                                                                    APSharedList, COPY_IN);

          jstart = jend;
        }  // ENDFOR grids

#ifdef DEBUG_CCP
      for (i = StartGrid; i < EndGrid; i++)
        enzo::print("CCP[P{}DD]: grid {}, {} proc, {} particles, {} active particles\n",
                    MyProcessorNumber, i,
                    GridHierarchyPointer[i]->GridData->ReturnProcessorNumber(),
                    GridHierarchyPointer[i]->GridData->ReturnNumberOfParticles(),
                    GridHierarchyPointer[i]->GridData->ReturnNumberOfActiveParticles());
#endif /* DEBUG_CCP */

      /* Cleanup. */

      if (SendList != SharedList)
        delete[] SendList;
      delete[] SharedList;

      if (StarSendList != StarSharedList)
        delete[] StarSendList;
      delete[] StarSharedList;

    }  // ENDFOR grid batches

    /************************************************************************
       If the particles and stars are only on the grid's host
       processor, set number of particles so everybody agrees. 
    ************************************************************************/

    if (SyncNumberOfParticles)
      CommunicationSyncNumberOfParticles(GridHierarchyPointer, NumberOfGrids);
    else {
      for (i = 0; i < NumberOfGrids; i++)
        if (MyProcessorNumber != GridHierarchyPointer[i]->GridData->ReturnProcessorNumber()) {
          GridHierarchyPointer[i]->GridData->SetNumberOfParticles(0);
          if (MoveStars)
            GridHierarchyPointer[i]->GridData->SetNumberOfStars(0);
          GridHierarchyPointer[i]->GridData->SetNumberOfActiveParticles(0);
        }
    }

#ifdef DEBUG_AP
    for (i = 0; i < NumberOfGrids; i++)
      GridHierarchyPointer[i]->GridData->DebugActiveParticles(level);
#endif /* DEBUG_AP */

  }  // ENDIF sibling grids and multi-processor

  delete[] NumberToMove;
  delete[] StarsToMove;
  delete[] APNumberToMove;

  return SUCCESS;
}
