/***********************************************************************
/
/  COMMUNICATION ROUTINE: TRANSFER PARTICLES AND STARS TO SIBLING GRIDS
/
/  written by: John Wise
/  date:       September, 2009
/  modified:   
/
/  PURPOSE: Move particles to sibling grids if they have moved 
/           beyond the parent level-0 grid boundary in the last 
/           timestep.  CommunicationTransferParticles does not handle
/           this.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "EnzoTarget.h"
#include "Grid.h"
#include "FastSiblingLocator.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "CommunicationUtilities.h"
#include "ActiveParticle.h"

// function prototypes

Eint GenerateGridArray(LevelHierarchyEntry *LevelArray[], Eint level, HierarchyEntry **Grids[]);
Eint FastSiblingLocatorInitialize(ChainingMeshStructure *Mesh, Eint Rank, Eint TopGridDims[]);
Eint FastSiblingLocatorFinalize(ChainingMeshStructure *Mesh);
Eint CommunicationSyncNumberOfParticles(HierarchyEntry *GridHierarchyPointer[], Eint NumberOfGrids);
Eint CommunicationShareParticles(Eint *NumberToMove, particle_data *&SendList,
                                 Eint &NumberOfReceives, particle_data *&SharedList);
Eint CommunicationShareStars(Eint *NumberToMove, star_data *&SendList, Eint &NumberOfReceives,
                             star_data *&SharedList);
Eint CommunicationShareActiveParticles(Eint *NumberToMove,
                                       ActiveParticleList<ActiveParticleType> &SendList,
                                       Eint &NumberOfReceives,
                                       ActiveParticleList<ActiveParticleType> &SharedList);

Eint CommunicationTransferSubgridParticles(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
                                           Eint level) {
  Eint i, j, k, TotalNumber, TotalStars;
  Eint Zero = 0;

  HierarchyEntry **Grids;
  grid **GridPointers;
  Eint grid1, grid2, NumberOfGrids, ID;
  ChainingMeshStructure ChainingMesh;
  SiblingGridList SiblingList;

  /* Star and particle lists for communication */

  particle_data *SendList = NULL;
  particle_data *SharedList = NULL;
  star_data *StarSendList = NULL;
  star_data *StarSharedList = NULL;
  ActiveParticleList<ActiveParticleType> APSendList;
  ActiveParticleList<ActiveParticleType> APSharedList;

  Eint NumberOfReceives = 0, StarNumberOfReceives = 0, APNumberOfReceives = 0;
  Eint *NumberToMove = new Eint[NumberOfProcessors];
  Eint *StarsToMove = new Eint[NumberOfProcessors];
  Eint *APNumberToMove = new Eint[NumberOfProcessors];

  // Needed for TransferSubgridParticles.  This means that the
  // particles can be transferred to grids on other processors.
  bool KeepLocal = false;
  bool ParticlesAreLocal = true;

  /******************************************************************/

  for (i = 0; i < NumberOfProcessors; i++) {
    NumberToMove[i] = 0;
    StarsToMove[i] = 0;
    APNumberToMove[i] = 0;
  }

  /* Generate array of all grids on this level */

  NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);

  /* TransferSubgridParticles needs grid pointers instead of
     HierarchyEntry pointers. */

  GridPointers = new grid *[NumberOfGrids];
  for (i = 0; i < NumberOfGrids; i++)
    GridPointers[i] = Grids[i]->GridData;

  /* Initialize and fill out the fast sibling chaining mesh */

  FastSiblingLocatorInitialize(&ChainingMesh, MetaData->TopGridRank, MetaData->TopGridDims);
  for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
    Grids[grid1]->GridData->FastSiblingLocatorAddGrid(&ChainingMesh);

  /* Loop over grids and count particles that need transferring to
     sibling grids.  In the next step, we will allocate the memory and
     transfer them. */

  /* Pre-stage particles on host serially when GPU offload is active so host
     OpenMP threads never issue concurrent D2H transfers. */
  if (enzo::target::gpu_active()) {
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber &&
          Grids[grid1]->GridData->ReturnNumberOfParticles() > 0) {
        Grids[grid1]->GridData->RequireOnHost(enzo::target::kParticles,
                                              enzo::target::AccessMode::kReadOnly);
      }
    }
  }

  Eint ParticleCounter1 = 0;
  Eint ParticleCounter2 = 0;
  Eint StarCounter = 0;
  Eint APCounter = 0;
#ifdef _OPENMP
#pragma omp parallel
  {
#pragma omp for reduction(                                                           \
        + : NumberToMove[ : NumberOfProcessors], StarsToMove[ : NumberOfProcessors], \
            APNumberToMove[ : NumberOfProcessors]) private(ID, grid2, SiblingList)
#endif
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      /* Get a list of possible siblings from the chaining mesh */

      Grids[grid1]->GridData->FastSiblingLocatorFindSiblings(&ChainingMesh, &SiblingList,
                                                             MetaData->LeftFaceBoundaryCondition,
                                                             MetaData->RightFaceBoundaryCondition);

      /* Fill out the UnderSubgrid field with the index of the grid that
         we want to transfer the particles to (excluding self and
         including ghost zones). */

      Grids[grid1]->GridData->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD);

      /* Last two arguments (AllProcessors = FALSE, IncludeGhostZones =
         TRUE) mean that each grid only marked on its host processor and
         mark cells in the ghost zones, respectively. */

      for (grid2 = 0; grid2 < SiblingList.NumberOfSiblings; grid2++) {
        ID = SiblingList.GridList[grid2]->GetGridID();
        if (Grids[grid1]->GridData != SiblingList.GridList[grid2])
          Grids[grid1]->GridData->ZeroSolutionUnderSubgrid(
              SiblingList.GridList[grid2], ZERO_UNDER_SUBGRID_FIELD, Real(ID + 1), FALSE, TRUE);
      }

      /*
         Now collect any particles that have crossed the grid boundary.
         Re-use grid::TransferSubgridParticles(), but give it sibling
         grids instead of subgrids. The last argument (TRUE) makes it
         consider ghost zones.

         We use the whole grid list instead of the sibling list because
         we marked the subgrid field with grid IDs.  This is needed when
         we move the particles back into the grids because the sharing
         routine (below) assumes a complete grid list.  Note that this
         doesn't slow it down because we're only using the grid list for
         grid processor numbers.
      */

      Grids[grid1]->GridData->TransferSubgridStars(GridPointers, NumberOfGrids, StarsToMove, Zero,
                                                   Zero, StarSendList, KeepLocal, ParticlesAreLocal,
                                                   COPY_OUT, TRUE, TRUE);

      Grids[grid1]->GridData->TransferSubgridActiveParticles(
          GridPointers, NumberOfGrids, APNumberToMove, Zero, Zero, APSendList, KeepLocal,
          ParticlesAreLocal, COPY_OUT, TRUE, TRUE);

      Grids[grid1]->GridData->TransferSubgridParticles(
          GridPointers, NumberOfGrids, NumberToMove, ParticleCounter1, Zero, Zero, SendList,
          KeepLocal, ParticlesAreLocal, COPY_OUT, TRUE, TRUE);

      delete[] SiblingList.GridList;

    }  // ENDFOR grid1

    /* Allocate the memory for the move list and transfer the particles */

#ifdef _OPENMP
#pragma omp single
#endif
    {
      TotalNumber = 0;
      TotalStars = 0;
      for (j = 0; j < NumberOfProcessors; j++) {
        TotalNumber += NumberToMove[j];
        TotalStars += StarsToMove[j];
        NumberToMove[j] = 0;  // Zero-out to use in the next step
        StarsToMove[j] = 0;
        APNumberToMove[j] = 0;
      }
      SendList = new particle_data[TotalNumber];
      StarSendList = new star_data[TotalStars];
      StarCounter = 0;
      APCounter = 0;
    }

#ifdef _OPENMP
#pragma omp for reduction(+ : NumberToMove[ : NumberOfProcessors], \
                              StarsToMove[ : NumberOfProcessors],  \
                              APNumberToMove[ : NumberOfProcessors])
#endif
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      Grids[grid1]->GridData->TransferSubgridStars(GridPointers, NumberOfGrids, StarsToMove,
                                                   StarCounter, Zero, Zero, StarSendList, KeepLocal,
                                                   ParticlesAreLocal, COPY_OUT, TRUE, FALSE);

      Grids[grid1]->GridData->TransferSubgridActiveParticles(
          GridPointers, NumberOfGrids, APNumberToMove, APCounter, Zero, Zero, APSendList, KeepLocal,
          ParticlesAreLocal, COPY_OUT, TRUE, FALSE);

      Grids[grid1]->GridData->TransferSubgridParticles(
          GridPointers, NumberOfGrids, NumberToMove, ParticleCounter2, Zero, Zero, SendList,
          KeepLocal, ParticlesAreLocal, COPY_OUT, TRUE, FALSE);

    }  // ENDFOR grid1
#ifdef _OPENMP
  }  // end omp parallel section
#endif

  FastSiblingLocatorFinalize(&ChainingMesh);

  /* Now we have a list of particles to move to subgrids, so we
     communicate them with all processors. */

  CommunicationShareParticles(NumberToMove, SendList, NumberOfReceives, SharedList);
  CommunicationShareStars(StarsToMove, StarSendList, StarNumberOfReceives, StarSharedList);
  CommunicationShareActiveParticles(APNumberToMove, APSendList, APNumberOfReceives, APSharedList);

  Eint TotalReceives[3] = {NumberOfReceives, StarNumberOfReceives, APNumberOfReceives};
  CommunicationSumValues(TotalReceives, 3);
  if (debug) {
    enzo::print(
        "TransferSubgridParticles[{}]: Moved {} particles, {} stars, {} active particles.\n", level,
        TotalReceives[0], TotalReceives[1], TotalReceives[2]);
  }

  /*******************************************************************/
  /****************** Copy particles back to grids. ******************/
  /*******************************************************************/

  std::vector<Eint> jstart(NumberOfGrids + 1, 0);
  std::vector<Eint> jend(NumberOfGrids + 1, 0);
  Eint ParticleIterations = 0;

  // Copy shared particles to grids, if any
  if (NumberOfReceives > 0) {
    for (j = 0; j < NumberOfGrids && jend[j] < NumberOfReceives; j++) {
      while (SharedList[jend[j]].grid <= j) {
        jend[j]++;
        if (jend[j] == NumberOfReceives)
          break;
      }
      ParticleIterations++;
      jstart[j + 1] = jend[j];
    }
  }

  std::vector<Eint> kstart(NumberOfGrids + 1, 0);
  std::vector<Eint> kend(NumberOfGrids + 1, 0);
  Eint StarParticleIterations = 0;

  // Copy shared stars to grids, if any
  if (StarNumberOfReceives > 0) {
    for (k = 0; k < NumberOfGrids && kend[k] < StarNumberOfReceives; k++) {
      while (StarSharedList[kend[k]].grid <= k) {
        kend[k]++;
        if (kend[k] == StarNumberOfReceives)
          break;
      }
      StarParticleIterations++;
      kstart[k + 1] = kend[k];
    }
  }

  ParticleCounter1 = 0;
#ifdef _OPENMP
#pragma omp parallel
  {
#pragma omp for reduction(+ : NumberToMove[ : NumberOfProcessors], \
                              StarsToMove[ : NumberOfProcessors],  \
                              APNumberToMove[ : NumberOfProcessors])
#endif
    for (j = 0; j < ParticleIterations; j++) {
      GridPointers[j]->TransferSubgridParticles(GridPointers, NumberOfGrids, NumberToMove,
                                                ParticleCounter1, jstart[j], jend[j], SharedList,
                                                KeepLocal, ParticlesAreLocal, COPY_IN, TRUE);
    }  // ENDFOR grids

    /*******************************************************************/
    /******************** Copy stars back to grids. ********************/
    /*******************************************************************/

#ifdef _OPENMP
#pragma omp for reduction(+ : NumberToMove[ : NumberOfProcessors], \
                              StarsToMove[ : NumberOfProcessors],  \
                              APNumberToMove[ : NumberOfProcessors])
#endif
    for (k = 0; k < StarParticleIterations; k++) {
      GridPointers[k]->TransferSubgridStars(GridPointers, NumberOfGrids, StarsToMove, kstart[k],
                                            kend[k], StarSharedList, KeepLocal, ParticlesAreLocal,
                                            COPY_IN, TRUE);
    }  // ENDFOR grids
#ifdef _OPENMP
  }  // end omp parallel
#endif

  /*******************************************************************/
  /************** Copy Active Particles back to grids. ***************/
  /*******************************************************************/

  Eint ap_start = 0;
  Eint ap_end = 0;

  // Copy shared active particles to grids, if any

  if (APNumberOfReceives > 0)
    for (j = 0; j < NumberOfGrids && ap_end < APNumberOfReceives; j++) {
      while (APSharedList[ap_end]->ReturnGridID() <= j) {
        ap_end++;
        if (ap_end == APNumberOfReceives)
          break;
      }

      GridPointers[j]->TransferSubgridActiveParticles(GridPointers, NumberOfGrids, APNumberToMove,
                                                      ap_start, ap_end, APSharedList, KeepLocal,
                                                      ParticlesAreLocal, COPY_IN, TRUE);

      ap_start = ap_end;
    }  // ENDFOR grids

  /************************************************************************
     Since the particles and stars are only on the grid's host
     processor, set number of particles so everybody agrees.
  ************************************************************************/

  CommunicationSyncNumberOfParticles(Grids, NumberOfGrids);

  /* Cleanup. */

  if (SendList != SharedList)
    delete[] SendList;
  delete[] SharedList;
  if (StarSendList != StarSharedList)
    delete[] StarSendList;
  delete[] StarSharedList;

  delete[] Grids;
  delete[] GridPointers;

  delete[] NumberToMove;
  delete[] StarsToMove;
  delete[] APNumberToMove;
  return SUCCESS;
}
