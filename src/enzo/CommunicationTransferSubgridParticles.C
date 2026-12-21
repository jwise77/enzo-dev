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
#include <cstdint>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "EnzoDebugFlag.h"
#include "EnzoLevelPipeline.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "Grid.h"
#include "FastSiblingLocator.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "CommunicationUtilities.h"
#include "ActiveParticle.h"

// function prototypes

int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);
int FastSiblingLocatorInitialize(ChainingMeshStructure *Mesh, int Rank, int TopGridDims[]);
int FastSiblingLocatorFinalize(ChainingMeshStructure *Mesh);
int CommunicationSyncNumberOfParticles(HierarchyEntry *GridHierarchyPointer[], int NumberOfGrids);
int CommunicationShareParticles(int *NumberToMove, particle_data *&SendList, int &NumberOfReceives,
                                particle_data *&SharedList);
int CommunicationShareStars(int *NumberToMove, star_data *&SendList, int &NumberOfReceives,
                            star_data *&SharedList);
int CommunicationShareActiveParticles(int *NumberToMove,
                                      ActiveParticleList<ActiveParticleType> &SendList,
                                      int &NumberOfReceives,
                                      ActiveParticleList<ActiveParticleType> &SharedList,
                                      HierarchyEntry *const *TargetGrids = NULL,
                                      int NumTargetGrids = 0);

int CommunicationTransferSubgridParticles(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
                                          int level) {
  int i, j, k, TotalNumber, TotalStars;
  int Zero = 0;

  HierarchyEntry **Grids;
  grid **GridPointers;
  int grid1, grid2, NumberOfGrids, ID;
  ChainingMeshStructure ChainingMesh;
  SiblingGridList SiblingList;

  /* Star and particle lists for communication */

  particle_data *SendList = NULL;
  particle_data *SharedList = NULL;
  star_data *StarSendList = NULL;
  star_data *StarSharedList = NULL;
  ActiveParticleList<ActiveParticleType> APSendList;
  ActiveParticleList<ActiveParticleType> APSharedList;

  int NumberOfReceives = 0, StarNumberOfReceives = 0, APNumberOfReceives = 0;
  int *NumberToMove = new int[NumberOfProcessors];
  int *StarsToMove = new int[NumberOfProcessors];
  int *APNumberToMove = new int[NumberOfProcessors];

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
  if (NumberOfGrids <= 1) {
    delete[] Grids;
    delete[] NumberToMove;
    delete[] StarsToMove;
    delete[] APNumberToMove;
    return SUCCESS;
  }

  /* TransferSubgridParticles needs grid pointers instead of
     HierarchyEntry pointers. */

  GridPointers = new grid *[NumberOfGrids];
  for (i = 0; i < NumberOfGrids; i++)
    GridPointers[i] = Grids[i]->GridData;

  /* On GPU, scan device-resident ParticlePosition arrays for active-box boundary
     crossers first so grids with zero crossers keep kParticles device-resident (0 B D2H). */
  std::vector<std::uint8_t> part_crosser_status(static_cast<std::size_t>(NumberOfGrids), 2);
  std::vector<std::uint8_t> grid_needs_scan(static_cast<std::size_t>(NumberOfGrids), 1);
  if (enzo::level::LevelPipeline::DeviceOffloadActive()) {
    enzo::level::LevelPipeline::ScanSiblingParticleCrossersDevice(GridPointers, NumberOfGrids,
                                                                  part_crosser_status.data());
    bool any_work = false;
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      grid *g = GridPointers[grid1];
      if (g->ReturnProcessorNumber() != MyProcessorNumber) {
        grid_needs_scan[static_cast<std::size_t>(grid1)] = 0;
        continue;
      }
      const bool need_part = (g->ReturnNumberOfParticles() > 0 && part_crosser_status[grid1] != 0);
      const bool need_other =
          (g->ReturnNumberOfStars() > 0 || g->ReturnNumberOfActiveParticles() > 0);
      grid_needs_scan[static_cast<std::size_t>(grid1)] = (need_part || need_other) ? 1 : 0;
      if (need_part || need_other) {
        any_work = true;
      }
      if (need_part) {
        g->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
      }
    }
    if (!any_work && NumberOfProcessors == 1) {
      delete[] Grids;
      delete[] GridPointers;
      delete[] NumberToMove;
      delete[] StarsToMove;
      delete[] APNumberToMove;
      return SUCCESS;
    }
  }

  /* Initialize and fill out the fast sibling chaining mesh */

  FastSiblingLocatorInitialize(&ChainingMesh, MetaData->TopGridRank, MetaData->TopGridDims);
  FastSiblingLocatorAddGrids(&ChainingMesh, GridPointers, NumberOfGrids);

  /* Loop over grids and count particles that need transferring to
     sibling grids.  In the next step, we will allocate the memory and
     transfer them. */

  int ParticleCounter1 = 0;
  int ParticleCounter2 = 0;
  int StarCounter = 0;
  int APCounter = 0;
  enzo_omp::ParallelExceptionGuard copy_out_guard;
#ifdef _OPENMP
#pragma omp parallel
  {
#pragma omp for reduction(                                                           \
        + : NumberToMove[ : NumberOfProcessors], StarsToMove[ : NumberOfProcessors], \
            APNumberToMove[ : NumberOfProcessors]) private(ID, grid2, SiblingList)
#endif
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      if (!grid_needs_scan[static_cast<std::size_t>(grid1)] || copy_out_guard.failed()) {
        continue;
      }
      copy_out_guard.run([&]() -> int {
        /* Get a list of possible siblings from the chaining mesh */

        Grids[grid1]->GridData->FastSiblingLocatorFindSiblings(
            &ChainingMesh, &SiblingList, MetaData->LeftFaceBoundaryCondition,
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

        Grids[grid1]->GridData->TransferSubgridStars(GridPointers, NumberOfGrids, StarsToMove, Zero,
                                                     Zero, StarSendList, KeepLocal,
                                                     ParticlesAreLocal, COPY_OUT, TRUE, TRUE);

        Grids[grid1]->GridData->TransferSubgridActiveParticles(
            GridPointers, NumberOfGrids, APNumberToMove, Zero, Zero, APSendList, KeepLocal,
            ParticlesAreLocal, COPY_OUT, TRUE, TRUE);

        if (part_crosser_status[static_cast<std::size_t>(grid1)] != 0) {
          Grids[grid1]->GridData->TransferSubgridParticles(
              GridPointers, NumberOfGrids, NumberToMove, ParticleCounter1, Zero, Zero, SendList,
              KeepLocal, ParticlesAreLocal, COPY_OUT, TRUE, TRUE);
        }

        delete[] SiblingList.GridList;
        return SUCCESS;
      });
    }  // ENDFOR grid1

    /* Allocate the memory for the move list and transfer the particles */

#ifdef _OPENMP
#pragma omp single
#endif
    if (!copy_out_guard.failed()) {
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
      if (!grid_needs_scan[static_cast<std::size_t>(grid1)] || copy_out_guard.failed()) {
        continue;
      }
      copy_out_guard.run([&]() -> int {
        Grids[grid1]->GridData->TransferSubgridStars(
            GridPointers, NumberOfGrids, StarsToMove, StarCounter, Zero, Zero, StarSendList,
            KeepLocal, ParticlesAreLocal, COPY_OUT, TRUE, FALSE);

        Grids[grid1]->GridData->TransferSubgridActiveParticles(
            GridPointers, NumberOfGrids, APNumberToMove, APCounter, Zero, Zero, APSendList,
            KeepLocal, ParticlesAreLocal, COPY_OUT, TRUE, FALSE);

        if (part_crosser_status[static_cast<std::size_t>(grid1)] != 0) {
          Grids[grid1]->GridData->TransferSubgridParticles(
              GridPointers, NumberOfGrids, NumberToMove, ParticleCounter2, Zero, Zero, SendList,
              KeepLocal, ParticlesAreLocal, COPY_OUT, TRUE, FALSE);
        } else {
          Grids[grid1]->GridData->FreeBaryonFieldSlot(
              Grids[grid1]->GridData->ReturnNumberOfBaryonFields());
        }
        return SUCCESS;
      });
    }  // ENDFOR grid1
#ifdef _OPENMP
  }  // end omp parallel section
#endif
  if (copy_out_guard.check_or_rethrow() == FAIL) {
    ENZO_FAIL("Error in CommunicationTransferSubgridParticles (copy out).\n");
  }

  FastSiblingLocatorFinalize(&ChainingMesh);

  /* Now we have a list of particles to move to subgrids, so we
     communicate them with all processors. */

  CommunicationShareParticles(NumberToMove, SendList, NumberOfReceives, SharedList);
  CommunicationShareStars(StarsToMove, StarSendList, StarNumberOfReceives, StarSharedList);
  CommunicationShareActiveParticles(APNumberToMove, APSendList, APNumberOfReceives, APSharedList,
                                    Grids, NumberOfGrids);

  if (enzo::debug_all_ranks()) {
    int TotalReceives[3] = {NumberOfReceives, StarNumberOfReceives, APNumberOfReceives};
    CommunicationSumValues(TotalReceives, 3);
    if (debug) {
      enzo::print(
          "TransferSubgridParticles[{}]: Moved {} particles, {} stars, {} active particles.\n",
          level, TotalReceives[0], TotalReceives[1], TotalReceives[2]);
    }
  }

  /*******************************************************************/
  /****************** Copy particles back to grids. ******************/
  /*******************************************************************/

  std::vector<int> jstart(NumberOfGrids + 1, 0);
  std::vector<int> jend(NumberOfGrids + 1, 0);
  int ParticleIterations = 0;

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

  std::vector<int> kstart(NumberOfGrids + 1, 0);
  std::vector<int> kend(NumberOfGrids + 1, 0);
  int StarParticleIterations = 0;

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

  if (ParticleIterations > 0) {
    enzo::level::LevelPipeline::EnsureGridListOnHost(GridPointers, ParticleIterations,
                                                     enzo::target::kParticles,
                                                     enzo::target::AccessMode::kReadOnly);
  }

  ParticleCounter1 = 0;
  enzo_omp::ParallelExceptionGuard copy_in_guard;
#ifdef _OPENMP
#pragma omp parallel
  {
#pragma omp for reduction(+ : NumberToMove[ : NumberOfProcessors], \
                              StarsToMove[ : NumberOfProcessors],  \
                              APNumberToMove[ : NumberOfProcessors])
#endif
    for (j = 0; j < ParticleIterations; j++) {
      if (jend[j] > jstart[j] && !copy_in_guard.failed()) {
        copy_in_guard.run([&]() -> int {
          return GridPointers[j]->TransferSubgridParticles(
              GridPointers, NumberOfGrids, NumberToMove, ParticleCounter1, jstart[j], jend[j],
              SharedList, KeepLocal, ParticlesAreLocal, COPY_IN, TRUE);
        });
      }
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
      if (!copy_in_guard.failed()) {
        copy_in_guard.run([&]() -> int {
          return GridPointers[k]->TransferSubgridStars(GridPointers, NumberOfGrids, StarsToMove,
                                                       kstart[k], kend[k], StarSharedList,
                                                       KeepLocal, ParticlesAreLocal, COPY_IN, TRUE);
        });
      }
    }  // ENDFOR grids
#ifdef _OPENMP
  }  // end omp parallel
#endif
  if (copy_in_guard.check_or_rethrow() == FAIL) {
    ENZO_FAIL("Error in CommunicationTransferSubgridParticles (copy in).\n");
  }

  /*******************************************************************/
  /************** Copy Active Particles back to grids. ***************/
  /*******************************************************************/

  int ap_start = 0;
  int ap_end = 0;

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
