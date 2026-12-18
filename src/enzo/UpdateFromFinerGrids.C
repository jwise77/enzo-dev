/***********************************************************************
/
/  UPDATE FROM FINER GRIDS (CALLED BY EVOLVE LEVEL)
/
/  written by: Greg Bryan
/  date:       June, 1999
/  modifiedN:  Robert Harkness
/  date:       February, 2008
/
/  PURPOSE:  
/  ======================================================================= 
/  This routines does the flux correction and project for all grids on this
/  level from the list of subgrids. 
/
/  This is part of a collection of routines called by EvolveLevel.
/  These have been optimized for enhanced message passing
/  performance by performing two passes -- one which generates
/  sends and the second which receives them.
/
/  modified: Robert Harkness, December 2007
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif /* USE_MPI */

#include <stdio.h>
#include <algorithm>
#include <utility>
#include <vector>
#include "performance.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "EnzoLevelPipeline.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "communication.h"
#include "CommunicationUtilities.h"

/* function prototypes */

Eint CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                 Eint NumberOfSubgrids[] = NULL, Eint FluxFlag = FALSE,
                                 TopGridData *MetaData = NULL);

#define GRIDS_PER_LOOP 100000

Eint UpdateFromFinerGrids(Eint level, HierarchyEntry *Grids[], Eint NumberOfGrids,
                          Eint NumberOfSubgrids[], fluxes **SubgridFluxesEstimate[],
                          LevelHierarchyEntry *SUBlingList[], TopGridData *MetaData)

{
  LCAPERF_START("UpdateFromFinerGrids");

  Eint grid1, StartGrid, EndGrid;
  HierarchyEntry *NextGrid;
  LevelHierarchyEntry *NextSubgrid;

  LevelHierarchyEntry *NextEntry;

  /* Define a temporary flux holder for the refined fluxes. */

  fluxes SubgridFluxesRefined;
  InitializeFluxes(&SubgridFluxesRefined);

  /* For each grid,
     (a)  project the proper and neighboring subgrids' solutions into 
          this grid (step #18)
     (b)  correct for the difference between this grid's fluxes and the
          subgrid's fluxes. (step #19) */

#ifdef FORCE_MSG_PROGRESS
  CommunicationBarrier();
#endif

  TIME_MSG("UpdateFromFinerGrids");
  LCAPERF_START("GetProjectedBoundaryFluxes");
  {
    enzo_omp::ScopedProfile prof_ufg(enzo_omp::PROF_EL_UFG_FLUX, level);
    for (StartGrid = 0; StartGrid < NumberOfGrids; StartGrid += GRIDS_PER_LOOP) {
      EndGrid = enzo::min(StartGrid + GRIDS_PER_LOOP, NumberOfGrids);

      /* -------------- FIRST PASS ----------------- */

      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      CommunicationReceiveIndex = 0;
      if (NumberOfProcessors > 1 && FluxCorrection) {
        for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
          /* Loop over subgrids for this grid. */

          NextGrid = Grids[grid1]->NextGridNextLevel;
#ifdef USE_MPI
          Eint subgrid = 0;
#endif
          CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;

          while (NextGrid != NULL) {
            /* Project subgrid's refined fluxes to the level of this grid. */

#ifdef USE_MPI
            CommunicationReceiveArgumentInt[0][CommunicationReceiveIndex] = grid1;
            CommunicationReceiveArgumentInt[1][CommunicationReceiveIndex] = subgrid;
            CommunicationReceiveArgumentInt[2][CommunicationReceiveIndex] = 0;
#endif /* USE_MPI */

            NextGrid->GridData->GetProjectedBoundaryFluxes(Grids[grid1]->GridData,
                                                           SubgridFluxesRefined);

            NextGrid = NextGrid->NextGridThisLevel;
#ifdef USE_MPI
            subgrid++;
#endif
          }  // ENDWHILE subgrids

          /* Loop over SUBlings for this grid. */

          NextEntry = SUBlingList[grid1];
          while (NextEntry != NULL) {
            /* make sure this isn't a "proper" subgrid */
            if (NextEntry->GridHierarchyEntry->ParentGrid != Grids[grid1]) {
#ifdef USE_MPI
              // For SUBlings, flag it by setting the third argument
              CommunicationReceiveArgumentInt[0][CommunicationReceiveIndex] = grid1;
              CommunicationReceiveArgumentInt[1][CommunicationReceiveIndex] =
                  NumberOfSubgrids[grid1] - 1;
              CommunicationReceiveArgumentInt[2][CommunicationReceiveIndex] = 1;
#endif /* USE_MPI */

              NextEntry->GridData->GetProjectedBoundaryFluxes(Grids[grid1]->GridData,
                                                              SubgridFluxesRefined);

            }  // ENDIF not proper subgrid
            NextEntry = NextEntry->NextGridThisLevel;
          }  // ENDWHILE SUBlings

        }  // ENDFOR grids
      }

      /* -------------- SECOND PASS ----------------- */

      CommunicationDirection = COMMUNICATION_SEND;

      if (FluxCorrection) {
        /* Step A (master thread): issue cross-rank MPI flux sends immediately. */
        std::vector<Eint> local_flux_grids;
        local_flux_grids.reserve(EndGrid - StartGrid);
        for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
          const Eint parent_proc = Grids[grid1]->GridData->ReturnProcessorNumber();
          if (parent_proc == MyProcessorNumber) {
            local_flux_grids.push_back(grid1);
          }
          if (NumberOfProcessors > 1) {
            NextGrid = Grids[grid1]->NextGridNextLevel;
            while (NextGrid != NULL) {
              const Eint child_proc = NextGrid->GridData->ReturnProcessorNumber();
              if (child_proc != parent_proc && child_proc == MyProcessorNumber) {
                NextGrid->GridData->GetProjectedBoundaryFluxes(Grids[grid1]->GridData,
                                                               SubgridFluxesRefined);
              }
              NextGrid = NextGrid->NextGridThisLevel;
            }
            NextEntry = SUBlingList[grid1];
            while (NextEntry != NULL) {
              if (NextEntry->GridHierarchyEntry->ParentGrid != Grids[grid1]) {
                const Eint sub_proc = NextEntry->GridData->ReturnProcessorNumber();
                if (sub_proc != parent_proc && sub_proc == MyProcessorNumber) {
                  NextEntry->GridData->GetProjectedBoundaryFluxes(Grids[grid1]->GridData,
                                                                  SubgridFluxesRefined);
                }
              }
              NextEntry = NextEntry->NextGridThisLevel;
            }
          }
        }

        /* Step B (OpenMP parallel across local parent grids, or batched GPU level pass):
           process all local subgrids and local SUBlings concurrently while MPI fluxes are in flight. */
        const Eint nloc_flux = static_cast<Eint>(local_flux_grids.size());
        const bool use_gpu_ufg = enzo::level::LevelPipeline::DeviceOffloadActive();
        bool gpu_ufg_done = false;
        if (use_gpu_ufg && nloc_flux > 0) {
          gpu_ufg_done = enzo::level::LevelPipeline::UpdateFromFinerGridsFluxLevelDevice(
              Grids, local_flux_grids.data(), nloc_flux, NumberOfSubgrids, SubgridFluxesEstimate,
              SUBlingList, MetaData);
        }
        if (!gpu_ufg_done) {
#ifdef _OPENMP
#pragma omp parallel for if (nloc_flux > 1 && !use_gpu_ufg) schedule(dynamic, 1)
#endif
          for (Eint idx = 0; idx < nloc_flux; idx++) {
            Eint g1 = local_flux_grids[idx];
            fluxes LocalFluxRefined;
            InitializeFluxes(&LocalFluxRefined);
            HierarchyEntry *LocNextGrid = Grids[g1]->NextGridNextLevel;
            Eint loc_sub = 0;
            while (LocNextGrid != NULL) {
              if (LocNextGrid->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
                LocNextGrid->GridData->GetProjectedBoundaryFluxes(Grids[g1]->GridData,
                                                                  LocalFluxRefined);
                Grids[g1]->GridData->CorrectForRefinedFluxes(
                    SubgridFluxesEstimate[g1][loc_sub], &LocalFluxRefined,
                    SubgridFluxesEstimate[g1][NumberOfSubgrids[g1] - 1], FALSE, MetaData);
              }
              LocNextGrid = LocNextGrid->NextGridThisLevel;
              loc_sub++;
            }
            LevelHierarchyEntry *LocNextEntry = SUBlingList[g1];
            while (LocNextEntry != NULL) {
              if (LocNextEntry->GridHierarchyEntry->ParentGrid != Grids[g1] &&
                  LocNextEntry->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
                LocNextEntry->GridData->GetProjectedBoundaryFluxes(Grids[g1]->GridData,
                                                                   LocalFluxRefined);
                Grids[g1]->GridData->CorrectForRefinedFluxes(
                    SubgridFluxesEstimate[g1][NumberOfSubgrids[g1] - 1], &LocalFluxRefined,
                    SubgridFluxesEstimate[g1][NumberOfSubgrids[g1] - 1], TRUE, MetaData);
              }
              LocNextEntry = LocNextEntry->NextGridThisLevel;
            }
            DeleteFluxes(&LocalFluxRefined);
          }
        }
      }

      /* -------------- THIRD PASS ----------------- */

      if (NumberOfProcessors > 1)
        CommunicationReceiveHandler(SubgridFluxesEstimate, NumberOfSubgrids, FALSE, MetaData);

    }  // ENDFOR grid batches
  }
  LCAPERF_STOP("GetProjectedBoundaryFluxes");

  /************************************************************************
    (b) correct for the difference between this grid's fluxes and the
        subgrid's fluxes. (step #19) 
  ************************************************************************/

  TIME_MSG("Projecting solution to parent");
  LCAPERF_START("ProjectSolutionToParentGrid");
  {
    enzo_omp::ScopedProfile prof_ufg(enzo_omp::PROF_EL_UFG_PROJ, level);
    for (StartGrid = 0; StartGrid < NumberOfGrids; StartGrid += GRIDS_PER_LOOP) {
      EndGrid = enzo::min(StartGrid + GRIDS_PER_LOOP, NumberOfGrids);

      /* -------------- FIRST PASS ----------------- */

      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      CommunicationReceiveIndex = 0;
      if (NumberOfProcessors > 1) {
        for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
          /* Loop over subgrids for this grid: replace solution. */

          CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
          NextGrid = Grids[grid1]->NextGridNextLevel;
          while (NextGrid != NULL) {
            /* Project the subgrid solution into this grid. */

            NextGrid->GridData->ProjectSolutionToParentGrid(*Grids[grid1]->GridData);
            NextGrid = NextGrid->NextGridThisLevel;
          }  // ENDWHILE subgrids
        }  // ENDFOR grids
      }

      /* -------------- SECOND PASS ----------------- */

      CommunicationDirection = COMMUNICATION_SEND;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      {
        /* Step A (master thread): issue cross-rank MPI parent projections immediately. */
        std::vector<Eint> local_proj_grids;
        std::vector<std::pair<Eint, grid *>> local_proj_pairs;
        local_proj_grids.reserve(EndGrid - StartGrid);
        for (grid1 = StartGrid; grid1 < EndGrid; grid1++) {
          if (Grids[grid1]->NextGridNextLevel == NULL)
            continue;
          const Eint parent_proc = Grids[grid1]->GridData->ReturnProcessorNumber();
          if (parent_proc == MyProcessorNumber) {
            local_proj_grids.push_back(grid1);
            if (!UseMHDCT) {
              NextGrid = Grids[grid1]->NextGridNextLevel;
              while (NextGrid != NULL) {
                if (NextGrid->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
                  local_proj_pairs.emplace_back(grid1, NextGrid->GridData);
                }
                NextGrid = NextGrid->NextGridThisLevel;
              }
            }
          }
          if (NumberOfProcessors > 1) {
            NextGrid = Grids[grid1]->NextGridNextLevel;
            while (NextGrid != NULL) {
              const Eint child_proc = NextGrid->GridData->ReturnProcessorNumber();
              if (child_proc != parent_proc && child_proc == MyProcessorNumber) {
                NextGrid->GridData->ProjectSolutionToParentGrid(*Grids[grid1]->GridData);
              }
              NextGrid = NextGrid->NextGridThisLevel;
            }
          }
        }
        /* Step B (OpenMP parallel): proper subgrids project onto strictly disjoint parent
         cell boxes when !UseMHDCT, so flatten all (parent, subgrid) pairs to saturate
         threads even on few-parent levels (e.g., Level_00 and Level_04). */
        if (!UseMHDCT) {
          const Eint npairs = static_cast<Eint>(local_proj_pairs.size());
          const bool use_gpu_proj = enzo::level::LevelPipeline::DeviceOffloadActive();
          if (use_gpu_proj && npairs > 0) {
            std::vector<grid *> proj_parents(static_cast<std::size_t>(npairs));
            std::vector<grid *> proj_subs(static_cast<std::size_t>(npairs));
            for (Eint idx = 0; idx < npairs; ++idx) {
              proj_parents[static_cast<std::size_t>(idx)] =
                  Grids[local_proj_pairs[static_cast<std::size_t>(idx)].first]->GridData;
              proj_subs[static_cast<std::size_t>(idx)] =
                  local_proj_pairs[static_cast<std::size_t>(idx)].second;
            }
            if (grid::ProjectSolutionToParentGridBatch(proj_parents.data(), proj_subs.data(),
                                                       npairs) == FAIL) {
              ENZO_FAIL("Error in grid::ProjectSolutionToParentGridBatch.");
            }
          } else {
            if (npairs > 1) {
              std::sort(local_proj_pairs.begin(), local_proj_pairs.end(),
                        [](const std::pair<Eint, grid *> &a, const std::pair<Eint, grid *> &b) {
                          return a.second->GetActiveSize() > b.second->GetActiveSize();
                        });
            }
#ifdef _OPENMP
#pragma omp parallel for if (npairs > 1) schedule(dynamic, 1)
#endif
            for (Eint idx = 0; idx < npairs; idx++) {
              const Eint g1 = local_proj_pairs[idx].first;
              grid *sub = local_proj_pairs[idx].second;
              sub->ProjectSolutionToParentGrid(*Grids[g1]->GridData);
            }
          }
        } else {
          const Eint nloc_proj = static_cast<Eint>(local_proj_grids.size());
          [[maybe_unused]] const bool use_gpu_proj =
              enzo::level::LevelPipeline::DeviceOffloadActive();
#ifdef _OPENMP
#pragma omp parallel for if (nloc_proj > 1 && !use_gpu_proj) schedule(dynamic, 1)
#endif
          for (Eint idx = 0; idx < nloc_proj; idx++) {
            Eint g1 = local_proj_grids[idx];
            HierarchyEntry *LocNextGrid = Grids[g1]->NextGridNextLevel;
            while (LocNextGrid != NULL) {
              if (LocNextGrid->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
                LocNextGrid->GridData->ProjectSolutionToParentGrid(*Grids[g1]->GridData);
              }
              LocNextGrid = LocNextGrid->NextGridThisLevel;
            }
          }
        }
      }

      /* -------------- THIRD PASS ----------------- */

      if (NumberOfProcessors > 1)
        CommunicationReceiveHandler();

    }  // ENDFOR grid batches
  }
  LCAPERF_STOP("ProjectSolutionToParentGrid");

  /* -------------- Face Projection.  Still with blocking receive. ----------------- */

  if (UseMHDCT) {
    CommunicationDirection = COMMUNICATION_SEND;

    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      NextSubgrid = SUBlingList[grid1];
      while (NextSubgrid != NULL) {
        if (NextSubgrid->GridData->MHD_ProjectFace(*Grids[grid1]->GridData,
                                                   MetaData->LeftFaceBoundaryCondition,
                                                   MetaData->RightFaceBoundaryCondition) == FAIL)
          ENZO_FAIL("Error in grid->MHD_ProjectFace, Send Pass.");

        NextSubgrid = NextSubgrid->NextGridThisLevel;
      }
    }
    CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      NextSubgrid = SUBlingList[grid1];
      while (NextSubgrid != NULL) {
        if (NextSubgrid->GridData->MHD_ProjectFace(*Grids[grid1]->GridData,
                                                   MetaData->LeftFaceBoundaryCondition,
                                                   MetaData->RightFaceBoundaryCondition) == FAIL)
          ENZO_FAIL("Error in grid->MHD_ProjectFace, Receive Pass.");

        NextSubgrid = NextSubgrid->NextGridThisLevel;
      }
    }  //2nd grid loop
  }  //MHD Used

#ifdef FORCE_MSG_PROGRESS
  CommunicationBarrier();
#endif

  CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

  LCAPERF_STOP("UpdateFromFinerGrids");
  return SUCCESS;
}
