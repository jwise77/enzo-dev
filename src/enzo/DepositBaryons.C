/***********************************************************************
/
/  DEPOSIT BARYONS IN THIS GRID AND ALL SUBGRIDS INTO
/      GRAVITATINGMASSFIELD IN THIS GRID
/
/  written by: Greg Bryan
/  date:       March, 1999
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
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

/* function prototypes */

bool g_enzo_atomic_deposit_baryons = false;

int DepositBaryonsChildren(HierarchyEntry *DepositGrid, HierarchyEntry *Grid, FLOAT Time);

/*
 * DepositBaryons
 *
 * Purpose & pipeline role:
 *   Deposits baryon mass from `Grid` and its entire descendant subgrid subtree
 *   into `Grid->GridData`'s `GravitatingMassField` (GMF) at fractional timestep
 *   offset `When` (e.g., `When = 0.5` for midpoint gravity during `EvolveLevel`).
 *
 * Refinement masking & hybrid parallelization:
 *   Marks coarse cells covered by child grids using `ZeroSolutionUnderSubgrid`
 *   before depositing so refined zones are replaced by subgrid contributions.
 *   When `Grid` is local, `CommunicationDirection` is `SEND` or `SEND_RECEIVE`,
 *   outer OpenMP is inactive, and `inner_threads() > 1`, descendant grids are
 *   flattened via DFS so local descendants deposit concurrently via OpenMP with
 *   atomic GMF accumulation (`g_enzo_atomic_deposit_baryons`).
 *
 * Algorithm steps:
 *   Step 1: Compute target epoch `TimeMidStep = Time + When * dt` (code time)
 *           and mask coarse cells covered by direct children.
 *   Step 2: Deposit `Grid`'s own baryon mass into its GMF.
 *   Step 3: Deposit descendant subgrids via flattened local-parallel /
 *           remote-serial passes or recursive `DepositBaryonsChildren`.
 *
 * MPI & OpenMP invariants:
 *   Cross-rank descendants execute serially on the master thread prior to the
 *   OpenMP region; `g_enzo_atomic_deposit_baryons` is active only across the
 *   `ndesc >= 4` parallel loop.
 */
int DepositBaryons(HierarchyEntry *Grid, FLOAT When) {
  // Step 1: Compute target epoch (Time + When * dt) and mask direct children.

  FLOAT TimeMidStep = Grid->GridData->ReturnTime() + When * Grid->GridData->ReturnTimeStep();

  if (CommunicationDirection == COMMUNICATION_SEND ||
      CommunicationDirection == COMMUNICATION_SEND_RECEIVE) {
    /* Set the under_subgrid field (indicating if a cell is refined or not)
       on this grid. */
    HierarchyEntry *Temp = Grid->NextGridNextLevel;
    Grid->GridData->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD);
    while (Temp != NULL) {
      Grid->GridData->ZeroSolutionUnderSubgrid(Temp->GridData, ZERO_UNDER_SUBGRID_FIELD);
      Temp = Temp->NextGridThisLevel;
    }

  }  // end: (CommunicationDirection != SEND || SEND_RECEIVE)

  // Step 2: Deposit this grid's own baryon mass into its GravitatingMassField.

  if (Grid->GridData->DepositBaryons(Grid->GridData, TimeMidStep) == FAIL) {
    ENZO_FAIL("Error in grid->DepositBaryons.\n");
  }

  // Step 3: Deposit descendant subgrids at TimeMidStep, flattening local
  // descendants for atomic OpenMP GMF accumulation when inner threads exist.

  if (Grid->NextGridNextLevel != NULL) {
    const bool can_parallel_desc = (Grid->GridData->ReturnProcessorNumber() == MyProcessorNumber &&
                                    (CommunicationDirection == COMMUNICATION_SEND ||
                                     CommunicationDirection == COMMUNICATION_SEND_RECEIVE) &&
                                    enzo_omp::inner_threads() > 1 && !enzo_omp::in_parallel());
    if (can_parallel_desc) {
      // Partition descendants via DFS into local (OpenMP) and remote (MPI) lists.
      std::vector<HierarchyEntry *> local_desc;
      std::vector<HierarchyEntry *> remote_desc;
      local_desc.reserve(128);
      std::vector<HierarchyEntry *> stack;
      stack.push_back(Grid->NextGridNextLevel);
      while (!stack.empty()) {
        HierarchyEntry *cur = stack.back();
        stack.pop_back();
        if (cur->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
          local_desc.push_back(cur);
        } else {
          remote_desc.push_back(cur);
        }
        if (cur->NextGridThisLevel != NULL)
          stack.push_back(cur->NextGridThisLevel);
        if (cur->NextGridNextLevel != NULL)
          stack.push_back(cur->NextGridNextLevel);
      }
      // Deposit cross-rank descendants serially on master before OpenMP work.
      for (HierarchyEntry *cur : remote_desc) {
        if (CommunicationDirection == COMMUNICATION_SEND ||
            CommunicationDirection == COMMUNICATION_SEND_RECEIVE) {
          cur->GridData->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD, 1.0, FALSE, TRUE);
          for (HierarchyEntry *sub = cur->NextGridNextLevel; sub != NULL;
               sub = sub->NextGridThisLevel) {
            cur->GridData->ZeroSolutionUnderSubgrid(sub->GridData, ZERO_UNDER_SUBGRID_FIELD, 1.0,
                                                    FALSE, TRUE);
          }
        }
        if (cur->GridData->DepositBaryons(Grid->GridData, TimeMidStep) == FAIL) {
          ENZO_FAIL("Error in remote DepositBaryonsChildren.\n");
        }
      }
      // Use atomic GMF updates in parallel when >= 4 local descendants exist.
      const int ndesc = static_cast<int>(local_desc.size());
      if (ndesc >= 4) {
        g_enzo_atomic_deposit_baryons = true;
        int desc_failed = FALSE;
        enzo_omp::ParallelExceptionGuard desc_exc;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
        for (int di = 0; di < ndesc; di++) {
          desc_exc.run([&]() -> int {
            HierarchyEntry *cur = local_desc[di];
            cur->GridData->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD, 1.0, FALSE,
                                                    TRUE);
            for (HierarchyEntry *sub = cur->NextGridNextLevel; sub != NULL;
                 sub = sub->NextGridThisLevel) {
              cur->GridData->ZeroSolutionUnderSubgrid(sub->GridData, ZERO_UNDER_SUBGRID_FIELD, 1.0,
                                                      FALSE, TRUE);
            }
            if (cur->GridData->DepositBaryons(Grid->GridData, TimeMidStep) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
              desc_failed = TRUE;
              return FAIL;
            }
            return SUCCESS;
          });
        }
        g_enzo_atomic_deposit_baryons = false;
        if (desc_exc.check_or_rethrow() == FAIL || desc_failed) {
          ENZO_FAIL("Error in parallel DepositBaryonsChildren.\n");
        }
      } else {
        // Serial fallback when fewer than 4 local descendants are present.
        for (HierarchyEntry *cur : local_desc) {
          cur->GridData->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD, 1.0, FALSE, TRUE);
          for (HierarchyEntry *sub = cur->NextGridNextLevel; sub != NULL;
               sub = sub->NextGridThisLevel) {
            cur->GridData->ZeroSolutionUnderSubgrid(sub->GridData, ZERO_UNDER_SUBGRID_FIELD, 1.0,
                                                    FALSE, TRUE);
          }
          if (cur->GridData->DepositBaryons(Grid->GridData, TimeMidStep) == FAIL) {
            ENZO_FAIL("Error in DepositBaryonsChildren.\n");
          }
        }
      }
    } else {
      // Recursive fallback for receive phase, single-thread, or nested OpenMP.
      if (DepositBaryonsChildren(Grid, Grid->NextGridNextLevel, TimeMidStep) == FAIL) {
        ENZO_FAIL("Error in DepositBaryonsChildren.\n");
      }
    }
  }

  return SUCCESS;
}

// Recursively traverses sibling and child grids starting at `Grid`, masking
// refined cells under subgrids and depositing baryon mass into `DepositGrid`'s
// GravitatingMassField at `DepositTime` (code time units).
int DepositBaryonsChildren(HierarchyEntry *DepositGrid, HierarchyEntry *Grid, FLOAT DepositTime) {
  /* Set the field indicating if a cell is refined or not. */

  if (CommunicationDirection == COMMUNICATION_SEND ||
      CommunicationDirection == COMMUNICATION_SEND_RECEIVE) {
    HierarchyEntry *Temp = Grid->NextGridNextLevel;
    Grid->GridData->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD, 1.0, FALSE, TRUE);
    while (Temp != NULL) {
      Grid->GridData->ZeroSolutionUnderSubgrid(Temp->GridData, ZERO_UNDER_SUBGRID_FIELD, 1.0, FALSE,
                                               TRUE);
      Temp = Temp->NextGridThisLevel;
    }
  }

  /* Deposit baryons in Grid into DepositGrid at the given time. */

  if (Grid->GridData->DepositBaryons(DepositGrid->GridData, DepositTime) == FAIL) {
    ENZO_FAIL("Error in grid->DepositBaryons.\n");
  }

  /* Next grid on this level. */

  if (Grid->NextGridThisLevel != NULL)
    if (DepositBaryonsChildren(DepositGrid, Grid->NextGridThisLevel, DepositTime) == FAIL) {
      ENZO_FAIL("Error in DepositBaryonsChildren(1).\n");
    }

  /* Recursively deposit baryons in children. */

  if (Grid->NextGridNextLevel != NULL)
    if (DepositBaryonsChildren(DepositGrid, Grid->NextGridNextLevel, DepositTime) == FAIL) {
      ENZO_FAIL("Error in DepositBaryonsChildren(2).\n");
    }

  return SUCCESS;
}
