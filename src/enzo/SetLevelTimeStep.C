/***********************************************************************
/
/  SET THE TIMESTEP FOR A LEVEL
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Matthew Turk, split off
/  date:       June 2009
/
/  PURPOSE:
/       Determine the timestep for this iteration of the loop.
/
************************************************************************/

#include "performance.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "CommunicationUtilities.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"

Eint SetLevelTimeStep(HierarchyEntry *Grids[], Eint NumberOfGrids, Eint level,
                      Real *dtThisLevelSoFar, Real *dtThisLevel, Real dtLevelAbove) {
  Real dtGrid, dtActual;
  Eint grid1;

  LCAPERF_START("SetLevelTimeStep");  // SetTimeStep()

  if (level == 0) {
    /* For root level, use dtLevelAbove. */

    *dtThisLevel = dtLevelAbove;
    *dtThisLevelSoFar = dtLevelAbove;
    dtActual = dtLevelAbove;

  } else {
    /* Calculate timestep without conduction and get conduction separately later. */

    Eint my_isotropic_conduction = IsotropicConduction;
    Eint my_anisotropic_conduction = AnisotropicConduction;
    Eint dynamic_hierarchy_rebuild = ConductionDynamicRebuildHierarchy &&
                                     level >= ConductionDynamicRebuildMinLevel &&
                                     dtRebuildHierarchy[level] <= 0.0;

    if (dynamic_hierarchy_rebuild) {
      IsotropicConduction = AnisotropicConduction = FALSE;
    }

    /* Compute the minimum timestep for all grids. */

    Real dtMin = huge_number;
    if (enzo::target::gpu_active()) {
      dtMin = grid::ComputeTimeStepBatched(Grids, NumberOfGrids, level);
    } else {
#ifdef _OPENMP
#pragma omp parallel for if (NumberOfGrids > 1) schedule(dynamic, 1) \
    reduction(min : dtMin) private(dtGrid)
#endif
      for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
        dtGrid = Grids[grid1]->GridData->ComputeTimeStep();
        if (dtGrid < dtMin)
          dtMin = dtGrid;
      }
    }
    *dtThisLevel = CommunicationMinValue(dtMin);

    /* Compute conduction timestep and use to set the number 
       of iterations without rebuiding the hierarchy. */

    if (dynamic_hierarchy_rebuild) {
      /* Return conduction parameters to original values. */
      IsotropicConduction = my_isotropic_conduction;
      AnisotropicConduction = my_anisotropic_conduction;

      Real dt_conduction;
      Real dt_cond_temp;
      dt_conduction = huge_number;
      for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
        if (Grids[grid1]->GridData->ComputeConductionTimeStep(dt_cond_temp) == FAIL)
          ENZO_FAIL("Error in ComputeConductionTimeStep.\n");
        dt_conduction = enzo::min(dt_conduction, dt_cond_temp);
      }
      dt_conduction = CommunicationMinValue(dt_conduction);
      dt_conduction *= Real(NumberOfGhostZones);  // for subcycling

      Eint my_cycle_skip = enzo::max(1, (Eint)(*dtThisLevel / dt_conduction));
      dtRebuildHierarchy[level] = *dtThisLevel;
      if (debug)
        enzo::print(stderr,
                    "Conduction dt[{}] = {:g}, will rebuild hierarchy in about {} cycles.\n", level,
                    dt_conduction, my_cycle_skip);

      /* Set actual timestep correctly. */
      *dtThisLevel = enzo::min(*dtThisLevel, dt_conduction);
    }

    dtActual = *dtThisLevel;

#ifdef USE_DT_LIMIT

    //    dtLimit = LevelZeroDeltaT/(4.0)/POW(RefineBy,level);

    dtLimit = 0.5 / (4.0) / enzo::pow(2.0, level);

    if (dtActual < dtLimit)
      *dtThisLevel = dtLimit;

#endif

    /* Advance dtThisLevelSoFar (don't go over dtLevelAbove). */

    if (*dtThisLevelSoFar + *dtThisLevel * 1.05 >= dtLevelAbove) {
      *dtThisLevel = dtLevelAbove - *dtThisLevelSoFar;
      *dtThisLevelSoFar = dtLevelAbove;
    } else
      *dtThisLevelSoFar += *dtThisLevel;
  }

  if (debug)
    enzo::print("Level[{}]: dt = {:g}  {:g} ({:g}/{:g})\n", level, *dtThisLevel, dtActual,
                *dtThisLevelSoFar, dtLevelAbove);

  /* Set all grid's timestep to this minimum dt. */

  for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
    Grids[grid1]->GridData->SetTimeStep(*dtThisLevel);

  LCAPERF_STOP("SetLevelTimeStep");  // SetTimeStep()
  return SUCCESS;
}
