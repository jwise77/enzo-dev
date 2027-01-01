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

#ifdef USE_MPI
#include <mpi.h>
#endif
#include <vector>
#include "performance.h"
#include "ErrorExceptions.h"
#include "EnzoOpenMP.h"
#include "macros_and_parameters.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "CommunicationUtilities.h"
#include "global_data.h"
#include "EnzoCFLHost.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);
int CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
int CosmologyComputeExpansionTimestep(FLOAT time, Real *dtExpansion);

namespace {

int ComputeLevelLocalMinTimeStep(HierarchyEntry *Grids[], int NumberOfGrids, int level,
                                 Real *dtLocalMin) {
  Real dtMin = huge_number;
  if (enzo::target::gpu_active()) {
    dtMin = grid::ComputeTimeStepBatched(Grids, NumberOfGrids, level);
  } else {
    std::vector<grid *> local_grids;
    local_grids.reserve(static_cast<std::size_t>(
        NumberOfProcessors > 1 ? (NumberOfGrids / NumberOfProcessors + 16) : NumberOfGrids));
    for (int grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      grid *gd = Grids[grid1]->GridData;
      if (gd->ReturnProcessorNumber() == MyProcessorNumber) {
        local_grids.push_back(gd);
      }
    }
    const int nloc = static_cast<int>(local_grids.size());
    // Memoize level-wide unit conversions and cosmology expansion once across local grids.
    enzo::hydro::LevelTimeStepCache lvl_cache{};
    if (nloc > 0) {
      lvl_cache.time = local_grids[0]->ReturnTime();
      if (GetUnits(&lvl_cache.density_units, &lvl_cache.length_units, &lvl_cache.temperature_units,
                   &lvl_cache.time_units, &lvl_cache.velocity_units, lvl_cache.time) == SUCCESS) {
        bool cosmo_ok = true;
        if (ComovingCoordinates) {
          if (CosmologyComputeExpansionFactor(lvl_cache.time, &lvl_cache.a, &lvl_cache.dadt) ==
              FAIL) {
            cosmo_ok = false;
          } else if (CosmologyComputeExpansionTimestep(lvl_cache.time, &lvl_cache.dt_expansion) ==
                     SUCCESS) {
            lvl_cache.has_dt_expansion = true;
          }
        }
        lvl_cache.valid = cosmo_ok;
      }
    }
    enzo::hydro::ScopedLevelTimeStepCache cache_guard(lvl_cache);
    enzo_omp::ParallelExceptionGuard exc_guard;
    Real dtGrid = huge_number;
#ifdef _OPENMP
#pragma omp parallel for if (nloc > 1) schedule(dynamic, 1) reduction(min : dtMin) private(dtGrid)
#endif
    for (int grid1 = 0; grid1 < nloc; grid1++) {
      exc_guard.run([&]() -> int {
        dtGrid = local_grids[static_cast<std::size_t>(grid1)]->ComputeTimeStep();
        if (dtGrid < dtMin)
          dtMin = dtGrid;
        return SUCCESS;
      });
    }
    if (exc_guard.check_or_rethrow() == FAIL) {
      return FAIL;
    }
  }
  *dtLocalMin = dtMin;
  return SUCCESS;
}

}  // namespace

// Computes the globally MPI-reduced minimum CFL/physics timestep across all grids on `level`
// without mutating `dtThisLevelSoFar` or per-grid `dtFixed`. Used for post-EvolvePhotons CFL
// re-checks when coupled photo-heating or radiation pressure abruptly shrinks the stable dt.
int ComputeLevelMinTimeStep(HierarchyEntry *Grids[], int NumberOfGrids, int level, Real *dtMinOut) {
  Real dtLocalMin = huge_number;
  if (ComputeLevelLocalMinTimeStep(Grids, NumberOfGrids, level, &dtLocalMin) == FAIL) {
    return FAIL;
  }
  *dtMinOut = CommunicationMinValue(dtLocalMin);
  return SUCCESS;
}

// Computes and assigns the shared integration timestep dtThisLevel (in code time
// units) across all grids at AMR level, enforcing CFL/physics constraints, optional
// dynamic conduction rebuild cadence (dtRebuildHierarchy), and dtLevelAbove sync
// (snapping within 5% to avoid tiny trailing steps). Uses GPU batched evaluation when
// active, else OpenMP over Grids[0..NumberOfGrids-1], then global MPI_MIN reduction.
int SetLevelTimeStep(HierarchyEntry *Grids[], int NumberOfGrids, int level, Real *dtThisLevelSoFar,
                     Real *dtThisLevel, Real dtLevelAbove) {
  Real dtActual;
  int grid1;

  LCAPERF_START("SetLevelTimeStep");  // SetTimeStep()

  if (level == 0) {
    if (*dtThisLevelSoFar > Real(0.0) && *dtThisLevelSoFar < dtLevelAbove) {
      /* Subcycling root level after a post-RT CFL shrink on unigrid runs. */
      Real dtMin = huge_number;
      if (ComputeLevelLocalMinTimeStep(Grids, NumberOfGrids, level, &dtMin) == FAIL) {
        return FAIL;
      }
      dtActual = CommunicationMinValue(dtMin) * RootGridCourantSafetyNumber;
      *dtThisLevel = dtActual;
      if (*dtThisLevelSoFar + *dtThisLevel * Real(1.05) >= dtLevelAbove) {
        *dtThisLevel = dtLevelAbove - *dtThisLevelSoFar;
        *dtThisLevelSoFar = dtLevelAbove;
      } else {
        *dtThisLevelSoFar += *dtThisLevel;
      }
    } else {
      /* For root level, use dtLevelAbove. */
      *dtThisLevel = dtLevelAbove;
      *dtThisLevelSoFar = dtLevelAbove;
      dtActual = dtLevelAbove;
    }
  } else {
    /* Calculate timestep without conduction and get conduction separately later. */

    int my_isotropic_conduction = IsotropicConduction;
    int my_anisotropic_conduction = AnisotropicConduction;
    int dynamic_hierarchy_rebuild = ConductionDynamicRebuildHierarchy &&
                                    level >= ConductionDynamicRebuildMinLevel &&
                                    dtRebuildHierarchy[level] <= 0.0;

    if (dynamic_hierarchy_rebuild) {
      IsotropicConduction = AnisotropicConduction = FALSE;
    }

    /* Compute the minimum timestep for all grids. */

    Real dtMin = huge_number;
    if (ComputeLevelLocalMinTimeStep(Grids, NumberOfGrids, level, &dtMin) == FAIL) {
      return FAIL;
    }
    if (dynamic_hierarchy_rebuild) {
      /* Return conduction parameters to original values. */
      IsotropicConduction = my_isotropic_conduction;
      AnisotropicConduction = my_anisotropic_conduction;

      Real dt_cond_temp;
      Real dt_conduction = huge_number;
      for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
        if (Grids[grid1]->GridData->ComputeConductionTimeStep(dt_cond_temp) == FAIL)
          ENZO_FAIL("Error in ComputeConductionTimeStep.\n");
        dt_conduction = enzo::min(dt_conduction, dt_cond_temp);
      }
      Real dt_pair[2] = {dtMin, dt_conduction};
#ifdef USE_MPI
      CommunicationAllReduceValues(dt_pair, 2, MPI_MIN);
#endif
      *dtThisLevel = dt_pair[0];
      dt_conduction = dt_pair[1] * Real(NumberOfGhostZones);  // for subcycling

      int my_cycle_skip = enzo::max(1, (int)(*dtThisLevel / dt_conduction));
      dtRebuildHierarchy[level] = *dtThisLevel;
      if (debug)
        enzo::print(stderr,
                    "Conduction dt[{}] = {:g}, will rebuild hierarchy in about {} cycles.\n", level,
                    dt_conduction, my_cycle_skip);

      /* Set actual timestep correctly. */
      *dtThisLevel = enzo::min(*dtThisLevel, dt_conduction);
    } else {
      int sole_owner = -1;
      if (NumberOfProcessors > 1 && NumberOfGrids > 0) {
        const int p0 = Grids[0]->GridData->ReturnProcessorNumber();
        bool all_same = true;
        for (grid1 = 1; grid1 < NumberOfGrids; grid1++) {
          if (Grids[grid1]->GridData->ReturnProcessorNumber() != p0) {
            all_same = false;
            break;
          }
        }
        if (all_same && p0 >= 0 && p0 < NumberOfProcessors) {
          sole_owner = p0;
        }
      }
#ifdef USE_MPI
      if (sole_owner >= 0) {
        Real dt_bcast = dtMin;
        MPI_Bcast(&dt_bcast, 1, enzo::mpi_type<Real>(), sole_owner, MPI_COMM_WORLD);
        *dtThisLevel = dt_bcast;
      } else
#endif
      {
        *dtThisLevel = CommunicationMinValue(dtMin);
      }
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
