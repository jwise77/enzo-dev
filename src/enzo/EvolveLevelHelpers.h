/***********************************************************************
/
/  EVOLVE LEVEL HELPER DECLARATIONS
/
/  PURPOSE:
/    Helper routines supporting EvolveLevel(): hydro stage dispatch,
/    GPU inactive old-field VRAM pressure eviction, ancestor hierarchy
/    rebuild prediction, and optional problem event hooks.
/
************************************************************************/

#ifndef ENZO_EVOLVE_LEVEL_HELPERS_H_
#define ENZO_EVOLVE_LEVEL_HELPERS_H_

#include <cstddef>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"

#ifdef NEW_PROBLEM_TYPES
#include "EventHooks.h"
#else
void RunEventHooks(const char *event_name, HierarchyEntry *Grid[], TopGridData &MetaData);
#endif

// Returns true when `method` uses Runge-Kutta multi-stage time integration.
inline bool IsRungeKuttaHydro(int method) noexcept {
  return method == HD_RK || method == MHD_RK;
}

// Overload including CT_Method so MHD_Li with UCT/4th-order CT routes through the RK engine.
inline bool IsRungeKuttaHydro(int method, int ct_method) noexcept {
  return method == HD_RK || method == MHD_RK || enzo::hydro::is_rk_uct_mhd(method, ct_method);
}

// Advances a single grid through one flat or Runge-Kutta hydro/MHD stage
// (including stage-1 non-ideal MHD and viscosity source terms).
void AdvanceGridHydroStage(grid *this_grid, int stage, int cycle_number, fluxes *subgrid_fluxes[],
                           int num_subgrids, int level, ExternalBoundary *Exterior);

// Evicts inactive OldBaryonField / OldAccel device slabs on `target_level` to
// reclaim GPU VRAM under memory pressure (lossless D2H spillover when
// `discard_device == false`, or immediate discard at level subcycle exit).
void EvictInactiveLevelOldFields(LevelHierarchyEntry *LevelArray[], int target_level,
                                 bool discard_device, std::size_t min_level_bytes);

// Returns true if a coarser ancestor level `a < level` will immediately invoke
// RebuildHierarchy(a) once EvolveLevel(level) returns.
bool AncestorWillRebuildHierarchy(int level) noexcept;

#endif  // ENZO_EVOLVE_LEVEL_HELPERS_H_
