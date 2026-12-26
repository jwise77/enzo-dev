/***********************************************************************
/
/  DETERMINE MINIMUM AND MAXIMUM SIZES FOR SUBGRIDS
/
/  written by: John Wise
/  date:       August, 2010
/  modified1:
/
/  PURPOSE:  This is done for every level>0.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdlib.h>
#include <stdio.h>
#include <unistd.h>
#include <string.h>
#include "EnzoTarget.h"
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
#include "CommunicationUtilities.h"

namespace {
// Active-cell subgrid floors/ceilings tuned separately for CPU (L2/L3 cache +
// OpenMP/MPI balance + tight AMR fill on deep subcycled levels, exposed via
// SubgridSizeAutoAdjust{MinCells,MaxCells,CoresPerUnit} and
// OptimalStaticSubgridsPerProcessor) vs GPU offload (SM occupancy, ghost-cell
// VRAM, fewer launches).
inline constexpr int kCpuMinSubgridEdge = 4;

inline constexpr std::int64_t kGpuMinSubgridSize = 8192;    // 20^3 (tight deep AMR, batched GPU)
inline constexpr std::int64_t kGpuMaxSubgridSize = 131072;  // ~51^3
inline constexpr int kGpuMinSubgridEdge = 6;
inline constexpr int kGpuMaxSubgridEdge = 8;  // guard against over-refining empty volume
}  // namespace

/* Adaptively compute MaximumSubgridSize and even MinimumSubgridEdge for
   level > 0 when SubgridSizeAutoAdjust is enabled. Balances per-rank/core
   target grid counts separately for GPU offload vs CPU OpenMP+MPI using
   NumberOfCells, level, and MaximumStaticSubgridLevel. */
int DetermineSubgridSizeExtrema(std::int64_t NumberOfCells, int level,
                                int MaximumStaticSubgridLevel) {
  if (SubgridSizeAutoAdjust == FALSE)
    return SUCCESS;

  /* Now determine subgrid size parameters separately for GPU vs CPU OpenMP+MPI. */
  const bool gpu_mode = enzo::target::gpu_active();
  const bool is_dynamic = (level > MaximumStaticSubgridLevel);

  const int static_grids = enzo::max(1, OptimalStaticSubgridsPerProcessor);
  const int cores_per_unit = enzo::max(1, SubgridSizeAutoAdjustCoresPerUnit);
  const int grids_per_rank =
      gpu_mode ? (is_dynamic ? 8 : static_grids)
               : (is_dynamic ? enzo::max(2, OptimalSubgridsPerProcessor / 2) : static_grids);
  const std::int64_t target_units =
      gpu_mode ? static_cast<std::int64_t>(enzo::max(1, NumberOfProcessors))
               : static_cast<std::int64_t>(
                     enzo::max(NumberOfProcessors, enzo::max(1, NumberOfCores / cores_per_unit)));
  const std::int64_t target_grids =
      enzo::max<std::int64_t>(1, target_units * static_cast<std::int64_t>(grids_per_rank));

  /* Clamp MaximumSubgridSize within GPU or CPU min/max active-cell bounds. */
  const std::int64_t cpu_min_size =
      static_cast<std::int64_t>(enzo::max(1, SubgridSizeAutoAdjustMinCells));
  const std::int64_t min_size = gpu_mode ? kGpuMinSubgridSize : cpu_min_size;
  std::int64_t max_sg = NumberOfCells / target_grids;
  if (gpu_mode) {
    max_sg = enzo::max(min_size, enzo::min(kGpuMaxSubgridSize, max_sg));
  } else if (SubgridSizeAutoAdjustMaxCells > 0) {
    const std::int64_t cpu_max_size =
        enzo::max(min_size, static_cast<std::int64_t>(SubgridSizeAutoAdjustMaxCells));
    max_sg = enzo::max(min_size, enzo::min(cpu_max_size, max_sg));
  } else {
    max_sg = enzo::max(min_size, max_sg);
  }
  max_sg = enzo::min<std::int64_t>(max_sg, std::numeric_limits<int>::max());
  const int min_edge = gpu_mode ? kGpuMinSubgridEdge : kCpuMinSubgridEdge;
  MaximumSubgridSize = static_cast<int>(max_sg);

  /* Derive even MinimumSubgridEdge from cube root of MaximumSubgridSize. */
  const double edge_scale = is_dynamic ? 0.25 : 0.1;
  MinimumSubgridEdge =
      enzo::nint<int>(std::cbrt(static_cast<double>(MaximumSubgridSize)) * edge_scale);
  MinimumSubgridEdge += MinimumSubgridEdge % 2;
  MinimumSubgridEdge = enzo::max(MinimumSubgridEdge, min_edge);
  if (gpu_mode) {
    MinimumSubgridEdge = enzo::min(MinimumSubgridEdge, kGpuMaxSubgridEdge);
  }

  if (debug)
    enzo::print(
        "DetermineSGSize({}): MaxSubgridSize = {}, MinSubgridEdge = {}, ncells = {}, "
        "target_grids = {}\n",
        gpu_mode ? "gpu" : "cpu", MaximumSubgridSize, MinimumSubgridEdge, NumberOfCells,
        target_grids);

  return SUCCESS;
}
