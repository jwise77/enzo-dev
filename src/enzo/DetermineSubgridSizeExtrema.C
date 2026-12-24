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
// OpenMP/MPI balance + tight AMR fill on deep subcycled levels) vs GPU offload
// (SM occupancy, ghost-cell VRAM, fewer launches).
inline constexpr std::int64_t kCpuMinSubgridSize = 512;      // 8^3 (tight deep AMR)
inline constexpr std::int64_t kCpuL1MaxSubgridSize = 16384;  // ~25^3 (high-fill L1)
inline constexpr std::int64_t kCpuMaxSubgridSize = 2048;     // ~12.7^3 (tight AMR L2+)
inline constexpr int kCpuMinSubgridEdge = 4;

inline constexpr std::int64_t kGpuMinSubgridSize = 32768;   // 32^3
inline constexpr std::int64_t kGpuMaxSubgridSize = 262144;  // 64^3 (~48 MiB FP32 / 35 fields)
inline constexpr int kGpuMinSubgridEdge = 12;
inline constexpr int kGpuMaxSubgridEdge = 16;  // guard against over-refining empty volume
}  // namespace

int DetermineSubgridSizeExtrema(std::int64_t NumberOfCells, int level,
                                int MaximumStaticSubgridLevel) {
  if (SubgridSizeAutoAdjust == FALSE)
    return SUCCESS;

  /* Now determine subgrid size parameters separately for GPU vs CPU OpenMP+MPI. */
  const bool gpu_mode = enzo::target::gpu_active();
  const bool is_dynamic = (level > MaximumStaticSubgridLevel);

  const int grids_per_rank =
      gpu_mode ? (is_dynamic ? 8 : 4)
               : (is_dynamic ? enzo::max(2, OptimalSubgridsPerProcessor / 2) : 4);
  const std::int64_t target_units =
      gpu_mode ? static_cast<std::int64_t>(enzo::max(1, NumberOfProcessors))
               : static_cast<std::int64_t>(
                     enzo::max(NumberOfProcessors, enzo::max(1, NumberOfCores / 4)));
  const std::int64_t target_grids =
      enzo::max<std::int64_t>(1, target_units * static_cast<std::int64_t>(grids_per_rank));

  const std::int64_t min_size = gpu_mode ? kGpuMinSubgridSize : kCpuMinSubgridSize;
  const std::int64_t max_size =
      gpu_mode ? kGpuMaxSubgridSize : ((level <= 1) ? kCpuL1MaxSubgridSize : kCpuMaxSubgridSize);
  const int min_edge = gpu_mode ? kGpuMinSubgridEdge : kCpuMinSubgridEdge;

  std::int64_t max_sg = NumberOfCells / target_grids;
  max_sg = enzo::max(min_size, enzo::min(max_size, max_sg));
  MaximumSubgridSize = static_cast<int>(max_sg);

  const double edge_scale = is_dynamic ? 0.25 : 0.1;
  MinimumSubgridEdge =
      enzo::nint<int>(std::cbrt(static_cast<double>(MaximumSubgridSize)) * edge_scale);
  MinimumSubgridEdge += MinimumSubgridEdge % 2;
  MinimumSubgridEdge = enzo::max(MinimumSubgridEdge, min_edge);
  if (gpu_mode) {
    MinimumSubgridEdge = enzo::min(MinimumSubgridEdge, kGpuMaxSubgridEdge);
  }

  if (debug)
    enzo::print("DetermineSGSize({}): MaxSubgridSize = {}, MinSubgridEdge = {}, ncells = {}, "
                "target_grids = {}\n",
                gpu_mode ? "gpu" : "cpu", MaximumSubgridSize, MinimumSubgridEdge, NumberOfCells,
                target_grids);

  return SUCCESS;
}
