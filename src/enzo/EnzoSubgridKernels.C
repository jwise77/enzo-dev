/***********************************************************************
/
/  SHARED SUBGRID ACCRETION, SPHERICAL FEEDBACK, AND JET KERNELS
/
/  Standalone translation unit verifying EnzoSubgridKernels.h compiles
/  cleanly without precompiled headers and hosting grid-level wrappers.
/
************************************************************************/

#include "EnzoSubgridKernels.h"

namespace enzo {
namespace subgrid {

Real ComputeGridCellVolume(Eint grid_rank, const FLOAT *const cell_width[MAX_DIMENSION]) {
  Real cell_volume = static_cast<Real>(1.0);
  for (Eint dim = 0; dim < grid_rank; dim++) {
    cell_volume *= static_cast<Real>(cell_width[dim][0]);
  }
  return cell_volume;
}

}  // namespace subgrid
}  // namespace enzo
