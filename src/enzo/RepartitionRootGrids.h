/***********************************************************************
/
/  RESTART-TIME LEVEL-0 ROOT GRID REPARTITIONING (HDF5 HYPERSLABS)
/
/  PURPOSE:
/    Determines an isotropic optimal Level-0 root-grid factorization
/    separately for GPU offload vs CPU OpenMP+MPI runs, constructs the
/    new Level-0 hierarchy, reads intersecting baryon fields directly via
/    HDF5 hyperslabs from on-disk Level-0 files, routes Level-0 particles
/    to the owning new root grids, and splits any Level-1 grids that
/    straddle a newly introduced Level-0 cut plane.
/
************************************************************************/

#ifndef ENZO_REPARTITION_ROOT_GRIDS_H_
#define ENZO_REPARTITION_ROOT_GRIDS_H_

#include <string>

#include "macros_and_parameters.h"

struct HierarchyEntry;
struct TopGridData;
class ExternalBoundary;
class grid;

namespace enzo::io {

struct DiskRootGridMeta {
  int grid_id = 0;
  int old_task = 0;
  int rank = 3;
  int dims[MAX_DIMENSION] = {0, 0, 0};
  int start[MAX_DIMENSION] = {0, 0, 0};
  int end[MAX_DIMENSION] = {0, 0, 0};
  int nbf = 0;
  int field_type[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  int npart = 0;
  FLOAT left[MAX_DIMENSION] = {0, 0, 0};
  FLOAT right[MAX_DIMENSION] = {0, 0, 0};
  std::string data_filename;
};

// Fail fast via ENZO_VFAIL if RepartitionRootGridsOnRestart is enabled alongside
// CheckpointRestart == TRUE, unsupported MHD-CT face fields, active particles, or
// ParticleIOFormat != 0.
void ValidateRepartitionRootGridsConfig(grid *g = nullptr);

// Clear cached on-disk Level-0 metadata before starting a hierarchy read.
void ClearDiskRootGridMetadata() noexcept;

// Record the resolved BaryonFileName/DataFilename read by Group_ReadGrid when ReadData=FALSE.
void SetPendingRootGridFilename(const char *filename);

// Record on-disk Level-0 metadata read with ReadData = FALSE.
void RecordDiskRootGridMetadata(int grid_id, int old_task, grid *g, const char *data_filename);

// Choose an isotropic (nx, ny, nz) factorization of top_dims[0..2] whose
// product is closest to target_grids = units * grids_per_unit.
void ComputeOptimalRootGridLayout(const int top_dims[3], bool gpu_mode, int nprocs, int ncores,
                                  int optimal_per_unit, int out_layout[3]) noexcept;

// Build the new Level-0 grid chain, read HDF5 hyperslabs from cached on-disk
// Level-0 files, route particles, and split any Level-1 grids straddling new
// Level-0 cut planes. Returns SUCCESS or FAIL.
int RepartitionRootGridsFromDiskMetadata(HierarchyEntry *TopGrid, TopGridData &MetaData,
                                         ExternalBoundary *Exterior);

}  // namespace enzo::io

#endif  // ENZO_REPARTITION_ROOT_GRIDS_H_
