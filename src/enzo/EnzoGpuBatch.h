#ifndef ENZO_GPU_BATCH_H_
#define ENZO_GPU_BATCH_H_

#include "macros_and_parameters.h"
#include "typedefs.h"

struct HierarchyEntry;
struct LevelHierarchyEntry;
struct SiblingGridList;
struct TopGridData;
struct fluxes;
class grid;
class ProtoSubgrid;

struct EnzoGpuBatch {
  /* Batched GPU RebuildHierarchy::FindSubgrids (Methods 2/4/6/8 + FlagBufferZones + StaticRegions).
     Returns true if handled on GPU, false to fall back to the host FindSubgrids path. */
  static bool FindSubgridsLevelDevice(HierarchyEntry *Grids[], Eint count, Eint level,
                                      Eint &TotalFlaggedCells, Eint &FlaggedGrids);

  /* Populate a ProtoSubgrid's active GridFlaggingField directly from a compact 1-byte active mask. */
  static void InitProtoSubgridFromMask(ProtoSubgrid *ps, const grid *g, const std::uint8_t *mask);
};

#endif  // ENZO_GPU_BATCH_H_
