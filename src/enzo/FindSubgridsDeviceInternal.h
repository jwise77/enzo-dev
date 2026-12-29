/***********************************************************************
/
/  INTERNAL TYPES FOR BATCHED GPU FIND-SUBGRIDS WAVE-BFS & SUBTREE SPLIT
/
/  PURPOSE:
/    Shared POD descriptors and entry-point declarations connecting
/    FindSubgridsDevice.C (cell flagging + buffer zones) with
/    FindSubgridsSubtreeDevice.C (wave-BFS signature projection, 1-warp
/    device subtree completion, and parallel HierarchyEntry creation).
/
************************************************************************/

#ifndef ENZO_FIND_SUBGRIDS_DEVICE_INTERNAL_H_
#define ENZO_FIND_SUBGRIDS_DEVICE_INTERNAL_H_

#include <cstddef>
#include <cstdint>
#include <vector>

#include "EnzoTarget.h"
#include "graph/RhDeviceKernels.h"
#include "macros_and_parameters.h"

struct HierarchyEntry;
namespace enzo::amr {
struct LevelFlaggingAndNestingPlan;
struct LocalBox3D;
}  // namespace enzo::amr

namespace enzo::amr::subgrid_detail {

ENZO_BEGIN_DECLARE_TARGET
inline constexpr int kMaxGpuStaticBoxes = MAX_STATIC_REGIONS;
inline constexpr int kMaxTeamSigInts = 1536;
inline constexpr int kMaxGpuSubtreeSigInts = 128;
inline constexpr int kMaxGpuSubtreeAxisDim = 64;
inline constexpr int kMaxGpuSubtreeNodes = 16;
ENZO_END_DECLARE_TARGET

struct StaticBoxDesc {
  int lo[3] = {0, 0, 0};
  int hi[3] = {0, 0, 0};
};

using FlagGridDesc = enzo::rh_dev::FlagGridDesc;

struct GpuProtoBoxDesc {
  std::size_t act_off = 0;
  int p_nx = 1;
  int p_aplane = 1;
  int lo0 = 0, lo1 = 0, lo2 = 0;
  int dim0 = 1, dim1 = 1, dim2 = 1;
  int sig_off0 = 0, sig_off1 = 0, sig_off2 = 0;
  int num_teams = 1;
};

struct GpuSubtreeNode {
  std::size_t act_off = 0;
  int p_nx = 1;
  int p_aplane = 1;
  int parent_k = 0;
  int lo[3] = {0, 0, 0};
  int dim[3] = {1, 1, 1};
  int start_idx[3] = {0, 0, 0};
  int end_idx[3] = {0, 0, 0};
  FLOAT left[3] = {FLOAT(0), FLOAT(0), FLOAT(0)};
  FLOAT right[3] = {FLOAT(0), FLOAT(0), FLOAT(0)};
};

struct GpuSubtreeParams {
  Real min_edge_cubed = Real(1);
  Real min_efficiency = Real(0.2);
  Real critical_grid_ratio = Real(3.0);
  int half_max_dir = 1024;
  int max_subgrid_size = 2000;
  int num_procs = 1;
  int min_subgrid_edge = 4;
};

struct HostSplitNode {
  int parent_k = 0;
  int lo[3] = {0, 0, 0};
  int dim[3] = {1, 1, 1};
  int start_idx[3] = {0, 0, 0};
  int end_idx[3] = {0, 0, 0};
  FLOAT left[3] = {FLOAT(0), FLOAT(0), FLOAT(0)};
  FLOAT right[3] = {FLOAT(0), FLOAT(0), FLOAT(0)};
  int first_child = -1;
  int num_children = 0;
};

struct GpuFlagForbBoxDesc {
  int lo[3] = {0, 0, 0};
  int hi[3] = {0, 0, 0};
};

struct GpuFlagHaloCopyDesc {
  std::size_t src_off = 0;
  std::size_t dst_off = 0;
  int src_nx = 1;
  int src_ny = 1;
  int dst_px = 1;
  int dst_py = 1;
  int src_lo[3] = {0, 0, 0};
  int dst_lo[3] = {0, 0, 0};
  int ext[3] = {1, 1, 1};
  std::size_t buf_off = 0;
  std::size_t count = 0;
};

void run_wave_bfs_and_create_subgrids(const std::uint8_t *d_act,
                                      const std::vector<FlagGridDesc> &h_grids,
                                      const std::vector<int> &flagged_idx,
                                      const std::vector<HierarchyEntry *> &local_entries,
                                      const enzo::amr::LevelFlaggingAndNestingPlan &plan,
                                      int level);

}  // namespace enzo::amr::subgrid_detail

#endif  // ENZO_FIND_SUBGRIDS_DEVICE_INTERNAL_H_
