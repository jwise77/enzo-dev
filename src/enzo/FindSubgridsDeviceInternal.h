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

struct FlagGridDesc {
  const Real *d_baryon = nullptr;
  std::size_t bstride = 0;
  std::size_t raw_off = 0;
  std::size_t act_off = 0;
  std::int64_t pmff_word_off = -1;
  int gd0 = 1, gd1 = 1, gd2 = 1;
  int gplane = 1;
  int gs0 = 0, gs1 = 0, gs2 = 0;
  int nx = 1, ny = 1, nz = 1;
  int aplane = 1, nact = 1;
  int r0_lo = 0, r1_lo = 0, r2_lo = 0;
  int rx = 1, rplane = 1, rsize = 1;
  int static_off = 0, n_static = 0;
  int forb_off = 0, n_forb = 0;
  std::size_t pad_off = 0;
  std::size_t tx_off = 0;
  std::size_t ty_off = 0;
  std::uint8_t has_inbound_halo = 0;
  std::uint8_t skip_k1 = 0;
  std::uint8_t pad[2] = {0, 0};
  Real cell_vol = Real(1.0);
  Real temp_units = Real(1.0);
  FLOAT dx2 = FLOAT(0.0);
  FLOAT jl_sq = FLOAT(0.0);
  FLOAT cle0 = FLOAT(0.0), cle1 = FLOAT(0.0), cle2 = FLOAT(0.0);
  FLOAT cw0 = FLOAT(1.0), cw1 = FLOAT(1.0), cw2 = FLOAT(1.0);
  std::int16_t dens_f = -1, ge_f = -1, te_f = -1;
  std::int16_t v1_f = -1, v2_f = -1, v3_f = -1;
  std::int16_t de_f = -1, hi_f = -1, hii_f = -1;
  std::int16_t hei_f = -1, heii_f = -1, heiii_f = -1;
  std::int16_t hm_f = -1, h2i_f = -1, h2ii_f = -1;
  std::int16_t metal_f = -1;
};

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
