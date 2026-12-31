/***********************************************************************
/
/  INTERNAL SHARED TYPES & HELPERS FOR PARTICLE REBINNING (CPU & GPU)
/
/  PURPOSE:
/    Single-source POD descriptors, locator/classification inline kernels,
/    VRAM-adaptive scratch sizing, and declarations for pure-SPMD GPU
/    particle rebinning launchers implemented in RankParticleRebinDevice.C.
/
************************************************************************/

#ifndef ENZO_PARTICLES_RANK_PARTICLE_REBIN_INTERNAL_H_
#define ENZO_PARTICLES_RANK_PARTICLE_REBIN_INTERNAL_H_

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "macros_and_parameters.h"
#include "particles/EnzoMorton3D.h"
#include "particles/RankParticleRebin.h"

namespace enzo::particles::rebin_detail {

ENZO_BEGIN_DECLARE_TARGET
inline constexpr int kMortonSortMinGridParticles = 64;
inline constexpr int kMaxChainAxis = 32;
inline constexpr int kInlineNonDmCap = 8192;
inline constexpr int kInlineNonDmFastDownload = 64;
inline constexpr int kSmallSortMaxParticles = 16384;
inline constexpr int kMinTotalBigSortWarps = 2048;
inline constexpr int kStayedStripes = 64;
ENZO_END_DECLARE_TARGET

inline std::size_t align256_offset(std::size_t bytes) noexcept {
  return (bytes + 255u) & ~std::size_t(255u);
}

// Computes the VRAM-adaptive temporary slab cap for fused multi-channel GPU
// particle permutations (up to 1152 MiB on >= 8 GiB GPUs, else <= 640 MiB and
// at most half of currently free device memory, floored at 64 MiB).
inline std::size_t max_fused_temp_bytes() noexcept {
  constexpr std::size_t kMiB = 1024ull * 1024ull;
  constexpr std::size_t kGiB = 1024ull * kMiB;
  std::size_t free_bytes = 0;
  std::size_t total_bytes = 0;
  if (!enzo::device_pool::query_vram_info_cached(0, &free_bytes, &total_bytes) ||
      total_bytes == 0) {
    return 512ull * kMiB;
  }
  if (total_bytes >= 8ull * kGiB) {
    return 1152ull * kMiB;
  }
  const std::size_t half_free = (free_bytes > 0) ? (free_bytes / 2u) : (256ull * kMiB);
  return std::max<std::size_t>(64ull * kMiB, std::min<std::size_t>(640ull * kMiB, half_free));
}

static_assert(enzo::rebin_dev::kMaxHierarchyDepth == MAX_DEPTH_OF_HIERARCHY,
              "kMaxHierarchyDepth must match MAX_DEPTH_OF_HIERARCHY");
using DeviceLocatorHeaderPOD = enzo::rebin_dev::DeviceLocatorHeaderPOD;
using MedSortGridDescPOD = enzo::rebin_dev::MedSortGridDescPOD;
using BigSortGridDescPOD = enzo::rebin_dev::BigSortGridDescPOD;

struct NonDmSlotPOD {
  Coord pos[3];
  Real vel[3];
  PINT id;
  int dst;
  int type;
};

struct DeviceParticleChannels {
  Coord *pos[3] = {nullptr, nullptr, nullptr};
  Real *vel[3] = {nullptr, nullptr, nullptr};
  Real *mass = nullptr;
  PINT *id = nullptr;
  int *type = nullptr;
  Real *attr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {nullptr};
  int *local_grid_idx = nullptr;
  std::int8_t *level = nullptr;
};

struct HostNonDmSyncTarget {
  Coord *h_pos[3] = {nullptr, nullptr, nullptr};
  Real *h_vel[3] = {nullptr, nullptr, nullptr};
  PINT *h_id = nullptr;
  int *h_type = nullptr;
  int *h_local_grid_idx = nullptr;
  std::int8_t *h_level = nullptr;
  int capacity = 0;
  std::vector<int> *host_non_dm_slots = nullptr;
  bool *host_non_dm_slots_valid = nullptr;
};

struct GpuRebinLaunchParams {
  int min_level = 0;
  int sb = 0;
  int n_old = 0;
  int n_recv = 0;
  int n_new_suffix = 0;
  int ndim = 3;
  int nattr = 0;
  int prefix_grids = 0;
  int suffix_store_grids = 0;
  int num_loc_grids_table = 0;
  int check_remote = 0;
  int my_proc = 0;
  int chunk_len = 32;
  int b_eff = 1;
  bool do_morton_sort = false;
  bool single_grid_no_recv = false;
};

struct GpuIndexBuffers {
  const int *d_dst = nullptr;
  const std::uint32_t *d_morton = nullptr;
  const Real *d_mass_scale = nullptr;
  const int *d_gprocs = nullptr;
  int *d_bhist = nullptr;
};

using enzo::rebin_dev::clamp_int;
using enzo::rebin_dev::classify_single_particle_kernel;
using enzo::rebin_dev::classify_single_particle_scalar;
using enzo::rebin_dev::compute_grid_morton30;
using enzo::rebin_dev::find_covering_child;
using enzo::rebin_dev::lower_bound_starts;
using enzo::rebin_dev::point_in_grid_box;

// Pure-SPMD GPU launchers implemented in particles/RankParticleRebinDevice.C.
void launch_classify_warp_device(int n_cls_blocks, int n_suf, int sb,
                                 const DeviceLocatorHeaderPOD *d_hdr, const LocatorGridPOD *d_grids,
                                 const LocatorChildBoxPOD *d_cb, const int *d_cbo, const int *d_cbi,
                                 const OldGridMapPOD *d_old, const int *d_l0s, const int *d_l0m,
                                 const int *d_co, const int *d_cg, const Real *d_mt, Coord *d_px,
                                 Coord *d_py, Coord *d_pz, const int *d_og, const std::int8_t *d_ol,
                                 int *d_dst, std::uint32_t *d_mk, Real *d_ms, int *d_sgc,
                                 int do_dev_sg_tally, int do_dev_stayed, int sg_beg_dev,
                                 int sg_end_dev, int stayed_off_dev);

void launch_inplace_collapse_warp_device(
    int n_cls_blocks, int n_suf, int sb, int prefix_grids, int min_level_val, int num_base_grids,
    const DeviceLocatorHeaderPOD *d_hdr, const LocatorGridPOD *d_grids,
    const LocatorChildBoxPOD *d_cb, const int *d_cbo, const int *d_cbi, const OldGridMapPOD *d_old,
    const int *d_l0s, const int *d_l0m, const int *d_co, const int *d_cg, const Real *d_mt,
    Coord *d_px, Coord *d_py, Coord *d_pz, Real *d_mass, int *d_og, std::int8_t *d_ol, int *d_sgc,
    int do_dev_stayed, int stayed_off_dev);

void launch_gpu_rebin_histogram(int beff, int n_in, int clen, int G, int check_remote, int my_proc,
                                int level, const int *d_dst, const int *d_gprocs, int *d_bhist,
                                int *d_gcnts, int *d_brem);

void launch_gpu_pack_remote_wire(int beff, int clen, int n_in, int G, int my_proc, int n_procs,
                                 int ndim, int nattr, int do_mk, int level, const int *d_roffs,
                                 const int *d_gprocs, const int *d_glvls, int *d_rprocs,
                                 ParticleWirePOD *d_wire, const int *d_dst, const Real *d_ms,
                                 const std::uint32_t *d_mk, const DeviceParticleChannels &ch,
                                 int *d_spec_cnt = nullptr, PINT *d_spec_ids = nullptr,
                                 int max_spec_ids = 0, int *d_spec_procs = nullptr);

void launch_gpu_count_wire_peers(int n_rem, int n_procs, const int *d_rprocs, int *d_peer_cnts);

void launch_gpu_bucket_wire_by_peer(int n_rem, int n_procs, const int *d_rprocs,
                                    const ParticleWirePOD *d_src, ParticleWirePOD *d_dst,
                                    int *d_peer_cursors);

void launch_gpu_extract_wire_dst_idx(int n_recv, const ParticleWirePOD *d_wire, int *d_dst_out);

void launch_gpu_pack_remote_wire_by_slots(int n_rem, int ndim, int nattr, int sb,
                                          const int *d_rem_slots, ParticleWirePOD *d_wire,
                                          const Real *d_ms_dev, const DeviceParticleChannels &ch);

void launch_gpu_identity_single_grid_update(int n_in, int sb, int sg_val, std::int8_t gl_val,
                                            const Real *d_ms, const DeviceParticleChannels &ch);

void run_gpu_scatter_permute_channels(int sb, int n_old, int n_recv, int n_new_suffix, int ndim,
                                      int nattr, const int *d_lp, const Real *d_ms, const int *d_rp,
                                      const ParticleWirePOD *d_rw,
                                      const DeviceParticleChannels &ch);

bool launch_gpu_fill_grid_level_meta(int sb, int n_new_suffix, int prefix_grids,
                                     int suffix_store_grids, int min_lvl,
                                     const std::vector<int> &h_rel_offs,
                                     const std::vector<std::int8_t> &h_grid_lvls,
                                     const DeviceParticleChannels &ch);

// Runs Stage A scatter, 2-tier Morton radix sort, fused gather permute, and
// sparse non-DM host metadata extraction. Returns true if host non-DM
// kinematics were synced without full-slab D2H.
bool run_gpu_index_permute_and_non_dm(
    const GpuRebinLaunchParams &prm, const GpuIndexBuffers &idx_bufs,
    const DeviceParticleChannels &ch, const std::vector<int> &h_dl_base_off,
    const std::vector<int> &h_rel_offs, const std::vector<std::int8_t> &h_grid_lvls,
    const std::vector<int> &suffix_max_adim, const std::vector<int> &h_recv_pos,
    const std::vector<ParticleWirePOD> &recv_wire, const HostNonDmSyncTarget &non_dm_target,
    bool &did_full_id_type_d2h_out, int &non_dm_cnt_out, NonDmSlotPOD *non_dm_inline_out,
    const ParticleWirePOD *d_recv_wire_direct = nullptr);

}  // namespace enzo::particles::rebin_detail

#endif  // ENZO_PARTICLES_RANK_PARTICLE_REBIN_INTERNAL_H_
