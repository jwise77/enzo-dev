/***********************************************************************
/
/  CACHED PER-LEVEL GPU COMMAND GRAPH EXECUTOR FOR 3D PPM_DE HYDRO
/
/  PURPOSE:
/    Loads the offline-compiled PPM_DE GPU kernel module (`enzo_ppm_blob`),
/    caches instantiated per-topology `GraphExecHandle[3]` objects (for
/    cyclic Strang axis permutations `ixyz = 0, 1, 2`) alongside persistent
/    VRAM workspaces, and replays the full 3-axis PPM sweep in a single
/    `GpuGraphBackend::launch()` call with device-gated Stage 3b fallback
/    (Tier A CUDA IF, Tier B+ Level Zero indirect, Tier B predicated).
/
************************************************************************/

#include "graph/PpmLevelGraphCache.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <mutex>
#include <optional>
#include <vector>

#include "EnzoBatchExec.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "graph/GpuGraphBackend.h"
#include "graph/HfLevelCacheSnapshots.h"
#include "graph/PpmGraphRecorder.h"

namespace enzo::graph {

namespace {

std::mutex &ppm_cache_mutex() noexcept {
  static std::mutex mtx;
  return mtx;
}

PpmGraphCacheStats &ppm_cache_stats() noexcept {
  static PpmGraphCacheStats stats{};
  return stats;
}

#if defined(ENZO_GPU_GRAPHS)

constexpr std::size_t kMaxPpmCacheEntries = 16;

// FNV-1a 64-bit hash helper for fast topology-key lookup (always paired with exact equality).
inline void hash_bytes(std::uint64_t &h, const void *data, std::size_t n) noexcept {
  const auto *p = static_cast<const unsigned char *>(data);
  for (std::size_t i = 0; i < n; ++i) {
    h ^= static_cast<std::uint64_t>(p[i]);
    h *= 1099511628211ULL;
  }
}

template <typename T>
inline void hash_pod(std::uint64_t &h, const T &v) noexcept {
  hash_bytes(h, &v, sizeof(T));
}

inline bool field_index_bundle_equal(const enzo::eos::FieldIndexBundle &a,
                                     const enzo::eos::FieldIndexBundle &b) noexcept {
  return a.dens == b.dens && a.ge == b.ge && a.te == b.te && a.vel1 == b.vel1 && a.vel2 == b.vel2 &&
         a.vel3 == b.vel3 && a.b1 == b.b1 && a.b2 == b.b2 && a.b3 == b.b3 && a.cr == b.cr &&
         a.de == b.de && a.hi == b.hi && a.hii == b.hii && a.hei == b.hei && a.heii == b.heii &&
         a.heiii == b.heiii && a.h2i == b.h2i && a.h2ii == b.h2ii;
}

inline void hash_field_index_bundle(std::uint64_t &h,
                                    const enzo::eos::FieldIndexBundle &fb) noexcept {
  hash_pod(h, fb.dens);
  hash_pod(h, fb.ge);
  hash_pod(h, fb.te);
  hash_pod(h, fb.vel1);
  hash_pod(h, fb.vel2);
  hash_pod(h, fb.vel3);
  hash_pod(h, fb.b1);
  hash_pod(h, fb.b2);
  hash_pod(h, fb.b3);
  hash_pod(h, fb.cr);
  hash_pod(h, fb.de);
  hash_pod(h, fb.hi);
  hash_pod(h, fb.hii);
  hash_pod(h, fb.hei);
  hash_pod(h, fb.heii);
  hash_pod(h, fb.heiii);
  hash_pod(h, fb.h2i);
  hash_pod(h, fb.h2ii);
}

inline bool eos_params_equal(const enzo::eos::EOSParams &a,
                             const enzo::eos::EOSParams &b) noexcept {
  // Exclude time/cosmology-varying unit scalars (`eos_rho_cr`, `temp_units`,
  // `min_support_coeff`, `eos_pmin_coeff`); refreshed live into `entry->sl_descs` on hit.
  return a.rank == b.rank && a.max_vel_index == b.max_vel_index &&
         a.hydro_method == b.hydro_method && a.equation_of_state == b.equation_of_state &&
         a.eos_type == b.eos_type && a.dual_energy == b.dual_energy && a.use_mhd == b.use_mhd &&
         a.use_mhd_ct == b.use_mhd_ct && a.pressure_free == b.pressure_free &&
         a.multi_species == b.multi_species && a.cr_model == b.cr_model &&
         a.include_crs == b.include_crs && a.gamma == b.gamma && a.cr_gamma == b.cr_gamma &&
         a.iso_cs == b.iso_cs && a.eos_cs == b.eos_cs && a.eos_gamma == b.eos_gamma &&
         a.tiny_val == b.tiny_val;
}

inline void hash_eos_params(std::uint64_t &h, const enzo::eos::EOSParams &p) noexcept {
  hash_pod(h, p.rank);
  hash_pod(h, p.max_vel_index);
  hash_pod(h, p.hydro_method);
  hash_pod(h, p.equation_of_state);
  hash_pod(h, p.eos_type);
  hash_pod(h, p.dual_energy);
  hash_pod(h, p.use_mhd);
  hash_pod(h, p.use_mhd_ct);
  hash_pod(h, p.pressure_free);
  hash_pod(h, p.multi_species);
  hash_pod(h, p.cr_model);
  hash_pod(h, p.include_crs);
  hash_pod(h, p.gamma);
  hash_pod(h, p.cr_gamma);
  hash_pod(h, p.iso_cs);
  hash_pod(h, p.eos_cs);
  hash_pod(h, p.eos_gamma);
  hash_pod(h, p.tiny_val);
}

inline bool ppm_sweep_params_equal(const enzo::ppm::PpmSweepParams &a,
                                   const enzo::ppm::PpmSweepParams &b) noexcept {
  return a.gamma == b.gamma && a.dt == b.dt && a.eta1 == b.eta1 && a.eta2 == b.eta2 &&
         a.small_rho == b.small_rho && a.tiny_val == b.tiny_val &&
         a.min_pressure == b.min_pressure && a.color_floor_val == b.color_floor_val &&
         a.min_color_val == b.min_color_val && a.twoshock_tol == b.twoshock_tol &&
         a.rank == b.rank && a.dual_energy == b.dual_energy && a.gravity_on == b.gravity_on &&
         a.pressure_free == b.pressure_free && a.ppm_diffusion == b.ppm_diffusion &&
         a.ppm_flattening == b.ppm_flattening && a.ppm_steepening == b.ppm_steepening &&
         a.cons_rec == b.cons_rec && a.pos_rec == b.pos_rec &&
         a.riemann_solver == b.riemann_solver && a.riemann_fallback == b.riemann_fallback &&
         a.reconstruction_method == b.reconstruction_method && a.problem_type == b.problem_type &&
         a.self_gravity == b.self_gravity;
}

inline void hash_ppm_sweep_params(std::uint64_t &h, const enzo::ppm::PpmSweepParams &p) noexcept {
  hash_pod(h, p.gamma);
  hash_pod(h, p.dt);
  hash_pod(h, p.eta1);
  hash_pod(h, p.eta2);
  hash_pod(h, p.small_rho);
  hash_pod(h, p.tiny_val);
  hash_pod(h, p.min_pressure);
  hash_pod(h, p.color_floor_val);
  hash_pod(h, p.min_color_val);
  hash_pod(h, p.twoshock_tol);
  hash_pod(h, p.rank);
  hash_pod(h, p.dual_energy);
  hash_pod(h, p.gravity_on);
  hash_pod(h, p.pressure_free);
  hash_pod(h, p.ppm_diffusion);
  hash_pod(h, p.ppm_flattening);
  hash_pod(h, p.ppm_steepening);
  hash_pod(h, p.cons_rec);
  hash_pod(h, p.pos_rec);
  hash_pod(h, p.riemann_solver);
  hash_pod(h, p.riemann_fallback);
  hash_pod(h, p.reconstruction_method);
  hash_pod(h, p.problem_type);
  hash_pod(h, p.self_gravity);
}

inline bool ppm_grid_desc_equal(const enzo::ppm::PpmGridDesc &a,
                                const enzo::ppm::PpmGridDesc &b) noexcept {
  // Exclude live device pointers (`baryon_slab`, `accel_slab`, `mctp_mass_flux`) and `dt`
  // from the topology key; all kernels read them via `entry->d_descs` refreshed on hit.
  if (a.baryon_stride != b.baryon_stride || a.accel_stride != b.accel_stride ||
      a.cell_offset != b.cell_offset || a.total_cells != b.total_cells || a.rank != b.rank ||
      a.gravity_on != b.gravity_on || a.ncolors != b.ncolors || a.color_offset != b.color_offset) {
    return false;
  }
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    if ((a.mctp_mass_flux[d] != nullptr) != (b.mctp_mass_flux[d] != nullptr) ||
        a.cw_offset[d] != b.cw_offset[d] || a.dims[d] != b.dims[d] || a.start[d] != b.start[d] ||
        a.end[d] != b.end[d] || a.active[d] != b.active[d] ||
        a.subgrid_offset[d] != b.subgrid_offset[d] || a.subgrid_count[d] != b.subgrid_count[d] ||
        a.uniform_dx[d] != b.uniform_dx[d]) {
      return false;
    }
  }
  return field_index_bundle_equal(a.fb, b.fb) && eos_params_equal(a.eos_p, b.eos_p);
}

inline void hash_ppm_grid_desc(std::uint64_t &h, const enzo::ppm::PpmGridDesc &g) noexcept {
  hash_pod(h, g.baryon_stride);
  hash_pod(h, g.accel_stride);
  hash_pod(h, g.cell_offset);
  hash_pod(h, g.total_cells);
  hash_pod(h, g.rank);
  hash_pod(h, g.gravity_on);
  hash_pod(h, g.ncolors);
  hash_pod(h, g.color_offset);
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    const std::uint8_t has_mctp = (g.mctp_mass_flux[d] != nullptr) ? 1u : 0u;
    hash_pod(h, has_mctp);
    hash_pod(h, g.cw_offset[d]);
    hash_pod(h, g.dims[d]);
    hash_pod(h, g.start[d]);
    hash_pod(h, g.end[d]);
    hash_pod(h, g.active[d]);
    hash_pod(h, g.subgrid_offset[d]);
    hash_pod(h, g.subgrid_count[d]);
    hash_pod(h, g.uniform_dx[d]);
  }
  hash_field_index_bundle(h, g.fb);
  hash_eos_params(h, g.eos_p);
}

inline bool ppm_subface_equal(const enzo::ppm::PpmSubgridFaceDesc &a,
                              const enzo::ppm::PpmSubgridFaceDesc &b) noexcept {
  // Exclude ephemeral `d_flux_slab`/`h_flux_slab` pointers (refreshed in `entry->sl_sf[d]`).
  return a.dim_offset == b.dim_offset && a.face_size == b.face_size && a.nfields == b.nfields &&
         a.fistart == b.fistart && a.fiend == b.fiend && a.fjstart == b.fjstart &&
         a.fjend == b.fjend && a.lface == b.lface && a.rface == b.rface &&
         a.grid_idx == b.grid_idx && a.dim == b.dim;
}

inline void hash_ppm_subface(std::uint64_t &h, const enzo::ppm::PpmSubgridFaceDesc &sf) noexcept {
  hash_pod(h, sf.dim_offset);
  hash_pod(h, sf.face_size);
  hash_pod(h, sf.nfields);
  hash_pod(h, sf.fistart);
  hash_pod(h, sf.fiend);
  hash_pod(h, sf.fjstart);
  hash_pod(h, sf.fjend);
  hash_pod(h, sf.lface);
  hash_pod(h, sf.rface);
  hash_pod(h, sf.grid_idx);
  hash_pod(h, sf.dim);
}

struct PpmTopologyKey {
  std::uint64_t hash = 0;
  enzo::ppm::PpmSweepParams base_sp{};
  int level = -1;
  std::uint64_t level_epoch = 0;
  std::uint64_t child_epoch = 0;
  int ng = 0;
  std::size_t total_cells = 0;
  std::size_t cw_count = 0;
  int max_rank = 3;
  int max_ncolors = 0;
  bool any_active_dir[MAX_DIMENSION] = {false, false, false};
  bool can_prune_transverse = false;
  bool uniform_level_dt = false;
  std::vector<enzo::ppm::PpmGridDesc> descs;
  std::vector<std::size_t> cell_offsets;
  std::vector<int> colnum_all;
  std::vector<enzo::ppm::PpmSubgridFaceDesc> subfaces[MAX_DIMENSION];
  std::vector<std::size_t> copy_old_counts;

  bool operator==(const PpmTopologyKey &o) const noexcept {
    if (hash != o.hash || level != o.level || ng != o.ng || total_cells != o.total_cells ||
        cw_count != o.cw_count || max_rank != o.max_rank || max_ncolors != o.max_ncolors ||
        can_prune_transverse != o.can_prune_transverse ||
        uniform_level_dt != o.uniform_level_dt) {
      return false;
    }
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      if (any_active_dir[d] != o.any_active_dir[d]) {
        return false;
      }
    }
    if (!ppm_sweep_params_equal(base_sp, o.base_sp)) {
      return false;
    }
    if (descs.size() != o.descs.size() || cell_offsets != o.cell_offsets ||
        colnum_all != o.colnum_all || copy_old_counts != o.copy_old_counts) {
      return false;
    }
    for (std::size_t i = 0; i < descs.size(); ++i) {
      if (!ppm_grid_desc_equal(descs[i], o.descs[i])) {
        return false;
      }
    }
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      if (subfaces[d].size() != o.subfaces[d].size()) {
        return false;
      }
      for (std::size_t i = 0; i < subfaces[d].size(); ++i) {
        if (!ppm_subface_equal(subfaces[d][i], o.subfaces[d][i])) {
          return false;
        }
      }
    }
    return true;
  }
};

std::uint64_t hash_ppm_request(const PpmGraphBatchRequest &req) noexcept {
  enzo::ppm::PpmSweepParams bsp = *req.base_sp;
  bsp.dt = Real(0.0);
  const bool can_prune = (req.base_sp->ppm_diffusion == 0 && req.ng > 1);
  std::uint64_t h = 14695981039346656037ULL;
  hash_ppm_sweep_params(h, bsp);
  hash_pod(h, req.level);
  hash_pod(h, req.ng);
  hash_pod(h, req.total_cells);
  hash_pod(h, req.cw_count);
  hash_pod(h, req.max_rank);
  hash_pod(h, req.max_ncolors);
  hash_pod(h, can_prune);
  hash_pod(h, req.uniform_level_dt);
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    hash_pod(h, req.any_active_dir[d]);
  }
  for (int g = 0; g < req.ng; ++g) {
    hash_ppm_grid_desc(h, req.h_descs[g]);
  }
  hash_bytes(h, req.h_cell_offsets, static_cast<std::size_t>(req.ng + 1) * sizeof(std::size_t));
  if (req.h_colnum_all != nullptr && req.colnum_count > 0) {
    hash_bytes(h, req.h_colnum_all, req.colnum_count * sizeof(int));
  }
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    if (req.h_subfaces[d] != nullptr && req.subface_counts[d] > 0) {
      for (std::size_t i = 0; i < req.subface_counts[d]; ++i) {
        hash_ppm_subface(h, req.h_subfaces[d][i]);
      }
    }
  }
  const std::size_t req_co = (req.h_copy_old != nullptr) ? req.copy_old_count : 0u;
  hash_pod(h, req_co);
  for (std::size_t i = 0; i < req_co; ++i) {
    hash_pod(h, req.h_copy_old[i].count);
  }
  return h;
}

bool ppm_key_matches_request(const PpmTopologyKey &k, std::uint64_t req_hash,
                             const PpmGraphBatchRequest &req) noexcept {
  const bool can_prune = (req.base_sp->ppm_diffusion == 0 && req.ng > 1);
  if (k.hash != req_hash || k.level != req.level || k.ng != req.ng ||
      k.total_cells != req.total_cells || k.cw_count != req.cw_count ||
      k.max_rank != req.max_rank || k.max_ncolors != req.max_ncolors ||
      k.can_prune_transverse != can_prune || k.uniform_level_dt != req.uniform_level_dt) {
    return false;
  }
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    if (k.any_active_dir[d] != req.any_active_dir[d]) {
      return false;
    }
  }
  enzo::ppm::PpmSweepParams bsp = *req.base_sp;
  bsp.dt = Real(0.0);
  if (!ppm_sweep_params_equal(k.base_sp, bsp)) {
    return false;
  }
  if (k.descs.size() != static_cast<std::size_t>(req.ng) ||
      k.cell_offsets.size() != static_cast<std::size_t>(req.ng + 1)) {
    return false;
  }
  if (std::memcmp(k.cell_offsets.data(), req.h_cell_offsets,
                  k.cell_offsets.size() * sizeof(std::size_t)) != 0) {
    return false;
  }
  const std::size_t req_col = (req.h_colnum_all != nullptr) ? req.colnum_count : 0u;
  if (k.colnum_all.size() != req_col ||
      (req_col > 0 && std::memcmp(k.colnum_all.data(), req.h_colnum_all, req_col * sizeof(int)) != 0)) {
    return false;
  }
  for (int g = 0; g < req.ng; ++g) {
    if (!ppm_grid_desc_equal(k.descs[static_cast<std::size_t>(g)], req.h_descs[g])) {
      return false;
    }
  }
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    const std::size_t req_sf = (req.h_subfaces[d] != nullptr) ? req.subface_counts[d] : 0u;
    if (k.subfaces[d].size() != req_sf) {
      return false;
    }
    for (std::size_t i = 0; i < req_sf; ++i) {
      if (!ppm_subface_equal(k.subfaces[d][i], req.h_subfaces[d][i])) {
        return false;
      }
    }
  }
  const std::size_t req_co = (req.h_copy_old != nullptr) ? req.copy_old_count : 0u;
  if (k.copy_old_counts.size() != req_co) {
    return false;
  }
  for (std::size_t i = 0; i < req_co; ++i) {
    if (k.copy_old_counts[i] != req.h_copy_old[i].count) {
      return false;
    }
  }
  return true;
}

inline bool ppm_live_descs_changed(const enzo::ppm::PpmGridDesc *cached,
                                   const enzo::ppm::PpmGridDesc *live, int ng,
                                   bool ignore_dt) noexcept {
  if (!ignore_dt) {
    return std::memcmp(cached, live, static_cast<std::size_t>(ng) * sizeof(enzo::ppm::PpmGridDesc)) !=
           0;
  }
  for (int g = 0; g < ng; ++g) {
    const auto &a = cached[g];
    const auto &b = live[g];
    if (a.baryon_slab != b.baryon_slab || a.accel_slab != b.accel_slab ||
        a.mctp_mass_flux[0] != b.mctp_mass_flux[0] || a.mctp_mass_flux[1] != b.mctp_mass_flux[1] ||
        a.mctp_mass_flux[2] != b.mctp_mass_flux[2] || a.eos_p.temp_units != b.eos_p.temp_units ||
        a.eos_p.min_support_coeff != b.eos_p.min_support_coeff ||
        a.eos_p.eos_rho_cr != b.eos_p.eos_rho_cr ||
        a.eos_p.eos_pmin_coeff != b.eos_p.eos_pmin_coeff) {
      return true;
    }
  }
  return false;
}

template <typename T>
inline void upload_slice_fast(GpuGraphBackend *be, enzo::staging::StagingPack &pack,
                              enzo::staging::Slice<T> sl, std::uint64_t *host_dma_epoch = nullptr,
                              std::size_t byte_len = 0) {
  const std::size_t nbytes = (byte_len > 0) ? byte_len : sl.bytes;
  if (nbytes == 0) {
    return;
  }
  if (upload_h2d_ring_async(be, pack.device_ptr(sl), pack.host_ptr(sl), nbytes)) {
    return;
  }
  if (!enzo::target::unified_memory_compiled() && be != nullptr &&
      be->memcpy_h2d_async(pack.device_ptr(sl), pack.host_ptr(sl), nbytes)) {
    if (host_dma_epoch != nullptr) {
      *host_dma_epoch = has_dirty_stream() ? current_sync_epoch() : 0u;
    }
    return;
  }
  pack.upload_slice(sl, 0, enzo::target::FieldGroupIndex::kCount);
}

PpmTopologyKey make_topology_key(const PpmGraphBatchRequest &req, std::uint64_t precomputed_hash) {
  PpmTopologyKey key{};
  key.base_sp = *req.base_sp;
  key.base_sp.dt = Real(0.0);
  key.level = req.level;
  key.level_epoch = req.level_epoch;
  key.child_epoch = req.child_epoch;
  key.ng = req.ng;
  key.total_cells = req.total_cells;
  key.cw_count = req.cw_count;
  key.max_rank = req.max_rank;
  key.max_ncolors = req.max_ncolors;
  key.can_prune_transverse = (req.base_sp->ppm_diffusion == 0 && req.ng > 1);
  key.uniform_level_dt = req.uniform_level_dt;
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    key.any_active_dir[d] = req.any_active_dir[d];
  }
  key.descs.assign(req.h_descs, req.h_descs + req.ng);
  key.cell_offsets.assign(req.h_cell_offsets, req.h_cell_offsets + req.ng + 1);
  if (req.h_colnum_all != nullptr && req.colnum_count > 0) {
    key.colnum_all.assign(req.h_colnum_all, req.h_colnum_all + req.colnum_count);
  }
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    if (req.h_subfaces[d] != nullptr && req.subface_counts[d] > 0) {
      key.subfaces[d].assign(req.h_subfaces[d], req.h_subfaces[d] + req.subface_counts[d]);
    }
  }
  if (req.h_copy_old != nullptr && req.copy_old_count > 0) {
    key.copy_old_counts.resize(req.copy_old_count);
    for (std::size_t i = 0; i < req.copy_old_count; ++i) {
      key.copy_old_counts[i] = req.h_copy_old[i].count;
    }
  }
  key.hash = precomputed_hash;
  return key;
}

struct PpmPermTilePack {
  enzo::staging::StagingPack pack;
  const std::int32_t *pad1_256[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  std::int32_t n_pad1_256[MAX_DIMENSION] = {0, 0, 0};
  const std::int32_t *iface_128[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  std::int32_t n_iface_128[MAX_DIMENSION] = {0, 0, 0};
  const std::int32_t *iface_256[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  std::int32_t n_iface_256[MAX_DIMENSION] = {0, 0, 0};
  const std::int32_t *s5_128[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  std::int32_t n_s5_128[MAX_DIMENSION] = {0, 0, 0};
  const std::int32_t *s6_256[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  std::int32_t n_s6_256[MAX_DIMENSION] = {0, 0, 0};
  bool built = false;
};

struct PpmGraphCacheEntry {
  PpmTopologyKey key;
  std::uint64_t last_used_tick = 0;
  std::uint64_t busy_epoch = 0;
  std::uint64_t host_dma_epoch = 0;

  enzo::staging::StagingPack meta_pack;
  enzo::staging::Slice<enzo::ppm::PpmGridDesc> sl_descs{};
  enzo::staging::Slice<Real> sl_cw{};
  enzo::staging::Slice<enzo::ppm::PpmSubgridFaceDesc> sl_sf[MAX_DIMENSION];
  enzo::staging::Slice<PpmCopyOldDesc> sl_copy_old{};
  enzo::staging::Slice<enzo::ppm::PpmStepControl> sl_ctrl{};
  enzo::ppm::PpmGridDesc *d_descs = nullptr;
  std::size_t *d_offs = nullptr;
  Real *d_cw = nullptr;
  int *d_colnum = nullptr;
  enzo::ppm::PpmSweepParams *d_base_sp = nullptr;
  enzo::ppm::PpmStepControl *d_ctrl = nullptr;
  IndirectGroupCount *d_fb_gc = nullptr;
  enzo::ppm::PpmSubgridFaceDesc *d_subfaces[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  std::size_t *d_subface_offs[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  std::size_t total_face_elems[MAX_DIMENSION] = {0, 0, 0};
  bool all_unif_dir[MAX_DIMENSION] = {true, true, true};
  PpmCopyOldDesc *d_copy_old = nullptr;
  std::int32_t *d_copy_old_toffs = nullptr;
  std::int32_t n_copy_old = 0;
  std::int32_t n_copy_old_tiles = 0;

  // Non-owning views into PpmCacheState's two-tier shared scratch workspaces.
  Real *d_ws = nullptr;
  std::size_t ws_bytes = 0;
  Real *d_col_ws = nullptr;
  std::size_t col_ws_bytes = 0;
  bool uses_coarse_ws = false;
  bool uses_transient_ws = false;
  int color_chunk = 0;
  bool fuse_col_post = false;

  PpmPermTilePack perm_tiles[MAX_DIMENSION];
  GraphExecHandle exec[MAX_DIMENSION];
  int perm_uses[MAX_DIMENSION] = {0, 0, 0};

  std::size_t vram_bytes() const noexcept { return meta_pack.total_bytes(); }

  void release(GpuGraphBackend *be) noexcept {
    if (busy_epoch != 0u && busy_epoch == current_sync_epoch()) {
      sync_active_backend_if_dirty();
    }
    busy_epoch = 0u;
    if (be != nullptr) {
      for (int p = 0; p < MAX_DIMENSION; ++p) {
        if (exec[p]) {
          be->destroy_exec(exec[p]);
          exec[p] = GraphExecHandle{};
        }
      }
    }
    d_col_ws = nullptr;
    col_ws_bytes = 0;
    d_ws = nullptr;
    ws_bytes = 0;
  }
};

std::atomic<bool> g_ppm_cache_alive{false};

struct SharedPpmGraph {
  int riemann_solver = 0;
  bool dual_energy = false;
  bool has_colors = false;
  bool do_fb = false;
  bool has_copy_old = false;
  bool has_subfaces = false;
  std::uint32_t g_256 = 0;
  std::uint32_t g_128 = 0;
  GraphExecHandle exec{};
};

struct PpmCacheState {
  PpmGraphKernelTable kernels;
  std::vector<std::unique_ptr<PpmGraphCacheEntry>> entries;
  std::optional<enzo::staging::StagingPack> live_bind_pack;
  enzo::staging::Slice<enzo::ppm::PpmGraphLiveBind> sl_live_bind{};
  std::vector<SharedPpmGraph> shared_ppm_graphs;
  std::uint64_t live_bind_busy_epoch = 0;
  std::uint64_t lru_tick = 0;
  bool registered_invalidator = false;
  enzo::device_pool::MappedDeviceErrorFlag err_flag{};
  enzo::device_pool::MappedDeviceErrorFlag fb_flag{};
  // Two-tier shared scratch slabs reused across cached AMR levels (only one PPM
  // graph executes at a time):
  //   - Fine tier (<= 128 MiB): stays warm across L1 VRAM pressure (L4..L8).
  //   - Coarse tier (> 128 MiB): evicted first on VRAM pressure to keep L1 unchunked.
  Real *fine_ws = nullptr;
  std::size_t fine_ws_cap = 0;
  Real *fine_col_ws = nullptr;
  std::size_t fine_col_ws_cap = 0;
  Real *coarse_ws = nullptr;
  std::size_t coarse_ws_cap = 0;
  Real *coarse_col_ws = nullptr;
  std::size_t coarse_col_ws_cap = 0;

  PpmCacheState() noexcept { g_ppm_cache_alive.store(true, std::memory_order_release); }

  std::size_t total_shared_bytes() const noexcept {
    return fine_ws_cap + fine_col_ws_cap + coarse_ws_cap + coarse_col_ws_cap;
  }

  void release_coarse_workspaces() noexcept {
    if (coarse_col_ws != nullptr) {
      enzo::device_pool::free_device_slab(coarse_col_ws, coarse_col_ws_cap);
      coarse_col_ws = nullptr;
      coarse_col_ws_cap = 0;
    }
    if (coarse_ws != nullptr) {
      enzo::device_pool::free_device_slab(coarse_ws, coarse_ws_cap);
      coarse_ws = nullptr;
      coarse_ws_cap = 0;
    }
  }

  void release_fine_workspaces() noexcept {
    if (fine_col_ws != nullptr) {
      enzo::device_pool::free_device_slab(fine_col_ws, fine_col_ws_cap);
      fine_col_ws = nullptr;
      fine_col_ws_cap = 0;
    }
    if (fine_ws != nullptr) {
      enzo::device_pool::free_device_slab(fine_ws, fine_ws_cap);
      fine_ws = nullptr;
      fine_ws_cap = 0;
    }
  }

  void release_shared_workspaces() noexcept {
    release_coarse_workspaces();
    release_fine_workspaces();
  }

  void release_shared_ppm_graphs(GpuGraphBackend *be) noexcept {
    if (be != nullptr) {
      for (auto &sg : shared_ppm_graphs) {
        if (sg.exec) {
          be->destroy_exec(sg.exec);
          sg.exec = GraphExecHandle{};
        }
      }
    }
    shared_ppm_graphs.clear();
    live_bind_pack.reset();
    sl_live_bind = {};
    live_bind_busy_epoch = 0;
  }

  ~PpmCacheState() {
    g_ppm_cache_alive.store(false, std::memory_order_release);
    GpuGraphBackend *be = kernels.backend;
    for (auto &ep : entries) {
      if (ep) {
        ep->release(be);
      }
    }
    entries.clear();
    release_shared_ppm_graphs(be);
    release_shared_workspaces();
    err_flag.release();
    fb_flag.release();
    kernels.release();
  }
};

PpmCacheState &cache_state() noexcept {
  static PpmCacheState st;
  return st;
}

// Computes adaptive per-entry color-workspace cap and aggregate cache VRAM ceiling
// from live device VRAM availability instead of fixed large-GPU constants.
std::size_t query_ppm_color_ws_cap_bytes(std::size_t bytes_per_color) noexcept {
  std::size_t free_b = 0;
  std::size_t total_b = 0;
  const std::size_t min_cap = std::size_t(4) * bytes_per_color;
  if (enzo::device_pool::query_vram_info_cached(0u, &free_b, &total_b) && total_b > 0) {
    const std::size_t dynamic_cap =
        std::min<std::size_t>(std::size_t(2048) * 1024u * 1024u,
                              std::min<std::size_t>(total_b / 24u, free_b / 4u));
    return std::max<std::size_t>(min_cap, dynamic_cap);
  }
  constexpr std::size_t kFallbackCap = std::size_t(128) * 1024u * 1024u;
  return std::max<std::size_t>(min_cap, kFallbackCap);
}

std::size_t query_ppm_cache_vram_budget_bytes(std::size_t /*current_cached_bytes*/) noexcept {
  static const long long env_mb = []() noexcept -> long long {
    const char *env = std::getenv("ENZO_GRAPH_CACHE_MAX_MB");
    if (env != nullptr && env[0] != '\0') {
      char *end = nullptr;
      const long long mb = std::strtoll(env, &end, 10);
      if (end != env && mb >= 0) {
        return mb;
      }
    }
    return -1;
  }();
  if (env_mb >= 0) {
    return static_cast<std::size_t>(env_mb) * 1024u * 1024u;
  }
  return enzo::device_pool::vram_cache_budget_bytes(
      0.10, std::size_t(4096) * 1024u * 1024u, std::size_t(2048) * 1024u * 1024u);
}

std::size_t total_ppm_cached_vram_bytes(const PpmCacheState &st) noexcept {
  std::size_t total = 0;
  for (const auto &ep : st.entries) {
    if (ep) {
      total += ep->vram_bytes();
    }
  }
  return total;
}

void evict_ppm_cache_lru_for_budget(PpmCacheState &st, GpuGraphBackend *be,
                                    std::size_t incoming_bytes) noexcept {
  std::size_t cached = total_ppm_cached_vram_bytes(st);
  const std::size_t budget = query_ppm_cache_vram_budget_bytes(cached);
  while (!st.entries.empty() && (st.entries.size() >= kMaxPpmCacheEntries ||
                                 (incoming_bytes > 0 && cached + incoming_bytes > budget))) {
    auto oldest = std::min_element(st.entries.begin(), st.entries.end(),
                                   [](const std::unique_ptr<PpmGraphCacheEntry> &a,
                                      const std::unique_ptr<PpmGraphCacheEntry> &b) {
                                     return a->last_used_tick < b->last_used_tick;
                                   });
    if (oldest == st.entries.end()) {
      break;
    }
    const std::size_t freed = (*oldest)->vram_bytes();
    (*oldest)->release(be);
    st.entries.erase(oldest);
    cached = (cached >= freed) ? (cached - freed) : 0;
  }
}

inline std::size_t round_up_gran(std::size_t bytes, std::size_t gran) noexcept {
  return (bytes + gran - 1u) & ~(gran - 1u);
}

bool ensure_shared_ppm_workspaces(PpmCacheState &st, GpuGraphBackend *be, std::size_t need_ws,
                                  std::size_t need_col, std::size_t vram_budget,
                                  bool &out_uses_coarse, Real *&out_ws,
                                  Real *&out_col_ws) noexcept {
  if (vram_budget > 0 && (need_ws + need_col > vram_budget)) {
    return false;
  }
  constexpr std::size_t kFineTierMax = std::size_t(128) * 1024u * 1024u;
  const bool use_coarse = ((need_ws + need_col) > kFineTierMax);
  out_uses_coarse = use_coarse;

  Real *&tier_ws = use_coarse ? st.coarse_ws : st.fine_ws;
  std::size_t &tier_ws_cap = use_coarse ? st.coarse_ws_cap : st.fine_ws_cap;
  Real *&tier_col = use_coarse ? st.coarse_col_ws : st.fine_col_ws;
  std::size_t &tier_col_cap = use_coarse ? st.coarse_col_ws_cap : st.fine_col_ws_cap;

  const bool grow_ws = (need_ws > tier_ws_cap);
  const bool grow_col = (need_col > tier_col_cap);
  if (grow_ws || grow_col) {
    sync_active_backend_if_dirty();
    // Only invalidate cached entries sharing the tier whose pointer is changing.
    st.entries.erase(std::remove_if(st.entries.begin(), st.entries.end(),
                                    [&](std::unique_ptr<PpmGraphCacheEntry> &ep) {
                                      if (!ep ||
                                          (!ep->uses_transient_ws &&
                                           ep->uses_coarse_ws == use_coarse)) {
                                        if (ep) {
                                          ep->release(be);
                                        }
                                        return true;
                                      }
                                      return false;
                                    }),
                     st.entries.end());

    constexpr std::size_t kGran = std::size_t(4) * 1024u * 1024u;
    if (grow_ws) {
      if (tier_ws != nullptr) {
        enzo::device_pool::free_device_slab(tier_ws, tier_ws_cap);
        tier_ws = nullptr;
        tier_ws_cap = 0;
      }
      const std::size_t target = round_up_gran(need_ws, kGran);
      tier_ws = static_cast<Real *>(enzo::device_pool::alloc_device_slab(target));
      if (tier_ws == nullptr) {
        return false;
      }
      tier_ws_cap = target;
    }
    if (grow_col) {
      if (tier_col != nullptr) {
        enzo::device_pool::free_device_slab(tier_col, tier_col_cap);
        tier_col = nullptr;
        tier_col_cap = 0;
      }
      const std::size_t target = round_up_gran(need_col, kGran);
      tier_col = static_cast<Real *>(enzo::device_pool::alloc_device_slab(target));
      if (tier_col == nullptr) {
        return false;
      }
      tier_col_cap = target;
    }
  }
  out_ws = tier_ws;
  out_col_ws = (need_col > 0) ? tier_col : nullptr;
  return true;
}

bool init_cache_entry_resources(PpmCacheState &st, GpuGraphBackend *be, PpmGraphCacheEntry &e,
                                const PpmGraphBatchRequest &req, std::int32_t *d_err_ext,
                                std::int32_t *d_fb_used_ext, std::size_t vram_budget,
                                bool transient_ws) {
  using namespace enzo::ppm;
  const int ng = req.ng;
  const int max_rank = req.max_rank;
  const int max_ncolors = req.max_ncolors;
  const std::size_t total_cells = req.total_cells;

  for (int d = 0; d < max_rank; ++d) {
    e.all_unif_dir[d] = true;
    for (int g = 0; g < ng; ++g) {
      if (req.h_descs[g].uniform_dx[d] == 0) {
        e.all_unif_dir[d] = false;
        break;
      }
    }
  }

  std::vector<std::size_t> h_sfo[MAX_DIMENSION];
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    e.total_face_elems[d] = 0;
    const std::size_t nsf = e.key.subfaces[d].size();
    h_sfo[d].reserve(nsf + 1);
    h_sfo[d].push_back(0);
    for (const PpmSubgridFaceDesc &fd : e.key.subfaces[d]) {
      const std::size_t nfi = static_cast<std::size_t>(fd.fiend - fd.fistart + 1);
      const std::size_t nfj = static_cast<std::size_t>(fd.fjend - fd.fjstart + 1);
      e.total_face_elems[d] += nfi * nfj;
      h_sfo[d].push_back(e.total_face_elems[d]);
    }
  }

  const std::size_t need_ws = kWsTotalFields * total_cells * sizeof(Real);
  std::size_t need_col = 0;
  if (max_ncolors > 0) {
    const std::size_t bytes_per_color = enzo::max<std::size_t>(total_cells, 1) * sizeof(Real);
    const std::size_t max_col_ws_bytes = query_ppm_color_ws_cap_bytes(bytes_per_color);
    const int mem_chunk = enzo::max<int>(4, static_cast<int>(max_col_ws_bytes / bytes_per_color));
    e.color_chunk = enzo::min<int>(max_ncolors, mem_chunk);
    if (max_ncolors > 4) {
      need_col = static_cast<std::size_t>(e.color_chunk) * bytes_per_color;
    }
    e.fuse_col_post = (e.color_chunk == max_ncolors);
  }
  if (transient_ws) {
    e.uses_transient_ws = true;
    e.uses_coarse_ws = false;
    e.d_ws = nullptr;
    e.ws_bytes = need_ws;
    e.d_col_ws = nullptr;
    e.col_ws_bytes = need_col;
  } else {
    Real *ws_ptr = nullptr;
    Real *col_ws_ptr = nullptr;
    bool uses_coarse = false;
    if (!ensure_shared_ppm_workspaces(st, be, need_ws, need_col, vram_budget, uses_coarse, ws_ptr,
                                      col_ws_ptr)) {
      return false;
    }
    e.uses_transient_ws = false;
    e.uses_coarse_ws = uses_coarse;
    e.d_ws = ws_ptr;
    e.ws_bytes = need_ws;
    e.d_col_ws = col_ws_ptr;
    e.col_ws_bytes = need_col;
  }

  std::vector<std::int32_t> h_copy_toffs;
  if (req.h_copy_old != nullptr && req.copy_old_count > 0) {
    h_copy_toffs = enzo::batch::build_tile_offsets(
        req.copy_old_count,
        [&](std::size_t i) -> std::int32_t {
          return static_cast<std::int32_t>(req.h_copy_old[i].count);
        },
        4096);
  }

  auto &mp = e.meta_pack;
  e.sl_descs = mp.reserve<PpmGridDesc>(static_cast<std::size_t>(ng));
  const auto sl_offs = mp.reserve<std::size_t>(static_cast<std::size_t>(ng + 1));
  e.sl_cw = mp.reserve<Real>(enzo::max<std::size_t>(req.cw_count, 1));
  const auto sl_col = mp.reserve<int>(enzo::max<std::size_t>(req.colnum_count, 1));
  const auto sl_sp = mp.reserve<PpmSweepParams>(1);
  e.sl_ctrl = mp.reserve<PpmStepControl>(1);
  const auto sl_fb_gc = mp.reserve<IndirectGroupCount>(MAX_DIMENSION);
  enzo::staging::Slice<std::size_t> sl_sfo[MAX_DIMENSION];
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    if (!e.key.subfaces[d].empty()) {
      e.sl_sf[d] = mp.reserve(e.key.subfaces[d]);
      sl_sfo[d] = mp.reserve(h_sfo[d]);
    }
  }
  enzo::staging::Slice<std::int32_t> sl_co_toffs{};
  if (!h_copy_toffs.empty()) {
    e.sl_copy_old = mp.reserve<PpmCopyOldDesc>(req.copy_old_count);
    sl_co_toffs = mp.reserve(h_copy_toffs);
  }
  mp.allocate();
  mp.copy_in(e.sl_descs, req.h_descs, static_cast<std::size_t>(ng));
  mp.copy_in(sl_offs, req.h_cell_offsets, static_cast<std::size_t>(ng + 1));
  if (req.h_cw_all != nullptr && req.cw_count > 0) {
    mp.copy_in(e.sl_cw, req.h_cw_all, req.cw_count);
  } else {
    mp.zero_in(e.sl_cw);
  }
  if (req.h_colnum_all != nullptr && req.colnum_count > 0) {
    mp.copy_in(sl_col, req.h_colnum_all, req.colnum_count);
  } else {
    mp.zero_in(sl_col);
  }
  mp.copy_in_scalar(sl_sp, *req.base_sp);
  PpmStepControl init_ctrl{};
  init_ctrl.dt_override = req.dt_override;
  init_ctrl.use_dt_override = req.uniform_level_dt ? 1 : 0;
  init_ctrl.d_err_ext = d_err_ext;
  init_ctrl.d_fb_used_ext = d_fb_used_ext;
  mp.copy_in_scalar(e.sl_ctrl, init_ctrl);
  mp.zero_in(sl_fb_gc);
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    if (!e.sl_sf[d].empty()) {
      mp.copy_in(e.sl_sf[d], req.h_subfaces[d], req.subface_counts[d]);
      mp.copy_in(sl_sfo[d], h_sfo[d]);
    }
  }
  if (!e.sl_copy_old.empty()) {
    mp.copy_in(e.sl_copy_old, req.h_copy_old, req.copy_old_count);
    mp.copy_in(sl_co_toffs, h_copy_toffs);
  }
  if (!enzo::target::unified_memory_compiled() && be != nullptr && mp.total_bytes() > 0 &&
      be->memcpy_h2d_async(mp.device_base(), mp.host_base(), mp.total_bytes())) {
    // Uploaded asynchronously on the graph backend stream.
    e.host_dma_epoch = has_dirty_stream() ? current_sync_epoch() : 0u;
  } else {
    mp.upload(0, enzo::target::FieldGroupIndex::kCount);
    e.host_dma_epoch = 0u;
  }

  e.d_descs = mp.device_ptr(e.sl_descs);
  e.d_offs = mp.device_ptr(sl_offs);
  e.d_cw = mp.device_ptr(e.sl_cw);
  e.d_colnum = mp.device_ptr(sl_col);
  e.d_base_sp = mp.device_ptr(sl_sp);
  e.d_ctrl = mp.device_ptr(e.sl_ctrl);
  e.d_fb_gc = mp.device_ptr(sl_fb_gc);
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    if (!e.sl_sf[d].empty()) {
      e.d_subfaces[d] = mp.device_ptr(e.sl_sf[d]);
      e.d_subface_offs[d] = mp.device_ptr(sl_sfo[d]);
    }
  }
  if (!e.sl_copy_old.empty()) {
    e.d_copy_old = mp.device_ptr(e.sl_copy_old);
    e.d_copy_old_toffs = mp.device_ptr(sl_co_toffs);
    e.n_copy_old = static_cast<std::int32_t>(req.copy_old_count);
    e.n_copy_old_tiles = h_copy_toffs.back();
  }
  return true;
}

bool ensure_perm_tiles(GpuGraphBackend *be, PpmGraphCacheEntry &e, int ixyz) {
  using namespace enzo::ppm;
  const PpmSweepParams &bsp = e.key.base_sp;
  const int ng = e.key.ng;
  const int max_rank = e.key.max_rank;
  const int max_ncolors = e.key.max_ncolors;
  const bool can_prune = e.key.can_prune_transverse;

  PpmPermTilePack &tp = e.perm_tiles[ixyz];
  if (!tp.built) {
    auto build_box_toffs = [&](int dir, int prune0, int prune1, int lo_off, int hi_off,
                               std::int32_t kTile) -> std::vector<std::int32_t> {
      return enzo::batch::build_tile_offsets(
          static_cast<std::size_t>(ng),
          [&](std::size_t g) -> std::int32_t {
            const PpmSubBox b =
                ppm_sweep_subbox(e.key.descs[g], dir, prune0, prune1, lo_off, hi_off);
            return b.sz[0] * b.sz[1] * b.sz[2];
          },
          kTile);
    };

    std::vector<std::int32_t> h_pad1[MAX_DIMENSION];
    std::vector<std::int32_t> h_if128[MAX_DIMENSION];
    std::vector<std::int32_t> h_if256[MAX_DIMENSION];
    std::vector<std::int32_t> h_s5[MAX_DIMENSION];
    std::vector<std::int32_t> h_s6[MAX_DIMENSION];
    enzo::staging::Slice<std::int32_t> sl_pad1[MAX_DIMENSION];
    enzo::staging::Slice<std::int32_t> sl_if128[MAX_DIMENSION];
    enzo::staging::Slice<std::int32_t> sl_if256[MAX_DIMENSION];
    enzo::staging::Slice<std::int32_t> sl_s5[MAX_DIMENSION];
    enzo::staging::Slice<std::int32_t> sl_s6[MAX_DIMENSION];

    for (int step = 0; step < max_rank; ++step) {
      const int dir = (ixyz + step) % max_rank;
      if (!e.key.any_active_dir[dir]) {
        continue;
      }
      const int prune0 = (can_prune && step >= 1) ? ixyz : -1;
      const int prune1 = (can_prune && step >= 2) ? ((ixyz + 1) % max_rank) : -1;
      const bool is_last_pruned = (can_prune && step == max_rank - 1);
      if (bsp.cons_rec == 0 && e.all_unif_dir[dir]) {
        h_pad1[step] = build_box_toffs(dir, prune0, prune1, -1, 1, 256);
        sl_pad1[step] = tp.pack.reserve(h_pad1[step]);
      }
      h_if128[step] = build_box_toffs(dir, prune0, prune1, 0, 1, 128);
      sl_if128[step] = tp.pack.reserve(h_if128[step]);
      if (max_ncolors > 0 && e.all_unif_dir[dir]) {
        h_if256[step] = build_box_toffs(dir, prune0, prune1, 0, 1, 256);
        sl_if256[step] = tp.pack.reserve(h_if256[step]);
      }
      h_s5[step] = build_box_toffs(dir, prune0, prune1, is_last_pruned ? 0 : -3,
                                   is_last_pruned ? 0 : 3, 128);
      sl_s5[step] = tp.pack.reserve(h_s5[step]);
      if (bsp.dual_energy == 1) {
        h_s6[step] = build_box_toffs(dir, prune0, prune1, is_last_pruned ? 0 : -3,
                                     is_last_pruned ? 0 : 3, 256);
        sl_s6[step] = tp.pack.reserve(h_s6[step]);
      }
    }
    if (tp.pack.total_bytes() > 0) {
      tp.pack.allocate();
      for (int step = 0; step < max_rank; ++step) {
        if (!sl_pad1[step].empty()) {
          tp.pack.copy_in(sl_pad1[step], h_pad1[step]);
        }
        if (!sl_if128[step].empty()) {
          tp.pack.copy_in(sl_if128[step], h_if128[step]);
        }
        if (!sl_if256[step].empty()) {
          tp.pack.copy_in(sl_if256[step], h_if256[step]);
        }
        if (!sl_s5[step].empty()) {
          tp.pack.copy_in(sl_s5[step], h_s5[step]);
        }
        if (!sl_s6[step].empty()) {
          tp.pack.copy_in(sl_s6[step], h_s6[step]);
        }
      }
      if (!enzo::target::unified_memory_compiled() && be != nullptr && tp.pack.total_bytes() > 0 &&
          be->memcpy_h2d_async(tp.pack.device_base(), tp.pack.host_base(),
                               tp.pack.total_bytes())) {
        // Uploaded asynchronously on the graph backend stream.
      } else {
        tp.pack.upload(0, enzo::target::FieldGroupIndex::kCount);
      }
      for (int step = 0; step < max_rank; ++step) {
        if (!sl_pad1[step].empty()) {
          tp.pad1_256[step] = tp.pack.device_ptr(sl_pad1[step]);
          tp.n_pad1_256[step] = h_pad1[step].back();
        }
        if (!sl_if128[step].empty()) {
          tp.iface_128[step] = tp.pack.device_ptr(sl_if128[step]);
          tp.n_iface_128[step] = h_if128[step].back();
        }
        if (!sl_if256[step].empty()) {
          tp.iface_256[step] = tp.pack.device_ptr(sl_if256[step]);
          tp.n_iface_256[step] = h_if256[step].back();
        }
        if (!sl_s5[step].empty()) {
          tp.s5_128[step] = tp.pack.device_ptr(sl_s5[step]);
          tp.n_s5_128[step] = h_s5[step].back();
        }
        if (!sl_s6[step].empty()) {
          tp.s6_256[step] = tp.pack.device_ptr(sl_s6[step]);
          tp.n_s6_256[step] = h_s6[step].back();
        }
      }
    }
  tp.built = true;
  }
  return true;
}

PpmGraphSweepBindings make_ppm_sweep_bindings(const PpmGraphCacheEntry &e, int ixyz) noexcept {
  const PpmPermTilePack &tp = e.perm_tiles[ixyz];
  PpmGraphSweepBindings bind{};
  bind.base_sp = e.key.base_sp;
  bind.d_descs = e.d_descs;
  bind.d_offs = e.d_offs;
  bind.d_cw = e.d_cw;
  bind.d_colnum = e.d_colnum;
  bind.d_ws = e.d_ws;
  bind.d_col_ws = e.d_col_ws;
  bind.d_base_sp = e.d_base_sp;
  bind.d_ctrl = e.d_ctrl;
  bind.d_fb_gc = e.d_fb_gc;
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    bind.d_subfaces[d] = e.d_subfaces[d];
    bind.d_subface_offs[d] = e.d_subface_offs[d];
    bind.total_face_elems[d] = e.total_face_elems[d];
    bind.subface_counts[d] = static_cast<int>(e.key.subfaces[d].size());
    bind.d_pad1_256[d] = tp.pad1_256[d];
    bind.n_pad1_256[d] = tp.n_pad1_256[d];
    bind.d_iface_128[d] = tp.iface_128[d];
    bind.n_iface_128[d] = tp.n_iface_128[d];
    bind.d_iface_256[d] = tp.iface_256[d];
    bind.n_iface_256[d] = tp.n_iface_256[d];
    bind.d_s5_128[d] = tp.s5_128[d];
    bind.n_s5_128[d] = tp.n_s5_128[d];
    bind.d_s6_256[d] = tp.s6_256[d];
    bind.n_s6_256[d] = tp.n_s6_256[d];
    bind.all_unif_dir[d] = e.all_unif_dir[d];
    bind.any_active_dir[d] = e.key.any_active_dir[d];
  }
  bind.ng = e.key.ng;
  bind.total_cells = e.key.total_cells;
  bind.max_rank = e.key.max_rank;
  bind.max_ncolors = e.key.max_ncolors;
  bind.color_chunk = e.color_chunk;
  bind.fuse_col_post = e.fuse_col_post;
  bind.can_prune = e.key.can_prune_transverse;
  bind.ixyz = ixyz;
  bind.allow_conditional_fallback = true;
  return bind;
}

bool build_perm_graph(GpuGraphBackend *be, const PpmGraphKernelTable &kt, PpmGraphCacheEntry &e,
                      int ixyz) {
  GraphHandle graph{};
  if (!be->create_graph(graph)) {
    return false;
  }
  NodeHandle prev{};
  bool ok = true;

  // Node 0: Zero dynamic per-step flags (err_flag, fb_flag, fb_used) directly on GPU.
  {
    auto *d_flags_base =
        reinterpret_cast<std::uint8_t *>(e.d_ctrl) + offsetof(enzo::ppm::PpmStepControl, err_flag);
    constexpr std::size_t kFlagBytes = 3u * sizeof(std::int32_t);
    NodeHandle n_zero{};
    ok &= be->add_memset_node(graph, d_flags_base, 0u, kFlagBytes, nullptr, 0, n_zero);
    prev = n_zero;
  }

  // Optional Node 0b: Fused CopyBaryonFieldToOld (+ OldAccel) before PPM mutates BaryonSlab.
  if (ok && e.n_copy_old > 0 && e.n_copy_old_tiles > 0) {
    const KernelArg args[] = {
        KernelArg::from(e.d_copy_old),
        KernelArg::from(e.d_copy_old_toffs),
        KernelArg::from(e.n_copy_old),
    };
    const NodeHandle deps[] = {prev};
    NodeHandle n_copy{};
    ok &= be->add_kernel_node(graph, kt.copy_old,
                              Dim3{static_cast<std::uint32_t>(e.n_copy_old_tiles), 1, 1},
                              Dim3{256, 1, 1}, 0, args, sizeof(args) / sizeof(args[0]), deps, 1,
                              n_copy);
    prev = n_copy;
  }

  // Nodes 1..N: Full 3-axis PPM_DE sweep via shared single-source recorder.
  if (ok) {
    const PpmGraphSweepBindings bind = make_ppm_sweep_bindings(e, ixyz);
    ok &= append_ppm_sweep_nodes(be, graph, kt, bind, prev);
  }

  if (ok) {
    ok = be->instantiate(graph, e.exec[ixyz]);
  }
  be->destroy_graph(graph);
  return ok;
}

bool launch_perm_direct(GpuGraphBackend *be, const PpmGraphKernelTable &kt,
                        const PpmGraphCacheEntry &e, int ixyz) {
  if (e.n_copy_old > 0 && e.n_copy_old_tiles > 0) {
    const KernelArg args[] = {
        KernelArg::from(e.d_copy_old),
        KernelArg::from(e.d_copy_old_toffs),
        KernelArg::from(e.n_copy_old),
    };
    if (!be->launch_kernel(kt.copy_old,
                           Dim3{static_cast<std::uint32_t>(e.n_copy_old_tiles), 1, 1},
                           Dim3{256, 1, 1}, 0, args, sizeof(args) / sizeof(args[0]))) {
      return false;
    }
  }
  const PpmGraphSweepBindings bind = make_ppm_sweep_bindings(e, ixyz);
  return execute_ppm_sweep_direct(be, kt, bind);
}

inline std::uint32_t bucket_ppm_grid(std::uint32_t need, std::uint32_t cap) noexcept {
  if (need <= 16u) {
    return 16u;
  }
  if (need >= cap) {
    return cap;
  }
  std::uint32_t p = 32u;
  while (p < need && p < cap) {
    p <<= 1;
  }
  return (p < cap) ? p : cap;
}

bool shared_ppm_eligible(GpuGraphBackend *be, const PpmGraphKernelTable &kt,
                         const PpmGraphCacheEntry &e) noexcept {
  using namespace enzo::ppm;
  if (be == nullptr || !be->supports_conditional_nodes() || !kt.prep_step_ind ||
      !kt.copy_old_ind || !kt.init_pressure_ind || !kt.stage2_unif_clean_ind ||
      !kt.stage3_hllc_ind || !kt.stage3_twoshock_ind || !kt.stage4_unif_upwind_ind ||
      !kt.gate_fb_cond_ind || !kt.stage3b_fb_ind || !kt.stage4_unif_ind || !kt.stage5_ind ||
      !kt.stage6_ind || !kt.stage7_subface_ind) {
    return false;
  }
  const PpmSweepParams &bsp = e.key.base_sp;
  if (e.key.max_rank != 3 || bsp.ppm_flattening != 0 || bsp.ppm_diffusion != 0 ||
      bsp.ppm_steepening != 0 || bsp.cons_rec != 0) {
    return false;
  }
  if (bsp.riemann_solver != kPpmRiemannHLLC && bsp.riemann_solver != kPpmRiemannTwoShock) {
    return false;
  }
  if (!e.all_unif_dir[0] || !e.all_unif_dir[1] || !e.all_unif_dir[2]) {
    return false;
  }
  if (e.key.max_ncolors > 0 && (!e.fuse_col_post || e.d_col_ws == nullptr)) {
    return false;
  }
  return true;
}

GraphExecHandle get_or_build_shared_ppm_graph(PpmCacheState &st, GpuGraphBackend *be,
                                              int riemann_solver, bool dual_energy,
                                              bool has_colors, bool do_fb, bool has_copy_old,
                                              bool has_subfaces, std::uint32_t g_256,
                                              std::uint32_t g_128) {
  for (const auto &sg : st.shared_ppm_graphs) {
    if (sg.riemann_solver == riemann_solver && sg.dual_energy == dual_energy &&
        sg.has_colors == has_colors && sg.do_fb == do_fb && sg.has_copy_old == has_copy_old &&
        sg.has_subfaces == has_subfaces && sg.g_256 == g_256 && sg.g_128 == g_128 && sg.exec) {
      return sg.exec;
    }
  }
  if (!st.live_bind_pack.has_value()) {
    st.live_bind_pack.emplace();
    st.sl_live_bind = st.live_bind_pack->reserve<enzo::ppm::PpmGraphLiveBind>(1);
    st.live_bind_pack->allocate();
    st.live_bind_pack->zero_in(st.sl_live_bind);
  }
  const auto *d_bind = st.live_bind_pack->device_ptr(st.sl_live_bind);
  if (d_bind == nullptr) {
    return GraphExecHandle{};
  }
  const PpmGraphKernelTable &kt = st.kernels;
  GraphHandle graph{};
  if (!be->create_graph(graph)) {
    return GraphExecHandle{};
  }
  NodeHandle prev{};
  bool ok = true;
  auto add_node = [&](KernelHandle k, std::uint32_t gx, std::uint32_t bx, const KernelArg *args,
                      std::size_t nargs) {
    NodeHandle next{};
    if (!be->add_kernel_node(graph, k, Dim3{gx, 1u, 1u}, Dim3{bx, 1u, 1u}, 0u, args, nargs,
                             prev ? &prev : nullptr, prev ? 1u : 0u, next)) {
      ok = false;
      return;
    }
    prev = next;
  };

  const KernelArg arg_bind[] = {KernelArg::from(d_bind)};
  add_node(kt.prep_step_ind, 1u, 1u, arg_bind, 1u);
  if (ok && has_copy_old) {
    add_node(kt.copy_old_ind, g_256, 256u, arg_bind, 1u);
  }
  if (ok) {
    add_node(kt.init_pressure_ind, g_256, 256u, arg_bind, 1u);
  }
  const KernelHandle k3 =
      (riemann_solver == enzo::ppm::kPpmRiemannTwoShock) ? kt.stage3_twoshock_ind : kt.stage3_hllc_ind;
  for (std::int32_t step = 0; ok && step < 3; ++step) {
    const KernelArg arg_bs[] = {KernelArg::from(d_bind), KernelArg::from(step)};
    add_node(kt.stage2_unif_clean_ind, g_256, 256u, arg_bs, 2u);
    if (ok) {
      add_node(k3, g_128, 128u, arg_bs, 2u);
    }
    if (ok && has_colors) {
      add_node(kt.stage4_unif_upwind_ind, g_256, 256u, arg_bs, 2u);
    }
    if (ok && do_fb) {
      CondHandle cond_fb{};
      ok &= be->create_conditional_handle(graph, 0u, cond_fb);
      if (ok) {
        const std::uint64_t ch_val = cond_fb.value;
        const KernelArg gate_args[] = {KernelArg::from(d_bind), KernelArg::from(ch_val)};
        add_node(kt.gate_fb_cond_ind, 1u, 1u, gate_args, 2u);
      }
      if (ok) {
        NodeHandle n_if{};
        GraphHandle body{};
        ok &= be->add_if_node(graph, cond_fb, prev ? &prev : nullptr, prev ? 1u : 0u, n_if, body);
        if (ok) {
          NodeHandle n_fb{};
          ok &= be->add_kernel_node(body, kt.stage3b_fb_ind, Dim3{g_128, 1u, 1u},
                                    Dim3{128u, 1u, 1u}, 0u, arg_bs, 2u, nullptr, 0u, n_fb);
          if (ok && has_colors) {
            NodeHandle n_s4{};
            ok &= be->add_kernel_node(body, kt.stage4_unif_ind, Dim3{g_256, 1u, 1u},
                                      Dim3{256u, 1u, 1u}, 0u, arg_bs, 2u, &n_fb, 1u, n_s4);
          }
        }
        prev = n_if;
      }
    }
    if (ok) {
      add_node(kt.stage5_ind, g_128, 128u, arg_bs, 2u);
    }
    if (ok && dual_energy) {
      add_node(kt.stage6_ind, g_256, 256u, arg_bs, 2u);
    }
    if (ok && has_subfaces) {
      add_node(kt.stage7_subface_ind, g_256, 256u, arg_bs, 2u);
    }
  }

  GraphExecHandle exec{};
  if (ok) {
    ok = be->instantiate(graph, exec);
  }
  be->destroy_graph(graph);
  if (!ok || !exec) {
    return GraphExecHandle{};
  }
  st.shared_ppm_graphs.push_back(SharedPpmGraph{riemann_solver, dual_energy, has_colors, do_fb,
                                                has_copy_old, has_subfaces, g_256, g_128, exec});
  ++ppm_cache_stats().graph_builds;
  return exec;
}

int query_ppm_graph_min_uses() noexcept {
  static const int min_uses = []() noexcept -> int {
    const char *env = std::getenv("ENZO_GRAPH_PPM_MIN_USES");
    if (env != nullptr && env[0] != '\0') {
      char *end = nullptr;
      const long v = std::strtol(env, &end, 10);
      if (end != env && v >= 1) {
        return static_cast<int>(v);
      }
    }
    // Defer cuGraphInstantiate until the 6th use of an exact (topology, ixyz) permutation so
    // short-lived L5..L12 topologies (typically 1..3 uses/ixyz per rebuild) run direct
    // cuLaunchKernel without ~1.2 ms cuGraphInstantiateWithFlags churn that never pays back.
    return 6;
  }();
  return min_uses;
}

#endif  // defined(ENZO_GPU_GRAPHS)

// Computes runtime SM-scaled launch-bound active-cell threshold for PPM GPU
// command graphs. Levels exceeding this threshold are bandwidth-bound and run
// faster on OpenMP target offload without persistent graph workspace VRAM.
// Override with ENZO_GRAPH_PPM_MAX_CELLS_PER_SM (<= 0 disables the cell gate).
std::size_t query_ppm_graph_max_active_cells() noexcept {
  static const long long env_cpsm = []() noexcept -> long long {
    const char *env = std::getenv("ENZO_GRAPH_PPM_MAX_CELLS_PER_SM");
    if (env != nullptr && env[0] != '\0') {
      char *end = nullptr;
      const long long v = std::strtoll(env, &end, 10);
      if (end != env) {
        return v;
      }
    }
    return 65536LL;
  }();
  if (env_cpsm <= 0) {
    return 0;
  }
  const int num_sms = enzo::max<int>(1, enzo::device_pool::query_device_multiprocessor_count());
  return static_cast<std::size_t>(env_cpsm) * static_cast<std::size_t>(num_sms);
}

void print_ppm_graph_profile() noexcept {
  const auto st = get_ppm_graph_cache_stats(false);
  if (st.hits > 0 || st.misses > 0 || st.launches > 0 || st.vram_evictions > 0 ||
      st.gate_skips > 0) {
    auto *gbe = active_backend();
    const char *bname = (gbe != nullptr) ? gbe->name() : "NONE";
    const int cond = (gbe != nullptr && gbe->supports_conditional_nodes()) ? 1 : 0;
    std::printf(
        "[OMP_GPU_GRAPH] PPM (%s cond=%d): hits=%llu misses=%llu launches=%llu (direct=%llu "
        "gbuild=%llu) fb=%llu evict=%llu gate_skip=%llu\n",
        bname, cond, static_cast<unsigned long long>(st.hits),
        static_cast<unsigned long long>(st.misses), static_cast<unsigned long long>(st.launches),
        static_cast<unsigned long long>(st.direct_launches),
        static_cast<unsigned long long>(st.graph_builds),
        static_cast<unsigned long long>(st.fallback_triggers),
        static_cast<unsigned long long>(st.vram_evictions),
        static_cast<unsigned long long>(st.gate_skips));
    for (int lv = 0; lv < kPpmGraphStatLevels; ++lv) {
      if (st.lvl_launches[lv] > 0 || st.lvl_misses[lv] > 0 || st.lvl_gate_skips[lv] > 0) {
        std::printf(
            "[OMP_GPU_GRAPH_LVL] PPM L%d: hits=%llu misses=%llu launches=%llu fb=%llu "
            "gate_skip=%llu\n",
            lv, static_cast<unsigned long long>(st.lvl_hits[lv]),
            static_cast<unsigned long long>(st.lvl_misses[lv]),
            static_cast<unsigned long long>(st.lvl_launches[lv]),
            static_cast<unsigned long long>(st.lvl_fb[lv]),
            static_cast<unsigned long long>(st.lvl_gate_skips[lv]));
      }
    }
  }
}

void invalidate_ppm_graph_cache_from_level(int min_level) noexcept {
#if defined(ENZO_GPU_GRAPHS)
  if (!g_ppm_cache_alive.load(std::memory_order_acquire)) {
    return;
  }
  std::lock_guard<std::mutex> lock(ppm_cache_mutex());
  if (!g_ppm_cache_alive.load(std::memory_order_acquire)) {
    return;
  }
  auto &st = cache_state();
  GpuGraphBackend *be = st.kernels.backend;
  st.entries.erase(std::remove_if(st.entries.begin(), st.entries.end(),
                                  [&](std::unique_ptr<PpmGraphCacheEntry> &ep) {
                                    if (!ep) {
                                      return true;
                                    }
                                    if (ep->key.level < 0 || ep->key.level >= min_level) {
                                      ep->release(be);
                                      return true;
                                    }
                                    return false;
                                  }),
                   st.entries.end());
#endif
}

void evict_ppm_graph_cache_entries() noexcept {
#if defined(ENZO_GPU_GRAPHS)
  if (!g_ppm_cache_alive.load(std::memory_order_acquire)) {
    return;
  }
  std::unique_lock<std::mutex> lock(ppm_cache_mutex(), std::try_to_lock);
  if (!lock.owns_lock() || !g_ppm_cache_alive.load(std::memory_order_acquire)) {
    return;
  }
  auto &st = cache_state();
  if (st.entries.empty() && st.total_shared_bytes() == 0) {
    return;
  }
  GpuGraphBackend *be = st.kernels.backend;
  // Pass 1: Evict coarse tier (> 128 MiB, L2/L3) first so L4..L8 fine graphs stay warm
  // while immediately returning large VRAM headroom to L1.
  if (st.coarse_ws != nullptr || st.coarse_col_ws != nullptr) {
    st.entries.erase(std::remove_if(st.entries.begin(), st.entries.end(),
                                    [&](std::unique_ptr<PpmGraphCacheEntry> &ep) {
                                      if (!ep || (!ep->uses_transient_ws && ep->uses_coarse_ws)) {
                                        if (ep) {
                                          ep->release(be);
                                        }
                                        return true;
                                      }
                                      return false;
                                    }),
                     st.entries.end());
    st.release_coarse_workspaces();
  } else {
    // Pass 2: Under sustained pressure (e.g. tight pool), release fine tier as well.
    for (auto &ep : st.entries) {
      if (ep) {
        ep->release(be);
      }
    }
    st.entries.clear();
    st.release_fine_workspaces();
  }
  ++ppm_cache_stats().vram_evictions;
#endif
}

}  // namespace

void invalidate_ppm_graph_cache() noexcept {
#if defined(ENZO_GPU_GRAPHS)
  if (!g_ppm_cache_alive.load(std::memory_order_acquire)) {
    return;
  }
  std::lock_guard<std::mutex> lock(ppm_cache_mutex());
  if (!g_ppm_cache_alive.load(std::memory_order_acquire)) {
    return;
  }
  auto &st = cache_state();
  GpuGraphBackend *be = st.kernels.backend;
  for (auto &ep : st.entries) {
    if (ep) {
      ep->release(be);
    }
  }
  st.entries.clear();
  st.release_shared_ppm_graphs(be);
  st.release_shared_workspaces();
  st.err_flag.release();
  st.fb_flag.release();
  st.kernels.release();
#endif
}

bool ppm_graph_eligible([[maybe_unused]] std::size_t active_cells,
                        [[maybe_unused]] std::size_t total_cells, [[maybe_unused]] int max_ncolors,
                        [[maybe_unused]] bool is_chunked) noexcept {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (!graphs_enabled() || is_chunked || total_cells == 0) {
    return false;
  }
  GpuGraphBackend *be = active_backend();
  return (be != nullptr && be->is_available());
#endif
}

PpmGraphCacheStats get_ppm_graph_cache_stats(bool reset) noexcept {
  std::lock_guard<std::mutex> lock(ppm_cache_mutex());
  PpmGraphCacheStats out = ppm_cache_stats();
  if (reset) {
    ppm_cache_stats() = PpmGraphCacheStats{};
  }
  return out;
}

bool try_execute_ppm_graph([[maybe_unused]] const PpmGraphBatchRequest &req,
                           [[maybe_unused]] int ixyz, std::int32_t &out_err) {
  out_err = 0;
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (!graphs_enabled() || req.base_sp == nullptr || req.h_descs == nullptr || req.ng <= 0 ||
      req.total_cells == 0 || ixyz < 0 || ixyz >= MAX_DIMENSION) {
    return false;
  }
  GpuGraphBackend *be = active_backend();
  if (be == nullptr || !be->is_available()) {
    return false;
  }

  std::lock_guard<std::mutex> lock(ppm_cache_mutex());
  auto &st = cache_state();
  if (!st.registered_invalidator) {
    st.registered_invalidator = true;
    register_cache_invalidator(&invalidate_ppm_graph_cache);
    register_level_cache_invalidator(&invalidate_ppm_graph_cache_from_level);
    enzo::device_pool::register_vram_cache_evictor(&evict_ppm_graph_cache_entries);
    enzo_omp::register_profile_reporter(&print_ppm_graph_profile);
  }
  if (!st.kernels.ensure_loaded(be)) {
    return false;
  }

  std::size_t est_bytes = enzo::ppm::kWsTotalFields * req.total_cells * sizeof(Real);
  if (req.max_ncolors > 4) {
    const std::size_t bpc = enzo::max<std::size_t>(req.total_cells, 1) * sizeof(Real);
    const std::size_t col_cap = query_ppm_color_ws_cap_bytes(bpc);
    const int est_chunk =
        enzo::min<int>(req.max_ncolors, enzo::max<int>(4, static_cast<int>(col_cap / bpc)));
    est_bytes += static_cast<std::size_t>(est_chunk) * bpc;
  }

  // Runtime hardware-proportional gate: coarse/bandwidth-bound levels (> max_cells_per_sm *
  // num_sms, > 50% of graph VRAM budget, or chunked sub-batches) run direct CUDA kernels with
  // transient pooled workspaces (0 extra persistent VRAM, 0 OpenMP offload sync overhead)
  // while fine levels share persistent workspaces + reusable CUDA graphs.
  const std::size_t max_act = query_ppm_graph_max_active_cells();
  const std::size_t vram_budget = query_ppm_cache_vram_budget_bytes(st.total_shared_bytes());
  const bool need_transient_ws = req.is_chunked || (max_act > 0 && req.active_cells > max_act) ||
                                 (vram_budget > 0 && est_bytes > vram_budget / 2);

  const int cur_dev = enzo::target::target_device();
  st.err_flag.ensure(cur_dev);
  st.fb_flag.ensure(cur_dev);
  const bool use_zc_flags = st.err_flag.is_zero_copy() && st.fb_flag.is_zero_copy();
  std::int32_t *const d_err_ext = use_zc_flags ? st.err_flag.device_ptr() : nullptr;
  std::int32_t *const d_fb_ext = use_zc_flags ? st.fb_flag.device_ptr() : nullptr;

  PpmGraphCacheEntry tmp_chunk_entry{};
  PpmGraphCacheEntry *entry = nullptr;
  if (req.is_chunked) {
    tmp_chunk_entry.key = make_topology_key(req, 0u);
    if (!init_cache_entry_resources(st, be, tmp_chunk_entry, req, d_err_ext, d_fb_ext, vram_budget,
                                    /*transient_ws=*/true)) {
      tmp_chunk_entry.release(be);
      return false;
    }
    entry = &tmp_chunk_entry;
  }
  // O(1) epoch fast-hit path when level + child grid topologies are unchanged.
  if (entry == nullptr && req.level >= 0 && req.level_epoch != 0) {
    enzo::ppm::PpmSweepParams bsp = *req.base_sp;
    bsp.dt = Real(0.0);
    const bool can_prune = (req.base_sp->ppm_diffusion == 0 && req.ng > 1);
    const std::size_t req_col = (req.h_colnum_all != nullptr) ? req.colnum_count : 0u;
    const std::size_t req_co = (req.h_copy_old != nullptr) ? req.copy_old_count : 0u;
    for (auto &ep : st.entries) {
      if (!ep || ep->uses_transient_ws != need_transient_ws || ep->key.level != req.level ||
          ep->key.level_epoch != req.level_epoch || ep->key.child_epoch != req.child_epoch ||
          ep->key.ng != req.ng || ep->key.total_cells != req.total_cells ||
          ep->key.cw_count != req.cw_count || ep->key.colnum_all.size() != req_col ||
          ep->key.max_rank != req.max_rank || ep->key.max_ncolors != req.max_ncolors ||
          ep->key.can_prune_transverse != can_prune ||
          ep->key.uniform_level_dt != req.uniform_level_dt ||
          ep->key.copy_old_counts.size() != req_co || !ppm_sweep_params_equal(ep->key.base_sp, bsp)) {
        continue;
      }
      bool dims_ok = true;
      for (int d = 0; d < MAX_DIMENSION; ++d) {
        const std::size_t req_sf = (req.h_subfaces[d] != nullptr) ? req.subface_counts[d] : 0u;
        if (ep->key.any_active_dir[d] != req.any_active_dir[d] ||
            ep->key.subfaces[d].size() != req_sf) {
          dims_ok = false;
          break;
        }
      }
      if (dims_ok) {
        entry = ep.get();
        break;
      }
    }
  }
  std::uint64_t req_hash = 0;
  if (entry == nullptr) {
    req_hash = hash_ppm_request(req);
    for (auto &ep : st.entries) {
      if (ep && ep->uses_transient_ws == need_transient_ws &&
          ppm_key_matches_request(ep->key, req_hash, req)) {
        entry = ep.get();
        break;
      }
    }
  }

  if (entry == nullptr) {
    ++ppm_cache_stats().misses;
    if (req.level >= 0 && req.level < kPpmGraphStatLevels) {
      ++ppm_cache_stats().lvl_misses[req.level];
    }
    // Replace any stale entry for the same AMR level before allocating so a
    // changed subface layout never duplicates per-level workspace VRAM.
    if (req.level >= 0) {
      st.entries.erase(std::remove_if(st.entries.begin(), st.entries.end(),
                                      [&](std::unique_ptr<PpmGraphCacheEntry> &ep) {
                                        if (ep && ep->key.level == req.level) {
                                          ep->release(be);
                                          return true;
                                        }
                                        return false;
                                      }),
                       st.entries.end());
    }
    evict_ppm_cache_lru_for_budget(st, be, 0);
    auto fresh = std::make_unique<PpmGraphCacheEntry>();
    fresh->key = make_topology_key(req, req_hash);
    if (!init_cache_entry_resources(st, be, *fresh, req, d_err_ext, d_fb_ext, vram_budget,
                                    need_transient_ws)) {
      fresh->release(be);
      return false;
    }
    entry = fresh.get();
    st.entries.push_back(std::move(fresh));
  } else if (!req.is_chunked) {
    ++ppm_cache_stats().hits;
    if (req.level >= 0 && req.level < kPpmGraphStatLevels) {
      ++ppm_cache_stats().lvl_hits[req.level];
    }
    // Refresh live grid descriptors (slab pointers, cosmology scalars, and dt when
    // non-uniform), comoving cell widths `a(t)*dx`, and subgrid flux pointers.
    // Sync host staging buffer lazily ONLY if at least one slice actually changed.
    bool host_buf_synced = false;
    auto ensure_host_buf_free = [&]() {
      if (!host_buf_synced) {
        if (entry->host_dma_epoch != 0u && entry->host_dma_epoch == current_sync_epoch()) {
          sync_active_backend_if_dirty();
        }
        entry->host_dma_epoch = 0u;
        host_buf_synced = true;
      }
    };
    if (ppm_live_descs_changed(entry->meta_pack.host_ptr(entry->sl_descs), req.h_descs, req.ng,
                               req.uniform_level_dt)) {
      ensure_host_buf_free();
      entry->meta_pack.copy_in(entry->sl_descs, req.h_descs, static_cast<std::size_t>(req.ng));
      upload_slice_fast(be, entry->meta_pack, entry->sl_descs, &entry->host_dma_epoch);
    }
    if (req.h_cw_all != nullptr && req.cw_count > 0) {
      const std::size_t cw_bytes = req.cw_count * sizeof(Real);
      if (std::memcmp(entry->meta_pack.host_ptr(entry->sl_cw), req.h_cw_all, cw_bytes) != 0) {
        ensure_host_buf_free();
        entry->meta_pack.copy_in(entry->sl_cw, req.h_cw_all, req.cw_count);
        upload_slice_fast(be, entry->meta_pack, entry->sl_cw, &entry->host_dma_epoch);
      }
    }
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      if (!entry->sl_sf[d].empty() && req.h_subfaces[d] != nullptr && req.subface_counts[d] > 0) {
        const std::size_t sf_bytes =
            req.subface_counts[d] * sizeof(enzo::ppm::PpmSubgridFaceDesc);
        if (std::memcmp(entry->meta_pack.host_ptr(entry->sl_sf[d]), req.h_subfaces[d], sf_bytes) !=
            0) {
          ensure_host_buf_free();
          entry->meta_pack.copy_in(entry->sl_sf[d], req.h_subfaces[d], req.subface_counts[d]);
          upload_slice_fast(be, entry->meta_pack, entry->sl_sf[d], &entry->host_dma_epoch);
        }
      }
    }
    if (!entry->sl_copy_old.empty() && req.h_copy_old != nullptr && req.copy_old_count > 0) {
      const std::size_t co_bytes = req.copy_old_count * sizeof(PpmCopyOldDesc);
      if (std::memcmp(entry->meta_pack.host_ptr(entry->sl_copy_old), req.h_copy_old, co_bytes) !=
          0) {
        ensure_host_buf_free();
        entry->meta_pack.copy_in(entry->sl_copy_old, req.h_copy_old, req.copy_old_count);
        upload_slice_fast(be, entry->meta_pack, entry->sl_copy_old, &entry->host_dma_epoch);
      }
    }
  }

  entry->last_used_tick = ++st.lru_tick;

  if (!ensure_perm_tiles(be, *entry, ixyz)) {
    return false;
  }

  const bool defer_sync = (use_zc_flags && async_pipeline_enabled());
  std::int32_t fb_used = 0;
  if (use_zc_flags) {
    // Check any sticky error latched by a previous async PPM launch before launching next.
    if (const std::int32_t prev_err = st.err_flag.read_and_clear(); prev_err != 0) {
      out_err = prev_err;
      be->sync();
      if (req.is_chunked) {
        tmp_chunk_entry.release(be);
      }
      return true;
    }
    if (!defer_sync) {
      st.fb_flag.clear();
    }
  }

  Real *trans_ws = nullptr;
  Real *trans_col_ws = nullptr;
  if (entry->uses_transient_ws) {
    trans_ws = static_cast<Real *>(enzo::device_pool::alloc_device_slab(entry->ws_bytes));
    if (trans_ws == nullptr) {
      if (req.is_chunked) {
        tmp_chunk_entry.release(be);
      }
      return false;
    }
    if (entry->col_ws_bytes > 0) {
      trans_col_ws =
          static_cast<Real *>(enzo::device_pool::alloc_device_slab(entry->col_ws_bytes));
      if (trans_col_ws == nullptr) {
        enzo::device_pool::free_device_slab(trans_ws, entry->ws_bytes);
        if (req.is_chunked) {
          tmp_chunk_entry.release(be);
        }
        return false;
      }
    }
    entry->d_ws = trans_ws;
    entry->d_col_ws = trans_col_ws;
  }
  auto release_transient_ws = [&]() noexcept {
    if (entry->uses_transient_ws) {
      entry->d_ws = nullptr;
      entry->d_col_ws = nullptr;
      if (trans_col_ws != nullptr) {
        enzo::device_pool::free_device_slab(trans_col_ws, entry->col_ws_bytes);
        trans_col_ws = nullptr;
      }
      if (trans_ws != nullptr) {
        enzo::device_pool::free_device_slab(trans_ws, entry->ws_bytes);
        trans_ws = nullptr;
      }
    }
  };

  // Fast topology-independent SharedPpmGraph path (0 per-topology cuGraphInstantiate churn,
  // 0 direct cuLaunchKernel cascades, hardware-skipped Stage 3b/4 fallback on all levels).
  GraphExecHandle shared_exec{};
  if (shared_ppm_eligible(be, st.kernels, *entry)) {
    const PpmPermTilePack &tp = entry->perm_tiles[ixyz];
    const auto &bsp = entry->key.base_sp;
    const bool has_colors = (entry->key.max_ncolors > 0);
    const bool dual_energy = (bsp.dual_energy == 1);
    const bool do_fb = (bsp.riemann_fallback != 0);
    const bool has_copy_old = (entry->n_copy_old > 0 && entry->n_copy_old_tiles > 0);
    bool has_subfaces = false;
    std::uint32_t need_256 =
        static_cast<std::uint32_t>((entry->key.total_cells + 255u) / 256u);
    if (has_copy_old && static_cast<std::uint32_t>(entry->n_copy_old_tiles) > need_256) {
      need_256 = static_cast<std::uint32_t>(entry->n_copy_old_tiles);
    }
    std::uint32_t need_128 = 1u;
    for (int step = 0; step < 3; ++step) {
      const int dir = (ixyz + step) % 3;
      if (!entry->key.any_active_dir[dir]) {
        continue;
      }
      need_256 = enzo::max<std::uint32_t>(need_256, static_cast<std::uint32_t>(tp.n_pad1_256[step]));
      need_256 = enzo::max<std::uint32_t>(need_256, static_cast<std::uint32_t>(tp.n_iface_256[step]));
      need_256 = enzo::max<std::uint32_t>(need_256, static_cast<std::uint32_t>(tp.n_s6_256[step]));
      need_128 = enzo::max<std::uint32_t>(need_128, static_cast<std::uint32_t>(tp.n_iface_128[step]));
      need_128 = enzo::max<std::uint32_t>(need_128, static_cast<std::uint32_t>(tp.n_s5_128[step]));
      if (entry->total_face_elems[dir] > 0 && !entry->key.subfaces[dir].empty()) {
        has_subfaces = true;
        const std::uint32_t sf_blks =
            static_cast<std::uint32_t>((entry->total_face_elems[dir] + 255u) / 256u);
        need_256 = enzo::max<std::uint32_t>(need_256, sf_blks);
      }
    }
    const int num_sms = enzo::max<int>(1, enzo::device_pool::query_device_multiprocessor_count());
    const std::uint32_t g_256 =
        bucket_ppm_grid(need_256, static_cast<std::uint32_t>(num_sms * 8));
    const std::uint32_t g_128 =
        bucket_ppm_grid(need_128, static_cast<std::uint32_t>(num_sms * 12));
    shared_exec = get_or_build_shared_ppm_graph(st, be, bsp.riemann_solver, dual_energy, has_colors,
                                                do_fb, has_copy_old, has_subfaces, g_256, g_128);
    if (shared_exec) {
      enzo::ppm::PpmGraphLiveBind h_bind{};
      h_bind.d_descs = entry->d_descs;
      h_bind.d_offs = entry->d_offs;
      h_bind.d_cw = entry->d_cw;
      h_bind.d_colnum = entry->d_colnum;
      h_bind.d_ws = entry->d_ws;
      h_bind.d_col_ws = entry->d_col_ws;
      h_bind.d_base_sp = entry->d_base_sp;
      h_bind.d_ctrl = entry->d_ctrl;
      h_bind.d_err_ext = d_err_ext;
      h_bind.d_fb_used_ext = d_fb_ext;
      h_bind.d_copy_old = entry->d_copy_old;
      h_bind.d_copy_old_toffs = entry->d_copy_old_toffs;
      h_bind.total_cells = static_cast<std::uint64_t>(entry->key.total_cells);
      h_bind.dt_override = req.dt_override;
      h_bind.use_dt_override = req.uniform_level_dt ? 1 : 0;
      h_bind.ng = entry->key.ng;
      h_bind.max_ncolors = entry->key.max_ncolors;
      h_bind.n_copy_old = entry->n_copy_old;
      h_bind.n_copy_old_tiles = entry->n_copy_old_tiles;
      h_bind.prob_type = bsp.problem_type;
      h_bind.self_grav = bsp.self_gravity;
      h_bind.do_fb = do_fb ? 1 : 0;
      const bool can_prune = entry->key.can_prune_transverse;
      for (int step = 0; step < 3; ++step) {
        const int dir = (ixyz + step) % 3;
        if (!entry->key.any_active_dir[dir]) {
          h_bind.step_dir[step] = -1;
          continue;
        }
        h_bind.step_dir[step] = dir;
        h_bind.step_prune0[step] = (can_prune && step >= 1) ? ixyz : -1;
        h_bind.step_prune1[step] = (can_prune && step >= 2) ? ((ixyz + 1) % 3) : -1;
        h_bind.step_is_last_pruned[step] = (can_prune && step == 2) ? 1 : 0;
        h_bind.d_subfaces[step] = entry->d_subfaces[dir];
        h_bind.d_subface_offs[step] = entry->d_subface_offs[dir];
        h_bind.total_face_elems[step] = static_cast<std::uint64_t>(entry->total_face_elems[dir]);
        h_bind.subface_counts[step] = static_cast<std::int32_t>(entry->key.subfaces[dir].size());
        h_bind.d_pad1_256[step] = tp.pad1_256[step];
        h_bind.n_pad1_256[step] = tp.n_pad1_256[step];
        h_bind.d_iface_128[step] = tp.iface_128[step];
        h_bind.n_iface_128[step] = tp.n_iface_128[step];
        h_bind.d_iface_256[step] = tp.iface_256[step];
        h_bind.n_iface_256[step] = tp.n_iface_256[step];
        h_bind.d_s5_128[step] = tp.s5_128[step];
        h_bind.n_s5_128[step] = tp.n_s5_128[step];
        h_bind.d_s6_256[step] = tp.s6_256[step];
        h_bind.n_s6_256[step] = tp.n_s6_256[step];
      }
      auto *d_live = st.live_bind_pack->device_ptr(st.sl_live_bind);
      if (!upload_h2d_ring_async(be, d_live, &h_bind, sizeof(h_bind))) {
        if (st.live_bind_busy_epoch != 0u && st.live_bind_busy_epoch == current_sync_epoch()) {
          sync_active_backend_if_dirty();
        }
        st.live_bind_pack->copy_in_scalar(st.sl_live_bind, h_bind);
        upload_slice_fast(be, *st.live_bind_pack, st.sl_live_bind, &st.live_bind_busy_epoch);
      }
    }
  }

  if (shared_exec) {
    if (!be->launch(shared_exec)) {
      release_transient_ws();
      if (req.is_chunked) {
        tmp_chunk_entry.release(be);
      }
      return false;
    }
    if (!defer_sync && !be->sync()) {
      release_transient_ws();
      if (req.is_chunked) {
        tmp_chunk_entry.release(be);
      }
      return false;
    }
  } else {
    const int cur_perm_use = ++entry->perm_uses[ixyz];
    const bool want_graph =
        !entry->uses_transient_ws &&
        (entry->exec[ixyz] || cur_perm_use >= query_ppm_graph_min_uses());
    if (want_graph && !entry->exec[ixyz]) {
      if (!build_perm_graph(be, st.kernels, *entry, ixyz)) {
        release_transient_ws();
        if (req.is_chunked) {
          tmp_chunk_entry.release(be);
        }
        return false;
      }
      ++ppm_cache_stats().graph_builds;
    }
    const bool run_direct = entry->uses_transient_ws || !entry->exec[ixyz];

    // Update dynamic step control (`dt_override`, `use_dt_override`) — 8-byte async H2D via
    // pinned host ring (zero stream sync) for graph replay, or full control struct upload to
    // zero flags cleanly for direct stream-ordered launches.
    if (entry->host_dma_epoch != 0u && entry->host_dma_epoch == current_sync_epoch()) {
      sync_active_backend_if_dirty();
    }
    entry->host_dma_epoch = 0u;
    auto *h_ctrl = entry->meta_pack.host_ptr(entry->sl_ctrl);
    const bool ext_changed = (h_ctrl->d_err_ext != d_err_ext || h_ctrl->d_fb_used_ext != d_fb_ext);
    h_ctrl->dt_override = req.dt_override;
    h_ctrl->use_dt_override = req.uniform_level_dt ? 1 : 0;
    h_ctrl->d_err_ext = d_err_ext;
    h_ctrl->d_fb_used_ext = d_fb_ext;
    if (run_direct) {
      h_ctrl->err_flag = 0;
      h_ctrl->fb_flag = 0;
      h_ctrl->fb_used = 0;
    }
    const std::size_t ctrl_up_bytes =
        (run_direct || ext_changed) ? sizeof(enzo::ppm::PpmStepControl)
                                    : offsetof(enzo::ppm::PpmStepControl, err_flag);
    upload_slice_fast(be, entry->meta_pack, entry->sl_ctrl, &entry->host_dma_epoch, ctrl_up_bytes);

    if (run_direct) {
      if (!launch_perm_direct(be, st.kernels, *entry, ixyz)) {
        release_transient_ws();
        if (req.is_chunked) {
          tmp_chunk_entry.release(be);
        }
        return false;
      }
      if (!defer_sync && !be->sync()) {
        release_transient_ws();
        if (req.is_chunked) {
          tmp_chunk_entry.release(be);
        }
        return false;
      }
      ++ppm_cache_stats().direct_launches;
    } else {
      if (!be->launch(entry->exec[ixyz])) {
        release_transient_ws();
        if (req.is_chunked) {
          tmp_chunk_entry.release(be);
        }
        return false;
      }
      if (!defer_sync && !be->sync()) {
        release_transient_ws();
        if (req.is_chunked) {
          tmp_chunk_entry.release(be);
        }
        return false;
      }
    }
  }
  entry->busy_epoch = has_dirty_stream() ? current_sync_epoch() : 0u;
  release_transient_ws();
  ++ppm_cache_stats().launches;
  if (req.level >= 0 && req.level < kPpmGraphStatLevels) {
    ++ppm_cache_stats().lvl_launches[req.level];
  }

  if (use_zc_flags) {
    out_err = st.err_flag.read_and_clear();
    fb_used = st.fb_flag.read_and_clear();
  } else {
    const enzo::ppm::PpmStepControl ctrl_out =
        entry->meta_pack.download_scalar(entry->sl_ctrl, 0, enzo::target::FieldGroupIndex::kCount);
    out_err = ctrl_out.err_flag;
    fb_used = ctrl_out.fb_used;
  }
  if (req.is_chunked) {
    tmp_chunk_entry.release(be);
  }
  if (fb_used != 0) {
    ++ppm_cache_stats().fallback_triggers;
    if (req.level >= 0 && req.level < kPpmGraphStatLevels) {
      ++ppm_cache_stats().lvl_fb[req.level];
    }
  }
  return true;
#endif
}

bool get_cached_ppm_level([[maybe_unused]] int level, [[maybe_unused]] int num_grids,
                          [[maybe_unused]] std::uint64_t level_epoch,
                          [[maybe_unused]] std::uint64_t child_epoch, PpmCacheSnap &out,
                          [[maybe_unused]] bool allow_stale_subfaces) {
  out = PpmCacheSnap{};
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (!g_ppm_cache_alive.load(std::memory_order_acquire) || level < 0 || num_grids <= 0) {
    return false;
  }
  GpuGraphBackend *be = active_backend();
  if (be == nullptr || !be->is_available()) {
    return false;
  }
  const std::uint64_t cur_ep = level_epoch;
  const std::uint64_t cur_child_ep = child_epoch;
  std::lock_guard<std::mutex> lock(ppm_cache_mutex());
  auto &st = cache_state();
  PpmGraphCacheEntry *best = nullptr;
  for (auto &ep : st.entries) {
    if (ep && !ep->uses_transient_ws && ep->key.level == level && ep->key.level_epoch == cur_ep &&
        ep->key.child_epoch == cur_child_ep && ep->key.ng == num_grids && ep->d_descs != nullptr &&
        ep->d_ws != nullptr && shared_ppm_eligible(be, st.kernels, *ep)) {
      if (best == nullptr || ep->last_used_tick > best->last_used_tick) {
        best = ep.get();
      }
    }
  }
  if (best == nullptr && allow_stale_subfaces) {
    for (auto &ep : st.entries) {
      if (ep && !ep->uses_transient_ws && ep->key.level == level && ep->key.level_epoch == cur_ep &&
          ep->key.ng == num_grids && ep->d_descs != nullptr && ep->d_ws != nullptr &&
          shared_ppm_eligible(be, st.kernels, *ep)) {
        if (best == nullptr || ep->last_used_tick > best->last_used_tick) {
          best = ep.get();
        }
      }
    }
  }
  if (best == nullptr) {
    return false;
  }
  for (int ixyz = 0; ixyz < 3; ++ixyz) {
    if (!ensure_perm_tiles(be, *best, ixyz)) {
      return false;
    }
  }
  const auto &bsp = best->key.base_sp;
  const bool do_fb = (bsp.riemann_fallback != 0);
  const bool can_prune = best->key.can_prune_transverse;
  out.valid = true;
  out.subfaces_stale = (best->key.child_epoch != cur_child_ep);
  out.d_descs = best->d_descs;
  out.d_offs = best->d_offs;
  out.d_cw = best->d_cw;
  out.d_colnum = best->d_colnum;
  out.d_base_sp = best->d_base_sp;
  out.d_ctrl = best->d_ctrl;
  out.d_ws = best->d_ws;
  out.d_col_ws = best->d_col_ws;
  out.ng = best->key.ng;
  out.total_cells = static_cast<std::uint64_t>(best->key.total_cells);
  out.cw_count = static_cast<std::int32_t>(best->key.cw_count);
  out.max_rank = best->key.max_rank;
  out.max_ncolors = best->key.max_ncolors;
  out.n_copy_old = best->n_copy_old;
  out.n_copy_old_tiles = best->n_copy_old_tiles;
  out.riemann_solver = bsp.riemann_solver;
  out.dual_energy = (bsp.dual_energy == 1);
  out.do_fb = do_fb;
  out.uniform_level_dt = best->key.uniform_level_dt;
  out.prob_type = bsp.problem_type;
  out.self_grav = bsp.self_gravity;
  for (int d = 0; d < 3; ++d) {
    out.h_subfaces[d] = best->key.subfaces[d];
    out.d_subface_offs[d] = best->d_subface_offs[d];
    out.total_face_elems[d] = static_cast<std::uint64_t>(best->total_face_elems[d]);
  }
  for (int ixyz = 0; ixyz < 3; ++ixyz) {
    const PpmPermTilePack &tp = best->perm_tiles[ixyz];
    enzo::ppm::PpmGraphLiveBind b{};
    b.d_descs = best->d_descs;
    b.d_offs = best->d_offs;
    b.d_cw = best->d_cw;
    b.d_colnum = best->d_colnum;
    b.d_ws = best->d_ws;
    b.d_col_ws = best->d_col_ws;
    b.d_base_sp = best->d_base_sp;
    b.d_ctrl = best->d_ctrl;
    b.d_err_ext = nullptr;
    b.d_fb_used_ext = nullptr;
    b.d_copy_old = best->d_copy_old;
    b.d_copy_old_toffs = best->d_copy_old_toffs;
    b.total_cells = static_cast<std::uint64_t>(best->key.total_cells);
    b.dt_override = Real(0.0);
    b.use_dt_override = 1;
    b.ng = best->key.ng;
    b.max_ncolors = best->key.max_ncolors;
    b.n_copy_old = best->n_copy_old;
    b.n_copy_old_tiles = best->n_copy_old_tiles;
    b.prob_type = bsp.problem_type;
    b.self_grav = bsp.self_gravity;
    b.do_fb = do_fb ? 1 : 0;
    for (int step = 0; step < 3; ++step) {
      const int dir = (ixyz + step) % 3;
      if (!best->key.any_active_dir[dir]) {
        b.step_dir[step] = -1;
        continue;
      }
      b.step_dir[step] = dir;
      b.step_prune0[step] = (can_prune && step >= 1) ? ixyz : -1;
      b.step_prune1[step] = (can_prune && step >= 2) ? ((ixyz + 1) % 3) : -1;
      b.step_is_last_pruned[step] = (can_prune && step == 2) ? 1 : 0;
      b.d_subfaces[step] = best->d_subfaces[dir];
      b.d_subface_offs[step] = best->d_subface_offs[dir];
      b.total_face_elems[step] = static_cast<std::uint64_t>(best->total_face_elems[dir]);
      b.subface_counts[step] = static_cast<std::int32_t>(best->key.subfaces[dir].size());
      b.d_pad1_256[step] = tp.pad1_256[step];
      b.n_pad1_256[step] = tp.n_pad1_256[step];
      b.d_iface_128[step] = tp.iface_128[step];
      b.n_iface_128[step] = tp.n_iface_128[step];
      b.d_iface_256[step] = tp.iface_256[step];
      b.n_iface_256[step] = tp.n_iface_256[step];
      b.d_s5_128[step] = tp.s5_128[step];
      b.n_s5_128[step] = tp.n_s5_128[step];
      b.d_s6_256[step] = tp.s6_256[step];
      b.n_s6_256[step] = tp.n_s6_256[step];
    }
    out.perm_binds[ixyz] = b;
  }
  return true;
#endif
}

}  // namespace enzo::graph
