/***********************************************************************
/
/  CACHED PER-LEVEL GPU COMMAND GRAPH EXECUTOR FOR 3D MULTIGRID GRAVITY
/
/  PURPOSE:
/    Loads the offline-compiled 3D Multigrid GPU kernel module
/    (`enzo_mg_blob`), caches instantiated per-topology `GraphExecHandle`
/    objects with persistent pyramid/scratch slabs, and replays the full
/    Schwarz multigrid + sibling potential boundary shell loop in one
/    `GpuGraphBackend::launch()` call without cross-SM spinlock barriers.
/
************************************************************************/

#include "graph/GravityLevelGraphCache.h"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <mutex>
#include <optional>
#include <unordered_map>
#include <vector>

#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "LevelAdjacencyCache.h"
#include "graph/GpuGraphBackend.h"
#include "graph/HfLevelCacheSnapshots.h"
#include "graph/MgDeviceKernels.h"

namespace enzo::graph {

#if defined(ENZO_GPU_GRAPHS) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
namespace blobs {
extern const unsigned char enzo_mg_blob[];
extern const std::size_t enzo_mg_blob_size;
extern const unsigned char enzo_sched_blob[];
extern const std::size_t enzo_sched_blob_size;
}  // namespace blobs
#endif

namespace {

std::mutex &mg_cache_mutex() noexcept {
  static std::mutex mtx;
  return mtx;
}

MgGraphCacheStats &mg_cache_stats() noexcept {
  static MgGraphCacheStats stats{};
  return stats;
}

#if defined(ENZO_GPU_GRAPHS) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)

constexpr std::size_t kMaxMgCacheEntries = 16;
#if defined(ENZO_GPU_GRAPH_CUDA)
constexpr int kGraphMgTpb = 1024;
#else
constexpr int kGraphMgTpb = 256;
#endif
constexpr int kGraphShellTile = 256;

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

inline bool pot_dest_equal(const enzo::grav::PotDestDesc &a,
                           const enzo::grav::PotDestDesc &b) noexcept {
  // Exclude ephemeral `d_dst` pointer (refreshed live into `entry->sl_pd` on hit).
  return a.gdim0 == b.gdim0 && a.gdim1 == b.gdim1 && a.gdim2 == b.gdim2 &&
         a.n_shell == b.n_shell && a.ov_off == b.ov_off && a.ov_cnt == b.ov_cnt;
}

inline void hash_pot_dest(std::uint64_t &h, const enzo::grav::PotDestDesc &d) noexcept {
  hash_pod(h, d.gdim0);
  hash_pod(h, d.gdim1);
  hash_pod(h, d.gdim2);
  hash_pod(h, d.n_shell);
  hash_pod(h, d.ov_off);
  hash_pod(h, d.ov_cnt);
}

inline bool pot_overlap_equal(const enzo::grav::PotOverlapDesc &a,
                              const enzo::grav::PotOverlapDesc &b) noexcept {
  // Exclude ephemeral `d_src` pointer (refreshed live into `entry->sl_po` on hit).
  return a.s0 == b.s0 && a.s1 == b.s1 && a.s2 == b.s2 && a.d0 == b.d0 && a.d1 == b.d1 &&
         a.d2 == b.d2 && a.so0 == b.so0 && a.so1 == b.so1 && a.so2 == b.so2 &&
         a.odim0 == b.odim0 && a.odim1 == b.odim1 && a.do_avg == b.do_avg;
}

inline void hash_pot_overlap(std::uint64_t &h, const enzo::grav::PotOverlapDesc &o) noexcept {
  hash_pod(h, o.s0);
  hash_pod(h, o.s1);
  hash_pod(h, o.s2);
  hash_pod(h, o.d0);
  hash_pod(h, o.d1);
  hash_pod(h, o.d2);
  hash_pod(h, o.so0);
  hash_pod(h, o.so1);
  hash_pod(h, o.so2);
  hash_pod(h, o.odim0);
  hash_pod(h, o.odim1);
  hash_pod(h, o.do_avg);
}

struct MgTopologyKey {
  std::uint64_t hash = 0;
  int level = -1;
  std::uint64_t level_epoch = 0;
  std::uint64_t rebind_gen = 0;
  int num_patches = 0;
  int max_iter = 0;
  int num_pot_iters = 1;
  bool has_rhs_scales = false;
  bool skip_final_shell_copy = false;
  std::vector<int> dims_flat;
  std::vector<int> rhs_sizes;
  std::vector<Real> tols;
  std::vector<std::uint8_t> patch_has_overlap;
  std::vector<int> pot_dest_patch_idx;
  std::vector<enzo::grav::PotDestDesc> pot_dests;
  std::vector<enzo::grav::PotOverlapDesc> pot_overlaps;

  bool operator==(const MgTopologyKey &o) const noexcept {
    if (hash != o.hash || level != o.level || num_patches != o.num_patches ||
        max_iter != o.max_iter || num_pot_iters != o.num_pot_iters ||
        has_rhs_scales != o.has_rhs_scales || skip_final_shell_copy != o.skip_final_shell_copy) {
      return false;
    }
    if (dims_flat != o.dims_flat || rhs_sizes != o.rhs_sizes || tols != o.tols ||
        patch_has_overlap != o.patch_has_overlap || pot_dest_patch_idx != o.pot_dest_patch_idx) {
      return false;
    }
    if (pot_dests.size() != o.pot_dests.size() || pot_overlaps.size() != o.pot_overlaps.size()) {
      return false;
    }
    for (std::size_t i = 0; i < pot_dests.size(); ++i) {
      if (!pot_dest_equal(pot_dests[i], o.pot_dests[i])) {
        return false;
      }
    }
    for (std::size_t i = 0; i < pot_overlaps.size(); ++i) {
      if (!pot_overlap_equal(pot_overlaps[i], o.pot_overlaps[i])) {
        return false;
      }
    }
    return true;
  }
};

int find_sol_patch_idx(const MgGraphBatchRequest &req, const Real *d_dst) noexcept {
  for (int p = 0; p < req.num_patches; ++p) {
    if (req.d_sol_in[p] == d_dst) {
      return p;
    }
  }
  return -1;
}

std::uint64_t hash_mg_request(const MgGraphBatchRequest &req) noexcept {
  const bool has_rhs = (req.h_rhs_scales != nullptr);
  std::uint64_t h = 14695981039346656037ULL;
  hash_pod(h, req.level);
  hash_pod(h, req.num_patches);
  hash_pod(h, req.max_iter);
  hash_pod(h, req.num_pot_iters);
  hash_pod(h, has_rhs);
  hash_pod(h, req.skip_final_shell_copy);
  for (int p = 0; p < req.num_patches; ++p) {
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      hash_pod(h, req.top_dims[p][d]);
    }
  }
  if (has_rhs) {
    for (int p = 0; p < req.num_patches; ++p) {
      hash_pod(h, req.h_rhs_scales[p].sz);
    }
  }
  hash_bytes(h, req.tol_in, static_cast<std::size_t>(req.num_patches) * sizeof(Real));
  if (req.h_patch_has_overlap != nullptr) {
    hash_bytes(h, req.h_patch_has_overlap, static_cast<std::size_t>(req.num_patches));
  }
  if (req.num_pot_dests > 0 && req.h_pot_dests != nullptr) {
    if (req.num_patches > 16) {
      std::unordered_map<const Real *, int> sol_map;
      sol_map.reserve(static_cast<std::size_t>(req.num_patches) * 2u);
      for (int p = 0; p < req.num_patches; ++p) {
        sol_map[req.d_sol_in[p]] = p;
      }
      for (int d = 0; d < req.num_pot_dests; ++d) {
        auto it = sol_map.find(req.h_pot_dests[d].d_dst);
        const int pidx = (it != sol_map.end()) ? it->second : -1;
        hash_pod(h, pidx);
      }
    } else {
      for (int d = 0; d < req.num_pot_dests; ++d) {
        const int pidx = find_sol_patch_idx(req, req.h_pot_dests[d].d_dst);
        hash_pod(h, pidx);
      }
    }
    for (int d = 0; d < req.num_pot_dests; ++d) {
      hash_pot_dest(h, req.h_pot_dests[d]);
    }
  }
  if (req.num_pot_overlaps > 0 && req.h_pot_overlaps != nullptr) {
    for (int o = 0; o < req.num_pot_overlaps; ++o) {
      hash_pot_overlap(h, req.h_pot_overlaps[o]);
    }
  }
  return h;
}

bool mg_key_matches_request(const MgTopologyKey &k, std::uint64_t req_hash,
                            const MgGraphBatchRequest &req) noexcept {
  const bool has_rhs = (req.h_rhs_scales != nullptr);
  if (k.hash != req_hash || k.level != req.level || k.num_patches != req.num_patches ||
      k.max_iter != req.max_iter || k.num_pot_iters != req.num_pot_iters ||
      k.has_rhs_scales != has_rhs || k.skip_final_shell_copy != req.skip_final_shell_copy) {
    return false;
  }
  const std::size_t np = static_cast<std::size_t>(req.num_patches);
  if (k.dims_flat.size() != np * MAX_DIMENSION || k.tols.size() != np) {
    return false;
  }
  if (std::memcmp(k.tols.data(), req.tol_in, np * sizeof(Real)) != 0) {
    return false;
  }
  for (std::size_t p = 0; p < np; ++p) {
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      if (k.dims_flat[p * MAX_DIMENSION + static_cast<std::size_t>(d)] != req.top_dims[p][d]) {
        return false;
      }
    }
  }
  if (has_rhs) {
    if (k.rhs_sizes.size() != np) {
      return false;
    }
    for (std::size_t p = 0; p < np; ++p) {
      if (k.rhs_sizes[p] != req.h_rhs_scales[p].sz) {
        return false;
      }
    }
  } else if (!k.rhs_sizes.empty()) {
    return false;
  }
  const std::size_t req_ov_mask = (req.h_patch_has_overlap != nullptr) ? np : 0u;
  if (k.patch_has_overlap.size() != req_ov_mask ||
      (req_ov_mask > 0 &&
       std::memcmp(k.patch_has_overlap.data(), req.h_patch_has_overlap, np) != 0)) {
    return false;
  }
  const std::size_t req_pd =
      (req.num_pot_dests > 0 && req.h_pot_dests != nullptr)
          ? static_cast<std::size_t>(req.num_pot_dests)
          : 0u;
  const std::size_t req_po =
      (req.num_pot_overlaps > 0 && req.h_pot_overlaps != nullptr)
          ? static_cast<std::size_t>(req.num_pot_overlaps)
          : 0u;
  if (k.pot_dests.size() != req_pd || k.pot_dest_patch_idx.size() != req_pd ||
      k.pot_overlaps.size() != req_po) {
    return false;
  }
  for (std::size_t d = 0; d < req_pd; ++d) {
    if (!pot_dest_equal(k.pot_dests[d], req.h_pot_dests[d])) {
      return false;
    }
    const int pidx = k.pot_dest_patch_idx[d];
    const Real *want_dst = (pidx >= 0 && pidx < req.num_patches) ? req.d_sol_in[pidx] : nullptr;
    if (want_dst != req.h_pot_dests[d].d_dst) {
      if (find_sol_patch_idx(req, req.h_pot_dests[d].d_dst) != pidx) {
        return false;
      }
    }
  }
  for (std::size_t o = 0; o < req_po; ++o) {
    if (!pot_overlap_equal(k.pot_overlaps[o], req.h_pot_overlaps[o])) {
      return false;
    }
  }
  return true;
}

template <typename T>
inline void upload_mg_slice_fast(GpuGraphBackend *be, enzo::staging::StagingPack &pack,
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

MgTopologyKey make_mg_topology_key(const MgGraphBatchRequest &req, std::uint64_t precomputed_hash) {
  MgTopologyKey key{};
  key.level = req.level;
  key.level_epoch = req.level_epoch;
  key.rebind_gen = req.rebind_gen;
  key.num_patches = req.num_patches;
  key.max_iter = req.max_iter;
  key.num_pot_iters = req.num_pot_iters;
  key.has_rhs_scales = (req.h_rhs_scales != nullptr);
  key.skip_final_shell_copy = req.skip_final_shell_copy;

  const std::size_t np = static_cast<std::size_t>(req.num_patches);
  key.dims_flat.resize(np * MAX_DIMENSION);
  key.tols.assign(req.tol_in, req.tol_in + np);
  if (key.has_rhs_scales) {
    key.rhs_sizes.resize(np);
    for (std::size_t p = 0; p < np; ++p) {
      key.rhs_sizes[p] = req.h_rhs_scales[p].sz;
    }
  }
  for (std::size_t p = 0; p < np; ++p) {
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      key.dims_flat[p * MAX_DIMENSION + static_cast<std::size_t>(d)] = req.top_dims[p][d];
    }
  }
  if (req.h_patch_has_overlap != nullptr) {
    key.patch_has_overlap.assign(req.h_patch_has_overlap, req.h_patch_has_overlap + np);
  }
  if (req.num_pot_dests > 0 && req.h_pot_dests != nullptr) {
    key.pot_dests.assign(req.h_pot_dests, req.h_pot_dests + req.num_pot_dests);
    std::unordered_map<const Real *, int> sol_to_patch;
    sol_to_patch.reserve(np * 2u);
    for (std::size_t p = 0; p < np; ++p) {
      sol_to_patch[req.d_sol_in[p]] = static_cast<int>(p);
    }
    key.pot_dest_patch_idx.resize(static_cast<std::size_t>(req.num_pot_dests), -1);
    for (int d = 0; d < req.num_pot_dests; ++d) {
      auto it = sol_to_patch.find(req.h_pot_dests[d].d_dst);
      if (it != sol_to_patch.end()) {
        key.pot_dest_patch_idx[static_cast<std::size_t>(d)] = it->second;
      }
    }
  }
  if (req.num_pot_overlaps > 0 && req.h_pot_overlaps != nullptr) {
    key.pot_overlaps.assign(req.h_pot_overlaps, req.h_pot_overlaps + req.num_pot_overlaps);
  }
  key.hash = precomputed_hash;
  return key;
}

struct MgKernelTable {
  GpuGraphBackend *backend = nullptr;
  ModuleHandle mod{};
  ModuleHandle mod_cond{};
  KernelHandle light_patches{};
  KernelHandle light_patches_nowf{};
  KernelHandle coop_patches{};
  KernelHandle pot_shell_copy{};
  KernelHandle schwarz_ctrl_cond{};
  KernelHandle zero_flags_ind{};
  KernelHandle light_patches_ind{};
  KernelHandle light_patches_ind_1024_nowf{};
  KernelHandle coop_patches_ind{};
  KernelHandle pot_shell_copy_ind{};
  KernelHandle schwarz_ctrl_cond_ind{};
  KernelHandle persistent_schwarz_1024{};
  KernelHandle persistent_schwarz_1024_nowf{};
  KernelHandle persistent_schwarz_1024_static_nowf{};
  KernelHandle heavy_rhs_scale{};
  KernelHandle heavy_fine_relax{};
  KernelHandle heavy_fine_defect{};
  KernelHandle heavy_fine_restrict{};
  KernelHandle heavy_fine_prolong_add{};
  KernelHandle heavy_coarse_vcycle{};
  KernelHandle heavy_norm_part{};
  KernelHandle heavy_norm_finalize{};
  KernelHandle heavy_pot_shell_track{};
  bool loaded = false;

  void release() noexcept {
    if (backend == nullptr) {
      return;
    }
    auto dk = [&](KernelHandle &k) noexcept {
      if (k) {
        backend->destroy_kernel(k);
        k = KernelHandle{};
      }
    };
    dk(light_patches);
    dk(light_patches_nowf);
    dk(coop_patches);
    dk(pot_shell_copy);
    dk(schwarz_ctrl_cond);
    dk(zero_flags_ind);
    dk(light_patches_ind);
    dk(light_patches_ind_1024_nowf);
    dk(coop_patches_ind);
    dk(pot_shell_copy_ind);
    dk(schwarz_ctrl_cond_ind);
    dk(persistent_schwarz_1024);
    dk(persistent_schwarz_1024_nowf);
    dk(persistent_schwarz_1024_static_nowf);
    dk(heavy_rhs_scale);
    dk(heavy_fine_relax);
    dk(heavy_fine_defect);
    dk(heavy_fine_restrict);
    dk(heavy_fine_prolong_add);
    dk(heavy_coarse_vcycle);
    dk(heavy_norm_part);
    dk(heavy_norm_finalize);
    dk(heavy_pot_shell_track);
    if (mod_cond) {
      backend->unload_module(mod_cond);
      mod_cond = ModuleHandle{};
    }
    if (mod) {
      backend->unload_module(mod);
      mod = ModuleHandle{};
    }
    backend = nullptr;
    loaded = false;
  }

  bool ensure_loaded(GpuGraphBackend *be) {
    if (loaded && backend == be) {
      return true;
    }
    release();
    if (be == nullptr || !be->is_available() || blobs::enzo_mg_blob_size == 0) {
      return false;
    }
    backend = be;
    if (!be->load_module(blobs::enzo_mg_blob, blobs::enzo_mg_blob_size, mod)) {
      release();
      return false;
    }
    bool ok = true;
    ok &= be->get_kernel(mod, "enzo_mg_light_patches", light_patches);
    (void)be->get_kernel(mod, "enzo_mg_light_patches_nowf", light_patches_nowf);
    (void)be->get_kernel(mod, "enzo_mg_coop_patches", coop_patches);
    ok &= be->get_kernel(mod, "enzo_mg_pot_shell_copy", pot_shell_copy);
    if (be->supports_conditional_nodes()) {
      (void)be->get_kernel(mod, "enzo_mg_zero_flags_ind", zero_flags_ind);
      (void)be->get_kernel(mod, "enzo_mg_light_patches_ind", light_patches_ind);
      (void)be->get_kernel(mod, "enzo_mg_light_patches_ind_1024_nowf", light_patches_ind_1024_nowf);
      (void)be->get_kernel(mod, "enzo_mg_coop_patches_ind", coop_patches_ind);
      (void)be->get_kernel(mod, "enzo_mg_pot_shell_copy_ind", pot_shell_copy_ind);
      if (!be->get_kernel(mod, "enzo_mg_schwarz_ctrl_cond", schwarz_ctrl_cond) &&
          blobs::enzo_sched_blob_size > 0) {
        if (be->load_module(blobs::enzo_sched_blob, blobs::enzo_sched_blob_size, mod_cond)) {
          (void)be->get_kernel(mod_cond, "enzo_mg_schwarz_ctrl_cond", schwarz_ctrl_cond);
          (void)be->get_kernel(mod_cond, "enzo_mg_schwarz_ctrl_cond_ind", schwarz_ctrl_cond_ind);
        }
      } else {
        (void)be->get_kernel(mod, "enzo_mg_schwarz_ctrl_cond_ind", schwarz_ctrl_cond_ind);
      }
    }
    (void)be->get_kernel(mod, "enzo_mg_persistent_schwarz_1024", persistent_schwarz_1024);
    (void)be->get_kernel(mod, "enzo_mg_persistent_schwarz_1024_nowf", persistent_schwarz_1024_nowf);
    (void)be->get_kernel(mod, "enzo_mg_persistent_schwarz_1024_static_nowf",
                         persistent_schwarz_1024_static_nowf);
    (void)be->get_kernel(mod, "enzo_mg_heavy_rhs_scale", heavy_rhs_scale);
    (void)be->get_kernel(mod, "enzo_mg_heavy_fine_relax", heavy_fine_relax);
    (void)be->get_kernel(mod, "enzo_mg_heavy_fine_defect", heavy_fine_defect);
    (void)be->get_kernel(mod, "enzo_mg_heavy_fine_restrict", heavy_fine_restrict);
    (void)be->get_kernel(mod, "enzo_mg_heavy_fine_prolong_add", heavy_fine_prolong_add);
    (void)be->get_kernel(mod, "enzo_mg_heavy_coarse_vcycle", heavy_coarse_vcycle);
    (void)be->get_kernel(mod, "enzo_mg_heavy_norm_part", heavy_norm_part);
    (void)be->get_kernel(mod, "enzo_mg_heavy_norm_finalize", heavy_norm_finalize);
    (void)be->get_kernel(mod, "enzo_mg_heavy_pot_shell_track", heavy_pot_shell_track);
    if (!ok) {
      release();
      return false;
    }
    loaded = true;
    return true;
  }

  bool supports_hybrid_heavy() const noexcept {
    return light_patches && heavy_rhs_scale && heavy_fine_relax && heavy_fine_defect &&
           heavy_fine_restrict && heavy_fine_prolong_add && heavy_coarse_vcycle &&
           heavy_norm_part && heavy_norm_finalize && heavy_pot_shell_track;
  }

  bool supports_bucket_while() const noexcept {
    return zero_flags_ind && light_patches_ind && pot_shell_copy_ind && schwarz_ctrl_cond_ind;
  }
};

struct MgGraphCacheEntry {
  MgTopologyKey key;
  std::uint64_t last_used_tick = 0;
  std::uint64_t busy_epoch = 0;
  std::uint64_t host_dma_epoch = 0;

  enzo::staging::StagingPack meta_pack;
  enzo::staging::Slice<enzo::grav::MGPersistentCtrl> sl_ctrl{};
  enzo::staging::Slice<enzo::grav::MGDevicePatchDesc> sl_descs{};
  enzo::staging::Slice<enzo::grav::MGRhsScaleDesc> sl_rhs_scales{};
  enzo::staging::Slice<Real> sl_rhs_c{};
  enzo::staging::Slice<enzo::grav::PotDestDesc> sl_pd{};
  enzo::staging::Slice<enzo::grav::PotOverlapDesc> sl_po{};
  enzo::grav::MGPersistentCtrl *d_ctrl = nullptr;
  enzo::grav::PotDestDesc *d_pot_dests = nullptr;
  enzo::grav::PotOverlapDesc *d_pot_overlaps = nullptr;
  enzo::grav::PotShellTile *d_shell_tiles = nullptr;
  std::int32_t *d_dest_to_patch = nullptr;

  Real *d_slab = nullptr;
  std::size_t slab_bytes = 0;
  Real *d_nm = nullptr;

  std::vector<int> patch_size0;
  int max_patch_size = 0;
  int num_light = 0;
  int num_light_shell = 0;
  int num_coop = 0;
  int num_coop_shell = 0;
  int coop_k = 0;
  bool all_pot_dests_matched = false;
  int num_shell_tiles = 0;
  int outer_launches = 1;
  bool has_pot_shell = false;
  bool has_rhs_scales = false;
  bool skip_final_shell_copy = false;
  int uses = 0;

  GraphExecHandle exec{};

  void release(GpuGraphBackend *be) noexcept {
    if (busy_epoch != 0u && busy_epoch == current_sync_epoch()) {
      sync_active_backend_if_dirty();
    }
    busy_epoch = 0u;
    if (be != nullptr && exec) {
      be->destroy_exec(exec);
      exec = GraphExecHandle{};
    }
    // `d_slab` is a non-owning view into MgCacheState's shared high-water scratch slab.
    d_slab = nullptr;
    slab_bytes = 0;
    d_nm = nullptr;
  }
};

std::atomic<bool> g_mg_cache_alive{false};

struct SharedMgWhileGraph {
  std::uint32_t g_light = 0;
  std::uint32_t g_shell = 0;
  std::uint32_t g_coop = 0;
  int tpb = 1024;
  bool allow_wf = true;
  GraphExecHandle exec{};
};

struct SharedMgSingleGraph {
  std::uint32_t g_light = 0;
  std::uint32_t g_shell = 0;
  std::uint32_t g_coop = 0;
  int tpb = 1024;
  bool allow_wf = true;
  bool run_shell = false;
  GraphExecHandle exec{};
};

struct MgCacheState {
  MgKernelTable kernels;
  std::vector<std::unique_ptr<MgGraphCacheEntry>> entries;
  std::optional<enzo::staging::StagingPack> live_bind_pack;
  enzo::staging::Slice<enzo::grav::MgGraphLiveBind> sl_live_bind{};
  std::vector<SharedMgWhileGraph> shared_while_graphs;
  std::vector<SharedMgSingleGraph> shared_single_graphs;
  const MgGraphCacheEntry *last_bound_entry = nullptr;
  std::uint64_t live_bind_busy_epoch = 0;
  std::uint64_t lru_tick = 0;
  bool registered_invalidator = false;
  enzo::device_pool::MappedDeviceErrorFlag unconv_flag{};
  enzo::device_pool::MappedDeviceErrorFlag heavy_any_flag{};
  enzo::device_pool::MappedDeviceErrorFlag heavy_shell_flag{};
  Real *shared_slab = nullptr;
  std::size_t shared_slab_cap = 0;

  MgCacheState() noexcept { g_mg_cache_alive.store(true, std::memory_order_release); }

  void release_shared_while_graphs() noexcept {
    sync_active_backend_if_dirty();
    GpuGraphBackend *be = kernels.backend;
    if (be != nullptr) {
      for (auto &sg : shared_while_graphs) {
        if (sg.exec) {
          be->destroy_exec(sg.exec);
          sg.exec = GraphExecHandle{};
        }
      }
      for (auto &sg : shared_single_graphs) {
        if (sg.exec) {
          be->destroy_exec(sg.exec);
          sg.exec = GraphExecHandle{};
        }
      }
    }
    shared_while_graphs.clear();
    shared_single_graphs.clear();
    live_bind_pack.reset();
    last_bound_entry = nullptr;
  }

  void release_shared_slab() noexcept {
    if (shared_slab != nullptr) {
      sync_active_backend_if_dirty();
      enzo::device_pool::free_device_slab(shared_slab, shared_slab_cap);
      shared_slab = nullptr;
      shared_slab_cap = 0;
    }
  }

  ~MgCacheState() {
    g_mg_cache_alive.store(false, std::memory_order_release);
    GpuGraphBackend *be = kernels.backend;
    for (auto &ep : entries) {
      if (ep) {
        ep->release(be);
      }
    }
    entries.clear();
    release_shared_while_graphs();
    release_shared_slab();
    unconv_flag.release();
    heavy_any_flag.release();
    heavy_shell_flag.release();
    kernels.release();
  }
};

MgCacheState &mg_cache_state() noexcept {
  static MgCacheState st;
  return st;
}

std::size_t query_mg_cache_vram_budget_bytes(std::size_t /*current_cached_bytes*/) noexcept {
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
      0.08, std::size_t(4096) * 1024u * 1024u, std::size_t(2048) * 1024u * 1024u);
}

std::size_t total_mg_cached_vram_bytes(const MgCacheState &st) noexcept {
  std::size_t total = 0;
  for (const auto &ep : st.entries) {
    if (ep) {
      total += ep->slab_bytes;
    }
  }
  return total;
}

void evict_mg_cache_lru_for_budget(MgCacheState &st, GpuGraphBackend *be,
                                   std::size_t incoming_bytes) noexcept {
  std::size_t cached = total_mg_cached_vram_bytes(st);
  const std::size_t budget = query_mg_cache_vram_budget_bytes(cached);
  while (!st.entries.empty() && (st.entries.size() >= kMaxMgCacheEntries ||
                                 (incoming_bytes > 0 && cached + incoming_bytes > budget))) {
    auto oldest = std::min_element(st.entries.begin(), st.entries.end(),
                                   [](const std::unique_ptr<MgGraphCacheEntry> &a,
                                      const std::unique_ptr<MgGraphCacheEntry> &b) {
                                     return a->last_used_tick < b->last_used_tick;
                                   });
    if (oldest == st.entries.end()) {
      break;
    }
    const std::size_t freed = (*oldest)->slab_bytes;
    (*oldest)->release(be);
    st.entries.erase(oldest);
    cached = (cached >= freed) ? (cached - freed) : 0;
  }
}

bool init_mg_entry_resources(GpuGraphBackend *be, MgGraphCacheEntry &e,
                             const MgGraphBatchRequest &req, int *d_unconv_ext) {
  using namespace enzo::grav;
  const int np = req.num_patches;
  const int heavy_cell_threshold = (np >= 80) ? 2097152 : 524288;

  std::vector<MGDevicePatchDesc> h_descs(static_cast<std::size_t>(np));
  MGPersistentCtrl h_ctrl{};
  h_ctrl.any_active = 1;
  h_ctrl.unconverged = 0;
  h_ctrl.num_patches = np;
  h_ctrl.max_iter = req.max_iter;
  h_ctrl.num_pot_iters = req.num_pot_iters;
  h_ctrl.max_rhs_sz = 0;
  h_ctrl.num_pot_dests = req.num_pot_dests;
  h_ctrl.max_pot_shell = req.max_pot_shell;
  h_ctrl.d_unconv_ext = d_unconv_ext;

  e.has_rhs_scales = (req.h_rhs_scales != nullptr);
  e.patch_size0.resize(static_cast<std::size_t>(np));

  std::size_t total_rhs_elems = 0;
  std::size_t total_pyr_elems = 0;
  int max_fine_bottom = 0;
  for (int p = 0; p < np; ++p) {
    MGDevicePatchDesc &pd = h_descs[static_cast<std::size_t>(p)];
    init_mg_device_patch_pyramid(pd, req.d_rhs_in ? req.d_rhs_in[p] : nullptr, req.d_sol_in[p],
                                 req.top_dims[p], req.tol_in[p], total_pyr_elems, max_fine_bottom);
    if (pd.size[0] > heavy_cell_threshold && pd.fine_bottom > 0) {
      // Heavy patches use multi-SM tiled fine passes in MultigridSolverPersistentDevice.
      ++mg_cache_stats().heavy_rejects;
      if (req.level >= 0 && req.level < kMgGraphStatLevels) {
        ++mg_cache_stats().lvl_heavy_rej[req.level];
      }
      return false;
    }
    e.patch_size0[static_cast<std::size_t>(p)] = pd.size[0];
    for (int d = 0; d <= pd.bottom; ++d) {
      const int dd1 = pd.dims[d][0];
      const int dd2 = pd.dims[d][1];
      const int dd3 = pd.dims[d][2];
      const int nx = std::max(dd1 - 2, 1);
      const int ny = std::max(dd2 - 2, 1);
      const int nz = std::max(dd3 - 2, 1);
      const int hx = (nx + 1) / 2;
      pd.nint[d] = (dd1 > 2 && dd2 > 2 && dd3 > 2) ? (nx * ny * nz) : 0;
      pd.nhalf[d] = (dd1 > 2 && dd2 > 2 && dd3 > 2) ? (hx * ny * nz) : 0;
      pd.fd_d1[d] = make_mg_fdiv(dd1);
      pd.fd_pl[d] = make_mg_fdiv(dd1 * dd2);
      pd.fd_nx[d] = make_mg_fdiv(nx);
      pd.fd_nxy[d] = make_mg_fdiv(nx * ny);
      pd.fd_hx[d] = make_mg_fdiv(hx);
      pd.fd_hxy[d] = make_mg_fdiv(hx * ny);
      if (pd.size[d] > h_ctrl.max_cells[d]) {
        h_ctrl.max_cells[d] = pd.size[d];
      }
    }
    if (e.has_rhs_scales) {
      const int rsz = req.h_rhs_scales[p].sz;
      if (rsz > h_ctrl.max_rhs_sz) {
        h_ctrl.max_rhs_sz = rsz;
      }
      total_rhs_elems +=
          enzo::target::align_up_elements(static_cast<std::size_t>(rsz), sizeof(Real));
    }
  }

  // Build potential boundary shell tiles and mark patches with sibling overlap.
  std::vector<PotShellTile> h_shell_tiles;
  if (req.num_pot_dests > 0 && req.h_pot_dests != nullptr && req.num_pot_overlaps > 0 &&
      req.h_pot_overlaps != nullptr && req.max_pot_shell > 0) {
    std::unordered_map<const Real *, int> sol_to_patch;
    sol_to_patch.reserve(static_cast<std::size_t>(np) * 2u);
    for (int p = 0; p < np; ++p) {
      sol_to_patch[h_descs[static_cast<std::size_t>(p)].sol[0]] = p;
    }
    e.all_pot_dests_matched = true;
    h_shell_tiles.reserve(static_cast<std::size_t>(req.num_pot_dests) * 4u);
    for (int d = 0; d < req.num_pot_dests; ++d) {
      const int nsh = req.h_pot_dests[d].n_shell;
      if (nsh > 0 && req.h_pot_dests[d].ov_cnt > 0) {
        for (int sh0 = 0; sh0 < nsh; sh0 += kGraphShellTile) {
          h_shell_tiles.push_back(PotShellTile{d, sh0});
        }
        auto it = sol_to_patch.find(req.h_pot_dests[d].d_dst);
        if (it != sol_to_patch.end()) {
          MGDevicePatchDesc &pd = h_descs[static_cast<std::size_t>(it->second)];
          if (pd.pot_dest_idx >= 0) {
            e.all_pot_dests_matched = false;
          }
          pd.has_shell_overlap = 1;
          pd.pot_dest_idx = d;
        } else {
          e.all_pot_dests_matched = false;
        }
      }
    }
  }
  if (req.h_patch_has_overlap != nullptr) {
    for (int p = 0; p < np; ++p) {
      if (req.h_patch_has_overlap[p] != 0) {
        h_descs[static_cast<std::size_t>(p)].has_shell_overlap = 1;
      }
    }
  }

  // Sort light patches longest-processing-time first (LPT).
  std::vector<int> h_light(static_cast<std::size_t>(np));
  std::vector<int> h_light_shell;
  h_light_shell.reserve(static_cast<std::size_t>(np));
  for (int p = 0; p < np; ++p) {
    h_light[static_cast<std::size_t>(p)] = p;
    if (h_descs[static_cast<std::size_t>(p)].has_shell_overlap != 0) {
      h_light_shell.push_back(p);
    }
  }
  auto cmp_desc = [&](int a, int b) noexcept {
    return h_descs[static_cast<std::size_t>(a)].size[0] >
           h_descs[static_cast<std::size_t>(b)].size[0];
  };
  if (h_light.size() > 1) {
    std::sort(h_light.begin(), h_light.end(), cmp_desc);
  }
  if (h_light_shell.size() > 1) {
    std::sort(h_light_shell.begin(), h_light_shell.end(), cmp_desc);
  }

  e.max_patch_size = h_ctrl.max_cells[0];
  e.num_light = static_cast<int>(h_light.size());
  e.num_light_shell = static_cast<int>(h_light_shell.size());
  e.num_shell_tiles = static_cast<int>(h_shell_tiles.size());
  e.has_pot_shell = (e.num_shell_tiles > 0);
  e.outer_launches = e.has_pot_shell ? req.num_pot_iters : 1;

  // Multi-SM cooperative straggler acceleration for large patches (>= coop_min_cells):
  // splits fine-level sweeps across `coop_k` co-resident SMs (`max_coop * coop_k <= num_sms`).
  {
    const int num_sms = std::max(1, enzo::device_pool::query_device_multiprocessor_count());
    const int default_coop_k = (num_sms >= 64) ? 16 : 8;
    static const int s_coop_k = [default_coop_k]() noexcept -> int {
      const char *env = std::getenv("ENZO_MG_COOP_K");
      if (env != nullptr && env[0] != '\0') {
        const long v = std::strtol(env, nullptr, 10);
        if (v == 0 || v == 1 || v == 2 || v == 4 || v == 8 || v == 16) {
          return static_cast<int>(v);
        }
      }
      return default_coop_k;
    }();
    static const int s_coop_min_cells = []() noexcept -> int {
      const char *env = std::getenv("ENZO_MG_COOP_MIN_CELLS");
      if (env != nullptr && env[0] != '\0') {
        const long v = std::strtol(env, nullptr, 10);
        if (v >= 0) {
          return static_cast<int>(v);
        }
      }
      return 24576;
    }();
    const int max_coop =
        (s_coop_k > 1 && s_coop_min_cells > 0) ? std::min(16, num_sms / s_coop_k) : 0;
    int nc = 0;
    int nc_sh = 0;
    if (max_coop > 0) {
      for (int i = 0; i < e.num_light && nc < max_coop; ++i) {
        if (h_descs[static_cast<std::size_t>(h_light[static_cast<std::size_t>(i)])].size[0] >=
            s_coop_min_cells) {
          ++nc;
        } else {
          break;
        }
      }
      for (int i = 0; i < e.num_light_shell && nc_sh < max_coop; ++i) {
        if (h_descs[static_cast<std::size_t>(h_light_shell[static_cast<std::size_t>(i)])].size[0] >=
            s_coop_min_cells) {
          ++nc_sh;
        } else {
          break;
        }
      }
    }
    e.coop_k = (nc > 0 || nc_sh > 0) ? s_coop_k : 0;
    e.num_coop = nc;
    e.num_coop_shell = nc_sh;
  }

  h_ctrl.num_light = e.num_light;
  h_ctrl.num_light_shell = e.num_light_shell;
  h_ctrl.num_heavy = 0;

  // Allocate single persistent device workspace slab:
  //   [owned_rhs_slab (if has_rhs_scales)] + [pyramid] + [team_scr] + [nm (2*np)] + [nm_part]
  const std::size_t scr_elems = enzo::target::align_up_elements(
      static_cast<std::size_t>(e.num_light) * static_cast<std::size_t>(2 * kGraphMgTpb),
      sizeof(Real));
  const std::size_t nm_elems =
      enzo::target::align_up_elements(static_cast<std::size_t>(2 * np), sizeof(Real));
  const std::size_t nm_part_elems = enzo::target::align_up_elements(512u, sizeof(Real));
  const std::size_t total_slab_elems =
      total_rhs_elems + total_pyr_elems + scr_elems + nm_elems + nm_part_elems;
  e.slab_bytes = enzo::target::align_up_bytes(total_slab_elems * sizeof(Real));
  const std::size_t vram_budget = query_mg_cache_vram_budget_bytes(mg_cache_state().shared_slab_cap);
  if (vram_budget > 0 && e.slab_bytes > vram_budget / 2) {
    ++mg_cache_stats().gate_skips;
    if (req.level >= 0 && req.level < kMgGraphStatLevels) {
      ++mg_cache_stats().lvl_gate_skips[req.level];
    }
    return false;
  }
  auto &st_mg = mg_cache_state();
  evict_mg_cache_lru_for_budget(st_mg, be, 0);
  if (e.slab_bytes > st_mg.shared_slab_cap) {
    for (auto &ep : st_mg.entries) {
      if (ep) {
        ep->release(be);
      }
    }
    st_mg.entries.clear();
    st_mg.release_shared_slab();
    constexpr std::size_t kMgGran = std::size_t(2) * 1024u * 1024u;
    const std::size_t target = (e.slab_bytes + kMgGran - 1u) & ~(kMgGran - 1u);
    st_mg.shared_slab = static_cast<Real *>(enzo::device_pool::alloc_device_slab(target));
    if (st_mg.shared_slab == nullptr) {
      return false;
    }
    st_mg.shared_slab_cap = target;
  }
  e.d_slab = st_mg.shared_slab;

  Real *d_rhs_owned = e.d_slab;
  Real *d_pyr = d_rhs_owned + total_rhs_elems;
  Real *d_team_scr = d_pyr + total_pyr_elems;
  e.d_nm = d_team_scr + scr_elems;
  Real *d_nm_part = e.d_nm + nm_elems;

  std::vector<MGRhsScaleDesc> h_rhs_scales_owned;
  std::vector<Real> h_rhs_c;
  if (e.has_rhs_scales) {
    h_rhs_scales_owned.resize(static_cast<std::size_t>(np));
    h_rhs_c.resize(static_cast<std::size_t>(np));
    std::size_t roff = 0;
    for (int p = 0; p < np; ++p) {
      Real *d_rhs_p = d_rhs_owned + roff;
      h_descs[static_cast<std::size_t>(p)].rhs[0] = d_rhs_p;
      h_rhs_scales_owned[static_cast<std::size_t>(p)] = MGRhsScaleDesc{
          req.h_rhs_scales[p].gmf, d_rhs_p, req.h_rhs_scales[p].c, req.h_rhs_scales[p].sz};
      h_rhs_c[static_cast<std::size_t>(p)] = req.h_rhs_scales[p].c;
      roff += enzo::target::align_up_elements(static_cast<std::size_t>(req.h_rhs_scales[p].sz),
                                              sizeof(Real));
    }
  }

  std::size_t pyr_off = 0;
  for (int p = 0; p < np; ++p) {
    bind_mg_device_pyramid_ptrs(h_descs[static_cast<std::size_t>(p)], d_pyr, pyr_off);
  }

  // Pack all metadata into one StagingPack.
  auto &mp = e.meta_pack;
  e.sl_ctrl = mp.reserve<MGPersistentCtrl>(1);
  e.sl_descs = mp.reserve(h_descs);
  const auto sl_light = mp.reserve(h_light);
  enzo::staging::Slice<int> sl_light_sh{};
  if (!h_light_shell.empty()) {
    sl_light_sh = mp.reserve(h_light_shell);
  }
  if (e.has_rhs_scales) {
    e.sl_rhs_scales = mp.reserve(h_rhs_scales_owned);
    e.sl_rhs_c = mp.reserve(h_rhs_c);
  }
  enzo::staging::Slice<PotShellTile> sl_st{};
  enzo::staging::Slice<std::int32_t> sl_d2p{};
  std::vector<std::int32_t> h_d2p;
  if (e.has_pot_shell) {
    e.sl_pd = mp.reserve<PotDestDesc>(static_cast<std::size_t>(req.num_pot_dests));
    e.sl_po = mp.reserve<PotOverlapDesc>(static_cast<std::size_t>(req.num_pot_overlaps));
    sl_st = mp.reserve(h_shell_tiles);
    h_d2p.resize(static_cast<std::size_t>(req.num_pot_dests), -1);
    for (std::size_t d = 0; d < h_d2p.size() && d < e.key.pot_dest_patch_idx.size(); ++d) {
      h_d2p[d] = static_cast<std::int32_t>(e.key.pot_dest_patch_idx[d]);
    }
    sl_d2p = mp.reserve(h_d2p);
  }

  mp.allocate();
  e.d_ctrl = mp.device_ptr(e.sl_ctrl);
  h_ctrl.descs = mp.device_ptr(e.sl_descs);
  h_ctrl.team_scr = d_team_scr;
  h_ctrl.nm = e.d_nm;
  h_ctrl.nm_part = d_nm_part;
  h_ctrl.light_patches = mp.device_ptr(sl_light);
  if (!sl_light_sh.empty()) {
    h_ctrl.light_shell_patches = mp.device_ptr(sl_light_sh);
  }
  if (e.has_rhs_scales) {
    h_ctrl.rhs_scales = mp.device_ptr(e.sl_rhs_scales);
    h_ctrl.rhs_c_override = mp.device_ptr(e.sl_rhs_c);
  }
  if (e.has_pot_shell) {
    e.d_pot_dests = mp.device_ptr(e.sl_pd);
    e.d_pot_overlaps = mp.device_ptr(e.sl_po);
    e.d_shell_tiles = mp.device_ptr(sl_st);
    e.d_dest_to_patch = mp.device_ptr(sl_d2p);
    h_ctrl.pot_dests = e.d_pot_dests;
    h_ctrl.pot_overlaps = e.d_pot_overlaps;
  }
  e.skip_final_shell_copy = req.skip_final_shell_copy;

  mp.copy_in_scalar(e.sl_ctrl, h_ctrl);
  mp.copy_in(e.sl_descs, h_descs);
  mp.copy_in(sl_light, h_light);
  if (!sl_light_sh.empty()) {
    mp.copy_in(sl_light_sh, h_light_shell);
  }
  if (e.has_rhs_scales) {
    mp.copy_in(e.sl_rhs_scales, h_rhs_scales_owned);
    mp.copy_in(e.sl_rhs_c, h_rhs_c);
  }
  if (e.has_pot_shell) {
    mp.copy_in(e.sl_pd, req.h_pot_dests, static_cast<std::size_t>(req.num_pot_dests));
    mp.copy_in(e.sl_po, req.h_pot_overlaps, static_cast<std::size_t>(req.num_pot_overlaps));
    mp.copy_in(sl_st, h_shell_tiles);
    mp.copy_in(sl_d2p, h_d2p);
  }
  if (!enzo::target::unified_memory_compiled() && be != nullptr && mp.total_bytes() > 0 &&
      be->memcpy_h2d_async(mp.device_base(), mp.host_base(), mp.total_bytes())) {
    // Uploaded asynchronously on the graph backend stream.
    e.host_dma_epoch = has_dirty_stream() ? current_sync_epoch() : 0u;
  } else {
    mp.upload(0, enzo::target::FieldGroupIndex::kCount);
    e.host_dma_epoch = 0u;
  }
  return true;
}

bool build_mg_graph(GpuGraphBackend *be, const MgKernelTable &kt, MgGraphCacheEntry &e) {
  std::int32_t *const d_dest_to_patch = e.d_dest_to_patch;
  // Record the complete Schwarz multigrid command graph:
  //   memset(unconverged, any_shell_changed[0..1] = 0)
  //   Tier A (CUDA 12.4+, multi-iter Schwarz): iter 0 -> WHILE(any_shell_changed && it < max)
  //   Fallback / single-iter: unrolled [light_patches(it) -> pot_shell_copy(it)] x outer_launches.
  static_assert(offsetof(enzo::grav::MGPersistentCtrl, any_shell_changed) ==
                    offsetof(enzo::grav::MGPersistentCtrl, unconverged) + sizeof(int),
                "MGPersistentCtrl::unconverged and any_shell_changed[2] must be contiguous");
  GraphHandle graph{};
  if (!be->create_graph(graph)) {
    return false;
  }
  NodeHandle prev{};
  bool ok = true;

  {
    auto *d_unconv = reinterpret_cast<std::uint8_t *>(e.d_ctrl) +
                     offsetof(enzo::grav::MGPersistentCtrl, unconverged);
    NodeHandle n_zero{};
    ok &= be->add_memset_node(graph, d_unconv, 0u, 3u * sizeof(int), nullptr, 0, n_zero);
    prev = n_zero;
  }

  const std::int32_t scr_stride = kGraphMgTpb;
  const bool use_tier_a_while = (e.outer_launches > 1 && e.has_pot_shell &&
                                 be->supports_conditional_nodes() && kt.schwarz_ctrl_cond &&
                                 e.num_light_shell > 0);
  if (ok && use_tier_a_while) {
    // Iteration 0: full light_patches -> initial shell copy (do_avg=0) -> WHILE gate.
    {
      const std::int32_t it0 = 0;
      const std::int32_t n_l = e.num_light;
      const std::int32_t use_sh0 = 0;
      const KernelArg args_lp0[] = {
          KernelArg::from(e.d_ctrl),  KernelArg::from(it0),        KernelArg::from(n_l),
          KernelArg::from(use_sh0),   KernelArg::from(scr_stride),
      };
      NodeHandle n_lp0{};
      ok &= be->add_kernel_node(graph, kt.light_patches, Dim3{static_cast<std::uint32_t>(n_l), 1, 1},
                                Dim3{static_cast<std::uint32_t>(kGraphMgTpb), 1, 1}, 0, args_lp0,
                                sizeof(args_lp0) / sizeof(args_lp0[0]), prev ? &prev : nullptr,
                                prev ? 1u : 0u, n_lp0);
      prev = n_lp0;
    }
    if (ok) {
      const std::int32_t n_st = e.num_shell_tiles;
      const std::int32_t do_avg0 = 0;
      const KernelArg args_sh0[] = {
          KernelArg::from(e.d_pot_dests),   KernelArg::from(e.d_pot_overlaps),
          KernelArg::from(e.d_shell_tiles), KernelArg::from(e.d_ctrl),
          KernelArg::from(d_dest_to_patch), KernelArg::from(n_st),
          KernelArg::from(do_avg0),
      };
      NodeHandle n_sh0{};
      ok &= be->add_kernel_node(
          graph, kt.pot_shell_copy, Dim3{static_cast<std::uint32_t>(n_st), 1, 1},
          Dim3{static_cast<std::uint32_t>(kGraphShellTile), 1, 1}, 0, args_sh0,
          sizeof(args_sh0) / sizeof(args_sh0[0]), prev ? &prev : nullptr, prev ? 1u : 0u, n_sh0);
      prev = n_sh0;
    }
    CondHandle while_cond{};
    if (ok) {
      ok &= be->create_conditional_handle(graph, 0u, while_cond);
    }
    if (ok) {
      const std::uint64_t wh_val = while_cond.value;
      const KernelArg cargs[] = {KernelArg::from(e.d_ctrl), KernelArg::from(wh_val)};
      NodeHandle n_gate0{};
      ok &= be->add_kernel_node(graph, kt.schwarz_ctrl_cond, Dim3{1, 1, 1}, Dim3{1, 1, 1}, 0,
                                cargs, 2, prev ? &prev : nullptr, prev ? 1u : 0u, n_gate0);
      prev = n_gate0;
    }
    if (ok) {
      NodeHandle n_while{};
      GraphHandle body{};
      ok &= be->add_while_node(graph, while_cond, prev ? &prev : nullptr, prev ? 1u : 0u, n_while,
                               body);
      if (ok) {
        NodeHandle b_tail{};
        const std::int32_t it_dyn = -1;
        const std::int32_t n_ls = e.num_light_shell;
        const std::int32_t use_sh1 = 1;
        const KernelArg args_lpw[] = {
            KernelArg::from(e.d_ctrl),  KernelArg::from(it_dyn),     KernelArg::from(n_ls),
            KernelArg::from(use_sh1),   KernelArg::from(scr_stride),
        };
        NodeHandle n_lpw{};
        ok &= be->add_kernel_node(body, kt.light_patches,
                                  Dim3{static_cast<std::uint32_t>(n_ls), 1, 1},
                                  Dim3{static_cast<std::uint32_t>(kGraphMgTpb), 1, 1}, 0, args_lpw,
                                  sizeof(args_lpw) / sizeof(args_lpw[0]), nullptr, 0, n_lpw);
        b_tail = n_lpw;

        if (ok) {
          const std::int32_t n_st = e.num_shell_tiles;
          const std::int32_t do_avg_dyn = e.skip_final_shell_copy ? -1 : 1;
          const KernelArg args_shw[] = {
              KernelArg::from(e.d_pot_dests),   KernelArg::from(e.d_pot_overlaps),
              KernelArg::from(e.d_shell_tiles), KernelArg::from(e.d_ctrl),
              KernelArg::from(d_dest_to_patch), KernelArg::from(n_st),
              KernelArg::from(do_avg_dyn),
          };
          NodeHandle n_shw{};
          ok &= be->add_kernel_node(body, kt.pot_shell_copy,
                                    Dim3{static_cast<std::uint32_t>(n_st), 1, 1},
                                    Dim3{static_cast<std::uint32_t>(kGraphShellTile), 1, 1}, 0,
                                    args_shw, sizeof(args_shw) / sizeof(args_shw[0]), &b_tail, 1,
                                    n_shw);
          b_tail = n_shw;
        }
        if (ok) {
          const std::uint64_t wh_val = while_cond.value;
          const KernelArg cargs[] = {KernelArg::from(e.d_ctrl), KernelArg::from(wh_val)};
          NodeHandle n_gatew{};
          ok &= be->add_kernel_node(body, kt.schwarz_ctrl_cond, Dim3{1, 1, 1}, Dim3{1, 1, 1}, 0,
                                    cargs, 2, &b_tail, 1, n_gatew);
        }
      }
      prev = n_while;
    }
  } else {
    for (int outer_it = 0; ok && outer_it < e.outer_launches; ++outer_it) {
      const std::int32_t use_shell = (outer_it > 0) ? 1 : 0;
      const std::int32_t n_launch = (use_shell != 0) ? e.num_light_shell : e.num_light;
      const std::int32_t it32 = outer_it;
      if (n_launch > 0) {
        const KernelArg args_lp[] = {
            KernelArg::from(e.d_ctrl),  KernelArg::from(it32),       KernelArg::from(n_launch),
            KernelArg::from(use_shell), KernelArg::from(scr_stride),
        };
        NodeHandle n_lp{};
        ok &= be->add_kernel_node(
            graph, kt.light_patches, Dim3{static_cast<std::uint32_t>(n_launch), 1, 1},
            Dim3{static_cast<std::uint32_t>(kGraphMgTpb), 1, 1}, 0, args_lp,
            sizeof(args_lp) / sizeof(args_lp[0]), prev ? &prev : nullptr, prev ? 1u : 0u, n_lp);
        prev = n_lp;
      }
      if (ok && e.has_pot_shell && (!e.skip_final_shell_copy || outer_it + 1 < e.outer_launches)) {
        const std::int32_t n_st = e.num_shell_tiles;
        const std::int32_t do_avg = (outer_it > 0) ? 1 : 0;
        const KernelArg args_sh[] = {
            KernelArg::from(e.d_pot_dests),   KernelArg::from(e.d_pot_overlaps),
            KernelArg::from(e.d_shell_tiles), KernelArg::from(e.d_ctrl),
            KernelArg::from(d_dest_to_patch), KernelArg::from(n_st),
            KernelArg::from(do_avg),
        };
        NodeHandle n_sh{};
        ok &= be->add_kernel_node(
            graph, kt.pot_shell_copy, Dim3{static_cast<std::uint32_t>(n_st), 1, 1},
            Dim3{static_cast<std::uint32_t>(kGraphShellTile), 1, 1}, 0, args_sh,
            sizeof(args_sh) / sizeof(args_sh[0]), prev ? &prev : nullptr, prev ? 1u : 0u, n_sh);
        prev = n_sh;
      }
    }
  }

  if (ok) {
    ok = be->instantiate(graph, e.exec);
  }
  be->destroy_graph(graph);
  return ok;
}

inline std::uint32_t mg_bucket_blocks_exact(int count, std::uint32_t min_b) noexcept {
  if (count <= 0) {
    return min_b;
  }
  std::uint32_t b = min_b;
  const std::uint32_t target = static_cast<std::uint32_t>(count);
  while (b < target) {
    b <<= 1u;
  }
  return b;
}

GraphExecHandle get_or_build_shared_mg_while_graph(GpuGraphBackend *be, MgCacheState &st,
                                                   int num_light, int num_shell_tiles,
                                                   int max_patch_size, std::uint32_t g_coop) {
  if (!st.live_bind_pack.has_value()) {
    st.live_bind_pack.emplace();
    st.sl_live_bind = st.live_bind_pack->reserve<enzo::grav::MgGraphLiveBind>(1);
    st.live_bind_pack->allocate();
  }
  // Power-of-2 buckets strictly >= num_light and >= num_shell_tiles guarantee 1-block-per-patch
  // hardware scheduling with zero grid-stride loop and zero extra register spill!
  const std::uint32_t g_light = mg_bucket_blocks_exact(num_light, 8u);
  const std::uint32_t g_shell = mg_bucket_blocks_exact(num_shell_tiles, 32u);
  const bool allow_wf = (max_patch_size >= enzo::grav::kMgWavefrontMinCells);
  const int tpb = kGraphMgTpb;
  KernelHandle k_lp =
      (!allow_wf && st.kernels.light_patches_ind_1024_nowf) ? st.kernels.light_patches_ind_1024_nowf
                                                            : st.kernels.light_patches_ind;

  for (const auto &sg : st.shared_while_graphs) {
    if (sg.g_light == g_light && sg.g_shell == g_shell && sg.g_coop == g_coop && sg.tpb == tpb &&
        sg.allow_wf == allow_wf && sg.exec) {
      return sg.exec;
    }
  }

  const auto *d_bind = st.live_bind_pack->device_ptr(st.sl_live_bind);
  GraphHandle graph{};
  if (!be->create_graph(graph)) {
    return GraphExecHandle{};
  }
  NodeHandle prev{};
  bool ok = true;
  const std::int32_t scr_stride = kGraphMgTpb;

  // Node 0: Zero unconverged and any_shell_changed[0..1] + work_idx[0..31] via d_bind->d_ctrl.
  {
    const KernelArg zargs[] = {KernelArg::from(d_bind)};
    NodeHandle n_zero{};
    ok &= be->add_kernel_node(graph, st.kernels.zero_flags_ind, Dim3{1, 1, 1}, Dim3{1, 1, 1}, 0,
                              zargs, 1, nullptr, 0, n_zero);
    prev = n_zero;
  }
  // Nodes 1a & 1b: Launch Iter 0 cooperative multi-SM straggler patches and remaining light
  // patches concurrently as sibling graph branches (100% disjoint patch indices & workspace
  // slices), joining both into Node 2 (`pot_shell_copy_ind`) to saturate all SMs on L6..L12.
  NodeHandle iter0_deps[2]{};
  std::size_t n_iter0_deps = 0u;
  if (ok && g_coop > 0u && st.kernels.coop_patches_ind) {
    const std::int32_t it0 = 0;
    const std::int32_t use_sh0 = 0;
    const KernelArg args_cp0[] = {
        KernelArg::from(d_bind),
        KernelArg::from(it0),
        KernelArg::from(use_sh0),
    };
    NodeHandle n_cp0{};
    ok &= be->add_kernel_node(graph, st.kernels.coop_patches_ind, Dim3{g_coop, 1, 1},
                              Dim3{static_cast<std::uint32_t>(tpb), 1, 1}, 0, args_cp0, 3, &prev, 1,
                              n_cp0);
    iter0_deps[n_iter0_deps++] = n_cp0;
  }
  if (ok) {
    const std::int32_t it0 = 0;
    const std::int32_t use_sh0 = 0;
    const KernelArg args_lp0[] = {
        KernelArg::from(d_bind),
        KernelArg::from(it0),
        KernelArg::from(use_sh0),
        KernelArg::from(scr_stride),
    };
    NodeHandle n_lp0{};
    ok &= be->add_kernel_node(graph, k_lp, Dim3{g_light, 1, 1},
                              Dim3{static_cast<std::uint32_t>(tpb), 1, 1}, 0, args_lp0, 4, &prev, 1,
                              n_lp0);
    iter0_deps[n_iter0_deps++] = n_lp0;
  }
  // Node 2: Iter 0 pot_shell_copy_ind (do_avg=false), joining coop + light branches.
  if (ok) {
    const std::int32_t wp0 = 0;
    const KernelArg args_sh0[] = {KernelArg::from(d_bind), KernelArg::from(wp0)};
    NodeHandle n_sh0{};
    ok &= be->add_kernel_node(graph, st.kernels.pot_shell_copy_ind, Dim3{g_shell, 1, 1},
                              Dim3{static_cast<std::uint32_t>(kGraphShellTile), 1, 1}, 0, args_sh0,
                              2, iter0_deps, n_iter0_deps, n_sh0);
    prev = n_sh0;
  }
  CondHandle while_cond{};
  if (ok) {
    ok &= be->create_conditional_handle(graph, 0u, while_cond);
  }
  // Node 3: Initial WHILE gate check.
  if (ok) {
    const std::uint64_t wh_val = while_cond.value;
    const KernelArg cargs[] = {KernelArg::from(d_bind), KernelArg::from(wh_val)};
    NodeHandle n_gate0{};
    ok &= be->add_kernel_node(graph, st.kernels.schwarz_ctrl_cond_ind, Dim3{1, 1, 1}, Dim3{1, 1, 1},
                              0, cargs, 2, &prev, 1, n_gate0);
    prev = n_gate0;
  }
  // Node 4: WHILE body ((coop || light_patches_ind) -> pot_shell_copy_ind -> schwarz_ctrl_cond_ind).
  if (ok) {
    NodeHandle n_while{};
    GraphHandle body{};
    ok &= be->add_while_node(graph, while_cond, &prev, 1, n_while, body);
    if (ok) {
      NodeHandle body_deps[2]{};
      std::size_t n_body_deps = 0u;
      const std::int32_t it_dyn = -1;
      const std::int32_t use_sh1 = 1;
      if (g_coop > 0u && st.kernels.coop_patches_ind) {
        const KernelArg args_cpw[] = {
            KernelArg::from(d_bind),
            KernelArg::from(it_dyn),
            KernelArg::from(use_sh1),
        };
        NodeHandle n_cpw{};
        ok &= be->add_kernel_node(body, st.kernels.coop_patches_ind, Dim3{g_coop, 1, 1},
                                  Dim3{static_cast<std::uint32_t>(tpb), 1, 1}, 0, args_cpw, 3,
                                  nullptr, 0, n_cpw);
        body_deps[n_body_deps++] = n_cpw;
      }
      if (ok) {
        const KernelArg args_lpw[] = {
            KernelArg::from(d_bind),
            KernelArg::from(it_dyn),
            KernelArg::from(use_sh1),
            KernelArg::from(scr_stride),
        };
        NodeHandle n_lpw{};
        ok &= be->add_kernel_node(body, k_lp, Dim3{g_light, 1, 1},
                                  Dim3{static_cast<std::uint32_t>(tpb), 1, 1}, 0, args_lpw, 4,
                                  nullptr, 0, n_lpw);
        body_deps[n_body_deps++] = n_lpw;
      }

      NodeHandle b_tail{};
      if (ok) {
        const std::int32_t wp1 = 1;
        const KernelArg args_shw[] = {KernelArg::from(d_bind), KernelArg::from(wp1)};
        NodeHandle n_shw{};
        ok &= be->add_kernel_node(body, st.kernels.pot_shell_copy_ind, Dim3{g_shell, 1, 1},
                                  Dim3{static_cast<std::uint32_t>(kGraphShellTile), 1, 1}, 0,
                                  args_shw, 2, body_deps, n_body_deps, n_shw);
        b_tail = n_shw;
      }
      if (ok) {
        const std::uint64_t wh_val = while_cond.value;
        const KernelArg cargs[] = {KernelArg::from(d_bind), KernelArg::from(wh_val)};
        NodeHandle n_gatew{};
        ok &= be->add_kernel_node(body, st.kernels.schwarz_ctrl_cond_ind, Dim3{1, 1, 1},
                                  Dim3{1, 1, 1}, 0, cargs, 2, &b_tail, 1, n_gatew);
      }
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
  st.shared_while_graphs.push_back(SharedMgWhileGraph{g_light, g_shell, g_coop, tpb, allow_wf, exec});
  ++mg_cache_stats().graph_builds;
  return exec;
}

GraphExecHandle get_or_build_shared_mg_single_graph(GpuGraphBackend *be, MgCacheState &st,
                                                    int num_light, int num_shell_tiles,
                                                    bool run_shell, int max_patch_size,
                                                    std::uint32_t g_coop) {
  if (!st.live_bind_pack.has_value()) {
    st.live_bind_pack.emplace();
    st.sl_live_bind = st.live_bind_pack->reserve<enzo::grav::MgGraphLiveBind>(1);
    st.live_bind_pack->allocate();
  }
  const std::uint32_t g_light = mg_bucket_blocks_exact(num_light, 8u);
  const std::uint32_t g_shell = run_shell ? mg_bucket_blocks_exact(num_shell_tiles, 32u) : 0u;
  const bool allow_wf = (max_patch_size >= enzo::grav::kMgWavefrontMinCells);
  const int tpb = kGraphMgTpb;
  KernelHandle k_lp =
      (!allow_wf && st.kernels.light_patches_ind_1024_nowf) ? st.kernels.light_patches_ind_1024_nowf
                                                            : st.kernels.light_patches_ind;

  for (const auto &sg : st.shared_single_graphs) {
    if (sg.g_light == g_light && sg.g_shell == g_shell && sg.g_coop == g_coop && sg.tpb == tpb &&
        sg.allow_wf == allow_wf && sg.run_shell == run_shell && sg.exec) {
      return sg.exec;
    }
  }

  const auto *d_bind = st.live_bind_pack->device_ptr(st.sl_live_bind);
  GraphHandle graph{};
  if (!be->create_graph(graph)) {
    return GraphExecHandle{};
  }
  NodeHandle prev{};
  bool ok = true;
  const std::int32_t scr_stride = kGraphMgTpb;

  {
    const KernelArg zargs[] = {KernelArg::from(d_bind)};
    NodeHandle n_zero{};
    ok &= be->add_kernel_node(graph, st.kernels.zero_flags_ind, Dim3{1, 1, 1}, Dim3{1, 1, 1}, 0,
                              zargs, 1, nullptr, 0, n_zero);
    prev = n_zero;
  }
  NodeHandle single_deps[2]{};
  std::size_t n_single_deps = 0u;
  if (ok && g_coop > 0u && st.kernels.coop_patches_ind) {
    const std::int32_t it0 = 0;
    const std::int32_t use_sh0 = 0;
    const KernelArg args_cp0[] = {
        KernelArg::from(d_bind),
        KernelArg::from(it0),
        KernelArg::from(use_sh0),
    };
    NodeHandle n_cp0{};
    ok &= be->add_kernel_node(graph, st.kernels.coop_patches_ind, Dim3{g_coop, 1, 1},
                              Dim3{static_cast<std::uint32_t>(tpb), 1, 1}, 0, args_cp0, 3, &prev, 1,
                              n_cp0);
    single_deps[n_single_deps++] = n_cp0;
  }
  if (ok) {
    const std::int32_t it0 = 0;
    const std::int32_t use_sh0 = 0;
    const KernelArg args_lp0[] = {
        KernelArg::from(d_bind),
        KernelArg::from(it0),
        KernelArg::from(use_sh0),
        KernelArg::from(scr_stride),
    };
    NodeHandle n_lp0{};
    ok &= be->add_kernel_node(graph, k_lp, Dim3{g_light, 1, 1},
                              Dim3{static_cast<std::uint32_t>(tpb), 1, 1}, 0, args_lp0, 4, &prev, 1,
                              n_lp0);
    single_deps[n_single_deps++] = n_lp0;
  }
  if (ok && run_shell) {
    const std::int32_t wp0 = 0;
    const KernelArg args_sh0[] = {KernelArg::from(d_bind), KernelArg::from(wp0)};
    NodeHandle n_sh0{};
    ok &= be->add_kernel_node(graph, st.kernels.pot_shell_copy_ind, Dim3{g_shell, 1, 1},
                              Dim3{static_cast<std::uint32_t>(kGraphShellTile), 1, 1}, 0, args_sh0,
                              2, single_deps, n_single_deps, n_sh0);
    prev = n_sh0;
  }

  GraphExecHandle exec{};
  if (ok) {
    ok = be->instantiate(graph, exec);
  }
  be->destroy_graph(graph);
  if (!ok || !exec) {
    return GraphExecHandle{};
  }
  st.shared_single_graphs.push_back(
      SharedMgSingleGraph{g_light, g_shell, g_coop, tpb, allow_wf, run_shell, exec});
  ++mg_cache_stats().graph_builds;
  return exec;
}

bool execute_mg_direct(GpuGraphBackend *be, const MgKernelTable &kt, const MgGraphCacheEntry &e) {
  auto *d_flags = reinterpret_cast<int *>(reinterpret_cast<std::uint8_t *>(e.d_ctrl) +
                                          offsetof(enzo::grav::MGPersistentCtrl, unconverged));
  const int zeros[3] = {0, 0, 0};
  if (enzo::target::unified_memory_compiled()) {
    d_flags[0] = 0;
    d_flags[1] = 0;
    d_flags[2] = 0;
  } else if (!be->memcpy_h2d_async(d_flags, zeros, sizeof(zeros))) {
    return false;
  }

  const std::int32_t scr_stride = kGraphMgTpb;
  for (int outer_it = 0; outer_it < e.outer_launches; ++outer_it) {
    const std::int32_t use_shell = (outer_it > 0) ? 1 : 0;
    const std::int32_t n_launch = (use_shell != 0) ? e.num_light_shell : e.num_light;
    const std::int32_t it32 = outer_it;
    if (n_launch > 0) {
      const KernelArg args_lp[] = {
          KernelArg::from(e.d_ctrl),  KernelArg::from(it32),       KernelArg::from(n_launch),
          KernelArg::from(use_shell), KernelArg::from(scr_stride),
      };
      if (!be->launch_kernel(kt.light_patches, Dim3{static_cast<std::uint32_t>(n_launch), 1, 1},
                             Dim3{static_cast<std::uint32_t>(kGraphMgTpb), 1, 1}, 0, args_lp,
                             sizeof(args_lp) / sizeof(args_lp[0]))) {
        return false;
      }
    }
    const bool run_shell =
        (e.has_pot_shell && (!e.skip_final_shell_copy || outer_it + 1 < e.outer_launches));
    if (run_shell) {
      const std::int32_t n_st = e.num_shell_tiles;
      const std::int32_t do_avg = (outer_it > 0) ? 1 : 0;
      const KernelArg args_sh[] = {
          KernelArg::from(e.d_pot_dests),    KernelArg::from(e.d_pot_overlaps),
          KernelArg::from(e.d_shell_tiles),  KernelArg::from(e.d_ctrl),
          KernelArg::from(e.d_dest_to_patch), KernelArg::from(n_st),
          KernelArg::from(do_avg),
      };
      if (!be->launch_kernel(kt.pot_shell_copy, Dim3{static_cast<std::uint32_t>(n_st), 1, 1},
                             Dim3{static_cast<std::uint32_t>(kGraphShellTile), 1, 1}, 0, args_sh,
                             sizeof(args_sh) / sizeof(args_sh[0]))) {
        return false;
      }
    }
    if (outer_it + 1 < e.outer_launches) {
      if (!run_shell || e.num_light_shell <= 0) {
        break;
      }
      int h_changed = 0;
      if (!enzo::target::unified_memory_compiled()) {
        if (!be->memcpy_d2h_async(&h_changed, d_flags + 1, sizeof(int))) {
          return false;
        }
      }
      if (!be->sync()) {
        return false;
      }
      if (enzo::target::unified_memory_compiled()) {
        h_changed = d_flags[1];
      }
      if (h_changed == 0) {
        return true;
      }
      const int zero_one = 0;
      if (enzo::target::unified_memory_compiled()) {
        d_flags[1] = 0;
      } else if (!be->memcpy_h2d_async(d_flags + 1, &zero_one, sizeof(int))) {
        return false;
      }
    }
  }
  return be->sync();
}

int query_mg_graph_min_uses() noexcept {
  static const int min_uses = []() noexcept -> int {
    const char *env = std::getenv("ENZO_GRAPH_MG_MIN_USES");
    if (env != nullptr && env[0] != '\0') {
      char *end = nullptr;
      const long v = std::strtol(env, &end, 10);
      if (end != env && v >= 1) {
        return static_cast<int>(v);
      }
    }
    // Default to 1 (immediate Tier A WHILE graph build) so multi-iteration Schwarz solves
    // run completely inside VRAM with zero per-iteration host-device synchronization.
    return 1;
  }();
  return min_uses;
}

#endif  // defined(ENZO_GPU_GRAPHS) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)

// Computes runtime SM-scaled launch-bound patch threshold for standalone MG
// GPU command graphs. When `num_patches > max_patches`, MultigridSolver's
// single-launch cooperative persistent Schwarz kernel (1024 TPB, early exit,
// zero-copy error check) already saturates all SMs without duplicate pyramid
// VRAM. Override with ENZO_GRAPH_MG_MAX_PATCHES_PER_SM (<= 0 disables gate).
int query_mg_graph_max_patches() noexcept {
  static const long long env_ppsm = []() noexcept -> long long {
    const char *env = std::getenv("ENZO_GRAPH_MG_MAX_PATCHES_PER_SM");
    if (env != nullptr && env[0] != '\0') {
      char *end = nullptr;
      const long long v = std::strtoll(env, &end, 10);
      if (end != env) {
        return v;
      }
    }
#if defined(ENZO_GPU_GRAPH_CUDA)
    return 6LL;
#else
    return 1LL;
#endif
  }();
  if (env_ppsm <= 0) {
    return 0;
  }
  const int num_sms = enzo::max<int>(1, enzo::device_pool::query_device_multiprocessor_count());
  return static_cast<int>(env_ppsm) * num_sms;
}

void print_mg_graph_profile() noexcept {
  const auto st = get_mg_graph_cache_stats(false);
  if (st.hits > 0 || st.misses > 0 || st.launches > 0 || st.heavy_rejects > 0 ||
      st.vram_evictions > 0 || st.gate_skips > 0) {
    auto *gbe = active_backend();
    const char *bname = (gbe != nullptr) ? gbe->name() : "NONE";
    std::printf(
        "[OMP_GPU_GRAPH] MG  (%s): hits=%llu misses=%llu launches=%llu (direct=%llu gbuild=%llu) "
        "heavy_rej=%llu evict=%llu gate_skip=%llu\n",
        bname, static_cast<unsigned long long>(st.hits), static_cast<unsigned long long>(st.misses),
        static_cast<unsigned long long>(st.launches),
        static_cast<unsigned long long>(st.direct_launches),
        static_cast<unsigned long long>(st.graph_builds),
        static_cast<unsigned long long>(st.heavy_rejects),
        static_cast<unsigned long long>(st.vram_evictions),
        static_cast<unsigned long long>(st.gate_skips));
    for (int lv = 0; lv < kMgGraphStatLevels; ++lv) {
      if (st.lvl_launches[lv] > 0 || st.lvl_heavy_rej[lv] > 0 || st.lvl_gate_skips[lv] > 0) {
        std::printf(
            "[OMP_GPU_GRAPH_LVL] MG  L%d: hits=%llu misses=%llu launches=%llu heavy_rej=%llu "
            "gate_skip=%llu\n",
            lv, static_cast<unsigned long long>(st.lvl_hits[lv]),
            static_cast<unsigned long long>(st.lvl_misses[lv]),
            static_cast<unsigned long long>(st.lvl_launches[lv]),
            static_cast<unsigned long long>(st.lvl_heavy_rej[lv]),
            static_cast<unsigned long long>(st.lvl_gate_skips[lv]));
      }
    }
  }
}

void invalidate_mg_graph_cache_from_level(int min_level) noexcept {
#if defined(ENZO_GPU_GRAPHS) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  if (!g_mg_cache_alive.load(std::memory_order_acquire)) {
    return;
  }
  std::lock_guard<std::mutex> lock(mg_cache_mutex());
  if (!g_mg_cache_alive.load(std::memory_order_acquire)) {
    return;
  }
  auto &st = mg_cache_state();
  GpuGraphBackend *be = st.kernels.backend;
  st.entries.erase(std::remove_if(st.entries.begin(), st.entries.end(),
                                  [&](std::unique_ptr<MgGraphCacheEntry> &ep) {
                                    if (!ep) {
                                      return true;
                                    }
                                    if (ep->key.level < 0 || ep->key.level >= min_level) {
                                      if (st.last_bound_entry == ep.get()) {
                                        st.last_bound_entry = nullptr;
                                      }
                                      ep->release(be);
                                      return true;
                                    }
                                    return false;
                                  }),
                   st.entries.end());
#endif
}

void evict_mg_graph_cache_entries() noexcept {
#if defined(ENZO_GPU_GRAPHS) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  if (!g_mg_cache_alive.load(std::memory_order_acquire)) {
    return;
  }
  std::unique_lock<std::mutex> lock(mg_cache_mutex(), std::try_to_lock);
  if (!lock.owns_lock() || !g_mg_cache_alive.load(std::memory_order_acquire)) {
    return;
  }
  auto &st = mg_cache_state();
  if (st.entries.empty() && st.shared_slab == nullptr) {
    return;
  }
  GpuGraphBackend *be = st.kernels.backend;
  for (auto &ep : st.entries) {
    if (ep) {
      ep->release(be);
    }
  }
  st.entries.clear();
  st.last_bound_entry = nullptr;
  st.release_shared_slab();
  ++mg_cache_stats().vram_evictions;
#endif
}

}  // namespace

void invalidate_mg_graph_cache() noexcept {
#if defined(ENZO_GPU_GRAPHS) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  if (!g_mg_cache_alive.load(std::memory_order_acquire)) {
    return;
  }
  std::lock_guard<std::mutex> lock(mg_cache_mutex());
  if (!g_mg_cache_alive.load(std::memory_order_acquire)) {
    return;
  }
  auto &st = mg_cache_state();
  GpuGraphBackend *be = st.kernels.backend;
  for (auto &ep : st.entries) {
    if (ep) {
      ep->release(be);
    }
  }
  st.entries.clear();
  st.release_shared_while_graphs();
  st.release_shared_slab();
  st.unconv_flag.release();
  st.heavy_any_flag.release();
  st.heavy_shell_flag.release();
  st.kernels.release();
#endif
}

MgGraphCacheStats get_mg_graph_cache_stats(bool reset) noexcept {
  std::lock_guard<std::mutex> lock(mg_cache_mutex());
  MgGraphCacheStats out = mg_cache_stats();
  if (reset) {
    mg_cache_stats() = MgGraphCacheStats{};
  }
  return out;
}

bool try_execute_mg_graph([[maybe_unused]] const MgGraphBatchRequest &req, int &out_unconverged,
                          [[maybe_unused]] Real *out_norms, [[maybe_unused]] Real *out_means) {
  out_unconverged = 0;
#if !defined(ENZO_GPU_GRAPHS) || defined(GRAVITY_4S) || defined(GRAVITY_6S)
  return false;
#else
  if (!graphs_enabled() || req.num_patches <= 0 || req.num_pot_iters <= 0 ||
      req.d_sol_in == nullptr || req.top_dims == nullptr || req.tol_in == nullptr ||
      (req.h_rhs_scales == nullptr && req.d_rhs_in == nullptr)) {
    return false;
  }
  GpuGraphBackend *be = active_backend();
  if (be == nullptr || !be->is_available()) {
    return false;
  }

  std::lock_guard<std::mutex> lock(mg_cache_mutex());
  auto &st = mg_cache_state();
  if (!st.registered_invalidator) {
    st.registered_invalidator = true;
    register_cache_invalidator(&invalidate_mg_graph_cache);
    register_level_cache_invalidator(&invalidate_mg_graph_cache_from_level);
    enzo::device_pool::register_vram_cache_evictor(&evict_mg_graph_cache_entries);
    enzo_omp::register_profile_reporter(&print_mg_graph_profile);
  }
  if (!st.kernels.ensure_loaded(be)) {
    return false;
  }

  const int max_patches = query_mg_graph_max_patches();
  if (max_patches > 0 && req.num_patches > max_patches) {
    ++mg_cache_stats().gate_skips;
    if (req.level >= 0 && req.level < kMgGraphStatLevels) {
      ++mg_cache_stats().lvl_gate_skips[req.level];
    }
    return false;
  }

  const int cur_dev = enzo::target::target_device();
  st.unconv_flag.ensure(cur_dev);
  const bool use_zc_unconv = st.unconv_flag.is_zero_copy();
  int *const d_unconv_ext =
      use_zc_unconv ? reinterpret_cast<int *>(st.unconv_flag.device_ptr()) : nullptr;

  MgGraphCacheEntry *entry = nullptr;
  // O(1) epoch fast-hit path when level topology and potential rebind generation are unchanged.
  if (req.level >= 0 && req.level_epoch != 0) {
    const bool has_rhs = (req.h_rhs_scales != nullptr);
    const std::size_t req_ov_mask =
        (req.h_patch_has_overlap != nullptr) ? static_cast<std::size_t>(req.num_patches) : 0u;
    const std::size_t req_pd =
        (req.num_pot_dests > 0 && req.h_pot_dests != nullptr)
            ? static_cast<std::size_t>(req.num_pot_dests)
            : 0u;
    const std::size_t req_po =
        (req.num_pot_overlaps > 0 && req.h_pot_overlaps != nullptr)
            ? static_cast<std::size_t>(req.num_pot_overlaps)
            : 0u;
    for (auto &ep : st.entries) {
      if (ep && ep->key.level == req.level && ep->key.level_epoch == req.level_epoch &&
          ep->key.rebind_gen == req.rebind_gen && ep->key.num_patches == req.num_patches &&
          ep->key.max_iter == req.max_iter && ep->key.num_pot_iters == req.num_pot_iters &&
          ep->key.has_rhs_scales == has_rhs &&
          ep->key.skip_final_shell_copy == req.skip_final_shell_copy &&
          ep->key.patch_has_overlap.size() == req_ov_mask && ep->key.pot_dests.size() == req_pd &&
          ep->key.pot_overlaps.size() == req_po) {
        entry = ep.get();
        break;
      }
    }
  }
  std::uint64_t req_hash = 0;
  if (entry == nullptr) {
    req_hash = hash_mg_request(req);
    for (auto &ep : st.entries) {
      if (ep && mg_key_matches_request(ep->key, req_hash, req)) {
        entry = ep.get();
        break;
      }
    }
  }

  if (entry == nullptr) {
    if (req.level >= 0) {
      st.entries.erase(std::remove_if(st.entries.begin(), st.entries.end(),
                                      [&](std::unique_ptr<MgGraphCacheEntry> &ep) {
                                        if (ep && ep->key.level == req.level) {
                                          if (st.last_bound_entry == ep.get()) {
                                            st.last_bound_entry = nullptr;
                                          }
                                          ep->release(be);
                                          return true;
                                        }
                                        return false;
                                      }),
                       st.entries.end());
    }
    auto fresh = std::make_unique<MgGraphCacheEntry>();
    fresh->key = make_mg_topology_key(req, req_hash);
    if (!init_mg_entry_resources(be, *fresh, req, d_unconv_ext)) {
      fresh->release(be);
      return false;
    }
    ++mg_cache_stats().misses;
    if (req.level >= 0 && req.level < kMgGraphStatLevels) {
      ++mg_cache_stats().lvl_misses[req.level];
    }
    entry = fresh.get();
    st.entries.push_back(std::move(fresh));
  } else {
    ++mg_cache_stats().hits;
    if (req.level >= 0 && req.level < kMgGraphStatLevels) {
      ++mg_cache_stats().lvl_hits[req.level];
    }
    if (entry->host_dma_epoch != 0u && entry->host_dma_epoch == current_sync_epoch()) {
      sync_active_backend_if_dirty();
    }
    entry->host_dma_epoch = 0u;
    auto *h_ctrl = entry->meta_pack.host_ptr(entry->sl_ctrl);
    if (h_ctrl->d_unconv_ext != d_unconv_ext) {
      h_ctrl->d_unconv_ext = d_unconv_ext;
      upload_mg_slice_fast(be, entry->meta_pack, entry->sl_ctrl, &entry->host_dma_epoch);
    }
    // Refresh any changed live device pointers (`sol[0]`, `rhs[0]`, `gmf`, shell `d_dst`/`d_src`)
    // and dynamic per-patch RHS scaling constants `c` for changing a(t).
    auto *h_descs = entry->meta_pack.host_ptr(entry->sl_descs);
    bool descs_dirty = false;
    for (int p = 0; p < req.num_patches; ++p) {
      if (h_descs[p].sol[0] != req.d_sol_in[p]) {
        h_descs[p].sol[0] = req.d_sol_in[p];
        descs_dirty = true;
      }
      if (!entry->has_rhs_scales && h_descs[p].rhs[0] != req.d_rhs_in[p]) {
        h_descs[p].rhs[0] = req.d_rhs_in[p];
        descs_dirty = true;
      }
    }
    if (descs_dirty) {
      upload_mg_slice_fast(be, entry->meta_pack, entry->sl_descs, &entry->host_dma_epoch);
    }
    if (entry->has_rhs_scales) {
      auto *h_rs = entry->meta_pack.host_ptr(entry->sl_rhs_scales);
      Real *h_rc = entry->meta_pack.host_ptr(entry->sl_rhs_c);
      bool rs_dirty = false;
      bool rc_dirty = false;
      for (int p = 0; p < req.num_patches; ++p) {
        if (h_rs[p].gmf != req.h_rhs_scales[p].gmf) {
          h_rs[p].gmf = req.h_rhs_scales[p].gmf;
          rs_dirty = true;
        }
        if (h_rc[p] != req.h_rhs_scales[p].c) {
          h_rc[p] = req.h_rhs_scales[p].c;
          rc_dirty = true;
        }
      }
      if (rs_dirty) {
        upload_mg_slice_fast(be, entry->meta_pack, entry->sl_rhs_scales, &entry->host_dma_epoch);
      }
      if (rc_dirty) {
        upload_mg_slice_fast(be, entry->meta_pack, entry->sl_rhs_c, &entry->host_dma_epoch);
      }
    }
    if (entry->has_pot_shell) {
      auto *h_pd = entry->meta_pack.host_ptr(entry->sl_pd);
      bool pd_dirty = false;
      for (int d = 0; d < req.num_pot_dests; ++d) {
        if (h_pd[d].d_dst != req.h_pot_dests[d].d_dst) {
          h_pd[d].d_dst = req.h_pot_dests[d].d_dst;
          pd_dirty = true;
        }
      }
      if (pd_dirty) {
        upload_mg_slice_fast(be, entry->meta_pack, entry->sl_pd, &entry->host_dma_epoch);
      }
      auto *h_po = entry->meta_pack.host_ptr(entry->sl_po);
      bool po_dirty = false;
      for (int o = 0; o < req.num_pot_overlaps; ++o) {
        if (h_po[o].d_src != req.h_pot_overlaps[o].d_src) {
          h_po[o].d_src = req.h_pot_overlaps[o].d_src;
          po_dirty = true;
        }
      }
      if (po_dirty) {
        upload_mg_slice_fast(be, entry->meta_pack, entry->sl_po, &entry->host_dma_epoch);
      }
    }
  }

  entry->last_used_tick = ++st.lru_tick;

  const int cur_use = ++entry->uses;
  const bool can_use_shared_while =
      (entry->outer_launches > 1 && entry->has_pot_shell && entry->num_light_shell > 0 &&
       be->supports_conditional_nodes() && st.kernels.supports_bucket_while());
  const bool single_run_shell =
      (entry->has_pot_shell && !entry->skip_final_shell_copy && entry->num_shell_tiles > 0);
  const bool can_use_shared_single =
      (!can_use_shared_while && entry->outer_launches == 1 && entry->num_light > 0 &&
       static_cast<bool>(st.kernels.zero_flags_ind) &&
       static_cast<bool>(st.kernels.light_patches_ind) &&
       (!single_run_shell || static_cast<bool>(st.kernels.pot_shell_copy_ind)));

  const bool defer_sync = (out_norms == nullptr && out_means == nullptr && use_zc_unconv &&
                           async_pipeline_enabled());
  if (use_zc_unconv) {
    if (const int prev_unconv = static_cast<int>(st.unconv_flag.read_and_clear());
        prev_unconv != 0) {
      out_unconverged = prev_unconv;
      be->sync();
      return true;
    }
  }

  if (can_use_shared_while || can_use_shared_single) {
    const int num_sms = std::max(1, enzo::device_pool::query_device_multiprocessor_count());
    const int need_coop =
        can_use_shared_while ? std::max(entry->num_coop, entry->num_coop_shell) : entry->num_coop;
    const std::uint32_t g_coop =
        (st.kernels.coop_patches_ind && entry->coop_k > 1 && need_coop > 0)
            ? std::min<std::uint32_t>(
                  static_cast<std::uint32_t>(num_sms),
                  mg_bucket_blocks_exact(need_coop * entry->coop_k,
                                         static_cast<std::uint32_t>(entry->coop_k)))
            : 0u;
    const bool use_static_persist_1024 =
        (can_use_shared_while && g_coop == 0u && entry->all_pot_dests_matched &&
         entry->num_light > 0 && entry->num_light <= std::min(num_sms, 64) &&
         entry->max_patch_size < enzo::grav::kMgWavefrontMinCells &&
         static_cast<bool>(st.kernels.persistent_schwarz_1024_static_nowf));
    if (use_static_persist_1024) {
      const std::int32_t np_i32 = static_cast<std::int32_t>(entry->num_light);
      const std::int32_t ol_i32 = static_cast<std::int32_t>(entry->outer_launches);
      const std::int32_t skip_i32 = entry->skip_final_shell_copy ? 1 : 0;
      const std::int32_t stride_i32 = kGraphMgTpb;
      const Real rhs_mult = Real(1.0);
      const KernelArg pargs[] = {
          KernelArg::from(entry->d_ctrl), KernelArg::from(np_i32),
          KernelArg::from(ol_i32),        KernelArg::from(skip_i32),
          KernelArg::from(stride_i32),    KernelArg::from(rhs_mult),
      };
      if (!be->launch_kernel(st.kernels.persistent_schwarz_1024_static_nowf,
                             Dim3{static_cast<std::uint32_t>(entry->num_light), 1u, 1u},
                             Dim3{static_cast<std::uint32_t>(kGraphMgTpb), 1u, 1u}, 0u, pargs,
                             6u)) {
        return false;
      }
      if (!defer_sync && !be->sync()) {
        return false;
      }
    } else {
      GraphExecHandle shared_exec =
          can_use_shared_while
              ? get_or_build_shared_mg_while_graph(be, st, entry->num_light, entry->num_shell_tiles,
                                                   entry->max_patch_size, g_coop)
              : get_or_build_shared_mg_single_graph(be, st, entry->num_light,
                                                    entry->num_shell_tiles, single_run_shell,
                                                    entry->max_patch_size, g_coop);
      if (!shared_exec) {
        return false;
      }
      if (st.last_bound_entry != entry) {
        enzo::grav::MgGraphLiveBind h_bind{};
        h_bind.d_ctrl = entry->d_ctrl;
        h_bind.d_pot_dests = entry->d_pot_dests;
        h_bind.d_pot_overlaps = entry->d_pot_overlaps;
        h_bind.d_shell_tiles = entry->d_shell_tiles;
        h_bind.d_dest_to_patch = entry->d_dest_to_patch;
        h_bind.num_light = entry->num_light;
        h_bind.num_light_shell = entry->num_light_shell;
        h_bind.num_shell_tiles = entry->num_shell_tiles;
        h_bind.skip_final_shell_copy = entry->skip_final_shell_copy ? 1 : 0;
        if (g_coop > 0u) {
          h_bind.num_coop = entry->num_coop;
          h_bind.num_coop_shell = entry->num_coop_shell;
          h_bind.coop_k = entry->coop_k;
        }
        if (!upload_h2d_ring_async(be, st.live_bind_pack->device_ptr(st.sl_live_bind), &h_bind,
                                   sizeof(h_bind))) {
          if (st.live_bind_busy_epoch != 0u && st.live_bind_busy_epoch == current_sync_epoch()) {
            sync_active_backend_if_dirty();
          }
          *st.live_bind_pack->host_ptr(st.sl_live_bind) = h_bind;
          upload_mg_slice_fast(be, *st.live_bind_pack, st.sl_live_bind, &st.live_bind_busy_epoch);
        }
        st.last_bound_entry = entry;
      }
      if (!be->launch(shared_exec)) {
        return false;
      }
      if (!defer_sync && !be->sync()) {
        return false;
      }
    }
  } else {
    const bool want_graph = (entry->exec || cur_use >= query_mg_graph_min_uses());
    if (want_graph && !entry->exec) {
      if (!build_mg_graph(be, st.kernels, *entry)) {
        return false;
      }
      ++mg_cache_stats().graph_builds;
    }
    if (!entry->exec) {
      if (!execute_mg_direct(be, st.kernels, *entry)) {
        return false;
      }
      ++mg_cache_stats().direct_launches;
    } else {
      if (!be->launch(entry->exec)) {
        return false;
      }
      if (!defer_sync && !be->sync()) {
        return false;
      }
    }
  }
  entry->busy_epoch = has_dirty_stream() ? current_sync_epoch() : 0u;
  ++mg_cache_stats().launches;
  if (req.level >= 0 && req.level < kMgGraphStatLevels) {
    ++mg_cache_stats().lvl_launches[req.level];
  }

  if (use_zc_unconv) {
    out_unconverged = static_cast<int>(st.unconv_flag.read_and_clear());
  } else {
    const enzo::staging::Slice<int> sl_unconv{
        entry->sl_ctrl.offset + offsetof(enzo::grav::MGPersistentCtrl, unconverged), sizeof(int),
        1};
    out_unconverged =
        entry->meta_pack.download_scalar(sl_unconv, 0, enzo::target::FieldGroupIndex::kCount);
  }

  if (out_norms != nullptr || out_means != nullptr) {
    std::vector<Real> h_nm(static_cast<std::size_t>(2 * req.num_patches));
    enzo::device_pool::memcpy_d2h(h_nm.data(), entry->d_nm,
                                  static_cast<std::size_t>(2 * req.num_patches) * sizeof(Real), 0,
                                  enzo::target::FieldGroupIndex::kCount);
    for (int p = 0; p < req.num_patches; ++p) {
      const Real inv_sz =
          Real(1.0) / static_cast<Real>(entry->patch_size0[static_cast<std::size_t>(p)]);
      if (out_norms != nullptr) {
        out_norms[p] = enzo::sqrt(h_nm[static_cast<std::size_t>(2 * p)]) * inv_sz;
      }
      if (out_means != nullptr) {
        out_means[p] = h_nm[static_cast<std::size_t>(2 * p + 1)] * inv_sz;
      }
    }
  }
  return true;
#endif
}

bool try_launch_mg_persistent_schwarz_direct(enzo::grav::MGPersistentCtrl *d_ctrl, int n_persist,
                                             int outer_launches, int skip_last_shell,
                                             int light_tpb_stride, Real rhs_scale_mult,
                                             bool allow_wavefront, bool do_sync) {
#if !defined(ENZO_GPU_GRAPHS) || defined(GRAVITY_4S) || defined(GRAVITY_6S)
  (void)d_ctrl;
  (void)n_persist;
  (void)outer_launches;
  (void)skip_last_shell;
  (void)light_tpb_stride;
  (void)rhs_scale_mult;
  (void)allow_wavefront;
  (void)do_sync;
  return false;
#else
  if (!graphs_enabled() || d_ctrl == nullptr || n_persist <= 0 || outer_launches <= 0) {
    return false;
  }
  GpuGraphBackend *be = active_backend();
  if (be == nullptr || !be->is_available()) {
    return false;
  }
  std::lock_guard<std::mutex> lock(mg_cache_mutex());
  auto &st = mg_cache_state();
  if (!st.registered_invalidator) {
    st.registered_invalidator = true;
    register_cache_invalidator(&invalidate_mg_graph_cache);
    register_level_cache_invalidator(&invalidate_mg_graph_cache_from_level);
    enzo::device_pool::register_vram_cache_evictor(&evict_mg_graph_cache_entries);
    enzo_omp::register_profile_reporter(&print_mg_graph_profile);
  }
  if (!st.kernels.ensure_loaded(be)) {
    return false;
  }
  const KernelHandle &kern = (!allow_wavefront && st.kernels.persistent_schwarz_1024_nowf)
                                 ? st.kernels.persistent_schwarz_1024_nowf
                                 : st.kernels.persistent_schwarz_1024;
  if (!kern) {
    return false;
  }
  const std::int32_t np_i32 = static_cast<std::int32_t>(n_persist);
  const std::int32_t ol_i32 = static_cast<std::int32_t>(outer_launches);
  const std::int32_t sl_i32 = static_cast<std::int32_t>(skip_last_shell);
  const std::int32_t st_i32 = static_cast<std::int32_t>(light_tpb_stride);
  const KernelArg args[] = {
      KernelArg::from(d_ctrl),
      KernelArg::from(np_i32),
      KernelArg::from(ol_i32),
      KernelArg::from(sl_i32),
      KernelArg::from(st_i32),
      KernelArg::from(rhs_scale_mult),
  };
  if (!be->launch_kernel(kern, Dim3{static_cast<std::uint32_t>(n_persist), 1u, 1u},
                         Dim3{1024u, 1u, 1u}, 0u, args, 6u)) {
    return false;
  }
  if ((do_sync || !async_pipeline_enabled()) && !be->sync()) {
    return false;
  }
  ++mg_cache_stats().direct_launches;
  return true;
#endif
}

bool try_launch_mg_hybrid_heavy_direct(const MgHybridHeavyLaunchDesc &desc, int &out_unconverged,
                                       bool *out_cb_failed) {
  out_unconverged = 0;
  if (out_cb_failed != nullptr) {
    *out_cb_failed = false;
  }
#if !defined(ENZO_GPU_GRAPHS) || defined(GRAVITY_4S) || defined(GRAVITY_6S)
  (void)desc;
  return false;
#else
  if (!graphs_enabled() || desc.d_ctrl == nullptr || desc.d_descs == nullptr ||
      (desc.num_heavy <= 0 && desc.num_light <= 0) ||
      (desc.num_heavy > 0 && (desc.d_active == nullptr || desc.d_heavy_patches == nullptr)) ||
      desc.outer_launches <= 0 || desc.max_iter <= 0) {
    return false;
  }
  GpuGraphBackend *be = active_backend();
  if (be == nullptr || !be->is_available()) {
    return false;
  }
  // Light-only multi-rank path relies on CUDA __shared__ reduction in `enzo_mg_light_patches`.
  if (desc.between_iters_cb != nullptr && desc.num_light > 0 && !be->supports_conditional_nodes()) {
    return false;
  }
  MgKernelTable kt{};
  int *d_zc_any = nullptr;
  int *d_zc_shell = nullptr;
  enzo::device_pool::MappedDeviceErrorFlag *p_any_flag = nullptr;
  enzo::device_pool::MappedDeviceErrorFlag *p_shell_flag = nullptr;
  {
    std::lock_guard<std::mutex> lock(mg_cache_mutex());
    auto &st = mg_cache_state();
    if (!st.registered_invalidator) {
      st.registered_invalidator = true;
      register_cache_invalidator(&invalidate_mg_graph_cache);
      register_level_cache_invalidator(&invalidate_mg_graph_cache_from_level);
      enzo::device_pool::register_vram_cache_evictor(&evict_mg_graph_cache_entries);
      enzo_omp::register_profile_reporter(&print_mg_graph_profile);
    }
    if (!st.kernels.ensure_loaded(be) ||
        (desc.num_heavy > 0 && !st.kernels.supports_hybrid_heavy()) ||
        (desc.num_light > 0 && !st.kernels.light_patches)) {
      return false;
    }
    kt = st.kernels;
    if (desc.num_heavy > 0 || desc.track_shell_active || desc.mr_track != nullptr) {
      const int cur_dev = enzo::target::target_device();
      st.heavy_any_flag.ensure(cur_dev);
      st.heavy_shell_flag.ensure(cur_dev);
      if (!st.heavy_any_flag.is_zero_copy() || !st.heavy_shell_flag.is_zero_copy()) {
        return false;
      }
      d_zc_any = reinterpret_cast<int *>(st.heavy_any_flag.device_ptr());
      d_zc_shell = reinterpret_cast<int *>(st.heavy_shell_flag.device_ptr());
      p_any_flag = &st.heavy_any_flag;
      p_shell_flag = &st.heavy_shell_flag;
    }
  }

  // Step 1: Upload metadata pack (or compact cached RHS-scale patch) asynchronously on stream.
  if (!desc.skip_meta_upload) {
    if (desc.d_meta_dst != nullptr && desc.h_meta_src != nullptr && desc.meta_bytes > 0) {
      if (!be->memcpy_h2d_async(desc.d_meta_dst, desc.h_meta_src, desc.meta_bytes)) {
        return false;
      }
    }
  } else {
    if (desc.d_rhs_scales_patch != nullptr && desc.h_rhs_scales_patch != nullptr &&
        desc.num_patches > 0) {
      if (!be->memcpy_h2d_async(
              desc.d_rhs_scales_patch, desc.h_rhs_scales_patch,
              static_cast<std::size_t>(desc.num_patches) * sizeof(enzo::grav::MGRhsScaleDesc))) {
        return false;
      }
    }
    if (desc.reset_heavy_active && desc.d_active != nullptr && desc.num_patches > 0) {
      static thread_local std::vector<int> s_act_ones;
      if (static_cast<int>(s_act_ones.size()) < desc.num_patches) {
        s_act_ones.assign(static_cast<std::size_t>(desc.num_patches), 1);
      }
      if (!be->memcpy_h2d_async(desc.d_active, s_act_ones.data(),
                                static_cast<std::size_t>(desc.num_patches) * sizeof(int))) {
        return false;
      }
    }
  }

  const Real coef3 = Real(1.0) / Real(6.0);

  // Step 2: Fused heavy RHS scaling.
  if (desc.d_rhs_scales != nullptr && desc.d_heavy_rhs_tiles != nullptr &&
      desc.num_heavy_rhs_tiles > 0) {
    const std::int32_t nt_rhs = static_cast<std::int32_t>(desc.num_heavy_rhs_tiles);
    const KernelArg args[] = {KernelArg::from(desc.d_rhs_scales),
                              KernelArg::from(desc.d_heavy_rhs_tiles), KernelArg::from(nt_rhs)};
    if (!be->launch_kernel(kt.heavy_rhs_scale, Dim3{static_cast<std::uint32_t>(nt_rhs), 1u, 1u},
                           Dim3{256u, 1u, 1u}, 0u, args, 3u)) {
      return false;
    }
  }

  auto launch_relax = [&](int dep) -> bool {
    if (desc.d_relax_tiles == nullptr || desc.n_relax_tiles == nullptr) {
      return true;
    }
    const int ntiles = desc.n_relax_tiles[dep];
    const enzo::grav::MGWorkTile *d_t = desc.d_relax_tiles[dep];
    if (ntiles <= 0 || d_t == nullptr) {
      return true;
    }
    const std::int32_t nt32 = static_cast<std::int32_t>(ntiles);
    const std::int32_t dep32 = static_cast<std::int32_t>(dep);
    for (std::int32_t ipass = 0; ipass < 2; ++ipass) {
      const KernelArg args[] = {
          KernelArg::from(desc.d_descs), KernelArg::from(desc.d_active), KernelArg::from(d_t),
          KernelArg::from(nt32),         KernelArg::from(dep32),         KernelArg::from(ipass),
          KernelArg::from(coef3),
      };
      if (!be->launch_kernel(kt.heavy_fine_relax, Dim3{static_cast<std::uint32_t>(nt32), 1u, 1u},
                             Dim3{256u, 1u, 1u}, 0u, args, 7u)) {
        return false;
      }
    }
    return true;
  };

  auto launch_cell_op = [&](const KernelHandle &k, const enzo::grav::MGWorkTile *const *tarr,
                            const int *narr, int dep) -> bool {
    if (tarr == nullptr || narr == nullptr) {
      return true;
    }
    const int ntiles = narr[dep];
    const enzo::grav::MGWorkTile *d_t = tarr[dep];
    if (ntiles <= 0 || d_t == nullptr) {
      return true;
    }
    const std::int32_t nt32 = static_cast<std::int32_t>(ntiles);
    const std::int32_t dep32 = static_cast<std::int32_t>(dep);
    const KernelArg args[] = {
        KernelArg::from(desc.d_descs), KernelArg::from(desc.d_active), KernelArg::from(d_t),
        KernelArg::from(nt32),         KernelArg::from(dep32),
    };
    return be->launch_kernel(k, Dim3{static_cast<std::uint32_t>(nt32), 1u, 1u}, Dim3{256u, 1u, 1u},
                             0u, args, 5u);
  };

  auto eval_heavy_norm = [&](bool &any_act_out) -> bool {
    const std::int32_t nh32 = static_cast<std::int32_t>(desc.num_heavy);
    const std::int32_t tpp32 = static_cast<std::int32_t>(desc.norm_tpp);
    const std::uint32_t nteams = static_cast<std::uint32_t>(nh32 * tpp32);
    const KernelArg ap[] = {KernelArg::from(desc.d_ctrl), KernelArg::from(desc.d_active),
                            KernelArg::from(nh32), KernelArg::from(tpp32)};
    if (!be->launch_kernel(kt.heavy_norm_part, Dim3{nteams, 1u, 1u}, Dim3{256u, 1u, 1u}, 0u, ap,
                           4u)) {
      return false;
    }
    const KernelArg af[] = {KernelArg::from(desc.d_ctrl), KernelArg::from(desc.d_active),
                            KernelArg::from(nh32), KernelArg::from(tpp32),
                            KernelArg::from(d_zc_any)};
    if (!be->launch_kernel(kt.heavy_norm_finalize, Dim3{1u, 1u, 1u}, Dim3{256u, 1u, 1u}, 0u, af,
                           5u)) {
      return false;
    }
    if (!be->sync()) {
      return false;
    }
    any_act_out = (p_any_flag->read_and_clear() != 0);
    return true;
  };

  // Step 3: Outer Schwarz loop on CudaGraphBackend::stream_.
  bool run_heavy_this_iter = (desc.num_heavy > 0);
  int diag_outer_ran = 0;
  int diag_vcycles = 0;
  int diag_repeats = 0;
  const std::int32_t nh32 = static_cast<std::int32_t>(desc.num_heavy);
  const std::int32_t scr_st = static_cast<std::int32_t>(desc.light_tpb);
  const bool use_mr_track = (desc.mr_track != nullptr && desc.between_iters_cb != nullptr &&
                             kt.heavy_pot_shell_track && d_zc_shell != nullptr &&
                             p_shell_flag != nullptr);
  if (use_mr_track) {
    if (!be->memset_d8_async(&desc.d_ctrl->any_shell_changed[0], 0u, 2u * sizeof(int))) {
      return false;
    }
    p_shell_flag->clear();
    desc.mr_track->d_ctrl = desc.d_ctrl;
    desc.mr_track->d_active = desc.d_active;
    desc.mr_track->d_shell_flags_zc = d_zc_shell;
    desc.mr_track->heavy_thresh = desc.heavy_thresh;
    desc.mr_track->active = true;
    desc.mr_track->early_exit = false;
    desc.mr_track->any_heavy_changed = true;
  }
  const std::int32_t cb_flag_bit =
      (desc.between_iters_cb != nullptr && !use_mr_track) ? 2 : 0;
  for (int outer_it = 0; outer_it < desc.outer_launches; ++outer_it) {
    ++diag_outer_ran;
    // 3a. Optional multi-SM cooperative stragglers + remaining light patches (disjoint patch
    // indices & workspace slices; overlapped concurrently via aux_stream_ when both active).
    const int active_light = (outer_it == 0) ? desc.num_light : desc.num_light_shell;
    const int active_coop =
        (kt.coop_patches && desc.coop_k > 1)
            ? std::min(active_light, (outer_it == 0) ? desc.num_coop : desc.num_coop_shell)
            : 0;
    const int rem_light = active_light - active_coop;
    const std::int32_t oit32 = static_cast<std::int32_t>(outer_it);
    const int wave_cap = (desc.coop_wave_cap > 0) ? std::min(16, desc.coop_wave_cap) : 16;
    const KernelHandle k_lp =
        (!desc.allow_light_wf && kt.light_patches_nowf) ? kt.light_patches_nowf : kt.light_patches;
    if (active_coop > 0) {
      const std::int32_t ck32 = static_cast<std::int32_t>(desc.coop_k);
      for (int coff = 0; coff < active_coop; coff += wave_cap) {
        const int w_cnt = std::min(wave_cap, active_coop - coff);
        const bool is_last_wave = (coff + w_cnt >= active_coop);
        const std::int32_t nc32 = static_cast<std::int32_t>(w_cnt);
        const std::int32_t use_sh_c = ((outer_it > 0) ? 1 : 0) | cb_flag_bit | (coff << 4);
        const KernelArg acp[] = {KernelArg::from(desc.d_ctrl), KernelArg::from(oit32),
                                 KernelArg::from(nc32), KernelArg::from(use_sh_c),
                                 KernelArg::from(ck32)};
        if (is_last_wave && rem_light > 0) {
          const std::int32_t nl32 = static_cast<std::int32_t>(active_light);
          const std::int32_t use_sh_l = ((outer_it > 0) ? 1 : 0) | cb_flag_bit | (active_coop << 4);
          const KernelArg alp[] = {KernelArg::from(desc.d_ctrl), KernelArg::from(oit32),
                                   KernelArg::from(nl32), KernelArg::from(use_sh_l),
                                   KernelArg::from(scr_st)};
          if (!be->launch_kernel_pair_concurrent(
                  kt.coop_patches, Dim3{static_cast<std::uint32_t>(w_cnt * desc.coop_k), 1u, 1u},
                  Dim3{static_cast<std::uint32_t>(desc.light_tpb), 1u, 1u}, 0u, acp, 5u, k_lp,
                  Dim3{static_cast<std::uint32_t>(rem_light), 1u, 1u},
                  Dim3{static_cast<std::uint32_t>(desc.light_tpb), 1u, 1u}, 0u, alp, 5u)) {
            return false;
          }
        } else {
          if (!be->launch_kernel(kt.coop_patches,
                                 Dim3{static_cast<std::uint32_t>(w_cnt * desc.coop_k), 1u, 1u},
                                 Dim3{static_cast<std::uint32_t>(desc.light_tpb), 1u, 1u}, 0u, acp,
                                 5u)) {
            return false;
          }
        }
      }
    } else if (rem_light > 0) {
      const std::int32_t nl32 = static_cast<std::int32_t>(active_light);
      const std::int32_t use_sh = ((outer_it > 0) ? 1 : 0) | cb_flag_bit | (active_coop << 4);
      const KernelArg alp[] = {KernelArg::from(desc.d_ctrl), KernelArg::from(oit32),
                               KernelArg::from(nl32), KernelArg::from(use_sh),
                               KernelArg::from(scr_st)};
      if (!be->launch_kernel(k_lp, Dim3{static_cast<std::uint32_t>(rem_light), 1u, 1u},
                             Dim3{static_cast<std::uint32_t>(desc.light_tpb), 1u, 1u}, 0u, alp,
                             5u)) {
        return false;
      }
    }

    // 3b. Heavy patches: compact tiled all-SM fine depths + 1-team-per-patch coarse sub-V-cycle.
    if (run_heavy_this_iter && (outer_it == 0 || desc.any_heavy_has_shell)) {
      bool any_act = true;
      for (int iter = 0; iter < desc.max_iter && any_act; ++iter) {
        ++diag_vcycles;
        for (int dep = 0; dep < desc.max_heavy_fine_bottom; ++dep) {
          for (int sm = 0; sm < PRE_SMOOTH; ++sm) {
            if (!launch_relax(dep)) {
              return false;
            }
          }
          if (!launch_cell_op(kt.heavy_fine_defect, desc.d_cell_tiles, desc.n_cell_tiles, dep) ||
              !launch_cell_op(kt.heavy_fine_restrict, desc.d_restrict_tiles, desc.n_restrict_tiles,
                              dep)) {
            return false;
          }
        }
        {
          const KernelArg ac[] = {KernelArg::from(desc.d_descs), KernelArg::from(desc.d_active),
                                  KernelArg::from(desc.d_heavy_patches), KernelArg::from(nh32)};
          if (!be->launch_kernel(kt.heavy_coarse_vcycle,
                                 Dim3{static_cast<std::uint32_t>(nh32), 1u, 1u},
                                 Dim3{static_cast<std::uint32_t>(desc.light_tpb), 1u, 1u}, 0u, ac,
                                 4u)) {
            return false;
          }
        }
        for (int dep = desc.max_heavy_fine_bottom - 1; dep >= 0; --dep) {
          if (!launch_cell_op(kt.heavy_fine_prolong_add, desc.d_cell_tiles, desc.n_cell_tiles,
                              dep)) {
            return false;
          }
          for (int sm = 0; sm < POST_SMOOTH; ++sm) {
            if (!launch_relax(dep)) {
              return false;
            }
          }
        }
        if (!eval_heavy_norm(any_act)) {
          return false;
        }
      }
      for (int repeat = 0; repeat < 200 && any_act; ++repeat) {
        ++diag_repeats;
        if (!launch_relax(0) || !eval_heavy_norm(any_act)) {
          return false;
        }
      }
      if (any_act) {
        out_unconverged = 1;
      }
    }

    // 3c. Potential boundary shell exchange + per-patch active tracking (or multi-rank callback).
    if (!desc.skip_final_shell_copy || outer_it + 1 < desc.outer_launches) {
      if (desc.between_iters_cb != nullptr) {
        if (desc.between_iters_cb(desc.between_iters_ctx, outer_it) == 0) {
          if (use_mr_track) {
            desc.mr_track->active = false;
          }
          if (out_cb_failed != nullptr) {
            *out_cb_failed = true;
          }
          return false;
        }
        if (use_mr_track) {
          if (desc.mr_track->early_exit) {
            break;
          }
          if (desc.num_heavy > 0) {
            run_heavy_this_iter = desc.mr_track->any_heavy_changed;
          }
        } else if (desc.num_heavy > 0 && desc.any_heavy_has_shell &&
                   outer_it + 1 < desc.outer_launches && desc.h_active_shell != nullptr &&
                   desc.num_patches > 0) {
          if (!be->memcpy_h2d_async(desc.d_active, desc.h_active_shell,
                                    static_cast<std::size_t>(desc.num_patches) * sizeof(int))) {
            return false;
          }
        }
      } else if (desc.has_pot_shell && desc.num_shell_tiles > 0 && desc.d_pot_dests != nullptr &&
                 desc.d_pot_overlaps != nullptr && desc.d_shell_tiles != nullptr) {
        p_shell_flag->clear();
        const std::int32_t nst = static_cast<std::int32_t>(desc.num_shell_tiles);
        const std::int32_t do_avg = (outer_it > 0) ? 1 : 0;
        const std::int32_t track_i =
            desc.track_shell_active ? static_cast<std::int32_t>(outer_it + 1) : 0;
        const std::int32_t hth = static_cast<std::int32_t>(desc.heavy_thresh);
        const std::int32_t rst_h = (!desc.track_shell_active && desc.num_heavy > 0) ? nh32 : 0;
        const KernelArg ash[] = {
            KernelArg::from(desc.d_pot_dests),    KernelArg::from(desc.d_pot_overlaps),
            KernelArg::from(desc.d_shell_tiles),  KernelArg::from(desc.d_dest_to_patch),
            KernelArg::from(desc.d_ctrl),         KernelArg::from(desc.d_active),
            KernelArg::from(nst),                 KernelArg::from(do_avg),
            KernelArg::from(track_i),             KernelArg::from(hth),
            KernelArg::from(rst_h),               KernelArg::from(d_zc_shell),
        };
        if (!be->launch_kernel(kt.heavy_pot_shell_track,
                               Dim3{static_cast<std::uint32_t>(nst), 1u, 1u}, Dim3{256u, 1u, 1u},
                               0u, ash, 12u)) {
          return false;
        }
        if (desc.track_shell_active) {
          if (!be->sync()) {
            return false;
          }
          const std::int32_t sh_mask = p_shell_flag->read_and_clear();
          const int any_ch = (sh_mask & 1) ? 1 : 0;
          const int any_h_ch = (sh_mask & 2) ? 1 : 0;
          run_heavy_this_iter = (any_h_ch != 0);
          if (outer_it >= 1 && any_ch == 0) {
            break;
          }
        }
      }
    }
  }

  if (use_mr_track) {
    desc.mr_track->active = false;
  }

  // Ensure all kernels complete before MultigridSolverPersistentDevice frees uncached
  // d_slab/meta_pack. When cached (`skip_meta_upload`), light-only (`num_heavy == 0`), and
  // the final Schwarz iteration skipped exchange (`skip_final_shell_copy`, `outer_launches >= 2`),
  // h_rhs_scales_patch and all prior exchanges already completed during earlier iterations, so
  // the final solve can stay 100% async on `be->stream()` into EL_Grav / EL_Hydro.
  const bool defer_sync =
      (desc.skip_meta_upload && desc.skip_final_shell_copy && desc.num_heavy == 0 &&
       desc.between_iters_cb != nullptr && desc.outer_launches >= 2 && async_pipeline_enabled());
  if (!defer_sync && !be->sync()) {
    return false;
  }
  if (std::getenv("ENZO_MG_HYBRID_LOG") != nullptr) {
    std::printf(
        "[MG_HYBRID_CUDA] nh=%d nl=%d nl_sh=%d fb=%d tpp=%d outer=%d/%d vcyc=%d rep=%d "
        "hth=%d\n",
        desc.num_heavy, desc.num_light, desc.num_light_shell, desc.max_heavy_fine_bottom,
        desc.norm_tpp, diag_outer_ran, desc.outer_launches, diag_vcycles, diag_repeats,
        desc.heavy_thresh);
  }
  {
    std::lock_guard<std::mutex> lock(mg_cache_mutex());
    ++mg_cache_stats().direct_launches;
  }
  return true;
#endif
}

bool try_launch_mg_pot_shell_track_direct(
    [[maybe_unused]] const enzo::grav::PotDestDesc *d_pot_dests,
    [[maybe_unused]] const enzo::grav::PotOverlapDesc *d_pot_overlaps,
    [[maybe_unused]] const enzo::grav::PotShellTile *d_shell_tiles,
    [[maybe_unused]] const int *d_dest_to_patch,
    [[maybe_unused]] enzo::grav::MGPersistentCtrl *d_ctrl, [[maybe_unused]] int *d_active,
    [[maybe_unused]] int n_tiles, [[maybe_unused]] bool do_avg, [[maybe_unused]] int track_token,
    [[maybe_unused]] int heavy_thresh, [[maybe_unused]] int *d_shell_flags_zc) {
#if !defined(ENZO_GPU_GRAPHS) || defined(GRAVITY_4S) || defined(GRAVITY_6S)
  return false;
#else
  if (!graphs_enabled() || d_pot_dests == nullptr || d_pot_overlaps == nullptr ||
      d_shell_tiles == nullptr || d_dest_to_patch == nullptr || d_ctrl == nullptr ||
      n_tiles <= 0) {
    return false;
  }
  GpuGraphBackend *be = active_backend();
  if (be == nullptr || !be->is_available()) {
    return false;
  }
  KernelHandle k_track{};
  {
    std::lock_guard<std::mutex> lock(mg_cache_mutex());
    auto &st = mg_cache_state();
    if (!st.kernels.ensure_loaded(be) || !st.kernels.heavy_pot_shell_track) {
      return false;
    }
    k_track = st.kernels.heavy_pot_shell_track;
  }
  const std::int32_t nst = static_cast<std::int32_t>(n_tiles);
  const std::int32_t avg_i = do_avg ? 1 : 0;
  const std::int32_t tok_i = static_cast<std::int32_t>(track_token);
  const std::int32_t hth = static_cast<std::int32_t>(heavy_thresh);
  const std::int32_t rst_h = 0;
  const KernelArg ash[] = {
      KernelArg::from(d_pot_dests),    KernelArg::from(d_pot_overlaps),
      KernelArg::from(d_shell_tiles),  KernelArg::from(d_dest_to_patch),
      KernelArg::from(d_ctrl),         KernelArg::from(d_active),
      KernelArg::from(nst),            KernelArg::from(avg_i),
      KernelArg::from(tok_i),          KernelArg::from(hth),
      KernelArg::from(rst_h),          KernelArg::from(d_shell_flags_zc),
  };
  return be->launch_kernel(k_track, Dim3{static_cast<std::uint32_t>(nst), 1u, 1u},
                           Dim3{256u, 1u, 1u}, 0u, ash, 12u);
#endif
}

int read_and_clear_mg_shell_flag() noexcept {
#if !defined(ENZO_GPU_GRAPHS) || defined(GRAVITY_4S) || defined(GRAVITY_6S)
  return 1;
#else
  std::lock_guard<std::mutex> lock(mg_cache_mutex());
  auto &st = mg_cache_state();
  if (!st.heavy_shell_flag.is_zero_copy()) {
    return 1;
  }
  return static_cast<int>(st.heavy_shell_flag.read_and_clear());
#endif
}

bool get_cached_mg_level([[maybe_unused]] int level, [[maybe_unused]] int num_grids,
                         [[maybe_unused]] std::uint64_t level_epoch, MgCacheSnap &out) noexcept {
  out = MgCacheSnap{};
#if !defined(ENZO_GPU_GRAPHS) || defined(GRAVITY_4S) || defined(GRAVITY_6S)
  return false;
#else
  if (!g_mg_cache_alive.load(std::memory_order_acquire) || level < 0 || num_grids <= 0) {
    return false;
  }
  const std::uint64_t cur_ep = level_epoch;
  std::lock_guard<std::mutex> lock(mg_cache_mutex());
  auto &st = mg_cache_state();
  MgGraphCacheEntry *best = nullptr;
  for (auto &ep : st.entries) {
    if (ep && ep->key.level == level && ep->key.level_epoch == cur_ep &&
        ep->key.num_patches == num_grids && ep->d_ctrl != nullptr && ep->d_slab != nullptr) {
      if (best == nullptr || ep->last_used_tick > best->last_used_tick) {
        best = ep.get();
      }
    }
  }
  if (best == nullptr) {
    return false;
  }
  out.valid = true;
  out.d_ctrl = best->d_ctrl;
  out.d_pot_dests = best->d_pot_dests;
  out.d_pot_overlaps = best->d_pot_overlaps;
  out.d_shell_tiles = best->d_shell_tiles;
  out.d_dest_to_patch = best->d_dest_to_patch;
  out.num_patches = best->key.num_patches;
  out.num_light = best->num_light;
  out.num_light_shell = best->num_light_shell;
  out.num_shell_tiles = best->num_shell_tiles;
  out.outer_launches = best->outer_launches;
  out.max_patch_size = best->max_patch_size;
  out.has_pot_shell = best->has_pot_shell;
  out.has_rhs_scales = best->has_rhs_scales;
  out.skip_final_shell_copy = best->skip_final_shell_copy;
  const int num_sms = std::max(1, enzo::device_pool::query_device_multiprocessor_count());
  out.is_static_persistent =
      (best->all_pot_dests_matched && best->has_pot_shell && best->outer_launches > 1 &&
       best->num_light > 0 && best->num_light <= std::min(num_sms, 64) &&
       best->max_patch_size < enzo::grav::kMgWavefrontMinCells &&
       best->num_coop == 0 && best->num_coop_shell == 0);
  if (best->has_rhs_scales && !best->sl_rhs_c.empty()) {
    out.d_rhs_c = best->meta_pack.device_ptr(best->sl_rhs_c);
    const Real *h_rc = best->meta_pack.host_ptr(best->sl_rhs_c);
    out.rhs_c_last.assign(h_rc, h_rc + best->key.num_patches);
  }
  return true;
#endif
}

}  // namespace enzo::graph
