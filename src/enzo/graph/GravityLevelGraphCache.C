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
#include <unordered_map>
#include <vector>

#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "graph/GpuGraphBackend.h"
#include "graph/MgDeviceKernels.h"

namespace enzo::graph {

#if defined(ENZO_GPU_GRAPHS) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
namespace blobs {
extern const unsigned char enzo_mg_blob[];
extern const std::size_t enzo_mg_blob_size;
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
constexpr int kGraphMgTpb = 512;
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

MgTopologyKey make_mg_topology_key(const MgGraphBatchRequest &req) {
  MgTopologyKey key{};
  key.level = req.level;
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

  std::uint64_t h = 14695981039346656037ULL;
  hash_pod(h, key.level);
  hash_pod(h, key.num_patches);
  hash_pod(h, key.max_iter);
  hash_pod(h, key.num_pot_iters);
  hash_pod(h, key.has_rhs_scales);
  hash_pod(h, key.skip_final_shell_copy);
  if (!key.dims_flat.empty()) {
    hash_bytes(h, key.dims_flat.data(), key.dims_flat.size() * sizeof(key.dims_flat[0]));
  }
  if (!key.rhs_sizes.empty()) {
    hash_bytes(h, key.rhs_sizes.data(), key.rhs_sizes.size() * sizeof(key.rhs_sizes[0]));
  }
  if (!key.tols.empty()) {
    hash_bytes(h, key.tols.data(), key.tols.size() * sizeof(key.tols[0]));
  }
  if (!key.patch_has_overlap.empty()) {
    hash_bytes(h, key.patch_has_overlap.data(), key.patch_has_overlap.size());
  }
  if (!key.pot_dest_patch_idx.empty()) {
    hash_bytes(h, key.pot_dest_patch_idx.data(),
               key.pot_dest_patch_idx.size() * sizeof(key.pot_dest_patch_idx[0]));
  }
  for (const auto &pd : key.pot_dests) {
    hash_pot_dest(h, pd);
  }
  for (const auto &po : key.pot_overlaps) {
    hash_pot_overlap(h, po);
  }
  key.hash = h;
  return key;
}

struct MgKernelTable {
  GpuGraphBackend *backend = nullptr;
  ModuleHandle mod{};
  KernelHandle light_patches{};
  KernelHandle pot_shell_copy{};
  bool loaded = false;

  void release() noexcept {
    if (backend == nullptr) {
      return;
    }
    if (light_patches) {
      backend->destroy_kernel(light_patches);
      light_patches = KernelHandle{};
    }
    if (pot_shell_copy) {
      backend->destroy_kernel(pot_shell_copy);
      pot_shell_copy = KernelHandle{};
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
    ok &= be->get_kernel(mod, "enzo_mg_pot_shell_copy", pot_shell_copy);
    if (!ok) {
      release();
      return false;
    }
    loaded = true;
    return true;
  }
};

struct MgGraphCacheEntry {
  MgTopologyKey key;
  std::uint64_t last_used_tick = 0;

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

  Real *d_slab = nullptr;
  std::size_t slab_bytes = 0;
  Real *d_nm = nullptr;

  std::vector<int> patch_size0;
  int num_light = 0;
  int num_light_shell = 0;
  int num_shell_tiles = 0;
  int outer_launches = 1;
  bool has_pot_shell = false;
  bool has_rhs_scales = false;

  GraphExecHandle exec{};

  void release(GpuGraphBackend *be) noexcept {
    if (be != nullptr && exec) {
      be->destroy_exec(exec);
      exec = GraphExecHandle{};
    }
    if (d_slab != nullptr) {
      enzo::device_pool::free_device_slab(d_slab, slab_bytes);
      d_slab = nullptr;
      slab_bytes = 0;
    }
    d_nm = nullptr;
  }
};

std::atomic<bool> g_mg_cache_alive{false};

struct MgCacheState {
  MgKernelTable kernels;
  std::vector<std::unique_ptr<MgGraphCacheEntry>> entries;
  std::uint64_t lru_tick = 0;
  bool registered_invalidator = false;

  MgCacheState() noexcept { g_mg_cache_alive.store(true, std::memory_order_release); }

  ~MgCacheState() {
    g_mg_cache_alive.store(false, std::memory_order_release);
    GpuGraphBackend *be = kernels.backend;
    for (auto &ep : entries) {
      if (ep) {
        ep->release(be);
      }
    }
    entries.clear();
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

bool init_and_build_mg_entry(GpuGraphBackend *be, const MgKernelTable &kt, MgGraphCacheEntry &e,
                             const MgGraphBatchRequest &req) {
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
          pd.has_shell_overlap = 1;
          pd.pot_dest_idx = d;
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

  e.num_light = static_cast<int>(h_light.size());
  e.num_light_shell = static_cast<int>(h_light_shell.size());
  e.num_shell_tiles = static_cast<int>(h_shell_tiles.size());
  e.has_pot_shell = (e.num_shell_tiles > 0);
  e.outer_launches = e.has_pot_shell ? req.num_pot_iters : 1;

  h_ctrl.num_light = e.num_light;
  h_ctrl.num_light_shell = e.num_light_shell;
  h_ctrl.num_heavy = 0;

  // Allocate single persistent device workspace slab:
  //   [owned_rhs_slab (if has_rhs_scales)] + [pyramid] + [team_scr] + [nm (2*np)]
  const std::size_t scr_elems = enzo::target::align_up_elements(
      static_cast<std::size_t>(e.num_light) * static_cast<std::size_t>(2 * kGraphMgTpb),
      sizeof(Real));
  const std::size_t nm_elems =
      enzo::target::align_up_elements(static_cast<std::size_t>(2 * np), sizeof(Real));
  const std::size_t total_slab_elems = total_rhs_elems + total_pyr_elems + scr_elems + nm_elems;
  e.slab_bytes = enzo::target::align_up_bytes(total_slab_elems * sizeof(Real));
  const std::size_t vram_budget = enzo::device_pool::vram_cache_budget_bytes(8);
  if (vram_budget > 0 && e.slab_bytes > vram_budget / 2) {
    ++mg_cache_stats().gate_skips;
    if (req.level >= 0 && req.level < kMgGraphStatLevels) {
      ++mg_cache_stats().lvl_gate_skips[req.level];
    }
    return false;
  }
  evict_mg_cache_lru_for_budget(mg_cache_state(), be, e.slab_bytes);
  e.d_slab = static_cast<Real *>(enzo::device_pool::alloc_device_slab(e.slab_bytes));
  if (e.d_slab == nullptr) {
    return false;
  }

  Real *d_rhs_owned = e.d_slab;
  Real *d_pyr = d_rhs_owned + total_rhs_elems;
  Real *d_team_scr = d_pyr + total_pyr_elems;
  e.d_nm = d_team_scr + scr_elems;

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
  h_ctrl.light_patches = mp.device_ptr(sl_light);
  if (!sl_light_sh.empty()) {
    h_ctrl.light_shell_patches = mp.device_ptr(sl_light_sh);
  }
  if (e.has_rhs_scales) {
    h_ctrl.rhs_scales = mp.device_ptr(e.sl_rhs_scales);
    h_ctrl.rhs_c_override = mp.device_ptr(e.sl_rhs_c);
  }
  std::int32_t *d_dest_to_patch = nullptr;
  if (e.has_pot_shell) {
    e.d_pot_dests = mp.device_ptr(e.sl_pd);
    e.d_pot_overlaps = mp.device_ptr(e.sl_po);
    e.d_shell_tiles = mp.device_ptr(sl_st);
    d_dest_to_patch = mp.device_ptr(sl_d2p);
    h_ctrl.pot_dests = e.d_pot_dests;
    h_ctrl.pot_overlaps = e.d_pot_overlaps;
  }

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
  mp.upload(0, enzo::target::FieldGroupIndex::kCount);

  // Record the complete Schwarz multigrid command graph:
  //   memset(unconverged=0) -> [light_patches(it) -> pot_shell_copy(it)] x outer_launches.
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
    ok &= be->add_memset_node(graph, d_unconv, 0u, sizeof(int), nullptr, 0, n_zero);
    prev = n_zero;
  }

  const std::int32_t scr_stride = kGraphMgTpb;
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
    if (ok && e.has_pot_shell && (!req.skip_final_shell_copy || outer_it + 1 < e.outer_launches)) {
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

  if (ok) {
    ok = be->instantiate(graph, e.exec);
  }
  be->destroy_graph(graph);
  return ok;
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
    return 1LL;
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
        "[OMP_GPU_GRAPH] MG  (%s): hits=%llu misses=%llu launches=%llu heavy_rej=%llu evict=%llu "
        "gate_skip=%llu\n",
        bname, static_cast<unsigned long long>(st.hits), static_cast<unsigned long long>(st.misses),
        static_cast<unsigned long long>(st.launches),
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
  if (st.entries.empty()) {
    return;
  }
  GpuGraphBackend *be = st.kernels.backend;
  for (auto &ep : st.entries) {
    if (ep) {
      ep->release(be);
    }
  }
  st.entries.clear();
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

  const MgTopologyKey key = make_mg_topology_key(req);
  MgGraphCacheEntry *entry = nullptr;
  for (auto &ep : st.entries) {
    if (ep && ep->key == key) {
      entry = ep.get();
      break;
    }
  }

  if (entry == nullptr) {
    auto fresh = std::make_unique<MgGraphCacheEntry>();
    fresh->key = key;
    if (!init_and_build_mg_entry(be, st.kernels, *fresh, req)) {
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
      entry->meta_pack.upload_slice(entry->sl_descs, 0, enzo::target::FieldGroupIndex::kCount);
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
        entry->meta_pack.upload_slice(entry->sl_rhs_scales, 0,
                                      enzo::target::FieldGroupIndex::kCount);
      }
      if (rc_dirty) {
        entry->meta_pack.upload_slice(entry->sl_rhs_c, 0, enzo::target::FieldGroupIndex::kCount);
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
        entry->meta_pack.upload_slice(entry->sl_pd, 0, enzo::target::FieldGroupIndex::kCount);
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
        entry->meta_pack.upload_slice(entry->sl_po, 0, enzo::target::FieldGroupIndex::kCount);
      }
    }
  }

  entry->last_used_tick = ++st.lru_tick;

  if (!be->launch(entry->exec) || !be->sync()) {
    return false;
  }
  ++mg_cache_stats().launches;
  if (req.level >= 0 && req.level < kMgGraphStatLevels) {
    ++mg_cache_stats().lvl_launches[req.level];
  }

  const enzo::staging::Slice<int> sl_unconv{
      entry->sl_ctrl.offset + offsetof(enzo::grav::MGPersistentCtrl, unconverged), sizeof(int), 1};
  out_unconverged =
      entry->meta_pack.download_scalar(sl_unconv, 0, enzo::target::FieldGroupIndex::kCount);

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

}  // namespace enzo::graph
