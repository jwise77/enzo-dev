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
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <mutex>
#include <vector>

#include "EnzoBatchExec.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoTarget.h"
#include "graph/GpuGraphBackend.h"

namespace enzo::graph {

#if defined(ENZO_GPU_GRAPHS)
namespace blobs {
extern const unsigned char enzo_ppm_blob[];
extern const std::size_t enzo_ppm_blob_size;
}  // namespace blobs
#endif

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

struct PpmTopologyKey {
  std::uint64_t hash = 0;
  enzo::ppm::PpmSweepParams base_sp{};
  int ng = 0;
  std::size_t total_cells = 0;
  int max_rank = 3;
  int max_ncolors = 0;
  bool any_active_dir[MAX_DIMENSION] = {false, false, false};
  bool can_prune_transverse = false;
  bool uniform_level_dt = false;
  std::vector<enzo::ppm::PpmGridDesc> descs;
  std::vector<std::size_t> cell_offsets;
  std::vector<Real> cw_all;
  std::vector<int> colnum_all;
  std::vector<enzo::ppm::PpmSubgridFaceDesc> subfaces[MAX_DIMENSION];

  bool operator==(const PpmTopologyKey &o) const noexcept {
    if (hash != o.hash || ng != o.ng || total_cells != o.total_cells || max_rank != o.max_rank ||
        max_ncolors != o.max_ncolors || can_prune_transverse != o.can_prune_transverse ||
        uniform_level_dt != o.uniform_level_dt) {
      return false;
    }
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      if (any_active_dir[d] != o.any_active_dir[d]) {
        return false;
      }
    }
    if (std::memcmp(&base_sp, &o.base_sp, sizeof(base_sp)) != 0) {
      return false;
    }
    if (descs.size() != o.descs.size() || cell_offsets != o.cell_offsets || cw_all != o.cw_all ||
        colnum_all != o.colnum_all) {
      return false;
    }
    if (!descs.empty() &&
        std::memcmp(descs.data(), o.descs.data(), descs.size() * sizeof(descs[0])) != 0) {
      return false;
    }
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      if (subfaces[d].size() != o.subfaces[d].size()) {
        return false;
      }
      if (!subfaces[d].empty() && std::memcmp(subfaces[d].data(), o.subfaces[d].data(),
                                              subfaces[d].size() * sizeof(subfaces[d][0])) != 0) {
        return false;
      }
    }
    return true;
  }
};

PpmTopologyKey make_topology_key(const PpmGraphBatchRequest &req) {
  PpmTopologyKey key{};
  key.base_sp = *req.base_sp;
  key.base_sp.dt = Real(0.0);
  key.ng = req.ng;
  key.total_cells = req.total_cells;
  key.max_rank = req.max_rank;
  key.max_ncolors = req.max_ncolors;
  key.can_prune_transverse = (req.base_sp->ppm_diffusion == 0 && req.ng > 1);
  key.uniform_level_dt = req.uniform_level_dt;
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    key.any_active_dir[d] = req.any_active_dir[d];
  }
  key.descs.assign(req.h_descs, req.h_descs + req.ng);
  if (req.uniform_level_dt) {
    // Strip per-grid dt from the cache key when uniform_level_dt is true so timestep
    // changes reuse the instantiated graph via dynamic PpmStepControl::dt_override.
    for (auto &gd : key.descs) {
      gd.dt = Real(0.0);
    }
  }
  key.cell_offsets.assign(req.h_cell_offsets, req.h_cell_offsets + req.ng + 1);
  if (req.h_cw_all != nullptr && req.cw_count > 0) {
    key.cw_all.assign(req.h_cw_all, req.h_cw_all + req.cw_count);
  }
  if (req.h_colnum_all != nullptr && req.colnum_count > 0) {
    key.colnum_all.assign(req.h_colnum_all, req.h_colnum_all + req.colnum_count);
  }
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    if (req.h_subfaces[d] != nullptr && req.subface_counts[d] > 0) {
      key.subfaces[d].assign(req.h_subfaces[d], req.h_subfaces[d] + req.subface_counts[d]);
    }
  }

  std::uint64_t h = 14695981039346656037ULL;
  hash_pod(h, key.base_sp);
  hash_pod(h, key.ng);
  hash_pod(h, key.total_cells);
  hash_pod(h, key.max_rank);
  hash_pod(h, key.max_ncolors);
  hash_pod(h, key.can_prune_transverse);
  hash_pod(h, key.uniform_level_dt);
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    hash_pod(h, key.any_active_dir[d]);
  }
  if (!key.descs.empty()) {
    hash_bytes(h, key.descs.data(), key.descs.size() * sizeof(key.descs[0]));
  }
  if (!key.cell_offsets.empty()) {
    hash_bytes(h, key.cell_offsets.data(), key.cell_offsets.size() * sizeof(key.cell_offsets[0]));
  }
  if (!key.cw_all.empty()) {
    hash_bytes(h, key.cw_all.data(), key.cw_all.size() * sizeof(key.cw_all[0]));
  }
  if (!key.colnum_all.empty()) {
    hash_bytes(h, key.colnum_all.data(), key.colnum_all.size() * sizeof(key.colnum_all[0]));
  }
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    if (!key.subfaces[d].empty()) {
      hash_bytes(h, key.subfaces[d].data(), key.subfaces[d].size() * sizeof(key.subfaces[d][0]));
    }
  }
  key.hash = h;
  return key;
}

struct PpmKernelTable {
  GpuGraphBackend *backend = nullptr;
  ModuleHandle mod{};
  KernelHandle init_pressure{};
  KernelHandle stage1a{};
  KernelHandle stage1b{};
  KernelHandle stage2_unif_clean{};
  KernelHandle stage2_unif_full{};
  KernelHandle stage2_general{};
  KernelHandle stage2a_cons{};
  KernelHandle stage2b_cons{};
  KernelHandle stage3_twoshock{};
  KernelHandle stage3_hllc{};
  KernelHandle stage3_general{};
  KernelHandle gate_fb_indirect{};
  KernelHandle gate_fb_cond{};
  KernelHandle stage3b_fb_direct{};
  KernelHandle stage3b_fb_pred{};
  KernelHandle clear_fb_flag{};
  KernelHandle stage4_unif{};
  KernelHandle stage4_general{};
  KernelHandle stage4_mc_update{};
  KernelHandle stage4_mc_subface{};
  KernelHandle stage5{};
  KernelHandle stage6{};
  KernelHandle stage7_subface{};
  bool loaded = false;

  void release() noexcept {
    if (backend == nullptr) {
      return;
    }
    auto dk = [&](KernelHandle &k) {
      if (k) {
        backend->destroy_kernel(k);
        k = KernelHandle{};
      }
    };
    dk(init_pressure);
    dk(stage1a);
    dk(stage1b);
    dk(stage2_unif_clean);
    dk(stage2_unif_full);
    dk(stage2_general);
    dk(stage2a_cons);
    dk(stage2b_cons);
    dk(stage3_twoshock);
    dk(stage3_hllc);
    dk(stage3_general);
    dk(gate_fb_indirect);
    dk(gate_fb_cond);
    dk(stage3b_fb_direct);
    dk(stage3b_fb_pred);
    dk(clear_fb_flag);
    dk(stage4_unif);
    dk(stage4_general);
    dk(stage4_mc_update);
    dk(stage4_mc_subface);
    dk(stage5);
    dk(stage6);
    dk(stage7_subface);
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
    if (be == nullptr || !be->is_available() || blobs::enzo_ppm_blob_size == 0) {
      return false;
    }
    backend = be;
    if (!be->load_module(blobs::enzo_ppm_blob, blobs::enzo_ppm_blob_size, mod)) {
      release();
      return false;
    }
    bool ok = true;
    ok &= be->get_kernel(mod, "enzo_ppm_init_pressure", init_pressure);
    ok &= be->get_kernel(mod, "enzo_ppm_stage1a", stage1a);
    ok &= be->get_kernel(mod, "enzo_ppm_stage1b", stage1b);
    ok &= be->get_kernel(mod, "enzo_ppm_stage2_unif_clean", stage2_unif_clean);
    ok &= be->get_kernel(mod, "enzo_ppm_stage2_unif_full", stage2_unif_full);
    ok &= be->get_kernel(mod, "enzo_ppm_stage2_general", stage2_general);
    ok &= be->get_kernel(mod, "enzo_ppm_stage2a_cons", stage2a_cons);
    ok &= be->get_kernel(mod, "enzo_ppm_stage2b_cons", stage2b_cons);
    ok &= be->get_kernel(mod, "enzo_ppm_stage3_twoshock", stage3_twoshock);
    ok &= be->get_kernel(mod, "enzo_ppm_stage3_hllc", stage3_hllc);
    ok &= be->get_kernel(mod, "enzo_ppm_stage3_general", stage3_general);
    ok &= be->get_kernel(mod, "enzo_ppm_gate_fallback_indirect", gate_fb_indirect);
    ok &= be->get_kernel(mod, "enzo_ppm_stage3b_fallback_direct", stage3b_fb_direct);
    ok &= be->get_kernel(mod, "enzo_ppm_stage3b_fallback_predicated", stage3b_fb_pred);
    ok &= be->get_kernel(mod, "enzo_ppm_clear_fb_flag", clear_fb_flag);
    ok &= be->get_kernel(mod, "enzo_ppm_stage4_unif", stage4_unif);
    ok &= be->get_kernel(mod, "enzo_ppm_stage4_general", stage4_general);
    ok &= be->get_kernel(mod, "enzo_ppm_stage4_multichunk_update", stage4_mc_update);
    ok &= be->get_kernel(mod, "enzo_ppm_stage4_multichunk_subface", stage4_mc_subface);
    ok &= be->get_kernel(mod, "enzo_ppm_stage5", stage5);
    ok &= be->get_kernel(mod, "enzo_ppm_stage6", stage6);
    ok &= be->get_kernel(mod, "enzo_ppm_stage7_subface", stage7_subface);
    if (be->supports_conditional_nodes()) {
      be->get_kernel(mod, "enzo_ppm_gate_fallback_cond", gate_fb_cond);
    }
    if (!ok) {
      release();
      return false;
    }
    loaded = true;
    return true;
  }
};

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

  enzo::staging::StagingPack meta_pack;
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

  Real *d_ws = nullptr;
  std::size_t ws_bytes = 0;
  Real *d_col_ws = nullptr;
  std::size_t col_ws_bytes = 0;
  int color_chunk = 0;
  bool fuse_col_post = false;

  PpmPermTilePack perm_tiles[MAX_DIMENSION];
  GraphExecHandle exec[MAX_DIMENSION];

  void release(GpuGraphBackend *be) noexcept {
    if (be != nullptr) {
      for (int p = 0; p < MAX_DIMENSION; ++p) {
        if (exec[p]) {
          be->destroy_exec(exec[p]);
          exec[p] = GraphExecHandle{};
        }
      }
    }
    if (d_col_ws != nullptr) {
      enzo::device_pool::free_device_slab(d_col_ws, col_ws_bytes);
      d_col_ws = nullptr;
      col_ws_bytes = 0;
    }
    if (d_ws != nullptr) {
      enzo::device_pool::free_device_slab(d_ws, ws_bytes);
      d_ws = nullptr;
      ws_bytes = 0;
    }
  }
};

struct PpmCacheState {
  PpmKernelTable kernels;
  std::vector<std::unique_ptr<PpmGraphCacheEntry>> entries;
  std::uint64_t lru_tick = 0;
  bool registered_invalidator = false;
};

PpmCacheState &cache_state() noexcept {
  static PpmCacheState st;
  return st;
}

inline std::uint32_t ceil_div_u32(std::uint64_t n, std::uint32_t blk) noexcept {
  return static_cast<std::uint32_t>((n + static_cast<std::uint64_t>(blk) - 1ULL) /
                                    static_cast<std::uint64_t>(blk));
}

bool init_cache_entry_resources(PpmGraphCacheEntry &e, const PpmGraphBatchRequest &req) {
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

  auto &mp = e.meta_pack;
  const auto sl_descs = mp.reserve<PpmGridDesc>(static_cast<std::size_t>(ng));
  const auto sl_offs = mp.reserve<std::size_t>(static_cast<std::size_t>(ng + 1));
  const auto sl_cw = mp.reserve<Real>(enzo::max<std::size_t>(req.cw_count, 1));
  const auto sl_col = mp.reserve<int>(enzo::max<std::size_t>(req.colnum_count, 1));
  const auto sl_sp = mp.reserve<PpmSweepParams>(1);
  e.sl_ctrl = mp.reserve<PpmStepControl>(1);
  const auto sl_fb_gc = mp.reserve<IndirectGroupCount>(MAX_DIMENSION);
  enzo::staging::Slice<PpmSubgridFaceDesc> sl_sf[MAX_DIMENSION];
  enzo::staging::Slice<std::size_t> sl_sfo[MAX_DIMENSION];
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    if (!e.key.subfaces[d].empty()) {
      sl_sf[d] = mp.reserve(e.key.subfaces[d]);
      sl_sfo[d] = mp.reserve(h_sfo[d]);
    }
  }
  mp.allocate();
  mp.copy_in(sl_descs, req.h_descs, static_cast<std::size_t>(ng));
  mp.copy_in(sl_offs, req.h_cell_offsets, static_cast<std::size_t>(ng + 1));
  if (req.h_cw_all != nullptr && req.cw_count > 0) {
    mp.copy_in(sl_cw, req.h_cw_all, req.cw_count);
  } else {
    mp.zero_in(sl_cw);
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
  mp.copy_in_scalar(e.sl_ctrl, init_ctrl);
  mp.zero_in(sl_fb_gc);
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    if (!sl_sf[d].empty()) {
      mp.copy_in(sl_sf[d], e.key.subfaces[d]);
      mp.copy_in(sl_sfo[d], h_sfo[d]);
    }
  }
  mp.upload(0, enzo::target::FieldGroupIndex::kCount);

  e.d_descs = mp.device_ptr(sl_descs);
  e.d_offs = mp.device_ptr(sl_offs);
  e.d_cw = mp.device_ptr(sl_cw);
  e.d_colnum = mp.device_ptr(sl_col);
  e.d_base_sp = mp.device_ptr(sl_sp);
  e.d_ctrl = mp.device_ptr(e.sl_ctrl);
  e.d_fb_gc = mp.device_ptr(sl_fb_gc);
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    if (!sl_sf[d].empty()) {
      e.d_subfaces[d] = mp.device_ptr(sl_sf[d]);
      e.d_subface_offs[d] = mp.device_ptr(sl_sfo[d]);
    }
  }

  e.ws_bytes = kWsTotalFields * total_cells * sizeof(Real);
  e.d_ws = static_cast<Real *>(enzo::device_pool::alloc_device_slab(e.ws_bytes));
  if (e.d_ws == nullptr) {
    return false;
  }

  if (max_ncolors > 0) {
    constexpr std::size_t kMaxColWsBytes = std::size_t(512) * 1024u * 1024u;
    const std::size_t bytes_per_color = enzo::max<std::size_t>(total_cells, 1) * sizeof(Real);
    const int mem_chunk = enzo::max<int>(4, static_cast<int>(kMaxColWsBytes / bytes_per_color));
    e.color_chunk = enzo::min<int>(max_ncolors, mem_chunk);
    if (max_ncolors > 4) {
      e.col_ws_bytes = static_cast<std::size_t>(e.color_chunk) * bytes_per_color;
      e.d_col_ws = static_cast<Real *>(enzo::device_pool::alloc_device_slab(e.col_ws_bytes));
      if (e.d_col_ws == nullptr) {
        return false;
      }
    }
    e.fuse_col_post = (e.color_chunk == max_ncolors);
  }
  return true;
}

bool build_perm_tiles_and_graph(GpuGraphBackend *be, const PpmKernelTable &kt,
                                PpmGraphCacheEntry &e, int ixyz) {
  using namespace enzo::ppm;
  const PpmSweepParams &bsp = e.key.base_sp;
  const int ng = e.key.ng;
  const int max_rank = e.key.max_rank;
  const int max_ncolors = e.key.max_ncolors;
  const std::size_t total_cells = e.key.total_cells;
  const std::uint64_t total_cells_u64 = static_cast<std::uint64_t>(total_cells);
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
      tp.pack.upload(0, enzo::target::FieldGroupIndex::kCount);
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

  GraphHandle graph{};
  if (!be->create_graph(graph)) {
    return false;
  }
  NodeHandle prev{};
  auto deps_ptr = [&]() noexcept -> const NodeHandle * { return prev ? &prev : nullptr; };
  auto deps_cnt = [&]() noexcept -> std::size_t { return prev ? 1u : 0u; };

  auto append_kernel = [&](KernelHandle k, Dim3 grid, Dim3 block, const KernelArg *args,
                           std::size_t nargs) -> bool {
    if (grid.x == 0) {
      return true;
    }
    NodeHandle next{};
    if (!be->add_kernel_node(graph, k, grid, block, 0, args, nargs, deps_ptr(), deps_cnt(), next)) {
      return false;
    }
    prev = next;
    return true;
  };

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

  // Node 1: Kernel 0 — initial 3D thermal pressure evaluation into kWsPres.
  if (ok) {
    const std::int32_t ng32 = ng;
    const std::int32_t prob32 = bsp.problem_type;
    const std::int32_t sg32 = bsp.self_gravity;
    const KernelArg args[] = {
        KernelArg::from(e.d_descs), KernelArg::from(e.d_offs),        KernelArg::from(e.d_ws),
        KernelArg::from(ng32),      KernelArg::from(total_cells_u64), KernelArg::from(prob32),
        KernelArg::from(sg32),
    };
    ok &= append_kernel(kt.init_pressure, Dim3{ceil_div_u32(total_cells_u64, 256u), 1, 1},
                        Dim3{256, 1, 1}, args, sizeof(args) / sizeof(args[0]));
  }

  // Sweep loop across cyclic Strang directions.
  for (int step = 0; ok && step < max_rank; ++step) {
    const int dir = (ixyz + step) % max_rank;
    if (!e.key.any_active_dir[dir]) {
      continue;
    }
    const std::int32_t ng32 = ng;
    const std::int32_t dir32 = dir;
    const std::int32_t prune0 = (can_prune && step >= 1) ? ixyz : -1;
    const std::int32_t prune1 = (can_prune && step >= 2) ? ((ixyz + 1) % max_rank) : -1;
    const std::int32_t is_last_pruned = (can_prune && step == max_rank - 1) ? 1 : 0;

    // Stage 1: CW84 flattening & artificial diffusion.
    if (bsp.ppm_flattening != 0 || bsp.ppm_diffusion != 0) {
      if (bsp.ppm_flattening != 0 || bsp.ppm_diffusion == 2) {
        const KernelArg args[] = {
            KernelArg::from(e.d_descs),       KernelArg::from(e.d_offs),    KernelArg::from(e.d_cw),
            KernelArg::from(e.d_ws),          KernelArg::from(e.d_base_sp), KernelArg::from(ng32),
            KernelArg::from(total_cells_u64), KernelArg::from(dir32),
        };
        ok &= append_kernel(kt.stage1a, Dim3{ceil_div_u32(total_cells_u64, 128u), 1, 1},
                            Dim3{128, 1, 1}, args, sizeof(args) / sizeof(args[0]));
      }
      if (ok) {
        const KernelArg args[] = {
            KernelArg::from(e.d_descs), KernelArg::from(e.d_offs),        KernelArg::from(e.d_cw),
            KernelArg::from(e.d_ws),    KernelArg::from(e.d_base_sp),     KernelArg::from(e.d_ctrl),
            KernelArg::from(ng32),      KernelArg::from(total_cells_u64), KernelArg::from(dir32),
        };
        ok &= append_kernel(kt.stage1b, Dim3{ceil_div_u32(total_cells_u64, 128u), 1, 1},
                            Dim3{128, 1, 1}, args, sizeof(args) / sizeof(args[0]));
      }
    }

    // Stage 2: Parabolic reconstruction.
    if (ok) {
      if (bsp.cons_rec == 1) {
        const KernelArg args[] = {
            KernelArg::from(e.d_descs), KernelArg::from(e.d_offs),        KernelArg::from(e.d_cw),
            KernelArg::from(e.d_ws),    KernelArg::from(e.d_base_sp),     KernelArg::from(e.d_ctrl),
            KernelArg::from(ng32),      KernelArg::from(total_cells_u64), KernelArg::from(dir32),
        };
        ok &= append_kernel(kt.stage2a_cons, Dim3{ceil_div_u32(total_cells_u64, 128u), 1, 1},
                            Dim3{128, 1, 1}, args, sizeof(args) / sizeof(args[0]));
        if (ok) {
          ok &= append_kernel(kt.stage2b_cons, Dim3{ceil_div_u32(total_cells_u64, 128u), 1, 1},
                              Dim3{128, 1, 1}, args, sizeof(args) / sizeof(args[0]));
        }
      } else if (e.all_unif_dir[dir]) {
        const std::int32_t nt = tp.n_pad1_256[step];
        const KernelHandle k2 = (bsp.ppm_steepening == 0 && bsp.ppm_flattening == 0)
                                    ? kt.stage2_unif_clean
                                    : kt.stage2_unif_full;
        const KernelArg args[] = {
            KernelArg::from(e.d_descs),   KernelArg::from(tp.pad1_256[step]),
            KernelArg::from(e.d_cw),      KernelArg::from(e.d_ws),
            KernelArg::from(e.d_base_sp), KernelArg::from(ng32),
            KernelArg::from(nt),          KernelArg::from(total_cells_u64),
            KernelArg::from(dir32),       KernelArg::from(prune0),
            KernelArg::from(prune1),
        };
        ok &= append_kernel(k2, Dim3{static_cast<std::uint32_t>(nt), 1, 1}, Dim3{256, 1, 1}, args,
                            sizeof(args) / sizeof(args[0]));
      } else {
        const KernelArg args[] = {
            KernelArg::from(e.d_descs), KernelArg::from(e.d_offs),        KernelArg::from(e.d_cw),
            KernelArg::from(e.d_ws),    KernelArg::from(e.d_base_sp),     KernelArg::from(e.d_ctrl),
            KernelArg::from(ng32),      KernelArg::from(total_cells_u64), KernelArg::from(dir32),
        };
        ok &= append_kernel(kt.stage2_general, Dim3{ceil_div_u32(total_cells_u64, 128u), 1, 1},
                            Dim3{128, 1, 1}, args, sizeof(args) / sizeof(args[0]));
      }
    }

    // Stage 3a & 3b: Specialized Riemann solver + zero-host-sync HLL fallback.
    if (ok) {
      const std::int32_t nt3 = tp.n_iface_128[step];
      const bool do_fb = (bsp.riemann_fallback != 0 && bsp.riemann_solver != kPpmRiemannHLL);
      const std::int32_t do_fb_i32 = do_fb ? 1 : 0;
      const KernelHandle k3 =
          (bsp.riemann_solver == kPpmRiemannTwoShock)
              ? kt.stage3_twoshock
              : ((bsp.riemann_solver == kPpmRiemannHLLC) ? kt.stage3_hllc : kt.stage3_general);
      const KernelArg args3[] = {
          KernelArg::from(e.d_descs),
          KernelArg::from(tp.iface_128[step]),
          KernelArg::from(e.d_cw),
          KernelArg::from(e.d_ws),
          KernelArg::from(e.d_base_sp),
          KernelArg::from(e.d_ctrl),
          KernelArg::from(ng32),
          KernelArg::from(nt3),
          KernelArg::from(total_cells_u64),
          KernelArg::from(dir32),
          KernelArg::from(prune0),
          KernelArg::from(prune1),
          KernelArg::from(do_fb_i32),
      };
      ok &= append_kernel(k3, Dim3{static_cast<std::uint32_t>(nt3), 1, 1}, Dim3{128, 1, 1}, args3,
                          sizeof(args3) / sizeof(args3[0]));

      if (ok && do_fb && nt3 > 0) {
        const KernelArg args_fb[] = {
            KernelArg::from(e.d_descs),
            KernelArg::from(tp.iface_128[step]),
            KernelArg::from(e.d_cw),
            KernelArg::from(e.d_ws),
            KernelArg::from(e.d_base_sp),
            KernelArg::from(e.d_ctrl),
            KernelArg::from(ng32),
            KernelArg::from(nt3),
            KernelArg::from(total_cells_u64),
            KernelArg::from(dir32),
            KernelArg::from(prune0),
            KernelArg::from(prune1),
        };
        if (be->supports_conditional_nodes() && kt.gate_fb_cond) {
          CondHandle cond_fb{};
          ok &= be->create_conditional_handle(graph, 0u, cond_fb);
          if (ok) {
            const std::uint64_t ch_val = cond_fb.value;
            const KernelArg gate_args[] = {KernelArg::from(e.d_ctrl), KernelArg::from(ch_val)};
            ok &= append_kernel(kt.gate_fb_cond, Dim3{1, 1, 1}, Dim3{1, 1, 1}, gate_args, 2);
          }
          if (ok) {
            NodeHandle n_if{};
            GraphHandle body{};
            ok &= be->add_if_node(graph, cond_fb, deps_ptr(), deps_cnt(), n_if, body);
            if (ok) {
              NodeHandle n_fb{};
              ok &= be->add_kernel_node(body, kt.stage3b_fb_direct,
                                        Dim3{static_cast<std::uint32_t>(nt3), 1, 1},
                                        Dim3{128, 1, 1}, 0, args_fb,
                                        sizeof(args_fb) / sizeof(args_fb[0]), nullptr, 0, n_fb);
            }
            prev = n_if;
          }
        } else if (be->supports_indirect_dispatch()) {
          IndirectGroupCount *d_gc_step = e.d_fb_gc + step;
          const std::uint32_t nt3_u32 = static_cast<std::uint32_t>(nt3);
          const KernelArg gate_args[] = {KernelArg::from(e.d_ctrl), KernelArg::from(d_gc_step),
                                         KernelArg::from(nt3_u32)};
          ok &= append_kernel(kt.gate_fb_indirect, Dim3{1, 1, 1}, Dim3{1, 1, 1}, gate_args, 3);
          if (ok) {
            NodeHandle n_fb{};
            ok &= be->add_indirect_kernel_node(
                graph, kt.stage3b_fb_direct, d_gc_step, Dim3{128, 1, 1}, 0, args_fb,
                sizeof(args_fb) / sizeof(args_fb[0]), deps_ptr(), deps_cnt(), n_fb);
            prev = n_fb;
          }
        } else {
          ok &= append_kernel(kt.stage3b_fb_pred, Dim3{static_cast<std::uint32_t>(nt3), 1, 1},
                              Dim3{128, 1, 1}, args_fb, sizeof(args_fb) / sizeof(args_fb[0]));
          if (ok) {
            const KernelArg clr_args[] = {KernelArg::from(e.d_ctrl)};
            ok &= append_kernel(kt.clear_fb_flag, Dim3{1, 1, 1}, Dim3{1, 1, 1}, clr_args, 1);
          }
        }
      }
    }

    // Stage 4: Passive colours.
    const Real *d_fused_col_f = nullptr;
    if (ok && max_ncolors > 0) {
      Real *d_col_f = (e.d_col_ws != nullptr) ? e.d_col_ws : (e.d_ws + kWsP0 * total_cells);
      for (int c0 = 0; ok && c0 < max_ncolors; c0 += e.color_chunk) {
        const std::int32_t c0_i32 = c0;
        const std::int32_t nchunk_i32 = enzo::min<int>(e.color_chunk, max_ncolors - c0);
        if (e.all_unif_dir[dir]) {
          const std::int32_t nt4 = tp.n_iface_256[step];
          const KernelArg args4[] = {
              KernelArg::from(e.d_descs),
              KernelArg::from(tp.iface_256[step]),
              KernelArg::from(e.d_cw),
              KernelArg::from(e.d_colnum),
              KernelArg::from(e.d_ws),
              KernelArg::from(d_col_f),
              KernelArg::from(e.d_base_sp),
              KernelArg::from(e.d_ctrl),
              KernelArg::from(ng32),
              KernelArg::from(nt4),
              KernelArg::from(total_cells_u64),
              KernelArg::from(dir32),
              KernelArg::from(prune0),
              KernelArg::from(prune1),
              KernelArg::from(c0_i32),
              KernelArg::from(nchunk_i32),
          };
          ok &= append_kernel(kt.stage4_unif, Dim3{static_cast<std::uint32_t>(nt4), 1, 1},
                              Dim3{256, 1, 1}, args4, sizeof(args4) / sizeof(args4[0]));
        } else {
          const KernelArg args4[] = {
              KernelArg::from(e.d_descs),       KernelArg::from(e.d_offs), KernelArg::from(e.d_cw),
              KernelArg::from(e.d_colnum),      KernelArg::from(e.d_ws),   KernelArg::from(d_col_f),
              KernelArg::from(e.d_base_sp),     KernelArg::from(e.d_ctrl), KernelArg::from(ng32),
              KernelArg::from(total_cells_u64), KernelArg::from(dir32),    KernelArg::from(c0_i32),
              KernelArg::from(nchunk_i32),
          };
          ok &= append_kernel(kt.stage4_general, Dim3{ceil_div_u32(total_cells_u64, 128u), 1, 1},
                              Dim3{128, 1, 1}, args4, sizeof(args4) / sizeof(args4[0]));
        }

        if (ok && !e.fuse_col_post) {
          const KernelArg args_u[] = {
              KernelArg::from(e.d_descs),       KernelArg::from(e.d_offs),
              KernelArg::from(e.d_colnum),      KernelArg::from(d_col_f),
              KernelArg::from(e.d_base_sp),     KernelArg::from(ng32),
              KernelArg::from(total_cells_u64), KernelArg::from(dir32),
              KernelArg::from(prune0),          KernelArg::from(prune1),
              KernelArg::from(c0_i32),          KernelArg::from(nchunk_i32),
          };
          ok &= append_kernel(kt.stage4_mc_update, Dim3{ceil_div_u32(total_cells_u64, 256u), 1, 1},
                              Dim3{256, 1, 1}, args_u, sizeof(args_u) / sizeof(args_u[0]));
          const std::size_t n_fe = e.total_face_elems[dir];
          const std::int32_t n_sf = static_cast<std::int32_t>(e.key.subfaces[dir].size());
          if (ok && n_fe > 0 && n_sf > 0) {
            const std::uint64_t n_fe_u64 = static_cast<std::uint64_t>(n_fe);
            const KernelArg args_sf[] = {
                KernelArg::from(e.d_descs),
                KernelArg::from(e.d_colnum),
                KernelArg::from(d_col_f),
                KernelArg::from(e.d_subfaces[dir]),
                KernelArg::from(e.d_subface_offs[dir]),
                KernelArg::from(n_sf),
                KernelArg::from(n_fe_u64),
                KernelArg::from(total_cells_u64),
                KernelArg::from(dir32),
                KernelArg::from(c0_i32),
                KernelArg::from(nchunk_i32),
            };
            ok &= append_kernel(kt.stage4_mc_subface, Dim3{ceil_div_u32(n_fe_u64, 256u), 1, 1},
                                Dim3{256, 1, 1}, args_sf, sizeof(args_sf) / sizeof(args_sf[0]));
          }
        }
      }
      if (e.fuse_col_post) {
        d_fused_col_f = d_col_f;
      }
    }

    // Stage 5: Conservative Eulerian update + gravity + fused colours.
    if (ok) {
      const std::int32_t nt5 = tp.n_s5_128[step];
      const KernelArg args5[] = {
          KernelArg::from(e.d_descs),
          KernelArg::from(tp.s5_128[step]),
          KernelArg::from(e.d_cw),
          KernelArg::from(e.d_colnum),
          KernelArg::from(e.d_ws),
          KernelArg::from(d_fused_col_f),
          KernelArg::from(e.d_base_sp),
          KernelArg::from(e.d_ctrl),
          KernelArg::from(ng32),
          KernelArg::from(nt5),
          KernelArg::from(total_cells_u64),
          KernelArg::from(dir32),
          KernelArg::from(prune0),
          KernelArg::from(prune1),
          KernelArg::from(is_last_pruned),
      };
      ok &= append_kernel(kt.stage5, Dim3{static_cast<std::uint32_t>(nt5), 1, 1}, Dim3{128, 1, 1},
                          args5, sizeof(args5) / sizeof(args5[0]));
    }

    // Stage 6: Dual-energy synchronization (`pgas2d_dual`).
    if (ok && bsp.dual_energy == 1) {
      const std::int32_t nt6 = tp.n_s6_256[step];
      const KernelArg args6[] = {
          KernelArg::from(e.d_descs),
          KernelArg::from(tp.s6_256[step]),
          KernelArg::from(e.d_ws),
          KernelArg::from(e.d_base_sp),
          KernelArg::from(ng32),
          KernelArg::from(nt6),
          KernelArg::from(total_cells_u64),
          KernelArg::from(dir32),
          KernelArg::from(prune0),
          KernelArg::from(prune1),
          KernelArg::from(is_last_pruned),
      };
      ok &= append_kernel(kt.stage6, Dim3{static_cast<std::uint32_t>(nt6), 1, 1}, Dim3{256, 1, 1},
                          args6, sizeof(args6) / sizeof(args6[0]));
    }

    // Stage 7: Device subgrid boundary flux recording.
    if (ok) {
      const std::size_t n_fe = e.total_face_elems[dir];
      const std::int32_t n_sf = static_cast<std::int32_t>(e.key.subfaces[dir].size());
      if (n_fe > 0 && n_sf > 0) {
        const std::uint64_t n_fe_u64 = static_cast<std::uint64_t>(n_fe);
        const KernelArg args7[] = {
            KernelArg::from(e.d_descs),
            KernelArg::from(e.d_colnum),
            KernelArg::from(e.d_ws),
            KernelArg::from(d_fused_col_f),
            KernelArg::from(e.d_subfaces[dir]),
            KernelArg::from(e.d_subface_offs[dir]),
            KernelArg::from(e.d_base_sp),
            KernelArg::from(n_sf),
            KernelArg::from(n_fe_u64),
            KernelArg::from(total_cells_u64),
            KernelArg::from(dir32),
        };
        ok &= append_kernel(kt.stage7_subface, Dim3{ceil_div_u32(n_fe_u64, 256u), 1, 1},
                            Dim3{256, 1, 1}, args7, sizeof(args7) / sizeof(args7[0]));
      }
    }
  }

  if (ok) {
    ok = be->instantiate(graph, e.exec[ixyz]);
  }
  be->destroy_graph(graph);
  return ok;
}

#endif  // defined(ENZO_GPU_GRAPHS)

}  // namespace

void invalidate_ppm_graph_cache() noexcept {
#if defined(ENZO_GPU_GRAPHS)
  std::lock_guard<std::mutex> lock(ppm_cache_mutex());
  auto &st = cache_state();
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
  }
  if (!st.kernels.ensure_loaded(be)) {
    return false;
  }

  const PpmTopologyKey key = make_topology_key(req);
  PpmGraphCacheEntry *entry = nullptr;
  for (auto &ep : st.entries) {
    if (ep && ep->key == key) {
      entry = ep.get();
      break;
    }
  }

  if (entry == nullptr) {
    ++ppm_cache_stats().misses;
    if (st.entries.size() >= kMaxPpmCacheEntries) {
      auto oldest = std::min_element(st.entries.begin(), st.entries.end(),
                                     [](const std::unique_ptr<PpmGraphCacheEntry> &a,
                                        const std::unique_ptr<PpmGraphCacheEntry> &b) {
                                       return a->last_used_tick < b->last_used_tick;
                                     });
      if (oldest != st.entries.end()) {
        (*oldest)->release(be);
        st.entries.erase(oldest);
      }
    }
    auto fresh = std::make_unique<PpmGraphCacheEntry>();
    fresh->key = key;
    if (!init_cache_entry_resources(*fresh, req)) {
      fresh->release(be);
      return false;
    }
    entry = fresh.get();
    st.entries.push_back(std::move(fresh));
  } else {
    ++ppm_cache_stats().hits;
  }

  entry->last_used_tick = ++st.lru_tick;

  if (!entry->exec[ixyz]) {
    if (!build_perm_tiles_and_graph(be, st.kernels, *entry, ixyz)) {
      return false;
    }
  }

  // Update dynamic step control (`dt_override`, `use_dt_override`) — 16-byte H2D.
  enzo::ppm::PpmStepControl ctrl_in{};
  ctrl_in.dt_override = req.dt_override;
  ctrl_in.use_dt_override = req.uniform_level_dt ? 1 : 0;
  entry->meta_pack.copy_in_scalar(entry->sl_ctrl, ctrl_in);
  entry->meta_pack.upload_slice(entry->sl_ctrl, 0, enzo::target::FieldGroupIndex::kCount);

  if (!be->launch(entry->exec[ixyz]) || !be->sync()) {
    return false;
  }
  ++ppm_cache_stats().launches;

  const enzo::ppm::PpmStepControl ctrl_out =
      entry->meta_pack.download_scalar(entry->sl_ctrl, 0, enzo::target::FieldGroupIndex::kCount);
  out_err = ctrl_out.err_flag;
  if (ctrl_out.fb_used != 0) {
    ++ppm_cache_stats().fallback_triggers;
  }
  return true;
#endif
}

}  // namespace enzo::graph
