/***********************************************************************
/
/  UNIT TEST: GPU GRAPH & LOW-LEVEL GPU OPTIMIZATION ABSTRACTIONS
/
/  PURPOSE:
/    Verifies the 4-layer GPU graph & offload abstraction primitives on
/    both host CPU and hardware GPU targets (`OMP_TARGET_OFFLOAD=MANDATORY`):
/      1. `GraphCacheUtils.h`: FNV-1a hashing, env parsers, LRU VRAM budget
/         eviction, level-scoped invalidation, `GraphCacheLifecycle`,
/         `AsyncStagingRing<4>`, and `LevelEpochSlotCache`.
/      2. `GraphLaunchHelpers.h`: `make_grid_1d`, `GraphRecorder` linear/DAG
/         chaining & sticky error propagation, `launch_typed` argument packing,
/         and `BlobModuleLoader` primary + conditional-fallback load/rollback.
/      3. `HostFreePhysicsMath.h`: 1.05x timestep snapping, comoving Pade
/         factors, and KDK particle drift/kick coefficients.
/      4. `EnzoDevicePool::DeviceStreamOps`: callback registration &
/         `sync_async_stream_if_dirty()` delegation without graph linkage.
/      5. `EnzoDeviceIntrinsics.h` & `EnzoBoxGeometry.h` (Host + GPU target):
/         fast FP64 `rcp`/`div`/`sqrt`, SFU FP32 `lg2`/`ex2`/`ln`/`exp`/
/         `log10`/`pow10`, Montgomery `batch_rcp_pair_f32`/`quad_f32`,
/         `popcount_u32`/`ctz_u32`/`ctz_u64`, `atomic_add_real` (FP32/FP64),
/         `atomic_min_positive_real`, `warp_increment_bucket_if` (SM 6.1 safe),
/         `team_reduce_pair_sum` (FP32 & FP64 with 64-element scratch on
/         1024-thread teams), and `signed_min_image`.
/
************************************************************************/

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#define DEFINE_STORAGE
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "units.h"
#include "flowdefs.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"
#include "StarParticleData.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#undef DEFINE_STORAGE

#include "EnzoBoxGeometry.h"
#include "EnzoDeviceIntrinsics.h"
#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "graph/DirectBlobRegistry.h"
#include "graph/GravityLevelGraphCache.h"
#include "graph/MgDeviceKernels.h"
#include "graph/RebinDeviceKernels.h"
#include "graph/GpuGraphBackend.h"
#include "graph/GraphCacheUtils.h"
#include "graph/GraphLaunchHelpers.h"
#include "graph/HostFreePhysicsMath.h"
#include "rt/LwDeviceKernels.h"

void my_exit(int status) {
  std::exit(status);
}

namespace {

int g_failures = 0;

void check(bool cond, const char *msg, int line) {
  if (!cond) {
    std::fprintf(stderr, "FAIL (line %d): %s\n", line, msg);
    ++g_failures;
  }
}

#define CHECK(expr) check((expr), #expr, __LINE__)

// Minimal mock `GpuGraphBackend` for deterministic CPU testing of `GraphRecorder`,
// `launch_typed`, and `BlobModuleLoader` (primary + conditional fallback + rollback).
class MockGraphBackend final : public enzo::graph::GpuGraphBackend {
 public:
  bool fail_primary_symbol = false;
  bool fail_cond_symbol = false;
  bool fail_add_kernel = false;
  int modules_loaded = 0;
  int modules_unloaded = 0;
  int kernels_created = 0;
  int kernels_destroyed = 0;
  int launch_calls = 0;
  std::size_t last_launch_nargs = 0;
  int pair_launch_calls = 0;
  std::size_t last_pair_nargs_a = 0;
  std::size_t last_pair_nargs_b = 0;
  int node_calls = 0;
  std::size_t last_node_deps = 0;
  int h2d_calls = 0;
  int d2h_calls = 0;
  std::size_t last_h2d_bytes = 0;
  std::size_t last_d2h_bytes = 0;
  int sync_calls = 0;

  enzo::graph::BackendKind kind() const noexcept override {
    return enzo::graph::BackendKind::kCuda;
  }
  const char *name() const noexcept override { return "MOCK"; }
  bool is_available() const noexcept override { return true; }
  bool supports_conditional_nodes() const noexcept override { return true; }
  bool supports_indirect_dispatch() const noexcept override { return false; }

  bool load_module(const void *image, std::size_t bytes,
                   enzo::graph::ModuleHandle &out_mod) override {
    if (image == nullptr || bytes == 0u) {
      return false;
    }
    ++modules_loaded;
    out_mod.impl = const_cast<void *>(image);
    return true;
  }

  void unload_module(enzo::graph::ModuleHandle mod) noexcept override {
    if (mod) {
      ++modules_unloaded;
    }
  }

  bool get_kernel(enzo::graph::ModuleHandle mod, const char *symbol,
                  enzo::graph::KernelHandle &out_kern) override {
    if (!mod || symbol == nullptr) {
      return false;
    }
    const std::string sym(symbol);
    const bool is_cond_mod = (mod.impl == cond_tag);
    if (!is_cond_mod && fail_primary_symbol && sym == "missing_req") {
      return false;
    }
    if (!is_cond_mod && sym == "cond_only") {
      return false;
    }
    if (is_cond_mod && fail_cond_symbol && sym == "cond_only") {
      return false;
    }
    ++kernels_created;
    out_kern.impl = reinterpret_cast<void *>(static_cast<std::uintptr_t>(kernels_created));
    return true;
  }

  void destroy_kernel(enzo::graph::KernelHandle kern) noexcept override {
    if (kern) {
      ++kernels_destroyed;
    }
  }

  bool create_graph(enzo::graph::GraphHandle &out_graph) override {
    out_graph.impl = reinterpret_cast<void *>(std::uintptr_t(0x100));
    return true;
  }
  void destroy_graph(enzo::graph::GraphHandle) noexcept override {}

  bool add_kernel_node(enzo::graph::GraphHandle, enzo::graph::KernelHandle, enzo::graph::Dim3,
                       enzo::graph::Dim3, std::uint32_t, const enzo::graph::KernelArg *,
                       std::size_t, const enzo::graph::NodeHandle *, std::size_t num_deps,
                       enzo::graph::NodeHandle &out_node) override {
    if (fail_add_kernel) {
      return false;
    }
    ++node_calls;
    last_node_deps = num_deps;
    out_node.impl = reinterpret_cast<void *>(static_cast<std::uintptr_t>(node_calls));
    return true;
  }

  bool add_indirect_kernel_node(enzo::graph::GraphHandle, enzo::graph::KernelHandle,
                                const enzo::graph::IndirectGroupCount *, enzo::graph::Dim3,
                                std::uint32_t, const enzo::graph::KernelArg *, std::size_t,
                                const enzo::graph::NodeHandle *, std::size_t,
                                enzo::graph::NodeHandle &) override {
    return false;
  }

  bool add_memset_node(enzo::graph::GraphHandle, void *, std::uint8_t, std::size_t,
                       const enzo::graph::NodeHandle *, std::size_t num_deps,
                       enzo::graph::NodeHandle &out_node) override {
    ++node_calls;
    last_node_deps = num_deps;
    out_node.impl = reinterpret_cast<void *>(static_cast<std::uintptr_t>(node_calls));
    return true;
  }

  bool add_memcpy_d2d_node(enzo::graph::GraphHandle, void *, const void *, std::size_t,
                           const enzo::graph::NodeHandle *, std::size_t num_deps,
                           enzo::graph::NodeHandle &out_node) override {
    ++node_calls;
    last_node_deps = num_deps;
    out_node.impl = reinterpret_cast<void *>(static_cast<std::uintptr_t>(node_calls));
    return true;
  }

  bool create_conditional_handle(enzo::graph::GraphHandle, std::uint32_t,
                                 enzo::graph::CondHandle &out_cond) override {
    out_cond.value = 42u;
    return true;
  }

  bool add_while_node(enzo::graph::GraphHandle, enzo::graph::CondHandle,
                      const enzo::graph::NodeHandle *, std::size_t num_deps,
                      enzo::graph::NodeHandle &out_node,
                      enzo::graph::GraphHandle &out_body_graph) override {
    ++node_calls;
    last_node_deps = num_deps;
    out_node.impl = reinterpret_cast<void *>(static_cast<std::uintptr_t>(node_calls));
    out_body_graph.impl = reinterpret_cast<void *>(std::uintptr_t(0x200));
    return true;
  }

  bool add_if_node(enzo::graph::GraphHandle, enzo::graph::CondHandle,
                   const enzo::graph::NodeHandle *, std::size_t num_deps,
                   enzo::graph::NodeHandle &out_node,
                   enzo::graph::GraphHandle &out_body_graph) override {
    ++node_calls;
    last_node_deps = num_deps;
    out_node.impl = reinterpret_cast<void *>(static_cast<std::uintptr_t>(node_calls));
    out_body_graph.impl = reinterpret_cast<void *>(std::uintptr_t(0x300));
    return true;
  }

  bool instantiate(enzo::graph::GraphHandle, enzo::graph::GraphExecHandle &out_exec) override {
    out_exec.impl = reinterpret_cast<void *>(std::uintptr_t(0x400));
    return true;
  }
  void destroy_exec(enzo::graph::GraphExecHandle) noexcept override {}

  bool memcpy_h2d_async(void *d_dst, const void *h_src, std::size_t bytes) override {
    ++h2d_calls;
    last_h2d_bytes = bytes;
    if (d_dst != nullptr && h_src != nullptr && bytes > 0u) {
      std::memcpy(d_dst, h_src, bytes);
    }
    return true;
  }

  bool memcpy_d2h_async(void *h_dst, const void *d_src, std::size_t bytes) override {
    ++d2h_calls;
    last_d2h_bytes = bytes;
    if (h_dst != nullptr && d_src != nullptr && bytes > 0u) {
      std::memcpy(h_dst, d_src, bytes);
    }
    return true;
  }

  bool launch_kernel(enzo::graph::KernelHandle, enzo::graph::Dim3, enzo::graph::Dim3, std::uint32_t,
                     const enzo::graph::KernelArg *, std::size_t num_args) override {
    ++launch_calls;
    last_launch_nargs = num_args;
    return true;
  }

  bool launch_kernel_pair_concurrent(enzo::graph::KernelHandle, enzo::graph::Dim3,
                                     enzo::graph::Dim3, std::uint32_t,
                                     const enzo::graph::KernelArg *, std::size_t num_args_a,
                                     enzo::graph::KernelHandle, enzo::graph::Dim3,
                                     enzo::graph::Dim3, std::uint32_t,
                                     const enzo::graph::KernelArg *,
                                     std::size_t num_args_b) override {
    ++pair_launch_calls;
    last_pair_nargs_a = num_args_a;
    last_pair_nargs_b = num_args_b;
    return true;
  }

  bool launch(enzo::graph::GraphExecHandle) override { return true; }
  bool sync() override {
    ++sync_calls;
    return true;
  }

  void *cond_tag = nullptr;
};

void test_graph_launch_helpers() {
  using namespace enzo::graph;

  CHECK(make_grid_1d(0, 256).x == 0u);
  CHECK(make_grid_1d(1, 256).x == 1u);
  CHECK(make_grid_1d(256, 256).x == 1u);
  CHECK(make_grid_1d(257, 256).x == 2u);

  MockGraphBackend mock;
  const unsigned char primary_blob[4] = {1, 2, 3, 4};
  const unsigned char cond_blob[4] = {5, 6, 7, 8};
  mock.cond_tag = const_cast<unsigned char *>(cond_blob);

  KernelHandle k_a{}, k_b{}, k_cond{};
  const KernelBinding binds[] = {
      {"kern_a", &k_a, false, false},
      {"kern_b", &k_b, false, false},
      {"cond_only", &k_cond, false, true},
  };
  BlobModuleLoader loader;
  CHECK(
      loader.load(&mock, primary_blob, sizeof(primary_blob), binds, cond_blob, sizeof(cond_blob)));
  CHECK(loader.is_loaded());
  CHECK(static_cast<bool>(k_a) && static_cast<bool>(k_b) && static_cast<bool>(k_cond));
  CHECK(mock.modules_loaded == 2);

  // Typed variadic launch (0 args and 3 args).
  const int a0 = 7;
  const double a1 = 2.5;
  CHECK(launch_typed(&mock, k_a, Dim3{2, 1, 1}, Dim3{128, 1, 1}, 0u));
  CHECK(mock.launch_calls == 1 && mock.last_launch_nargs == 0u);
  CHECK(launch_typed(&mock, k_b, Dim3{4, 1, 1}, Dim3{256, 1, 1}, 0u, a0, a1, &a0));
  CHECK(mock.launch_calls == 2 && mock.last_launch_nargs == 3u);

  // Concurrent kernel pair launch (0+0 args and 2+1 args).
  CHECK(launch_pair_concurrent_typed(&mock, k_a, Dim3{1, 1, 1}, Dim3{32, 1, 1}, 0u,
                                     std::forward_as_tuple(), k_b, Dim3{2, 1, 1}, Dim3{64, 1, 1},
                                     0u, std::forward_as_tuple()));
  CHECK(mock.pair_launch_calls == 1 && mock.last_pair_nargs_a == 0u &&
        mock.last_pair_nargs_b == 0u);
  CHECK(launch_pair_concurrent_typed(&mock, k_a, Dim3{1, 1, 1}, Dim3{32, 1, 1}, 0u,
                                     std::forward_as_tuple(a0, a1), k_b, Dim3{2, 1, 1},
                                     Dim3{64, 1, 1}, 0u, std::forward_as_tuple(&a0)));
  CHECK(mock.pair_launch_calls == 2 && mock.last_pair_nargs_a == 2u &&
        mock.last_pair_nargs_b == 1u);

  // Verify new DirectKernelId entries exist within the contiguous DirectBlobRegistry enum.
  {
    using enzo::sbc::runtime::detail::DirectKernelId;
    const DirectKernelId new_ids[] = {
        DirectKernelId::kSibPack,
        DirectKernelId::kSibUnpack,
        DirectKernelId::kUfgPackFlux,
        DirectKernelId::kUfgProjUnpack,
        DirectKernelId::kPdfPackSubboxes,
        DirectKernelId::kPdfAddSubboxesCopy,
        DirectKernelId::kPdfAddSubboxesAtomic,
        DirectKernelId::kRtFindMaxRadLevel,
        DirectKernelId::kDseRadialShell,
        DirectKernelId::kPartSparseScatter,
        DirectKernelId::kPartApplyMirrorPatches,
        DirectKernelId::kRhPackXrank,
        DirectKernelId::kRhUnpackXrank,
        DirectKernelId::kRebinCountWirePeers,
        DirectKernelId::kRebinBucketWireTileCount,
        DirectKernelId::kRebinBucketWirePeerScan,
        DirectKernelId::kRebinBucketWireTileScatter,
        DirectKernelId::kRebinExtractWireDstIdx,
    };
    const auto kcount = static_cast<std::size_t>(DirectKernelId::kCount);
    for (DirectKernelId id : new_ids) {
      CHECK(static_cast<std::size_t>(id) < kcount);
    }
    using enzo::sbc::runtime::detail::DirectStatId;
    CHECK(static_cast<std::size_t>(DirectStatId::kPartMirrorDirect) <
          static_cast<std::size_t>(DirectStatId::kCount));
  }

  // GraphRecorder linear chaining & WHILE subgraph + sticky error tracking.
  GraphHandle g{};
  CHECK(mock.create_graph(g));
  GraphRecorder rec(&mock, g);
  CHECK(rec.ok());
  const NodeHandle n1 = rec.add_kernel(k_a, Dim3{1, 1, 1}, Dim3{32, 1, 1}, 0u, a0);
  CHECK(static_cast<bool>(n1) && mock.last_node_deps == 0u);
  const NodeHandle n2 = rec.add_memset(nullptr, 0u, 16u);
  CHECK(static_cast<bool>(n2) && mock.last_node_deps == 1u);
  CondHandle ch{};
  CHECK(mock.create_conditional_handle(g, 0u, ch));
  GraphRecorder body = rec.add_while_node(ch);
  CHECK(rec.ok() && body.ok() && mock.last_node_deps == 1u);
  body.add_kernel(k_cond, Dim3{1, 1, 1}, Dim3{1, 1, 1}, 0u, ch.value);
  CHECK(body.ok() && mock.last_node_deps == 0u);

  // Sticky failure propagation.
  mock.fail_add_kernel = true;
  (void)rec.add_kernel(k_b, Dim3{1, 1, 1}, Dim3{32, 1, 1}, 0u);
  CHECK(!rec.ok());

  // Clean unload releases all kernels & modules.
  loader.unload(&mock, binds);
  CHECK(!loader.is_loaded());
  CHECK(!k_a && !k_b && !k_cond);
  CHECK(mock.kernels_destroyed == mock.kernels_created);
  CHECK(mock.modules_unloaded == mock.modules_loaded);

  // Regression check (C1): distinct-buffer H2D/D2H staging must ALWAYS invoke driver copies
  // (never elided even under USM), while aliased buffers and zero-byte copies short-circuit.
  std::uint32_t h_src_buf[4] = {0x11223344u, 0x55667788u, 0x99AABBCCu, 0xDDEEFF00u};
  std::uint32_t d_buf[4] = {0u, 0u, 0u, 0u};
  std::uint32_t h_dst_buf[4] = {0u, 0u, 0u, 0u};
  CHECK(stage_h2d_if_needed(&mock, d_buf, h_src_buf, 0u) && mock.h2d_calls == 0);
  CHECK(stage_h2d_if_needed(&mock, h_src_buf, h_src_buf, sizeof(h_src_buf)) && mock.h2d_calls == 0);
  CHECK(stage_h2d_if_needed(&mock, d_buf, h_src_buf, sizeof(h_src_buf)));
  CHECK(mock.h2d_calls == 1 && mock.last_h2d_bytes == sizeof(h_src_buf));
  CHECK(std::memcmp(d_buf, h_src_buf, sizeof(h_src_buf)) == 0);
  CHECK(!stage_h2d_if_needed(nullptr, d_buf, h_src_buf, sizeof(h_src_buf)));

  CHECK(stage_d2h_if_needed(&mock, h_dst_buf, d_buf, 0u) && mock.d2h_calls == 0);
  CHECK(stage_d2h_if_needed(&mock, d_buf, d_buf, sizeof(d_buf)) && mock.d2h_calls == 0);
  CHECK(stage_d2h_if_needed(&mock, h_dst_buf, d_buf, sizeof(d_buf)));
  CHECK(mock.d2h_calls == 1 && mock.last_d2h_bytes == sizeof(d_buf));
  CHECK(std::memcmp(h_dst_buf, h_src_buf, sizeof(h_src_buf)) == 0);
  CHECK(!stage_d2h_if_needed(nullptr, h_dst_buf, d_buf, sizeof(d_buf)));

  // Regression check (I4): finish_direct_launch(be, force_sync) honors force_sync=true and
  // defaults force_sync=false cleanly.
  const int prev_syncs = mock.sync_calls;
  CHECK(!finish_direct_launch(nullptr));
  CHECK(finish_direct_launch(&mock, /*force_sync=*/true));
  CHECK(mock.sync_calls == prev_syncs + 1);
  CHECK(finish_direct_launch(&mock));
  CHECK(mock.sync_calls == prev_syncs + (async_pipeline_enabled() ? 1 : 2));

  // Rollback on missing required symbol.
  mock.fail_primary_symbol = true;
  KernelHandle k_ok{}, k_miss{};
  const KernelBinding bad_binds[] = {
      {"kern_a", &k_ok, false, false},
      {"missing_req", &k_miss, false, false},
  };
  CHECK(!loader.load(&mock, primary_blob, sizeof(primary_blob), bad_binds));
  CHECK(!loader.is_loaded() && !k_ok && !k_miss);
  // Deterministic multi-tile peer bucketing (I7): preserves exact ascending source order.
  {
    constexpr int kN = 137;
    constexpr int kP = 5;
    constexpr int kTileLen = 32;
    constexpr int kNumTiles = (kN + kTileLen - 1) / kTileLen;
    std::vector<int> rprocs(kN);
    std::vector<int> src_vals(kN);
    std::vector<int> peer_cnts(kP, 0);
    for (int i = 0; i < kN; ++i) {
      rprocs[static_cast<std::size_t>(i)] = (i * 7 + 3) % kP;
      src_vals[static_cast<std::size_t>(i)] = 1000 + i;
      ++peer_cnts[static_cast<std::size_t>(rprocs[static_cast<std::size_t>(i)])];
    }
    std::vector<int> peer_base(kP + 1, 0);
    for (int p = 0; p < kP; ++p) {
      peer_base[static_cast<std::size_t>(p + 1)] =
          peer_base[static_cast<std::size_t>(p)] + peer_cnts[static_cast<std::size_t>(p)];
    }
    std::vector<int> tile_offs(static_cast<std::size_t>(kNumTiles * kP), 0);
    for (int t = 0; t < kNumTiles; ++t) {
      enzo::rebin_dev::rebin_bucket_wire_tile_count_item(t, kNumTiles, kTileLen, kN, kP,
                                                         rprocs.data(), tile_offs.data());
    }
    for (int p = 0; p < kP; ++p) {
      enzo::rebin_dev::rebin_bucket_wire_peer_scan_item(p, kNumTiles, kP, peer_base.data(),
                                                        tile_offs.data());
    }
    std::vector<int> dst_vals(kN, -1);
    for (int t = 0; t < kNumTiles; ++t) {
      enzo::rebin_dev::rebin_bucket_wire_tile_scatter_item(
          t, kNumTiles, kTileLen, kN, kP, rprocs.data(),
          reinterpret_cast<const char *>(src_vals.data()),
          reinterpret_cast<char *>(dst_vals.data()), static_cast<int>(sizeof(int)),
          tile_offs.data());
    }
    for (int p = 0; p < kP; ++p) {
      int pos = peer_base[static_cast<std::size_t>(p)];
      for (int i = 0; i < kN; ++i) {
        if (rprocs[static_cast<std::size_t>(i)] == p) {
          CHECK(dst_vals[static_cast<std::size_t>(pos)] == 1000 + i);
          ++pos;
        }
      }
      CHECK(pos == peer_base[static_cast<std::size_t>(p + 1)]);
    }
  }

  // Shared cooperative MG sizing policy (I6): auto stepdown 16 -> 8 on multi-wave giant patches.
  {
    std::vector<enzo::grav::MGDevicePatchDesc> descs(12);
    std::vector<int> lp(12);
    for (int i = 0; i < 12; ++i) {
      descs[static_cast<std::size_t>(i)].size[0] = 300000;
      lp[static_cast<std::size_t>(i)] = i;
    }
    MgCoopSizingInput cin{};
    cin.num_sms = 132;
    cin.raw_k = -1;
    cin.k_overridden = false;
    cin.min_cells = 49152;
    cin.max_waves = 4;
    cin.extra_min_cells = 262144;
    cin.allow_multi_wave_stepdown = true;
    cin.num_light = 12;
    cin.num_light_shell = 12;
    cin.light_patches = lp.data();
    cin.light_shell_patches = lp.data();
    cin.descs = descs.data();
    const MgCoopSizingResult res = compute_mg_coop_config(cin);
    CHECK(res.coop_k == 8);
    CHECK(res.coop_wave_cap == 16);
    CHECK(res.num_coop == 12 && res.num_coop_shell == 12);
    // Explicit override preserves coop_k == 16 without stepping down.
    cin.raw_k = 16;
    cin.k_overridden = true;
    const MgCoopSizingResult res_ov = compute_mg_coop_config(cin);
    CHECK(res_ov.coop_k == 16);
    CHECK(res_ov.coop_wave_cap == 8);
    CHECK(res_ov.num_coop == 12);
  }
}

struct DummyCacheEntry {
  int level = -1;
  std::size_t bytes = 0;
  std::uint64_t last_use = 0;
  int *destroyed_count = nullptr;
};

struct DummySlotEntry {
  bool valid = false;
  bool in_use = false;
  int level = -1;
  std::uint64_t epoch_gen = 0;
  std::uint64_t last_use = 0;
  int tag = 0;
  void release() noexcept {
    valid = false;
    level = -1;
    epoch_gen = 0;
    last_use = 0;
    tag = 0;
  }
};

void test_graph_cache_utils() {
  using namespace enzo::graph;

  // FNV-1a determinism & avalanche.
  const std::uint64_t h1 = fnv1a_pod(fnv1a_pod(kFnv1aOffsetBasis, 123), 456);
  const std::uint64_t h2 = fnv1a_pod(fnv1a_pod(kFnv1aOffsetBasis, 123), 456);
  const std::uint64_t h3 = fnv1a_pod(fnv1a_pod(kFnv1aOffsetBasis, 123), 457);
  CHECK(h1 == h2 && h1 != h3);

  // Env parsers fall back cleanly for unset variables.
  CHECK(parse_env_int("ENZO_TEST_UNSET_INT_XYZ", 77) == 77);
  CHECK(parse_env_i64("ENZO_TEST_UNSET_I64_XYZ", 99LL) == 99LL);
  CHECK(std::abs(parse_env_double("ENZO_TEST_UNSET_DBL_XYZ", 3.25) - 3.25) < 1e-12);
  CHECK(parse_env_bool("ENZO_TEST_UNSET_BOOL_XYZ", true) == true);
  CHECK(parse_env_bool("ENZO_TEST_UNSET_BOOL_XYZ", false) == false);

  // Regression check (I3): ENZO_GRAPH_CACHE_MAX_MB distinguishes unset/<0 (dynamic) from 0 (0B).
  unsetenv("ENZO_TEST_GRAPH_CACHE_MAX_MB");
  CHECK(
      !GraphTuningConfig::parse_graph_cache_max_bytes("ENZO_TEST_GRAPH_CACHE_MAX_MB").has_value());
  setenv("ENZO_TEST_GRAPH_CACHE_MAX_MB", "-1", 1);
  CHECK(
      !GraphTuningConfig::parse_graph_cache_max_bytes("ENZO_TEST_GRAPH_CACHE_MAX_MB").has_value());
  setenv("ENZO_TEST_GRAPH_CACHE_MAX_MB", "0", 1);
  const auto zero_cap =
      GraphTuningConfig::parse_graph_cache_max_bytes("ENZO_TEST_GRAPH_CACHE_MAX_MB");
  CHECK(zero_cap.has_value() && *zero_cap == std::size_t(0));
  setenv("ENZO_TEST_GRAPH_CACHE_MAX_MB", "16", 1);
  const auto cap_16mb =
      GraphTuningConfig::parse_graph_cache_max_bytes("ENZO_TEST_GRAPH_CACHE_MAX_MB");
  CHECK(cap_16mb.has_value() && *cap_16mb == std::size_t(16) * 1024u * 1024u);
  unsetenv("ENZO_TEST_GRAPH_CACHE_MAX_MB");

  // Also verify GraphTuningConfig::graph_cache_max_bytes_override() with ENZO_GRAPH_CACHE_MAX_MB=0
  // feeds budget_bytes == 0u into evict_lru_for_vram_budget and evicts all cached entries.
  const char *prev_cache_max_env = std::getenv("ENZO_GRAPH_CACHE_MAX_MB");
  const std::string saved_cache_max_env = (prev_cache_max_env != nullptr) ? prev_cache_max_env : "";
  const bool had_cache_max_env = (prev_cache_max_env != nullptr);
  setenv("ENZO_GRAPH_CACHE_MAX_MB", "0", 1);
  const auto live_zero_cap = GraphTuningConfig::graph_cache_max_bytes_override();
  if (had_cache_max_env) {
    setenv("ENZO_GRAPH_CACHE_MAX_MB", saved_cache_max_env.c_str(), 1);
  } else {
    unsetenv("ENZO_GRAPH_CACHE_MAX_MB");
  }
  CHECK(live_zero_cap.has_value() && *live_zero_cap == std::size_t(0));

  // LRU eviction & level invalidation.
  int destroyed = 0;
  std::vector<DummyCacheEntry> entries = {
      {1, 100, 10, &destroyed},
      {2, 200, 5, &destroyed},
      {4, 150, 20, &destroyed},
  };
  evict_lru_for_vram_budget(
      entries, 120, 380, [](const DummyCacheEntry &e) { return e.bytes; },
      [](const DummyCacheEntry &e) { return e.last_use; },
      [](DummyCacheEntry &e) { ++(*e.destroyed_count); });
  // Total was 450; evicts LRU (level=2, 200B) -> 250 + 120 <= 380.
  CHECK(destroyed == 1 && entries.size() == 2);
  const std::size_t lvl_evicted = invalidate_entries_from_level(
      entries, 3, [](const DummyCacheEntry &e) { return e.level; },
      [](DummyCacheEntry &e) { ++(*e.destroyed_count); });
  CHECK(lvl_evicted == 1 && destroyed == 2 && entries.size() == 1 && entries[0].level == 1);

  // Zero-byte budget (ENZO_GRAPH_CACHE_MAX_MB=0) must evict all remaining entries.
  evict_lru_for_vram_budget(
      entries, 64, live_zero_cap.value_or(std::size_t(1)),
      [](const DummyCacheEntry &e) { return e.bytes; },
      [](const DummyCacheEntry &e) { return e.last_use; },
      [](DummyCacheEntry &e) { ++(*e.destroyed_count); });
  CHECK(destroyed == 3 && entries.empty());

  // AsyncStagingRing<4> slot acquisition, 128B alignment, growth, and release.
  {
    AsyncStagingRing<4> ring;
    auto *s0 = ring.acquire(100);
    CHECK(s0 != nullptr && s0->h_buf != nullptr && s0->cap >= 4096 && (s0->cap % 128) == 0);
    AsyncStagingRing<4>::mark_busy(s0);
    auto *s1 = ring.acquire(8192);
    CHECK(s1 != nullptr && s1 != s0 && s1->cap >= 8192);
    ring.release_all();
  }

  // Regression check (I2): AsyncStagingRing geometric 2x capacity growth (4096 -> 4224 => 8192).
  {
    AsyncStagingRing<1> grow_ring;
    auto *g0 = grow_ring.acquire(100);
    CHECK(g0 != nullptr && g0->cap == std::size_t(4096));
    auto *g1 = grow_ring.acquire(4224);
    CHECK(g1 == g0 && g1->cap == std::size_t(8192));
    auto *g2 = grow_ring.acquire(8320);
    CHECK(g2 == g0 && g2->cap == std::size_t(16384));
    grow_ring.release_all();
  }

  // LevelEpochSlotCache hit, epoch invalidation, and clear_from_level.
  {
    LevelEpochSlotCache<DummySlotEntry, 8> cache;
    auto &e2 = cache.acquire_victim(2);
    e2.valid = true;
    e2.tag = 202;
    auto &e4 = cache.acquire_victim(4);
    e4.valid = true;
    e4.tag = 404;

    auto *hit2 = cache.find_hit(2, [](const DummySlotEntry &e) { return e.tag == 202; });
    CHECK(hit2 != nullptr && hit2->tag == 202);
    auto *miss2 = cache.find_hit(2, [](const DummySlotEntry &e) { return e.tag == 999; });
    CHECK(miss2 == nullptr);

    // Invalidating level >= 3 must preserve level 2 while dropping level 4.
    cache.clear_from_level(3);
    CHECK(cache.find_hit(2, [](const DummySlotEntry &e) { return e.tag == 202; }) != nullptr);
    CHECK(cache.find_hit(4, [](const DummySlotEntry &e) { return e.tag == 404; }) == nullptr);

    // Pinned (`in_use`) entries must survive clear_all(), clear_from_level(), and acquire_victim().
    {
      auto &e5 = cache.acquire_victim(5);
      e5.valid = true;
      e5.tag = 505;
      {
        enzo::device_pool::ScopedCacheSlotPin pin_e5(e5.in_use);
        cache.clear_from_level(0);
        CHECK(cache.find_hit(5, [](const DummySlotEntry &e) { return e.tag == 505; }) != nullptr);
        cache.clear_all();
        CHECK(cache.find_hit(5, [](const DummySlotEntry &e) { return e.tag == 505; }) != nullptr);
        // Acquiring a victim must not evict the pinned slot.
        auto &e6 = cache.acquire_victim(6);
        e6.valid = true;
        e6.tag = 606;
        CHECK(&e6 != &e5);
        CHECK(cache.find_hit(5, [](const DummySlotEntry &e) { return e.tag == 505; }) != nullptr);
      }
      // Once unpinned, clear_all() must release the slot cleanly.
      cache.clear_all();
      CHECK(cache.find_hit(5, [](const DummySlotEntry &e) { return e.tag == 505; }) == nullptr);
    }

    // Monotonic VRAM eviction generation advances on full and per-level evictions.
    const std::uint64_t g0 = enzo::device_pool::vram_eviction_generation();
    enzo::device_pool::evict_registered_vram_caches();
    const std::uint64_t g1 = enzo::device_pool::vram_eviction_generation();
    enzo::device_pool::evict_registered_vram_caches_from_level(2);
    const std::uint64_t g2 = enzo::device_pool::vram_eviction_generation();
    CHECK(g1 > g0 && g2 > g1);

    cache.clear_all();
  }

  // Regression check (I1): quad-Montgomery Lyman-Werner reciprocal avoids intermediate
  // FP32 overflow (small c, large kdr2 -> old `kdr2 / (c0*c1) = 1e40` overflowed to +Inf)
  // and FTZ underflow (large c, tiny kdr2 -> old `kdr2 / (c0*c1) = 1e-40` flushed to 0).
  {
    // p0123 = (9e-8)*(1.6e-7)*(2.5e-7)*(3.6e-7) ~= 1.3e-27 in [1e-30, 1e30]: enters
    // the quad-Montgomery fast branch directly!
    enzo::rt::lw_dev::LWGpuRelProxy pr_hi{0.0f, 0.0f, 0.0f, 1.0e26f};
    float a0 = 0.0f, a1 = 0.0f, a2 = 0.0f, a3 = 0.0f;
    enzo::rt::lw_dev::lw_accum_x4_quad_montgomery_step(pr_hi, 3.0e-4f, 0.0f, 0.0f, 1.0e-4f,
                                                       1.0e-12f, a0, a1, a2, a3);
    CHECK(std::isfinite(a0) && std::isfinite(a1) && std::isfinite(a2) && std::isfinite(a3));
    CHECK(std::abs(a0 - (1.0e26f / 9.0e-8f)) / (1.0e26f / 9.0e-8f) < 1e-4f);
    CHECK(std::abs(a3 - (1.0e26f / 3.6e-7f)) / (1.0e26f / 3.6e-7f) < 1e-4f);

    // p0123 = (9e6)*(1.6e7)*(2.5e7)*(3.6e7) ~= 1.3e29 in [1e-30, 1e30]: enters
    // the quad-Montgomery fast branch directly!
    enzo::rt::lw_dev::LWGpuRelProxy pr_lo{0.0f, 0.0f, 0.0f, 1.0e-26f};
    float b0 = 0.0f, b1 = 0.0f, b2 = 0.0f, b3 = 0.0f;
    enzo::rt::lw_dev::lw_accum_x4_quad_montgomery_step(pr_lo, 3.0e3f, 0.0f, 0.0f, 1.0e3f, 1.0e-12f,
                                                       b0, b1, b2, b3);
    CHECK(std::isfinite(b0) && b0 > 0.0f && std::isfinite(b3) && b3 > 0.0f);
    CHECK(std::abs(b0 - (1.0e-26f / 9.0e6f)) / (1.0e-26f / 9.0e6f) < 1e-4f);
    CHECK(std::abs(b3 - (1.0e-26f / 3.6e7f)) / (1.0e-26f / 3.6e7f) < 1e-4f);
  }
}

void test_host_free_physics_math() {
  using namespace enzo::graph::hf_math;

  const double coord_tol = (sizeof(Coord) >= 8) ? 1e-14 : 1e-6;
  const double real_tol = (sizeof(Real) >= 8) ? 1e-12 : 1e-6;

  // Normal step (well below 1.05x snap).
  Coord next_sf = Coord(0.0);
  const Coord dt1 = compute_snapped_timestep(Coord(0.2), Coord(0.0), Coord(1.0), next_sf);
  CHECK(std::abs(static_cast<double>(dt1) - 0.2) < coord_tol);
  CHECK(std::abs(static_cast<double>(next_sf) - 0.2) < coord_tol);

  // 1.05x snap triggers when dt_so_far + 1.05 * dt_cand >= dt_parent.
  const Coord dt2 = compute_snapped_timestep(Coord(0.2), Coord(0.795), Coord(1.0), next_sf);
  CHECK(std::abs(static_cast<double>(dt2) - 0.205) < coord_tol);
  CHECK(std::abs(static_cast<double>(next_sf) - 1.0) < coord_tol);

  // Pade comoving factors.
  const auto pade = compute_comoving_pade_factors(Coord(0.5), Coord(0.25), Real(0.2));
  // c = 0.2 * 0.25 / 0.5 = 0.1
  CHECK(std::abs(static_cast<double>(pade.c_coef) - 0.1) < 1e-6);
  CHECK(std::abs(static_cast<double>(pade.efac) - (0.9 / 1.1)) < 1e-6);
  CHECK(std::abs(static_cast<double>(pade.vfac) - (0.95 / 1.05)) < 1e-6);
  CHECK(std::abs(static_cast<double>(pade.crfac) - (1.9 / 2.1)) < 1e-6);

  // KDK particle coefficients (comoving and non-comoving).
  const auto kdk_nc = compute_kdk_particle_coefs(Coord(1.0), Coord(0.0), Real(0.4), false);
  CHECK(std::abs(static_cast<double>(kdk_nc.half_dt) - 0.2) < 1e-6);
  CHECK(std::abs(static_cast<double>(kdk_nc.pos_coef) - 0.4) < 1e-6);
  CHECK(std::abs(static_cast<double>(kdk_nc.c1) - 1.0) < real_tol);
  CHECK(std::abs(static_cast<double>(kdk_nc.c2) - 1.0) < real_tol);

  const auto kdk_c = compute_kdk_particle_coefs(Coord(0.5), Coord(0.25), Real(0.4), true);
  // half_dt = 0.2, pcoef = 0.5 * 0.25 / 0.5 * 0.2 = 0.05
  CHECK(std::abs(static_cast<double>(kdk_c.pos_coef) - 0.8) < 1e-6);
  CHECK(std::abs(static_cast<double>(kdk_c.c1) - 0.95) < real_tol);
  CHECK(std::abs(static_cast<double>(kdk_c.c2) - (1.0 / 1.05)) < real_tol);
}

int g_mock_sync_calls = 0;
int g_mock_dirty_calls = 0;
int g_mock_stream_token = 1234;

void mock_sync_if_dirty() noexcept {
  ++g_mock_sync_calls;
}

void *mock_native_cuda_stream() noexcept {
  return &g_mock_stream_token;
}

void mock_mark_stream_dirty() noexcept {
  ++g_mock_dirty_calls;
}

void test_device_stream_ops_hook() {
  const auto saved = enzo::device_pool::device_stream_ops();
  enzo::device_pool::DeviceStreamOps mock_ops{};
  mock_ops.sync_if_dirty = &mock_sync_if_dirty;
  mock_ops.native_cuda_stream = &mock_native_cuda_stream;
  mock_ops.mark_stream_dirty = &mock_mark_stream_dirty;
  g_mock_sync_calls = 0;
  g_mock_dirty_calls = 0;
  enzo::device_pool::register_device_stream_ops(mock_ops);
  enzo::device_pool::sync_async_stream_if_dirty();
  CHECK(g_mock_sync_calls == 1);
  CHECK(enzo::device_pool::device_stream_ops().native_cuda_stream() == &g_mock_stream_token);
  enzo::device_pool::device_stream_ops().mark_stream_dirty();
  CHECK(g_mock_dirty_calls == 1);
  enzo::device_pool::register_device_stream_ops(saved);
}

void test_device_intrinsics_host_and_gpu() {
  // 1. Host bit & periodic geometry checks.
  CHECK(enzo::device::popcount_u32(0u) == 0);
  CHECK(enzo::device::popcount_u32(0xA5A5A5A5u) == 16);
  CHECK(enzo::device::ctz_u32(0x80u) == 7);
  CHECK(enzo::device::ctz_u64(1ULL << 41) == 41);

  CHECK(std::abs(enzo::geo::signed_min_image(0.8, 1.0, true) - (-0.2)) < 1e-14);
  CHECK(std::abs(enzo::geo::signed_min_image(-0.7, 1.0, true) - 0.3) < 1e-14);
  CHECK(std::abs(enzo::geo::signed_min_image(0.8, 1.0, false) - 0.8) < 1e-14);

  // 2. Host fast math, relaxed atomic load, read-only load, warp allocators, & batch reciprocals.
  int relaxed_val = 73;
  CHECK(enzo::device::atomic_load_relaxed_i32(&relaxed_val) == 73);
  CHECK(enzo::device::load_readonly(&relaxed_val) == 73);
  std::int32_t h_contig_cnt = 10;
  CHECK(enzo::device::warp_alloc_contiguous_if_i32(&h_contig_cnt, false, 2) == -1);
  CHECK(h_contig_cnt == 10);
  CHECK(enzo::device::warp_alloc_contiguous_if_i32(&h_contig_cnt, true, 3) == 10);
  CHECK(h_contig_cnt == 13);
  std::int32_t h_bkt_cnt[2] = {5, 9};
  CHECK(enzo::device::warp_alloc_bucket_slot_if_i32(h_bkt_cnt, 1, false) == -1);
  CHECK(enzo::device::warp_alloc_bucket_slot_if_i32(h_bkt_cnt, 1, true) == 9);
  CHECK(h_bkt_cnt[0] == 5 && h_bkt_cnt[1] == 10);
  CHECK(std::abs(enzo::device::rcp_approx_f32(4.0f) - 0.25f) < 1e-6f);
  CHECK(std::abs(enzo::device::fast_rcp_f64(3.0) - (1.0 / 3.0)) < 1e-14);
  CHECK(std::abs(enzo::device::fast_div_f64(7.0, 3.0) - (7.0 / 3.0)) < 1e-14);
  CHECK(std::abs(enzo::device::fast_sqrt_f64(2.0) - std::sqrt(2.0)) < 1e-14);
  CHECK(std::abs(enzo::device::fast_ln_f32(2.7182818f) - 1.0f) < 1e-4f);
  CHECK(std::abs(enzo::device::fast_exp_f32(1.0f) - 2.7182818f) < 1e-4f);
  CHECK(std::abs(enzo::device::fast_log10_f32(1000.0f) - 3.0f) < 1e-4f);
  CHECK(std::abs(enzo::device::fast_pow10_f32(3.0f) - 1000.0f) < 1e-2f);

  float ia = 0.0f, ib = 0.0f, ic = 0.0f, id = 0.0f;
  enzo::device::batch_rcp_pair_f32(2.0f, 5.0f, ia, ib);
  CHECK(std::abs(ia - 0.5f) < 1e-6f && std::abs(ib - 0.2f) < 1e-6f);
  enzo::device::batch_rcp_quad_f32(2.0f, 4.0f, 5.0f, 8.0f, ia, ib, ic, id);
  CHECK(std::abs(ia - 0.5f) < 1e-6f && std::abs(ib - 0.25f) < 1e-6f &&
        std::abs(ic - 0.2f) < 1e-6f && std::abs(id - 0.125f) < 1e-6f);

  // 3. GPU target regression test: atomic_add_real (FP32/FP64), atomic_min_positive_real,
  //    SM 6.1-safe warp_increment_bucket_if, and FP64 team_reduce_pair_sum with 64-element
  //    shared scratch on a 1024-thread team (regression for sh_red[64] OOB fix!).
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active()) {
    const int dev = enzo::target::target_device();
    float h_fsum = 0.0f;
    double h_dsum = 0.0;
    double h_dmin = 1.0e20;
    int h_buckets[4] = {0, 0, 0, 0};
    std::int32_t h_contig = 0;
    std::int32_t h_alloc_bkts[4] = {0, 0, 0, 0};
    int h_ldg_sum = 0;
    int h_slot_ok = 1;
    int h_bkt_slot_ok = 1;
    double h_red_a = 0.0;
    double h_red_b = 0.0;
    float h_red_fa = 0.0f;
    float h_red_fb = 0.0f;

#pragma omp target teams distribute parallel for device(dev) num_teams(4) thread_limit(256) \
    map(tofrom : h_fsum, h_dsum, h_dmin, h_buckets[0 : 4], h_contig, h_alloc_bkts[0 : 4],   \
            h_ldg_sum, h_slot_ok, h_bkt_slot_ok)
    for (int i = 0; i < 1024; ++i) {
      enzo::device::atomic_add_real(&h_fsum, 1.0f);
      enzo::device::atomic_add_real(&h_dsum, 0.5);
      enzo::device::atomic_min_positive_real(&h_dmin, static_cast<double>(i + 3));
      const int bucket = i & 3;
      const bool pred = ((i & 7) < 5);
      enzo::device::warp_increment_bucket_if(h_buckets, bucket, pred);
      const std::int32_t cslot = enzo::device::warp_alloc_contiguous_if_i32(&h_contig, pred, 1);
      if ((pred && cslot < 0) || (!pred && cslot != -1)) {
        h_slot_ok = 0;
      }
      const std::int32_t bslot =
          enzo::device::warp_alloc_bucket_slot_if_i32(h_alloc_bkts, bucket, pred);
      if ((pred && bslot < 0) || (!pred && bslot != -1)) {
        h_bkt_slot_ok = 0;
      }
      const int v = 1;
      enzo::device::atomic_fetch_add_i32(&h_ldg_sum, enzo::device::load_readonly(&v));
    }
    CHECK(std::abs(h_fsum - 1024.0f) < 1e-3f);
    CHECK(std::abs(h_dsum - 512.0) < 1e-12);
    CHECK(std::abs(h_dmin - 3.0) < 1e-12);
    // For i in [0, 1024), 128 blocks of 8: bucket 0 hits at mod8={0,4} -> 256,
    // bucket 1 hits at mod8={1} -> 128, bucket 2 hits at mod8={2} -> 128,
    // bucket 3 hits at mod8={3} -> 128.
    CHECK(h_buckets[0] == 256 && h_buckets[1] == 128 && h_buckets[2] == 128 && h_buckets[3] == 128);
    CHECK(h_slot_ok == 1 && h_bkt_slot_ok == 1 && h_contig == 640 && h_ldg_sum == 1024);
    CHECK(h_alloc_bkts[0] == 256 && h_alloc_bkts[1] == 128 && h_alloc_bkts[2] == 128 &&
          h_alloc_bkts[3] == 128);

    // 1024-thread team FP64 + FP32 pair reduction using strictly 64-element scratch arrays!
#pragma omp target teams num_teams(1) thread_limit(1024) device(dev) \
    map(from : h_red_a, h_red_b, h_red_fa, h_red_fb)
    {
      double sh_d[64];
      float sh_f[64];
#pragma omp parallel num_threads(1024)
      {
        const int tid = omp_get_thread_num();
        const int nth = omp_get_num_threads();
        double out_da = 0.0;
        double out_db = 0.0;
        enzo::device::team_reduce_pair_sum(sh_d, sh_d + 32, static_cast<double>(tid + 1), 2.0, tid,
                                           nth, out_da, out_db);
        float out_fa = 0.0f;
        float out_fb = 0.0f;
        enzo::device::team_reduce_pair_sum(sh_f, sh_f + 32, 1.0f, 3.0f, tid, nth, out_fa, out_fb);
        if (tid == 0) {
          h_red_a = out_da;
          h_red_b = out_db;
          h_red_fa = out_fa;
          h_red_fb = out_fb;
        }
      }
    }
    // sum_{k=1}^{1024} k = 1024 * 1025 / 2 = 524800.
    CHECK(std::abs(h_red_a - 524800.0) < 1e-9);
    CHECK(std::abs(h_red_b - 2048.0) < 1e-9);
    CHECK(std::abs(h_red_fa - 1024.0f) < 1e-3f);
    CHECK(std::abs(h_red_fb - 3072.0f) < 1e-3f);
  }
#endif
}

}  // namespace

int main() {
  test_graph_launch_helpers();
  test_graph_cache_utils();
  test_host_free_physics_math();
  test_device_stream_ops_hook();
  test_device_intrinsics_host_and_gpu();
  if (g_failures != 0) {
    std::fprintf(stderr, "test_gpu_graph_abstractions: %d failure(s)\n", g_failures);
    return 1;
  }
  std::printf("test_gpu_graph_abstractions: PASS\n");
  return 0;
}
