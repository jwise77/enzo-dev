/***********************************************************************
/
/  VENDOR-NEUTRAL GPU COMMAND GRAPH BACKEND REGISTRY
/
/  PURPOSE:
/    Lazily instantiates and caches the matching GpuGraphBackend for the
/    active OpenMP target offload backend (Intel Level Zero, NVIDIA CUDA,
/    or future AMD HIP) with clean CPU / disabled fallback, runtime
/    enablement controls, and deterministic cache invalidation on shutdown.
/
************************************************************************/

#include "graph/GpuGraphBackend.h"

#include <atomic>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <mutex>
#include <vector>

#include "EnzoDevicePool.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"

namespace enzo::graph {

std::unique_ptr<GpuGraphBackend> create_level_zero_graph_backend() noexcept;
std::unique_ptr<GpuGraphBackend> create_cuda_graph_backend() noexcept;
std::unique_ptr<GpuGraphBackend> create_hip_graph_backend() noexcept;

namespace {

struct BackendRegistry {
  std::mutex mtx;
  bool initialized = false;
  std::unique_ptr<GpuGraphBackend> backend;
  std::vector<void (*)() noexcept> invalidators;
  std::vector<void (*)(int) noexcept> level_invalidators;
  std::atomic<int> runtime_mode{-1};  // -1 = env default, 0 = off, 1 = on

  ~BackendRegistry() {
    for (auto fn : invalidators) {
      if (fn != nullptr) {
        fn();
      }
    }
    backend.reset();
    initialized = false;
  }
};

BackendRegistry &registry() noexcept {
  static BackendRegistry reg;
  return reg;
}

#if defined(ENZO_GPU_GRAPHS)
bool env_graphs_enabled() noexcept {
  const char *env = std::getenv("ENZO_USE_GPU_GRAPHS");
  return (env != nullptr && env[0] != '\0' && env[0] != '0');
}

bool env_async_pipeline_enabled() noexcept {
  static const bool enabled = []() noexcept -> bool {
    const char *env = std::getenv("ENZO_GPU_GRAPH_ASYNC");
    if (env != nullptr && env[0] != '\0') {
      return env[0] != '0';
    }
    return true;
  }();
  return enabled;
}
#endif

std::atomic<bool> g_stream_dirty{false};
std::atomic<std::uint64_t> g_sync_epoch{1u};

}  // namespace

void set_runtime_enabled(int mode) noexcept {
  const int clamped = (mode > 0) ? 1 : ((mode == 0) ? 0 : -1);
  registry().runtime_mode.store(clamped, std::memory_order_release);
}

bool graphs_enabled() noexcept {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (!enzo::target::gpu_active() ||
      enzo::target::device_mode() == enzo::target::DeviceMode::kHostTargetTest) {
    return false;
  }
  const int mode = registry().runtime_mode.load(std::memory_order_acquire);
  if (mode >= 0) {
    return mode != 0;
  }
  return env_graphs_enabled();
#endif
}

bool async_pipeline_enabled() noexcept {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  return graphs_enabled() && env_async_pipeline_enabled();
#endif
}

bool has_dirty_stream() noexcept {
  return g_stream_dirty.load(std::memory_order_acquire);
}

void mark_stream_dirty() noexcept {
  static const bool hooked = []() noexcept {
    enzo::exec::detail::pre_omp_offload_hook().store(&sync_active_backend_if_dirty,
                                                     std::memory_order_release);
    return true;
  }();
  (void)hooked;
  g_stream_dirty.store(true, std::memory_order_release);
}

std::uint64_t current_sync_epoch() noexcept {
  return g_sync_epoch.load(std::memory_order_acquire);
}

void note_stream_synced() noexcept {
  g_stream_dirty.store(false, std::memory_order_release);
  g_sync_epoch.fetch_add(1u, std::memory_order_acq_rel);
}

void sync_active_backend_if_dirty() noexcept {
#if defined(ENZO_GPU_GRAPHS)
  if (!g_stream_dirty.load(std::memory_order_acquire)) {
    return;
  }
  GpuGraphBackend *be = active_backend();
  if (be != nullptr && be->is_available()) {
    (void)be->sync();
  } else {
    note_stream_synced();
  }
#endif
}

namespace {

struct AsyncH2dHostRing {
  static constexpr std::size_t kQuarterBytes = std::size_t(512) * 1024u;
  static constexpr std::size_t kNumQuarters = 4u;
  static constexpr std::size_t kTotalBytes = kQuarterBytes * kNumQuarters;

  std::mutex mtx;
  unsigned char *base = nullptr;
  std::size_t quarter = 0;
  std::size_t offset = 0;
  std::uint64_t q_epoch[kNumQuarters] = {};
  bool alloc_failed = false;
};

AsyncH2dHostRing &h2d_host_ring() noexcept {
  static AsyncH2dHostRing ring;
  return ring;
}

}  // namespace

bool upload_h2d_ring_async([[maybe_unused]] GpuGraphBackend *be, [[maybe_unused]] void *d_dst,
                           [[maybe_unused]] const void *h_src,
                           [[maybe_unused]] std::size_t bytes) noexcept {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (bytes == 0 || d_dst == nullptr || h_src == nullptr || be == nullptr ||
      enzo::target::unified_memory_compiled() || bytes > AsyncH2dHostRing::kQuarterBytes) {
    return false;
  }
  auto &r = h2d_host_ring();
  std::lock_guard<std::mutex> lock(r.mtx);
  if (r.base == nullptr) {
    if (r.alloc_failed) {
      return false;
    }
    r.base = static_cast<unsigned char *>(
        enzo::device_pool::alloc_host_slab(AsyncH2dHostRing::kTotalBytes));
    if (r.base == nullptr) {
      r.alloc_failed = true;
      return false;
    }
    r.quarter = 0;
    r.offset = 0;
    for (std::size_t i = 0; i < AsyncH2dHostRing::kNumQuarters; ++i) {
      r.q_epoch[i] = 0u;
    }
  }
  const std::size_t aligned = (bytes + std::size_t(63)) & ~std::size_t(63);
  if (r.offset + aligned > AsyncH2dHostRing::kQuarterBytes) {
    r.quarter = (r.quarter + 1u) & (AsyncH2dHostRing::kNumQuarters - 1u);
    r.offset = 0;
    if (r.q_epoch[r.quarter] != 0u && has_dirty_stream() &&
        r.q_epoch[r.quarter] == current_sync_epoch()) {
      sync_active_backend_if_dirty();
    }
    r.q_epoch[r.quarter] = 0u;
  }
  unsigned char *slot = r.base + r.quarter * AsyncH2dHostRing::kQuarterBytes + r.offset;
  std::memcpy(slot, h_src, bytes);
  if (!be->memcpy_h2d_async(d_dst, slot, bytes)) {
    return false;
  }
  r.offset += aligned;
  r.q_epoch[r.quarter] = has_dirty_stream() ? current_sync_epoch() : 0u;
  return true;
#endif
}

void register_cache_invalidator(void (*fn)() noexcept) {
  if (fn == nullptr) {
    return;
  }
  auto &reg = registry();
  std::lock_guard<std::mutex> lock(reg.mtx);
  for (auto existing : reg.invalidators) {
    if (existing == fn) {
      return;
    }
  }
  reg.invalidators.push_back(fn);
}

void register_level_cache_invalidator(void (*fn)(int min_level) noexcept) {
  if (fn == nullptr) {
    return;
  }
  auto &reg = registry();
  std::lock_guard<std::mutex> lock(reg.mtx);
  for (auto existing : reg.level_invalidators) {
    if (existing == fn) {
      return;
    }
  }
  reg.level_invalidators.push_back(fn);
}

void invalidate_all_graph_caches() noexcept {
  std::vector<void (*)() noexcept> callbacks;
  {
    auto &reg = registry();
    std::lock_guard<std::mutex> lock(reg.mtx);
    callbacks = reg.invalidators;
  }
  for (auto fn : callbacks) {
    if (fn != nullptr) {
      fn();
    }
  }
}

void invalidate_graph_caches_from_level(int min_level) noexcept {
  std::vector<void (*)(int) noexcept> callbacks;
  {
    auto &reg = registry();
    std::lock_guard<std::mutex> lock(reg.mtx);
    callbacks = reg.level_invalidators;
  }
  for (auto fn : callbacks) {
    if (fn != nullptr) {
      fn(min_level);
    }
  }
}

GpuGraphBackend *active_backend() noexcept {
  if (!enzo::target::gpu_active() ||
      enzo::target::device_mode() == enzo::target::DeviceMode::kHostTargetTest) {
    return nullptr;
  }
  auto &reg = registry();
  std::lock_guard<std::mutex> lock(reg.mtx);
  if (!reg.initialized) {
    reg.initialized = true;
#if defined(ENZO_GPU_GRAPH_LEVEL_ZERO)
    reg.backend = create_level_zero_graph_backend();
#elif defined(ENZO_GPU_GRAPH_CUDA)
    reg.backend = create_cuda_graph_backend();
#elif defined(ENZO_GPU_GRAPH_HIP)
    reg.backend = create_hip_graph_backend();
#endif
  }
  return reg.backend.get();
}

void shutdown_backend() noexcept {
  invalidate_all_graph_caches();
  auto &reg = registry();
  std::lock_guard<std::mutex> lock(reg.mtx);
  reg.backend.reset();
  reg.initialized = false;
}

}  // namespace enzo::graph
