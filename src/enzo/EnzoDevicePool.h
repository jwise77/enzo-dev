/***********************************************************************
/
/  OPENMP HOST/DEVICE SLAB MEMORY POOL & TRACKED DATA TRANSFERS
/
/  PURPOSE:
/    Provides 128-byte aligned host slab pooling (with NUMA parallel
/    first-touch initialization), discrete OpenMP target device slab
/    pooling, and profiled per-FieldGroup H2D/D2H/D2D memory copies.
/
************************************************************************/

#ifndef ENZO_DEVICE_POOL_H_
#define ENZO_DEVICE_POOL_H_

#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <mutex>
#include <utility>
#include <vector>

#include "EnzoTarget.h"
#include "macros_and_parameters.h"

namespace enzo::device_pool {

inline constexpr std::size_t kNumTransferGroups = enzo::target::kNumFieldGroups + 1;

struct GroupTransferStats {
  std::uint64_t h2d_bytes = 0;
  std::uint64_t h2d_calls = 0;
  std::uint64_t d2h_bytes = 0;
  std::uint64_t d2h_calls = 0;
};

struct PoolStats {
  std::uint64_t h2d_bytes = 0;
  std::uint64_t h2d_calls = 0;
  double h2d_time_s = 0.0;
  std::uint64_t d2h_bytes = 0;
  std::uint64_t d2h_calls = 0;
  double d2h_time_s = 0.0;
  std::uint64_t d2d_bytes = 0;
  std::uint64_t d2d_calls = 0;
  double d2d_time_s = 0.0;
  std::uint64_t host_pool_hits = 0;
  std::uint64_t host_pool_misses = 0;
  std::uint64_t dev_pool_hits = 0;
  std::uint64_t dev_pool_misses = 0;
  std::uint64_t host_live_bytes = 0;
  std::uint64_t host_peak_bytes = 0;
  std::uint64_t host_cached_bytes = 0;
  std::uint64_t dev_live_bytes = 0;
  std::uint64_t dev_peak_bytes = 0;
  std::uint64_t dev_cached_bytes = 0;
  std::uint64_t host_pinned_bytes = 0;
  std::uint64_t host_pinned_peak_bytes = 0;
  std::uint64_t host_pin_registrations = 0;
  std::uint64_t dev_managed_fallbacks = 0;
  std::uint64_t dev_managed_fallback_bytes = 0;
  std::uint64_t pressure_eviction_count = 0;
  std::uint64_t pressure_eviction_bytes = 0;
  std::array<GroupTransferStats, kNumTransferGroups> groups{};
};

// Pure helpers for adaptive VRAM pool sizing, pressure-gated eviction, and swap alerts.
std::size_t compute_adaptive_pool_cap(std::size_t free_bytes, std::size_t total_bytes) noexcept;
std::size_t compute_evict_low_water_bytes(std::size_t total_bytes,
                                          long long env_low_water_mb = -1) noexcept;
std::size_t compute_evict_high_water_bytes(std::size_t total_bytes,
                                           long long env_low_water_mb = -1) noexcept;
// Scales the Old* eviction low-water mark to the actual VRAM demand of finer levels
// (>= target_level + 2) plus workspace headroom, capped by the default 20% watermark.
std::size_t compute_finer_level_evict_low_water_bytes(std::size_t total_bytes,
                                                      std::size_t finer_baryon_bytes) noexcept;
bool should_pressure_evict_old_fields(int evict_mode, std::size_t free_bytes,
                                      std::size_t total_bytes, std::size_t resident_bytes,
                                      std::size_t min_level_bytes, bool vram_ok,
                                      long long env_low_water_mb = -1,
                                      bool *evicting_state = nullptr) noexcept;

struct SwapWarningInputs {
  int mpi_rank = 0;
  bool final_summary = false;
  double window_wall_s = 0.0;
  double warn_pct_threshold = 25.0;
  bool vram_info_valid = false;
  std::size_t vram_total_bytes = 0;
  std::size_t vram_free_bytes = 0;
  std::size_t vram_initial_free_bytes = 0;
  bool host_mem_valid = false;
  std::size_t host_total_bytes = 0;
  std::size_t host_avail_bytes = 0;
  PoolStats cum{};
  std::uint64_t win_h2d_bytes = 0;
  std::uint64_t win_h2d_calls = 0;
  double win_h2d_s = 0.0;
  std::uint64_t win_d2h_bytes = 0;
  std::uint64_t win_d2h_calls = 0;
  double win_d2h_s = 0.0;
  std::uint64_t win_evictions = 0;
  std::uint64_t win_evict_bytes = 0;
  std::uint64_t win_managed_fallbacks = 0;
  std::array<GroupTransferStats, kNumTransferGroups> win_groups{};
};

bool should_emit_swap_warning(const SwapWarningInputs &in) noexcept;
bool format_vram_swap_warning(const SwapWarningInputs &in, char *buf,
                              std::size_t buf_size) noexcept;

// Thread-safe cached VRAM free/total tracker used by CudaPinRuntime.
// Forces a fresh query when TTL (10 ms) expires, cached call budget (64) is reached,
// cumulative or single need_bytes crosses 256 MiB, or invalidate() is called on free.
struct VramInfoCache {
  static constexpr std::uint64_t kMaxCachedCalls = 64;
  static constexpr std::int64_t kMaxAgeNs = 10'000'000;  // 10 ms
  static constexpr std::size_t kMaxAllocDelta = 256ull * 1024ull * 1024ull;

  std::mutex info_mtx;
  std::atomic<std::uint64_t> info_call_count{0};
  std::atomic<std::size_t> info_alloc_delta{0};
  std::atomic<std::size_t> cached_free_bytes{0};
  std::atomic<std::size_t> cached_total_bytes{0};
  std::atomic<std::int64_t> cached_info_ns{0};

  void store_fresh(std::size_t free_bytes, std::size_t total_bytes, std::int64_t now_ns) noexcept {
    cached_free_bytes.store(free_bytes, std::memory_order_release);
    cached_total_bytes.store(total_bytes, std::memory_order_release);
    cached_info_ns.store(now_ns, std::memory_order_release);
    info_alloc_delta.store(0, std::memory_order_relaxed);
    info_call_count.store(0, std::memory_order_relaxed);
  }

  void invalidate() noexcept {
    cached_total_bytes.store(0, std::memory_order_release);
    cached_info_ns.store(0, std::memory_order_release);
  }

  std::uint64_t call_count() const noexcept {
    return info_call_count.load(std::memory_order_relaxed);
  }

  // Returns cached GPU free/total bytes when valid, or invokes refresh_fn under info_mtx.
  // Re-checks cached_info_ns after locking so threads serialized on a concurrent miss reuse
  // the newly refreshed reading instead of issuing redundant driver memory queries.
  template <typename RefreshFn>
  bool query_cached(std::size_t need_bytes, std::size_t &free_bytes, std::size_t &total_bytes,
                    std::int64_t now_ns, RefreshFn &&refresh_fn) noexcept {
    const std::int64_t snap_ns = cached_info_ns.load(std::memory_order_acquire);
    const std::size_t c_tot = cached_total_bytes.load(std::memory_order_acquire);
    const std::size_t c_free = cached_free_bytes.load(std::memory_order_relaxed);
    const std::uint64_t calls = info_call_count.fetch_add(1, std::memory_order_relaxed) + 1;
    const std::size_t delta = info_alloc_delta.fetch_add(need_bytes, std::memory_order_relaxed);
    const bool ample_headroom = (c_free >= (std::size_t(4) << 30));
    const bool large_headroom = (c_free >= (std::size_t(8) << 30));
    const std::uint64_t max_calls =
        large_headroom ? 32768ull : (ample_headroom ? 2048ull : kMaxCachedCalls);
    const std::int64_t max_age_ns =
        large_headroom ? 2'000'000'000ll : (ample_headroom ? 500'000'000ll : kMaxAgeNs);
    if (c_tot > 0 && calls < max_calls && delta < kMaxAllocDelta &&
        need_bytes < kMaxAllocDelta - delta) {
      if (now_ns - snap_ns < max_age_ns) {
        free_bytes = c_free;
        total_bytes = c_tot;
        return true;
      }
    }
    std::lock_guard<std::mutex> lock(info_mtx);
    // Reuse only a refresh that completed while we waited for the lock.
    const std::size_t refreshed_tot = cached_total_bytes.load(std::memory_order_acquire);
    if (refreshed_tot > 0 && need_bytes < kMaxAllocDelta &&
        cached_info_ns.load(std::memory_order_acquire) > snap_ns) {
      free_bytes = cached_free_bytes.load(std::memory_order_relaxed);
      total_bytes = refreshed_tot;
      return true;
    }
    return refresh_fn(free_bytes, total_bytes);
  }
};

bool query_vram_info(std::size_t *free_bytes, std::size_t *total_bytes) noexcept;
bool query_vram_info_cached(std::size_t need_bytes, std::size_t *free_bytes,
                            std::size_t *total_bytes) noexcept;
// Returns the active GPU's SM (CUDA) or CU (HIP) count, or 0 if unavailable.
int query_device_multiprocessor_count() noexcept;
// Writes the active GPU's PCI bus ID (e.g., "0000:01:00.0") into out_buf[0..buf_len-1].
// Returns true on success, false if unavailable or running on CPU.
bool query_device_pci_bus_id(char *out_buf, std::size_t buf_len) noexcept;
std::uint64_t vram_info_cached_call_count() noexcept;
void record_pressure_eviction(std::size_t evicted_bytes) noexcept;
bool check_vram_swap_warning(double window_wall_s, bool final_summary = false,
                             int mpi_rank = 0) noexcept;

PoolStats stats() noexcept;
void reset_stats() noexcept;
void print_transfer_report(double total_wall_s = 0.0) noexcept;

std::size_t round_up_pool_bin(std::size_t bytes) noexcept;

void *alloc_host_slab(std::size_t bytes);
void free_host_slab(void *ptr, std::size_t bytes) noexcept;
void pin_host_slab(const void *ptr) noexcept;

// Zeroes count host elements using static OpenMP parallel loops above 16,384 elements to
// establish NUMA first-touch page placement; falls back to memset for small or nested calls.
template <typename T>
inline void zero_host_slab_numa(T *ptr, std::size_t count) noexcept {
  if (ptr == nullptr || count == 0) {
    return;
  }
#ifdef _OPENMP
  if (count >= 16384 && !omp_in_parallel() && omp_get_max_threads() > 1) {
#pragma omp parallel for schedule(static)
    for (std::size_t i = 0; i < count; ++i) {
      ptr[i] = T(0);
    }
    return;
  }
#endif
  std::memset(ptr, 0, count * sizeof(T));
}

void *alloc_device_slab(std::size_t bytes);
void free_device_slab(void *d_ptr, std::size_t bytes) noexcept;
void prefetch_managed_to_device(void *ptr, std::size_t bytes) noexcept;
bool warmup_device() noexcept;
void zero_device_slab(void *d_ptr, std::size_t bytes);
// Registers an optional direct-driver launcher for `zero_device_slabs_batch`
// (used by GPU graph runtimes without creating a hard link dependency from
// `EnzoDevicePool.C` onto offline device blobs in standalone unit tests).
using BatchZeroLauncherFn = bool (*)(void *d_stage, const void *h_stage, std::size_t pack_bytes,
                                     const void *d_descs, const std::size_t *d_offs,
                                     std::size_t n_slabs, std::size_t total_items);
void register_batch_zero_launcher(BatchZeroLauncherFn fn) noexcept;

// Optional stream-ordered async driver callbacks registered once by `GpuGraphBackend`
// at backend initialization so `EnzoDevicePool.C`, `EnzoBatchExec.h`, and `Grid_SlabManagement.C`
// never include `graph/GpuGraphBackend.h` directly.
struct DeviceStreamOps {
  bool (*async_pipeline_enabled)() noexcept = nullptr;
  bool (*has_dirty_stream)() noexcept = nullptr;
  std::uint64_t (*current_sync_epoch)() noexcept = nullptr;
  void (*sync_if_dirty)() noexcept = nullptr;
  bool (*memcpy_h2d_async)(void *d_dst, const void *h_src, std::size_t bytes) noexcept = nullptr;
  bool (*memcpy_d2h_async)(void *h_dst, const void *d_src, std::size_t bytes) noexcept = nullptr;
  bool (*memcpy_d2d_async)(void *d_dst, const void *d_src, std::size_t bytes) noexcept = nullptr;
  bool (*memset_d8_async)(void *d_dst, std::uint8_t val, std::size_t bytes) noexcept = nullptr;
  bool (*upload_h2d_ring_async)(void *d_dst, const void *h_src,
                                std::size_t bytes) noexcept = nullptr;
  void *(*native_cuda_stream)() noexcept = nullptr;
  void (*mark_stream_dirty)() noexcept = nullptr;
};

void register_device_stream_ops(const DeviceStreamOps &ops) noexcept;
const DeviceStreamOps &device_stream_ops() noexcept;
void sync_async_stream_if_dirty() noexcept;

void zero_device_slabs_batch(void *const *d_ptrs, const std::size_t *bytes, std::size_t count);

// Thread-local RAII scope that collects zero_device_slab() calls on discrete GPU
// and dispatches them in a single batched target kernel on flush() / destruction.
class ScopedBatchZero {
 public:
  ScopedBatchZero() noexcept;
  ~ScopedBatchZero();

  ScopedBatchZero(const ScopedBatchZero &) = delete;
  ScopedBatchZero &operator=(const ScopedBatchZero &) = delete;

  void flush();

 private:
  std::vector<std::pair<void *, std::size_t>> items_;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  std::vector<std::pair<void *, std::size_t>> *prev_ = nullptr;
#endif
  bool active_ = false;
};

// RAII scope that batches memcpy_h2d calls on the current thread into a single pipelined
// asynchronous transfer stream through a persistent pinned ring buffer, avoiding per-slab
// synchronous driver stalls and page-pinning registration overhead on one-shot uploads.
// Callers must keep all enqueued host source pointers valid until flush() or destruction.
class ScopedBatchH2D {
 public:
  struct Item {
    void *d_dst;
    const void *h_src;
    std::size_t bytes;
    int level;
    enzo::target::FieldGroupIndex group;
  };

  explicit ScopedBatchH2D(bool only_if_inactive = false) noexcept;
  ~ScopedBatchH2D();

  ScopedBatchH2D(const ScopedBatchH2D &) = delete;
  ScopedBatchH2D &operator=(const ScopedBatchH2D &) = delete;

  void flush();

 private:
  std::vector<Item> items_;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  std::vector<Item> *prev_ = nullptr;
#endif
  bool active_ = false;
};

// Thread-local RAII scope that defers free_host_slab / free_device_slab calls during
// bulk grid teardown (e.g., RebuildHierarchy CleanUp & CopyZonesFromOldGrids deletion),
// amortizing HostPool/DevPool mutex acquisition into one lock per pool and running
// over-cap pageable std::free calls in parallel OpenMP outside all pool locks.
class ScopedBatchSlabFree {
 public:
  ScopedBatchSlabFree() noexcept;
  ~ScopedBatchSlabFree() noexcept;

  ScopedBatchSlabFree(const ScopedBatchSlabFree &) = delete;
  ScopedBatchSlabFree &operator=(const ScopedBatchSlabFree &) = delete;

  void flush() noexcept;
  void enqueue_host(void *ptr, std::size_t bytes) noexcept {
    try {
      host_items_.emplace_back(ptr, bytes);
    } catch (...) {
    }
  }
  void enqueue_dev(void *ptr, std::size_t bytes) noexcept {
    try {
      dev_items_.emplace_back(ptr, bytes);
    } catch (...) {
    }
  }

 private:
  std::vector<std::pair<void *, std::size_t>> host_items_;
  std::vector<std::pair<void *, std::size_t>> dev_items_;
  ScopedBatchSlabFree *prev_ = nullptr;
  bool active_ = false;
};

void memcpy_h2d(void *d_dst, const void *h_src, std::size_t bytes, int level = 0,
                enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount);
void memcpy_d2h(void *h_dst, const void *d_src, std::size_t bytes, int level = 0,
                enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount);
void memcpy_d2d(void *d_dst, const void *d_src, std::size_t bytes);
// Records H2D/D2H bytes performed directly through the active GPU graph backend stream
// so device-pool transfer telemetry stays accurate across both pool and async-graph paths.
void record_external_h2d(std::size_t bytes, enzo::target::FieldGroupIndex group =
                                                enzo::target::FieldGroupIndex::kCount) noexcept;
void record_external_d2h(std::size_t bytes, enzo::target::FieldGroupIndex group =
                                                enzo::target::FieldGroupIndex::kCount) noexcept;

// Reusable, monotonically-growing pinned-host + device staging buffer pair.
// Thread-safe and reentrant: each live ScopedStagingBuffer checks out a distinct
// persistent slot and returns it on destruction with zero per-call alloc/free churn.
class ScopedStagingBuffer {
 public:
  explicit ScopedStagingBuffer(std::size_t bytes);
  ~ScopedStagingBuffer() noexcept;

  ScopedStagingBuffer(const ScopedStagingBuffer &) = delete;
  ScopedStagingBuffer &operator=(const ScopedStagingBuffer &) = delete;
  ScopedStagingBuffer(ScopedStagingBuffer &&) = delete;
  ScopedStagingBuffer &operator=(ScopedStagingBuffer &&) = delete;

  std::uint8_t *host() const noexcept { return host_; }
  std::uint8_t *device() const noexcept { return device_; }
  std::size_t capacity() const noexcept { return capacity_; }

  void upload(std::size_t bytes, int level = 0,
              enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) const;
  void upload_to(void *d_dst, std::size_t bytes, int level = 0,
                 enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) const;
  void download(std::size_t bytes, int level = 0,
                enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) const;
  void upload_slice(
      std::size_t offset, std::size_t bytes, int level = 0,
      enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) const;
  void download_slice(
      std::size_t offset, std::size_t bytes, int level = 0,
      enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) const;

 private:
  int slot_id_ = -1;
  std::uint8_t *host_ = nullptr;
  std::uint8_t *device_ = nullptr;
  std::size_t capacity_ = 0;
};

void trim_device_free_caches() noexcept;
void trim_free_caches() noexcept;
void shutdown() noexcept;

// --- Static VRAM Epoch Cache Eviction & VRAM Budgeting ---
// Subsystems holding persistent VRAM descriptor/workspace caches register an
// eviction callback so trim_device_free_caches(), OOM recovery, and shutdown()
// can reclaim cold slabs on 2-16 GiB GPUs without leaving dangling pointers.
void register_vram_cache_evictor(void (*cb)() noexcept);
void evict_registered_vram_caches() noexcept;
void register_vram_cache_level_evictor(void (*cb)(int min_level) noexcept);
void evict_registered_vram_caches_from_level(int min_level) noexcept;
// Monotonic generation incremented on every full or per-level VRAM cache eviction.
std::uint64_t vram_eviction_generation() noexcept;

// RAII pin protecting an active static VRAM cache slot from re-entrant eviction
// during nested RequireOnDevice() / alloc_device_slab() calls on the call stack.
class ScopedCacheSlotPin {
 public:
  ScopedCacheSlotPin() noexcept = default;
  explicit ScopedCacheSlotPin(bool &in_use_flag) noexcept : flag_(&in_use_flag) { *flag_ = true; }
  ~ScopedCacheSlotPin() noexcept { release(); }

  void pin(bool &in_use_flag) noexcept {
    release();
    flag_ = &in_use_flag;
    *flag_ = true;
  }

  void release() noexcept {
    if (flag_ != nullptr) {
      *flag_ = false;
      flag_ = nullptr;
    }
  }

  ScopedCacheSlotPin(const ScopedCacheSlotPin &) = delete;
  ScopedCacheSlotPin &operator=(const ScopedCacheSlotPin &) = delete;

 private:
  bool *flag_ = nullptr;
};

// Computes a VRAM-proportional byte ceiling for a subsystem's static cache:
// returns 0 when free VRAM is below min_free_margin_bytes or < 10% of total
// VRAM, and min(max_cap_bytes, fraction * total_vram) otherwise. Returns
// max_cap_bytes when VRAM info is unavailable (host/USM/non-CUDA).
std::size_t vram_cache_budget_bytes(double fraction, std::size_t max_cap_bytes,
                                    std::size_t min_free_margin_bytes = 256ull * 1024ull *
                                                                        1024ull) noexcept;

// Scales associative LRU cache slot counts down on small-VRAM GPUs (2-16 GiB)
// while retaining full slot counts on >= 32 GiB GPUs (e.g., H100/H200).
int vram_cache_max_slots(int default_slots) noexcept;

// --- ABA-Safe Per-Level Epoch Cache Invalidation ---
// Monotonic per-level (and global) atomic generations bumped on hierarchy grid
// destruction and RebuildHierarchy. Lock-free and O(1) so parallel destruction
// incurs zero contention and fine-level rebuilds never invalidate coarser levels.
std::uint64_t level_epoch_cache_generation(int level = -1) noexcept;
void register_level_epoch_cache_invalidator(void (*cb)() noexcept);
void invalidate_level_epoch_caches(int min_level = 0) noexcept;

// --- Zero-Copy Host-Mapped GPU Error Flag & Deferred Error Flushers ---
// Allocates a host-mapped zero-copy device-accessible error word under CUDA
// (CU_MEMHOSTALLOC_DEVICEMAP) or USM/host so kernels report errors with zero
// per-call cuMemcpyDtoH roundtrips while host checks take ~2 ns on every call.
// Falls back to a pooled device slab with explicit flushers off CUDA/USM.
struct MappedDeviceErrorFlag {
  std::int32_t *h_ptr = nullptr;
  std::int32_t *d_ptr = nullptr;
  int dev = -1;
  int pin_count = 0;
  bool zero_copy = false;
  bool cuda_host_alloc = false;

  // RAII pin preventing re-entrant VRAM cache evictors from releasing an active error flag.
  class ScopedPin {
   public:
    ScopedPin() noexcept = default;
    explicit ScopedPin(MappedDeviceErrorFlag &flag) noexcept : flag_(&flag) { ++flag_->pin_count; }
    ~ScopedPin() noexcept { release(); }

    void pin(MappedDeviceErrorFlag &flag) noexcept {
      release();
      flag_ = &flag;
      ++flag_->pin_count;
    }

    void release() noexcept {
      if (flag_ != nullptr) {
        if (flag_->pin_count > 0) {
          --flag_->pin_count;
        }
        flag_ = nullptr;
      }
    }

    ScopedPin(const ScopedPin &) = delete;
    ScopedPin &operator=(const ScopedPin &) = delete;

   private:
    MappedDeviceErrorFlag *flag_ = nullptr;
  };

  void ensure(int cur_dev);
  void release() noexcept;
  void clear() noexcept;
  std::int32_t read_and_clear() noexcept;

  std::int32_t *device_ptr() const noexcept { return d_ptr; }
  bool is_zero_copy() const noexcept { return zero_copy; }
};

void register_deferred_gpu_error_flusher(void (*cb)());
void flush_deferred_gpu_error_checks();
bool in_deferred_gpu_error_window() noexcept;

class ScopedDeferredGpuErrorWindow {
 public:
  ScopedDeferredGpuErrorWindow() noexcept;
  ~ScopedDeferredGpuErrorWindow() noexcept;

  ScopedDeferredGpuErrorWindow(const ScopedDeferredGpuErrorWindow &) = delete;
  ScopedDeferredGpuErrorWindow &operator=(const ScopedDeferredGpuErrorWindow &) = delete;
};

}  // namespace enzo::device_pool

#endif  // ENZO_DEVICE_POOL_H_
