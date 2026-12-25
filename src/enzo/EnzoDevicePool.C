/***********************************************************************
/
/  OPENMP HOST/DEVICE SLAB MEMORY POOL & TRACKED DATA TRANSFERS
/
************************************************************************/

#include "EnzoDevicePool.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <mutex>
#include <unordered_map>
#include <utility>
#include <vector>

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(__unix__)
#include <dlfcn.h>
#endif

#include "EnzoOpenMP.h"
#include "ErrorExceptions.h"

namespace enzo::cooling {
void free_device_tables() noexcept;
}  // namespace enzo::cooling

namespace enzo::device_pool {

namespace {

inline constexpr std::size_t kHostPageBytes = 4096;

inline std::size_t align_up_page(std::size_t bytes) noexcept {
  return (bytes == 0) ? 0 : (((bytes + kHostPageBytes - 1) / kHostPageBytes) * kHostPageBytes);
}

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY)
constexpr std::size_t kDefaultHostPoolMaxCachedBytes = 4096ull * 1024ull * 1024ull;
constexpr std::size_t kDefaultPinnedHostPoolMaxBytes = 4096ull * 1024ull * 1024ull;
#else
constexpr std::size_t kDefaultHostPoolMaxCachedBytes = 256ull * 1024ull * 1024ull;
#endif

constexpr std::size_t kMiB = 1024ull * 1024ull;

std::size_t host_pool_max_cached_bytes() noexcept {
  static std::size_t cap = []() noexcept -> std::size_t {
    const char *env = std::getenv("ENZO_HOST_POOL_MAX_MB");
    if (env != nullptr && env[0] != '\0') {
      char *end = nullptr;
      const long long mb = std::strtoll(env, &end, 10);
      if (end != env && mb >= 0) {
        return static_cast<std::size_t>(mb) * kMiB;
      }
    }
    return kDefaultHostPoolMaxCachedBytes;
  }();
  return cap;
}

const char *kTransferGroupNames[kNumTransferGroups] = {
    "Baryons",  "OldBaryons", "MHD_CT",    "OldMHD_CT", "Potential",
    "Accel",    "GravMass",   "Particles", "Fluxes",    "RT_Fields",
    "Flagging", "GravMassP",  "PartAccel", "OldAccel",  "Metadata",
};

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY)
constexpr std::size_t kDefaultDevicePoolMaxCachedBytes = 4096ull * 1024ull * 1024ull;

std::atomic<std::size_t> g_initial_vram_free_bytes{0};
std::atomic<std::size_t> g_initial_vram_total_bytes{0};
std::atomic<std::size_t> g_cached_auto_dev_pool_cap{0};
std::atomic<std::size_t> g_cached_auto_pin_pool_cap{0};

std::size_t device_pool_max_cached_bytes() noexcept {
  static const long long env_mb = []() noexcept -> long long {
    const char *env = std::getenv("ENZO_DEVICE_POOL_MAX_MB");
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
    return static_cast<std::size_t>(env_mb) * kMiB;
  }
  const std::size_t cached = g_cached_auto_dev_pool_cap.load(std::memory_order_acquire);
  if (cached > 0) {
    return cached;
  }
  std::size_t free_b = 0, total_b = 0;
  if (query_vram_info(&free_b, &total_b) && total_b > 0) {
    const std::size_t cap = compute_adaptive_pool_cap(free_b, total_b);
    g_cached_auto_dev_pool_cap.store(cap, std::memory_order_release);
    return cap;
  }
  return kDefaultDevicePoolMaxCachedBytes;
}

std::size_t pinned_host_pool_max_bytes() noexcept {
  static const long long env_mb = []() noexcept -> long long {
    const char *env = std::getenv("ENZO_PINNED_HOST_POOL_MAX_MB");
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
    return static_cast<std::size_t>(env_mb) * kMiB;
  }
  const std::size_t cached = g_cached_auto_pin_pool_cap.load(std::memory_order_acquire);
  if (cached > 0) {
    return cached;
  }
  std::size_t free_b = 0, total_b = 0;
  if (query_vram_info(&free_b, &total_b) && total_b > 0) {
    const std::size_t cap = compute_adaptive_pool_cap(free_b, total_b);
    g_cached_auto_pin_pool_cap.store(cap, std::memory_order_release);
    return cap;
  }
  return kDefaultPinnedHostPoolMaxBytes;
}

#if defined(__unix__)
// Copies a contiguous byte range using up to 8 OpenMP threads when large enough
// to amortize fork/join overhead (used to feed/drain the pinned DMA bounce ring).
inline void parallel_host_memcpy(unsigned char *dst, const unsigned char *src,
                                 std::size_t bytes) noexcept {
#ifdef _OPENMP
  const int copy_nt = std::min(8, enzo_omp::max_threads());
  if (bytes >= 262144u && copy_nt > 1 && !omp_in_parallel()) {
#pragma omp parallel num_threads(copy_nt)
    {
      const int tid = omp_get_thread_num();
      const int nt = omp_get_num_threads();
      const std::size_t beg = (bytes * static_cast<std::size_t>(tid)) / static_cast<std::size_t>(nt);
      const std::size_t end =
          (bytes * static_cast<std::size_t>(tid + 1)) / static_cast<std::size_t>(nt);
      if (end > beg) {
        std::memcpy(dst + beg, src + beg, end - beg);
      }
    }
    return;
  }
#endif
  std::memcpy(dst, src, bytes);
}

// Copies a list of packed chunks (sorted by ascending `slot_off`) into `slot_base`
// in one OpenMP parallel region by evenly partitioning `[0, total_bytes)` across
// threads and locating the starting chunk via binary search.
template <typename SlotChunkT>
inline void parallel_slot_chunks_memcpy(unsigned char *slot_base, const SlotChunkT *chunks_ptr,
                                        std::size_t n_chunks, std::size_t total_bytes) noexcept {
  if (n_chunks == 0 || total_bytes == 0) {
    return;
  }
  if (n_chunks == 1) {
    parallel_host_memcpy(slot_base + chunks_ptr[0].slot_off, chunks_ptr[0].src, chunks_ptr[0].len);
    return;
  }
#ifdef _OPENMP
  const int copy_nt = std::min(8, enzo_omp::max_threads());
  if (total_bytes >= 262144u && copy_nt > 1 && !omp_in_parallel()) {
#pragma omp parallel num_threads(copy_nt)
    {
      const int tid = omp_get_thread_num();
      const int nt = omp_get_num_threads();
      const std::size_t my_beg =
          (total_bytes * static_cast<std::size_t>(tid)) / static_cast<std::size_t>(nt);
      const std::size_t my_end =
          (total_bytes * static_cast<std::size_t>(tid + 1)) / static_cast<std::size_t>(nt);
      if (my_end > my_beg) {
        std::size_t lo = 0;
        std::size_t hi = n_chunks;
        while (lo + 1 < hi) {
          const std::size_t mid = lo + ((hi - lo) >> 1);
          if (chunks_ptr[mid].slot_off <= my_beg) {
            lo = mid;
          } else {
            hi = mid;
          }
        }
        for (std::size_t ci = lo; ci < n_chunks; ++ci) {
          const SlotChunkT &c = chunks_ptr[ci];
          if (c.slot_off >= my_end) {
            break;
          }
          const std::size_t c_end = c.slot_off + c.len;
          const std::size_t seg_beg = (my_beg > c.slot_off) ? my_beg : c.slot_off;
          const std::size_t seg_end = (my_end < c_end) ? my_end : c_end;
          if (seg_end > seg_beg) {
            std::memcpy(slot_base + seg_beg, c.src + (seg_beg - c.slot_off), seg_end - seg_beg);
          }
        }
      }
    }
    return;
  }
#endif
  for (std::size_t ci = 0; ci < n_chunks; ++ci) {
    std::memcpy(slot_base + chunks_ptr[ci].slot_off, chunks_ptr[ci].src, chunks_ptr[ci].len);
  }
}

struct CudaPinRuntime {
  using CuInitFn = int (*)(unsigned int);
  using CuDevGetFn = int (*)(int *, int);
  using CuDevGetAttrFn = int (*)(int *, int, int);
  static constexpr int kCuAttrMultiprocessorCount = 16;
  using CuRetainPrimaryCtxFn = int (*)(void **, int);
  using CuReleasePrimaryCtxFn = int (*)(int);
  using CuCtxGetCurrentFn = int (*)(void **);
  using CuCtxSetCurrentFn = int (*)(void *);
  using CuMemHostRegisterFn = int (*)(void *, std::size_t, unsigned int);
  using CuMemHostUnregisterFn = int (*)(void *);
  using CuMemAllocManagedFn = int (*)(std::uint64_t *, std::size_t, unsigned int);
  using CuMemFreeFn = int (*)(std::uint64_t);
  using CuMemGetInfoFn = int (*)(std::size_t *, std::size_t *);
  using CuMemPrefetchAsyncFn = int (*)(std::uint64_t, std::size_t, int, void *);
  using CuMemsetD8Fn = int (*)(std::uint64_t, unsigned char, std::size_t);
  using CuMemsetD8AsyncFn = int (*)(std::uint64_t, unsigned char, std::size_t, void *);
  using CuStreamSyncFn = int (*)(void *);
  using CuMemAllocHostFn = int (*)(void **, std::size_t);
  using CuMemFreeHostFn = int (*)(void *);
  using CuStreamCreateFn = int (*)(void **, unsigned int);
  using CuStreamDestroyFn = int (*)(void *);
  using CuEventCreateFn = int (*)(void **, unsigned int);
  using CuEventDestroyFn = int (*)(void *);
  using CuEventRecordFn = int (*)(void *, void *);
  using CuEventSyncFn = int (*)(void *);
  using CuMemcpyHtoDAsyncFn = int (*)(std::uint64_t, const void *, std::size_t, void *);
  using CuMemcpyDtoHAsyncFn = int (*)(void *, std::uint64_t, std::size_t, void *);

  static constexpr int kBounceSlots = 4;
  static constexpr std::size_t kBounceSlotBytes = 8ull * 1024ull * 1024ull;

  struct BounceH2DReq {
    void *d_dst;
    const void *h_src;
    std::size_t bytes;
    bool is_pinned;
  };

  std::mutex init_mtx;
  std::atomic<int> state{0};  // 0=uninit, 1=ready, -1=unavailable
  std::atomic<int> active_cudev{-1};
  std::atomic<int> retained_cudev_handle{-1};
  std::atomic<void *> primary_ctx{nullptr};
  CuDevGetFn fn_dev_get = nullptr;
  CuDevGetAttrFn fn_dev_get_attr = nullptr;
  CuRetainPrimaryCtxFn fn_retain = nullptr;
  CuReleasePrimaryCtxFn fn_release = nullptr;
  CuCtxGetCurrentFn fn_ctx_get = nullptr;
  CuCtxSetCurrentFn fn_ctx_set = nullptr;
  CuMemHostRegisterFn fn_register = nullptr;
  CuMemHostUnregisterFn fn_unregister = nullptr;
  CuMemAllocManagedFn fn_alloc_managed = nullptr;
  CuMemFreeFn fn_mem_free = nullptr;
  CuMemGetInfoFn fn_mem_get_info = nullptr;
  CuMemPrefetchAsyncFn fn_mem_prefetch_async = nullptr;
  CuMemsetD8Fn fn_memset_d8 = nullptr;
  CuMemsetD8AsyncFn fn_memset_d8_async = nullptr;
  CuStreamSyncFn fn_stream_sync = nullptr;
  CuMemAllocHostFn fn_mem_alloc_host = nullptr;
  CuMemFreeHostFn fn_mem_free_host = nullptr;
  CuStreamCreateFn fn_stream_create = nullptr;
  CuStreamDestroyFn fn_stream_destroy = nullptr;
  CuEventCreateFn fn_event_create = nullptr;
  CuEventDestroyFn fn_event_destroy = nullptr;
  CuEventRecordFn fn_event_record = nullptr;
  CuEventSyncFn fn_event_sync = nullptr;
  CuMemcpyHtoDAsyncFn fn_memcpy_htod_async = nullptr;
  CuMemcpyDtoHAsyncFn fn_memcpy_dtoh_async = nullptr;

  std::mutex bounce_mtx;
  void *bounce_buf[kBounceSlots] = {nullptr, nullptr, nullptr, nullptr};
  void *bounce_ev[kBounceSlots] = {nullptr, nullptr, nullptr, nullptr};
  void *bounce_stream = nullptr;
  bool bounce_ready = false;
  bool bounce_failed = false;

  // Cached cuMemGetInfo_v2 state to avoid per-allocation driver ioctls.
  VramInfoCache vram_cache;
  std::atomic<bool> vram_pressure_active{false};

  bool ensure_ready() noexcept {
    if (!enzo::target::gpu_active() ||
        enzo::target::device_mode() == enzo::target::DeviceMode::kHostTargetTest) {
      return false;
    }
    const int target_dev = enzo::target::target_device();
    const int st = state.load(std::memory_order_acquire);
    if (st < 0) {
      return false;
    }
    if (st == 1 && active_cudev.load(std::memory_order_acquire) == target_dev) {
      return true;
    }

    std::lock_guard<std::mutex> lock(init_mtx);
    const int cur_st = state.load(std::memory_order_relaxed);
    if (cur_st < 0) {
      return false;
    }
    if (cur_st == 0) {
      void *lib = dlopen("libcuda.so.1", RTLD_LAZY | RTLD_NOLOAD);
      if (lib == nullptr) {
        lib = dlopen("libcuda.so.1", RTLD_LAZY | RTLD_LOCAL);
      }
      if (lib == nullptr) {
        state.store(-1, std::memory_order_release);
        return false;
      }

      auto fn_init = reinterpret_cast<CuInitFn>(dlsym(lib, "cuInit"));
      fn_dev_get = reinterpret_cast<CuDevGetFn>(dlsym(lib, "cuDeviceGet"));
      fn_dev_get_attr = reinterpret_cast<CuDevGetAttrFn>(dlsym(lib, "cuDeviceGetAttribute"));
      fn_retain = reinterpret_cast<CuRetainPrimaryCtxFn>(dlsym(lib, "cuDevicePrimaryCtxRetain"));
      fn_release = reinterpret_cast<CuReleasePrimaryCtxFn>(dlsym(lib, "cuDevicePrimaryCtxRelease"));
      fn_ctx_get = reinterpret_cast<CuCtxGetCurrentFn>(dlsym(lib, "cuCtxGetCurrent"));
      fn_ctx_set = reinterpret_cast<CuCtxSetCurrentFn>(dlsym(lib, "cuCtxSetCurrent"));
      fn_register = reinterpret_cast<CuMemHostRegisterFn>(dlsym(lib, "cuMemHostRegister_v2"));
      if (fn_register == nullptr) {
        fn_register = reinterpret_cast<CuMemHostRegisterFn>(dlsym(lib, "cuMemHostRegister"));
      }
      fn_unregister = reinterpret_cast<CuMemHostUnregisterFn>(dlsym(lib, "cuMemHostUnregister"));
      fn_alloc_managed = reinterpret_cast<CuMemAllocManagedFn>(dlsym(lib, "cuMemAllocManaged"));
      fn_mem_free = reinterpret_cast<CuMemFreeFn>(dlsym(lib, "cuMemFree_v2"));
      if (fn_mem_free == nullptr) {
        fn_mem_free = reinterpret_cast<CuMemFreeFn>(dlsym(lib, "cuMemFree"));
      }
      fn_mem_get_info = reinterpret_cast<CuMemGetInfoFn>(dlsym(lib, "cuMemGetInfo_v2"));
      if (fn_mem_get_info == nullptr) {
        fn_mem_get_info = reinterpret_cast<CuMemGetInfoFn>(dlsym(lib, "cuMemGetInfo"));
      }
      fn_mem_prefetch_async =
          reinterpret_cast<CuMemPrefetchAsyncFn>(dlsym(lib, "cuMemPrefetchAsync"));
      fn_memset_d8 = reinterpret_cast<CuMemsetD8Fn>(dlsym(lib, "cuMemsetD8_v2"));
      if (fn_memset_d8 == nullptr) {
        fn_memset_d8 = reinterpret_cast<CuMemsetD8Fn>(dlsym(lib, "cuMemsetD8"));
      }
      fn_memset_d8_async = reinterpret_cast<CuMemsetD8AsyncFn>(dlsym(lib, "cuMemsetD8Async_v2"));
      if (fn_memset_d8_async == nullptr) {
        fn_memset_d8_async = reinterpret_cast<CuMemsetD8AsyncFn>(dlsym(lib, "cuMemsetD8Async"));
      }
      fn_stream_sync = reinterpret_cast<CuStreamSyncFn>(dlsym(lib, "cuStreamSynchronize"));
      fn_mem_alloc_host = reinterpret_cast<CuMemAllocHostFn>(dlsym(lib, "cuMemAllocHost_v2"));
      if (fn_mem_alloc_host == nullptr) {
        fn_mem_alloc_host = reinterpret_cast<CuMemAllocHostFn>(dlsym(lib, "cuMemAllocHost"));
      }
      fn_mem_free_host = reinterpret_cast<CuMemFreeHostFn>(dlsym(lib, "cuMemFreeHost"));
      fn_stream_create = reinterpret_cast<CuStreamCreateFn>(dlsym(lib, "cuStreamCreate"));
      fn_stream_destroy = reinterpret_cast<CuStreamDestroyFn>(dlsym(lib, "cuStreamDestroy_v2"));
      if (fn_stream_destroy == nullptr) {
        fn_stream_destroy = reinterpret_cast<CuStreamDestroyFn>(dlsym(lib, "cuStreamDestroy"));
      }
      fn_event_create = reinterpret_cast<CuEventCreateFn>(dlsym(lib, "cuEventCreate"));
      fn_event_destroy = reinterpret_cast<CuEventDestroyFn>(dlsym(lib, "cuEventDestroy_v2"));
      if (fn_event_destroy == nullptr) {
        fn_event_destroy = reinterpret_cast<CuEventDestroyFn>(dlsym(lib, "cuEventDestroy"));
      }
      fn_event_record = reinterpret_cast<CuEventRecordFn>(dlsym(lib, "cuEventRecord"));
      fn_event_sync = reinterpret_cast<CuEventSyncFn>(dlsym(lib, "cuEventSynchronize"));
      fn_memcpy_htod_async =
          reinterpret_cast<CuMemcpyHtoDAsyncFn>(dlsym(lib, "cuMemcpyHtoDAsync_v2"));
      if (fn_memcpy_htod_async == nullptr) {
        fn_memcpy_htod_async =
            reinterpret_cast<CuMemcpyHtoDAsyncFn>(dlsym(lib, "cuMemcpyHtoDAsync"));
      }
      fn_memcpy_dtoh_async =
          reinterpret_cast<CuMemcpyDtoHAsyncFn>(dlsym(lib, "cuMemcpyDtoHAsync_v2"));
      if (fn_memcpy_dtoh_async == nullptr) {
        fn_memcpy_dtoh_async =
            reinterpret_cast<CuMemcpyDtoHAsyncFn>(dlsym(lib, "cuMemcpyDtoHAsync"));
      }

      if (fn_init == nullptr || fn_dev_get == nullptr || fn_retain == nullptr ||
          fn_ctx_get == nullptr || fn_ctx_set == nullptr || fn_register == nullptr ||
          fn_unregister == nullptr || fn_init(0) != 0) {
        state.store(-1, std::memory_order_release);
        return false;
      }
    }

    const int latest_dev = enzo::target::target_device();
    if (state.load(std::memory_order_relaxed) == 1 &&
        active_cudev.load(std::memory_order_relaxed) == latest_dev) {
      return true;
    }

    int cudev = 0;
    void *pctx = nullptr;
    if (fn_dev_get(&cudev, latest_dev) != 0 || fn_retain(&pctx, cudev) != 0 || pctx == nullptr) {
      if (cur_st == 0) {
        state.store(-1, std::memory_order_release);
      }
      return false;
    }

    const int prev_cudev = retained_cudev_handle.load(std::memory_order_relaxed);
    if (cur_st == 1 && prev_cudev >= 0 && fn_release != nullptr) {
      (void)fn_release(prev_cudev);
    }
    retained_cudev_handle.store(cudev, std::memory_order_release);
    primary_ctx.store(pctx, std::memory_order_release);
    active_cudev.store(latest_dev, std::memory_order_release);
    state.store(1, std::memory_order_release);
    return true;
  }

  void ensure_thread_ctx() const noexcept {
    void *pctx = primary_ctx.load(std::memory_order_acquire);
    void *cur = nullptr;
    if (pctx != nullptr && fn_ctx_get(&cur) == 0 && cur != pctx) {
      (void)fn_ctx_set(pctx);
    }
  }

  bool register_host(void *ptr, std::size_t bytes) noexcept {
    if (ptr == nullptr || bytes == 0 || pinned_host_pool_max_bytes() == 0 || !ensure_ready()) {
      return false;
    }
    ensure_thread_ctx();
    // CU_MEMHOSTREGISTER_PORTABLE = 0x01
    return fn_register(ptr, bytes, 0x01u) == 0;
  }

  void unregister_host(void *ptr) noexcept {
    if (ptr == nullptr || state.load(std::memory_order_acquire) != 1) {
      return;
    }
    ensure_thread_ctx();
    (void)fn_unregister(ptr);
  }

  void *alloc_managed(std::size_t bytes) noexcept {
    if (bytes == 0 || !ensure_ready() || fn_alloc_managed == nullptr || fn_mem_free == nullptr) {
      return nullptr;
    }
    ensure_thread_ctx();
    std::uint64_t dptr = 0;
    // CU_MEM_ATTACH_GLOBAL = 0x1u
    if (fn_alloc_managed(&dptr, bytes, 0x1u) != 0 || dptr == 0) {
      return nullptr;
    }
    return reinterpret_cast<void *>(static_cast<std::uintptr_t>(dptr));
  }

  void free_managed(void *ptr) noexcept {
    if (ptr == nullptr || state.load(std::memory_order_acquire) != 1 || fn_mem_free == nullptr) {
      return;
    }
    ensure_thread_ctx();
    (void)fn_mem_free(static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(ptr)));
  }

  bool query_vram_free(std::size_t &free_bytes, std::size_t &total_bytes) noexcept {
    if (!ensure_ready() || fn_mem_get_info == nullptr) {
      return false;
    }
    ensure_thread_ctx();
    if (fn_mem_get_info(&free_bytes, &total_bytes) != 0) {
      return false;
    }
    const auto now_ns = std::chrono::duration_cast<std::chrono::nanoseconds>(
                            std::chrono::steady_clock::now().time_since_epoch())
                            .count();
    vram_cache.store_fresh(free_bytes, total_bytes, now_ns);
    return true;
  }

  bool query_vram_free_cached(std::size_t need_bytes, std::size_t &free_bytes,
                              std::size_t &total_bytes) noexcept {
    const auto now_ns = std::chrono::duration_cast<std::chrono::nanoseconds>(
                            std::chrono::steady_clock::now().time_since_epoch())
                            .count();
    return vram_cache.query_cached(need_bytes, free_bytes, total_bytes, now_ns,
                                   [this](std::size_t &fb, std::size_t &tb) noexcept {
                                     return this->query_vram_free(fb, tb);
                                   });
  }

  void invalidate_vram_cache() noexcept { vram_cache.invalidate(); }

  void prefetch_to_device(void *ptr, std::size_t bytes) noexcept {
    const int cudev = retained_cudev_handle.load(std::memory_order_acquire);
    if (ptr == nullptr || bytes == 0 || fn_mem_prefetch_async == nullptr ||
        state.load(std::memory_order_acquire) != 1 || cudev < 0) {
      return;
    }
    ensure_thread_ctx();
    (void)fn_mem_prefetch_async(static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(ptr)),
                                bytes, cudev, nullptr);
  }

  bool memset_zero_device(void *d_ptr, std::size_t bytes) noexcept {
    if (d_ptr == nullptr || bytes == 0 || !ensure_ready() || fn_memset_d8 == nullptr ||
        fn_stream_sync == nullptr) {
      return false;
    }
    ensure_thread_ctx();
    const std::uint64_t dptr =
        static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(d_ptr));
    if (fn_memset_d8(dptr, 0U, bytes) != 0) {
      return false;
    }
    return fn_stream_sync(nullptr) == 0;
  }

  bool ensure_bounce_locked() noexcept {
    if (bounce_ready) {
      return true;
    }
    if (bounce_failed || !ensure_ready() || fn_mem_alloc_host == nullptr ||
        fn_mem_free_host == nullptr || fn_stream_create == nullptr ||
        fn_stream_destroy == nullptr || fn_event_create == nullptr ||
        fn_event_destroy == nullptr || fn_event_record == nullptr || fn_event_sync == nullptr ||
        fn_memcpy_htod_async == nullptr || fn_memcpy_dtoh_async == nullptr ||
        fn_stream_sync == nullptr) {
      bounce_failed = true;
      return false;
    }
    ensure_thread_ctx();
    if (fn_stream_create(&bounce_stream, 0u) != 0 || bounce_stream == nullptr) {
      bounce_failed = true;
      return false;
    }
    for (int i = 0; i < kBounceSlots; ++i) {
      if (fn_mem_alloc_host(&bounce_buf[i], kBounceSlotBytes) != 0 || bounce_buf[i] == nullptr ||
          fn_event_create(&bounce_ev[i], 0x2u /* CU_EVENT_DISABLE_TIMING */) != 0 ||
          bounce_ev[i] == nullptr) {
        release_bounce_locked();
        bounce_failed = true;
        return false;
      }
    }
    bounce_ready = true;
    return true;
  }

  void release_bounce_locked() noexcept {
    if (state.load(std::memory_order_acquire) == 1) {
      ensure_thread_ctx();
      if (bounce_stream != nullptr && fn_stream_sync != nullptr) {
        (void)fn_stream_sync(bounce_stream);
      }
      for (int i = 0; i < kBounceSlots; ++i) {
        if (bounce_ev[i] != nullptr && fn_event_destroy != nullptr) {
          (void)fn_event_destroy(bounce_ev[i]);
        }
        bounce_ev[i] = nullptr;
        if (bounce_buf[i] != nullptr && fn_mem_free_host != nullptr) {
          (void)fn_mem_free_host(bounce_buf[i]);
        }
        bounce_buf[i] = nullptr;
      }
      if (bounce_stream != nullptr && fn_stream_destroy != nullptr) {
        (void)fn_stream_destroy(bounce_stream);
      }
      bounce_stream = nullptr;
    }
    bounce_ready = false;
  }

  void release_bounce() noexcept {
    std::lock_guard<std::mutex> lock(bounce_mtx);
    release_bounce_locked();
  }

  bool async_h2d_batch(const BounceH2DReq *reqs, std::size_t count) noexcept {
    if (reqs == nullptr || count == 0) {
      return true;
    }
    std::lock_guard<std::mutex> lock(bounce_mtx);
    if (!ensure_bounce_locked()) {
      return false;
    }
    ensure_thread_ctx();

    int cur_slot = 0;
    std::size_t cur_off = 0;
    bool slot_busy[kBounceSlots] = {false, false, false, false};

    auto flush_cur_slot = [&]() noexcept -> bool {
      if (cur_off == 0) {
        return true;
      }
      if (fn_event_record(bounce_ev[cur_slot], bounce_stream) != 0) {
        return false;
      }
      slot_busy[cur_slot] = true;
      cur_slot = (cur_slot + 1) & (kBounceSlots - 1);
      cur_off = 0;
      return true;
    };

    // Pass 1: issue all device-side zero fills back-to-back on bounce_stream so compute-engine
    // memsets never interleave with and stall the PCIe DMA copy engine during Pass 2.
    for (std::size_t i = 0; i < count; ++i) {
      const BounceH2DReq &r = reqs[i];
      if (r.bytes == 0 || r.d_dst == nullptr || r.h_src != nullptr) {
        continue;
      }
      const std::uint64_t dptr =
          static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(r.d_dst));
      if (fn_memset_d8_async == nullptr ||
          fn_memset_d8_async(dptr, 0U, r.bytes, bounce_stream) != 0) {
        (void)fn_stream_sync(bounce_stream);
        return false;
      }
    }

    // Pass 2: stream all H2D copies continuously over PCIe DMA through the 4-slot pinned
    // bounce ring. Accumulate up to kBounceSlotBytes of sub-requests per slot, fill the
    // entire slot in ONE OpenMP-parallel host->pinned memcpy, then submit all cuMemcpyHtoDAsync
    // back-to-back so the DMA engine never stalls waiting on per-request CPU memcpys.
    struct SlotChunk {
      const unsigned char *src;
      std::size_t slot_off;
      std::uint64_t dptr;
      std::size_t len;
    };
    thread_local std::vector<SlotChunk> slot_chunks;
    slot_chunks.clear();

    auto dispatch_cur_slot = [&]() noexcept -> bool {
      if (slot_chunks.empty()) {
        return true;
      }
      if (slot_busy[cur_slot]) {
        if (fn_event_sync(bounce_ev[cur_slot]) != 0) {
          return false;
        }
        slot_busy[cur_slot] = false;
      }
      auto *slot_base = static_cast<unsigned char *>(bounce_buf[cur_slot]);
      const std::size_t n_chunks = slot_chunks.size();
      const SlotChunk *chunks_ptr = slot_chunks.data();
      parallel_slot_chunks_memcpy(slot_base, chunks_ptr, n_chunks, cur_off);
      for (std::size_t ci = 0; ci < n_chunks; ++ci) {
        const SlotChunk &c = chunks_ptr[ci];
        if (fn_memcpy_htod_async(c.dptr, slot_base + c.slot_off, c.len, bounce_stream) != 0) {
          return false;
        }
      }
      slot_chunks.clear();
      return flush_cur_slot();
    };

    for (std::size_t i = 0; i < count; ++i) {
      const BounceH2DReq &r = reqs[i];
      if (r.bytes == 0 || r.d_dst == nullptr || r.h_src == nullptr) {
        continue;
      }
      const std::uint64_t dptr =
          static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(r.d_dst));
      if (r.is_pinned) {
        if (!dispatch_cur_slot()) {
          (void)fn_stream_sync(bounce_stream);
          return false;
        }
        if (fn_memcpy_htod_async(dptr, r.h_src, r.bytes, bounce_stream) != 0) {
          (void)fn_stream_sync(bounce_stream);
          return false;
        }
        continue;
      }
      const auto *src_b = static_cast<const unsigned char *>(r.h_src);
      std::size_t off = 0;
      while (off < r.bytes) {
        if (cur_off == kBounceSlotBytes) {
          if (!dispatch_cur_slot()) {
            (void)fn_stream_sync(bounce_stream);
            return false;
          }
        }
        const std::size_t chunk = std::min(r.bytes - off, kBounceSlotBytes - cur_off);
        slot_chunks.push_back(SlotChunk{src_b + off, cur_off, dptr + off, chunk});
        cur_off += chunk;
        off += chunk;
      }
    }
    if (!dispatch_cur_slot()) {
      (void)fn_stream_sync(bounce_stream);
      return false;
    }
    return fn_stream_sync(bounce_stream) == 0;
  }

  bool async_d2h_bounce(void *h_dst, const void *d_src, std::size_t bytes) noexcept {
    if (h_dst == nullptr || d_src == nullptr || bytes == 0) {
      return true;
    }
    std::lock_guard<std::mutex> lock(bounce_mtx);
    if (!ensure_bounce_locked()) {
      return false;
    }
    ensure_thread_ctx();

    const std::uint64_t dptr =
        static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(d_src));
    auto *dst_b = static_cast<unsigned char *>(h_dst);

    struct InFlight {
      std::size_t off = 0;
      std::size_t len = 0;
      bool active = false;
    };
    InFlight inflight[kBounceSlots];

    std::size_t next_off = 0;
    int issue_slot = 0;
    int drain_slot = 0;
    int in_flight_cnt = 0;

    while (next_off < bytes || in_flight_cnt > 0) {
      while (next_off < bytes && in_flight_cnt < kBounceSlots) {
        const std::size_t chunk = std::min(bytes - next_off, kBounceSlotBytes);
        if (fn_memcpy_dtoh_async(bounce_buf[issue_slot], dptr + next_off, chunk, bounce_stream) !=
                0 ||
            fn_event_record(bounce_ev[issue_slot], bounce_stream) != 0) {
          (void)fn_stream_sync(bounce_stream);
          return false;
        }
        inflight[issue_slot] = InFlight{next_off, chunk, true};
        next_off += chunk;
        issue_slot = (issue_slot + 1) & (kBounceSlots - 1);
        ++in_flight_cnt;
      }
      if (in_flight_cnt > 0) {
        if (fn_event_sync(bounce_ev[drain_slot]) != 0) {
          (void)fn_stream_sync(bounce_stream);
          return false;
        }
        const std::size_t copy_len = inflight[drain_slot].len;
        unsigned char *dst_slot = dst_b + inflight[drain_slot].off;
        const auto *src_slot = static_cast<const unsigned char *>(bounce_buf[drain_slot]);
        parallel_host_memcpy(dst_slot, src_slot, copy_len);
        inflight[drain_slot].active = false;
        drain_slot = (drain_slot + 1) & (kBounceSlots - 1);
        --in_flight_cnt;
      }
    }
    return true;
  }
};

bool force_managed_device_slabs() noexcept {
  static const bool enabled = []() noexcept -> bool {
    const char *env = std::getenv("ENZO_CUDA_MANAGED_DEVICE");
    return (env != nullptr && env[0] != '\0' && env[0] != '0');
  }();
  return enabled;
}

std::size_t vram_headroom_bytes() noexcept {
  static const std::size_t bytes = []() noexcept -> std::size_t {
    const char *env = std::getenv("ENZO_VRAM_HEADROOM_MB");
    if (env != nullptr && env[0] != '\0') {
      char *end = nullptr;
      const long long mb = std::strtoll(env, &end, 10);
      if (end != env && mb >= 0) {
        return static_cast<std::size_t>(mb) * 1024ull * 1024ull;
      }
    }
    // Keep 1.5 GiB physical HBM headroom (capped at 25% of total VRAM) so CUDA driver
    // and libomptarget runtime buffers never starve while maximizing native VRAM residency.
    return 1536ull * 1024ull * 1024ull;
  }();
  return bytes;
}

CudaPinRuntime &cuda_pin_runtime() noexcept {
  static CudaPinRuntime rt;
  return rt;
}
#endif  // __unix__
#endif  // _OPENMP && ENZO_OMP_OFFLOAD && !ENZO_OMP_UNIFIED_MEMORY

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
inline std::size_t group_slot(enzo::target::FieldGroupIndex g) noexcept {
  const std::size_t idx = static_cast<std::size_t>(g);
  return (idx < kNumTransferGroups) ? idx : (kNumTransferGroups - 1);
}
#endif

inline void update_peak(std::atomic<std::uint64_t> &peak, std::uint64_t cur) noexcept {
  std::uint64_t prev = peak.load(std::memory_order_relaxed);
  while (cur > prev && !peak.compare_exchange_weak(prev, cur, std::memory_order_relaxed)) {
  }
}

struct AtomicGroupStats {
  std::atomic<std::uint64_t> h2d_bytes{0};
  std::atomic<std::uint64_t> h2d_calls{0};
  std::atomic<std::uint64_t> d2h_bytes{0};
  std::atomic<std::uint64_t> d2h_calls{0};
};

struct AtomicPoolStats {
  std::atomic<std::uint64_t> h2d_bytes{0};
  std::atomic<std::uint64_t> h2d_calls{0};
  std::atomic<std::uint64_t> h2d_ns{0};
  std::atomic<std::uint64_t> d2h_bytes{0};
  std::atomic<std::uint64_t> d2h_calls{0};
  std::atomic<std::uint64_t> d2h_ns{0};
  std::atomic<std::uint64_t> d2d_bytes{0};
  std::atomic<std::uint64_t> d2d_calls{0};
  std::atomic<std::uint64_t> d2d_ns{0};
  std::atomic<std::uint64_t> host_pool_hits{0};
  std::atomic<std::uint64_t> host_pool_misses{0};
  std::atomic<std::uint64_t> dev_pool_hits{0};
  std::atomic<std::uint64_t> dev_pool_misses{0};
  std::atomic<std::uint64_t> host_live_bytes{0};
  std::atomic<std::uint64_t> host_peak_bytes{0};
  std::atomic<std::uint64_t> dev_live_bytes{0};
  std::atomic<std::uint64_t> dev_peak_bytes{0};
  std::atomic<std::uint64_t> host_pinned_bytes{0};
  std::atomic<std::uint64_t> host_pinned_peak_bytes{0};
  std::atomic<std::uint64_t> host_pin_registrations{0};
  std::atomic<std::uint64_t> dev_managed_fallbacks{0};
  std::atomic<std::uint64_t> dev_managed_fallback_bytes{0};
  std::atomic<std::uint64_t> pressure_eviction_count{0};
  std::atomic<std::uint64_t> pressure_eviction_bytes{0};
  AtomicGroupStats groups[kNumTransferGroups];
};

bool read_host_meminfo(std::size_t &total_bytes, std::size_t &avail_bytes) noexcept {
  total_bytes = 0;
  avail_bytes = 0;
#ifdef __linux__
  FILE *fp = std::fopen("/proc/meminfo", "r");
  if (fp == nullptr) {
    return false;
  }
  char line[256];
  std::size_t mem_free_kb = 0;
  bool got_total = false;
  bool got_avail = false;
  bool got_free = false;
  while (std::fgets(line, sizeof(line), fp) != nullptr) {
    unsigned long long val = 0;
    if (!got_total && std::sscanf(line, "MemTotal: %llu kB", &val) == 1) {
      total_bytes = static_cast<std::size_t>(val) * 1024ull;
      got_total = true;
    } else if (!got_avail && std::sscanf(line, "MemAvailable: %llu kB", &val) == 1) {
      avail_bytes = static_cast<std::size_t>(val) * 1024ull;
      got_avail = true;
    } else if (!got_free && std::sscanf(line, "MemFree: %llu kB", &val) == 1) {
      mem_free_kb = static_cast<std::size_t>(val);
      got_free = true;
    }
    if (got_total && got_avail) {
      break;
    }
  }
  std::fclose(fp);
  if (!got_avail && got_free) {
    avail_bytes = mem_free_kb * 1024ull;
    got_avail = true;
  }
  return got_total && got_avail;
#else
  return false;
#endif
}

struct SwapMonitorState {
  std::mutex mtx;
  std::uint64_t prev_h2d_bytes = 0;
  std::uint64_t prev_h2d_calls = 0;
  double prev_h2d_s = 0.0;
  std::uint64_t prev_d2h_bytes = 0;
  std::uint64_t prev_d2h_calls = 0;
  double prev_d2h_s = 0.0;
  std::uint64_t prev_evictions = 0;
  std::uint64_t prev_evict_bytes = 0;
  std::uint64_t prev_managed_fallbacks = 0;
  std::array<GroupTransferStats, kNumTransferGroups> prev_groups{};
  bool has_emitted_mid_run = false;
  std::chrono::steady_clock::time_point last_warn_tp{};
};

SwapMonitorState &swap_monitor_state() noexcept {
  static SwapMonitorState st;
  return st;
}

double swap_warn_pct_threshold() noexcept {
  static const double pct = []() noexcept -> double {
    const char *env = std::getenv("ENZO_VRAM_SWAP_WARN_PCT");
    if (env != nullptr && env[0] != '\0') {
      if (std::strcmp(env, "off") == 0 || std::strcmp(env, "OFF") == 0) {
        return 0.0;
      }
      char *end = nullptr;
      const double v = std::strtod(env, &end);
      if (end != env && v >= 0.0) {
        return v;
      }
    }
    return 25.0;
  }();
  return pct;
}

double swap_warn_interval_s() noexcept {
  static const double sec = []() noexcept -> double {
    const char *env = std::getenv("ENZO_VRAM_SWAP_WARN_INTERVAL_S");
    if (env != nullptr && env[0] != '\0') {
      char *end = nullptr;
      const double v = std::strtod(env, &end);
      if (end != env && v >= 0.0) {
        return v;
      }
    }
    return 30.0;
  }();
  return sec;
}

AtomicPoolStats &atomic_stats() noexcept {
  static AtomicPoolStats s;
  return s;
}

inline void unregister_pinned_ptr([[maybe_unused]] void *ptr,
                                  [[maybe_unused]] std::size_t bytes) noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY) && \
    defined(__unix__)
  cuda_pin_runtime().unregister_host(ptr);
  atomic_stats().host_pinned_bytes.fetch_sub(static_cast<std::uint64_t>(bytes),
                                             std::memory_order_relaxed);
#endif
}

struct HostSlabRec {
  std::size_t bin = 0;
  bool pinned = false;
  bool pin_attempted = false;
  bool pinning_in_flight = false;
};

struct HostPoolState {
  std::mutex mtx;
  std::condition_variable pin_cv;
  std::map<std::size_t, std::vector<void *>> pinned_free_bins;
  std::map<std::size_t, std::vector<void *>> pageable_free_bins;
  std::unordered_map<const void *, HostSlabRec> live_slabs;
  std::size_t cached_bytes = 0;

  ~HostPoolState() { release_all_locked(/*unregister_cuda=*/false); }

  void release_all_locked(bool unregister_cuda) noexcept {
    for (auto &kv : pinned_free_bins) {
      const std::size_t b = kv.first;
      for (void *p : kv.second) {
        if (unregister_cuda) {
          unregister_pinned_ptr(p, b);
        }
        std::free(p);
      }
    }
    pinned_free_bins.clear();
    for (auto &kv : pageable_free_bins) {
      for (void *p : kv.second) {
        std::free(p);
      }
    }
    pageable_free_bins.clear();
    cached_bytes = 0;
  }
};

struct DevSlabRec {
  std::size_t bin = 0;
  bool from_arena = false;
  bool is_managed = false;
};

struct DevFreeEntry {
  void *ptr = nullptr;
  bool from_arena = false;
  bool is_managed = false;
};

struct DevArenaChunk {
  void *base = nullptr;
  std::size_t size = 0;
  std::size_t used = 0;
  std::size_t live_count = 0;
  int dev = -1;
};

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY)
inline constexpr std::size_t kDevArenaChunkBytes = 64ull * 1024ull * 1024ull;
inline constexpr std::size_t kDevArenaMaxSlabBytes = 8ull * 1024ull * 1024ull;
inline constexpr std::size_t kManagedArenaChunkBytes = 64ull * 1024ull * 1024ull;
inline constexpr std::size_t kManagedArenaMaxSlabBytes = 4ull * 1024ull * 1024ull;
#endif

inline constexpr std::size_t kLiveShards = 16;

struct LiveSlabShard {
  std::mutex mtx;
  std::unordered_map<void *, DevSlabRec> map;
};

inline std::size_t live_shard_index(const void *p) noexcept {
  const std::uintptr_t h = reinterpret_cast<std::uintptr_t>(p) >> 12;
  return (h ^ (h >> 4) ^ (h >> 8)) & (kLiveShards - 1);
}

struct DevicePoolState {
  // Independent locks: never nest native_mtx, managed_mtx, or live_shards[i].mtx.
  std::mutex native_mtx;
  std::map<std::pair<int, std::size_t>, std::vector<DevFreeEntry>> free_bins;
  std::vector<DevArenaChunk> arena_chunks;
  std::size_t arena_total_bytes = 0;
  std::size_t native_cached_bytes = 0;

  std::mutex managed_mtx;
  std::map<std::pair<int, std::size_t>, std::vector<DevFreeEntry>> managed_free_bins;
  std::vector<DevArenaChunk> managed_arena_chunks;
  std::size_t managed_arena_total_bytes = 0;
  std::size_t managed_cached_bytes = 0;

  LiveSlabShard live_shards[kLiveShards];

  ~DevicePoolState() {
    release_native_locked(/*release_arenas=*/true);
    release_managed_locked(/*release_arenas=*/true, /*free_managed_cuda=*/false);
  }

  static bool ptr_in_idle_arena(const std::vector<DevArenaChunk> &chunks, void *p) noexcept {
    for (const DevArenaChunk &ch : chunks) {
      if (ch.live_count == 0 && ch.base != nullptr) {
        const auto *base_b = static_cast<const std::uint8_t *>(ch.base);
        const auto *p_b = static_cast<const std::uint8_t *>(p);
        if (p_b >= base_b && p_b < base_b + ch.size) {
          return true;
        }
      }
    }
    return false;
  }

  void release_managed_locked(bool release_arenas = false,
                              [[maybe_unused]] bool free_managed_cuda = true) noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    [[maybe_unused]] bool freed_any = false;
    for (auto &kv : managed_free_bins) {
      const std::size_t bin = kv.first.second;
      auto &vec = kv.second;
      std::size_t dst = 0;
      for (std::size_t i = 0; i < vec.size(); ++i) {
        if (!vec[i].from_arena) {
#if !defined(ENZO_OMP_UNIFIED_MEMORY) && defined(__unix__)
          if (free_managed_cuda) {
            cuda_pin_runtime().free_managed(vec[i].ptr);
            freed_any = true;
          }
#endif
          managed_cached_bytes -= bin;
        } else if (!release_arenas && !ptr_in_idle_arena(managed_arena_chunks, vec[i].ptr)) {
          vec[dst++] = vec[i];
        } else {
          managed_cached_bytes -= bin;
        }
      }
      vec.resize(dst);
    }
    if (release_arenas) {
      managed_free_bins.clear();
      managed_cached_bytes = 0;
      for (const DevArenaChunk &ch : managed_arena_chunks) {
        if (ch.base != nullptr) {
#if !defined(ENZO_OMP_UNIFIED_MEMORY) && defined(__unix__)
          if (free_managed_cuda) {
            cuda_pin_runtime().free_managed(ch.base);
            freed_any = true;
          }
#endif
        }
      }
      managed_arena_chunks.clear();
      managed_arena_total_bytes = 0;
    } else {
      std::size_t dst = 0;
      for (std::size_t i = 0; i < managed_arena_chunks.size(); ++i) {
        if (managed_arena_chunks[i].live_count == 0 && managed_arena_chunks[i].base != nullptr) {
#if !defined(ENZO_OMP_UNIFIED_MEMORY) && defined(__unix__)
          if (free_managed_cuda) {
            cuda_pin_runtime().free_managed(managed_arena_chunks[i].base);
            freed_any = true;
          }
#endif
          managed_arena_total_bytes -= managed_arena_chunks[i].size;
        } else {
          managed_arena_chunks[dst++] = managed_arena_chunks[i];
        }
      }
      managed_arena_chunks.resize(dst);
    }
#if !defined(ENZO_OMP_UNIFIED_MEMORY) && defined(__unix__)
    if (freed_any) {
      cuda_pin_runtime().invalidate_vram_cache();
    }
#endif
#else
    if (release_arenas) {
      managed_free_bins.clear();
      managed_arena_chunks.clear();
      managed_arena_total_bytes = 0;
      managed_cached_bytes = 0;
    }
#endif
  }

  void release_native_locked(bool release_arenas = false) noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    [[maybe_unused]] bool freed_any = false;
    for (auto &kv : free_bins) {
      const int dev = kv.first.first;
      const std::size_t bin = kv.first.second;
      auto &vec = kv.second;
      std::size_t dst = 0;
      for (std::size_t i = 0; i < vec.size(); ++i) {
        if (!vec[i].from_arena) {
          omp_target_free(vec[i].ptr, dev);
          freed_any = true;
          native_cached_bytes -= bin;
        } else if (!release_arenas && !ptr_in_idle_arena(arena_chunks, vec[i].ptr)) {
          vec[dst++] = vec[i];
        } else {
          native_cached_bytes -= bin;
        }
      }
      vec.resize(dst);
    }
    if (release_arenas) {
      free_bins.clear();
      native_cached_bytes = 0;
      for (const DevArenaChunk &ch : arena_chunks) {
        if (ch.base != nullptr) {
          omp_target_free(ch.base, ch.dev);
          freed_any = true;
        }
      }
      arena_chunks.clear();
      arena_total_bytes = 0;
    } else {
      std::size_t dst = 0;
      for (std::size_t i = 0; i < arena_chunks.size(); ++i) {
        if (arena_chunks[i].live_count == 0 && arena_chunks[i].base != nullptr) {
          omp_target_free(arena_chunks[i].base, arena_chunks[i].dev);
          freed_any = true;
          arena_total_bytes -= arena_chunks[i].size;
        } else {
          arena_chunks[dst++] = arena_chunks[i];
        }
      }
      arena_chunks.resize(dst);
    }
#if !defined(ENZO_OMP_UNIFIED_MEMORY) && defined(__unix__)
    if (freed_any) {
      cuda_pin_runtime().invalidate_vram_cache();
    }
#endif
#else
    if (release_arenas) {
      free_bins.clear();
      arena_chunks.clear();
      arena_total_bytes = 0;
      native_cached_bytes = 0;
    }
#endif
  }

  std::size_t total_cached_bytes() noexcept {
    std::size_t tot = 0;
    {
      std::lock_guard<std::mutex> lock(native_mtx);
      tot += native_cached_bytes;
    }
    {
      std::lock_guard<std::mutex> lock(managed_mtx);
      tot += managed_cached_bytes;
    }
    return tot;
  }

  void insert_live(void *ptr, DevSlabRec rec) {
    LiveSlabShard &sh = live_shards[live_shard_index(ptr)];
    std::lock_guard<std::mutex> lock(sh.mtx);
    sh.map[ptr] = rec;
  }

  bool erase_live(void *ptr, DevSlabRec &out) noexcept {
    LiveSlabShard &sh = live_shards[live_shard_index(ptr)];
    std::lock_guard<std::mutex> lock(sh.mtx);
    auto it = sh.map.find(ptr);
    if (it == sh.map.end()) {
      return false;
    }
    out = it->second;
    sh.map.erase(it);
    return true;
  }

  bool is_live_managed(const void *ptr) noexcept {
    LiveSlabShard &sh = live_shards[live_shard_index(ptr)];
    std::lock_guard<std::mutex> lock(sh.mtx);
    auto it = sh.map.find(const_cast<void *>(ptr));
    return (it != sh.map.end()) && it->second.is_managed;
  }
};

struct StagingSlot {
  void *h_ptr = nullptr;
  void *d_ptr = nullptr;
  std::size_t cap = 0;
  int dev = -1;
  bool pinned = false;
  bool in_use = false;
};

struct StagingPoolState {
  std::mutex mtx;
  std::vector<StagingSlot> slots;

  ~StagingPoolState() { release_all(/*unregister_cuda=*/false); }

  void release_all(bool unregister_cuda) noexcept {
    std::lock_guard<std::mutex> lock(mtx);
    for (StagingSlot &sl : slots) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY)
      if (sl.d_ptr != nullptr && sl.d_ptr != sl.h_ptr) {
        omp_target_free(sl.d_ptr, sl.dev);
      }
#endif
      if (sl.h_ptr != nullptr) {
        if (sl.pinned && unregister_cuda) {
          unregister_pinned_ptr(sl.h_ptr, sl.cap);
        }
        std::free(sl.h_ptr);
      }
      sl = StagingSlot{};
    }
    slots.clear();
  }
};

HostPoolState &host_pool() noexcept {
  static HostPoolState p;
  return p;
}

DevicePoolState &device_pool_state() noexcept {
  static DevicePoolState p;
  return p;
}

StagingPoolState &staging_pool() noexcept {
  static StagingPoolState p;
  return p;
}

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
thread_local std::vector<std::pair<void *, std::size_t>> *tls_batch_zero = nullptr;
thread_local std::vector<ScopedBatchH2D::Item> *tls_batch_h2d = nullptr;

struct ZeroSlabDesc {
  void *ptr;
  std::size_t bytes;
  std::size_t word_offset;
  std::size_t n_words;
};
#endif

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY) && \
    defined(__unix__)
bool is_host_slab_pinned(const void *h_ptr) noexcept {
  if (h_ptr == nullptr) {
    return false;
  }
  HostPoolState &pool = host_pool();
  std::lock_guard<std::mutex> lock(pool.mtx);
  auto it = pool.live_slabs.find(h_ptr);
  return (it != pool.live_slabs.end()) && it->second.pinned;
}
#endif

void maybe_pin_host_slab([[maybe_unused]] const void *h_ptr,
                         [[maybe_unused]] std::size_t xfer_bytes) noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY) && \
    defined(__unix__)
  if (h_ptr == nullptr || xfer_bytes < kHostPageBytes) {
    return;
  }
  const std::size_t pin_cap = pinned_host_pool_max_bytes();
  if (pin_cap == 0 || !enzo::target::gpu_active() ||
      enzo::target::device_mode() == enzo::target::DeviceMode::kHostTargetTest) {
    return;
  }

  HostPoolState &pool = host_pool();
  std::size_t reg_bytes = 0;
  {
    std::lock_guard<std::mutex> lock(pool.mtx);
    auto it = pool.live_slabs.find(h_ptr);
    if (it == pool.live_slabs.end() || it->second.pinned || it->second.pin_attempted) {
      return;
    }
    reg_bytes = it->second.bin;
    if (reg_bytes < kHostPageBytes || (reg_bytes % kHostPageBytes) != 0) {
      it->second.pin_attempted = true;
      return;
    }
    const std::uint64_t cur_pin = atomic_stats().host_pinned_bytes.load(std::memory_order_relaxed);
    if (cur_pin + static_cast<std::uint64_t>(reg_bytes) > static_cast<std::uint64_t>(pin_cap)) {
      return;
    }
    it->second.pin_attempted = true;
    it->second.pinning_in_flight = true;
  }

  const bool ok = cuda_pin_runtime().register_host(const_cast<void *>(h_ptr), reg_bytes);
  bool kept = false;
  {
    std::lock_guard<std::mutex> lock(pool.mtx);
    auto it = pool.live_slabs.find(h_ptr);
    if (it != pool.live_slabs.end()) {
      it->second.pinning_in_flight = false;
      if (ok) {
        it->second.pinned = true;
        kept = true;
      }
    }
  }
  pool.pin_cv.notify_all();
  if (ok) {
    if (kept) {
      AtomicPoolStats &st = atomic_stats();
      const std::uint64_t cur =
          st.host_pinned_bytes.fetch_add(static_cast<std::uint64_t>(reg_bytes),
                                         std::memory_order_relaxed) +
          static_cast<std::uint64_t>(reg_bytes);
      update_peak(st.host_pinned_peak_bytes, cur);
      st.host_pin_registrations.fetch_add(1, std::memory_order_relaxed);
    } else {
      cuda_pin_runtime().unregister_host(const_cast<void *>(h_ptr));
    }
  }
#endif
}

void memcpy_h2d_impl([[maybe_unused]] void *d_dst, [[maybe_unused]] const void *h_src,
                     [[maybe_unused]] std::size_t bytes, [[maybe_unused]] int level,
                     [[maybe_unused]] enzo::target::FieldGroupIndex group,
                     [[maybe_unused]] bool try_pin) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (bytes == 0 || d_dst == nullptr || h_src == nullptr) {
    return;
  }
  if (d_dst == h_src) {
    return;
  }
  if (enzo::target::unified_memory_compiled()) {
    std::memmove(d_dst, h_src, bytes);
    return;
  }
  if (tls_batch_h2d != nullptr) {
    tls_batch_h2d->push_back(ScopedBatchH2D::Item{d_dst, h_src, bytes, level, group});
    return;
  }
  const auto t0 = std::chrono::steady_clock::now();
  bool done_via_bounce = false;
#if !defined(ENZO_OMP_UNIFIED_MEMORY) && defined(__unix__)
  if (bytes >= 65536u && try_pin && !is_host_slab_pinned(h_src)) {
    const CudaPinRuntime::BounceH2DReq req{d_dst, h_src, bytes, false};
    done_via_bounce = cuda_pin_runtime().async_h2d_batch(&req, 1);
  }
#endif
  if (!done_via_bounce) {
    const int rc = omp_target_memcpy(d_dst, const_cast<void *>(h_src), bytes, 0, 0,
                                     enzo::target::target_device(), enzo::target::host_device());
    if (rc != 0) {
      ENZO_VFAIL("EnzoDevicePool::memcpy_h2d failed (rc={}, bytes={}).\n", rc, bytes);
    }
  }
  const auto dt_ns =
      std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t0)
          .count();
  AtomicPoolStats &st = atomic_stats();
  st.h2d_bytes.fetch_add(static_cast<std::uint64_t>(bytes), std::memory_order_relaxed);
  st.h2d_calls.fetch_add(1, std::memory_order_relaxed);
  if (dt_ns > 0) {
    st.h2d_ns.fetch_add(static_cast<std::uint64_t>(dt_ns), std::memory_order_relaxed);
  }
  const std::size_t g = group_slot(group);
  st.groups[g].h2d_bytes.fetch_add(static_cast<std::uint64_t>(bytes), std::memory_order_relaxed);
  st.groups[g].h2d_calls.fetch_add(1, std::memory_order_relaxed);
  if (enzo_omp::profile_enabled()) {
    enzo_omp::profile_add(enzo_omp::PROF_DEV_H2D, level, static_cast<double>(dt_ns) * 1e-9);
    enzo_omp::profile_add_bytes(enzo_omp::PROF_DEV_H2D, bytes);
  }
#endif
}

void memcpy_d2h_impl([[maybe_unused]] void *h_dst, [[maybe_unused]] const void *d_src,
                     [[maybe_unused]] std::size_t bytes, [[maybe_unused]] int level,
                     [[maybe_unused]] enzo::target::FieldGroupIndex group,
                     [[maybe_unused]] bool try_pin) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (bytes == 0 || h_dst == nullptr || d_src == nullptr) {
    return;
  }
  if (h_dst == d_src) {
    return;
  }
  if (enzo::target::unified_memory_compiled()) {
    std::memmove(h_dst, d_src, bytes);
    return;
  }
  const auto t0 = std::chrono::steady_clock::now();
  bool done_via_bounce = false;
#if !defined(ENZO_OMP_UNIFIED_MEMORY) && defined(__unix__)
  if (try_pin && bytes >= 65536u && !is_host_slab_pinned(h_dst)) {
    done_via_bounce = cuda_pin_runtime().async_d2h_bounce(h_dst, d_src, bytes);
  }
#endif
  if (!done_via_bounce) {
    const int rc = omp_target_memcpy(h_dst, const_cast<void *>(d_src), bytes, 0, 0,
                                     enzo::target::host_device(), enzo::target::target_device());
    if (rc != 0) {
      ENZO_VFAIL("EnzoDevicePool::memcpy_d2h failed (rc={}, bytes={}).\n", rc, bytes);
    }
  }
  const auto dt_ns =
      std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t0)
          .count();
  AtomicPoolStats &st = atomic_stats();
  st.d2h_bytes.fetch_add(static_cast<std::uint64_t>(bytes), std::memory_order_relaxed);
  st.d2h_calls.fetch_add(1, std::memory_order_relaxed);
  if (dt_ns > 0) {
    st.d2h_ns.fetch_add(static_cast<std::uint64_t>(dt_ns), std::memory_order_relaxed);
  }
  const std::size_t g = group_slot(group);
  st.groups[g].d2h_bytes.fetch_add(static_cast<std::uint64_t>(bytes), std::memory_order_relaxed);
  st.groups[g].d2h_calls.fetch_add(1, std::memory_order_relaxed);
  if (enzo_omp::profile_enabled()) {
    enzo_omp::profile_add(enzo_omp::PROF_DEV_D2H, level, static_cast<double>(dt_ns) * 1e-9);
    enzo_omp::profile_add_bytes(enzo_omp::PROF_DEV_D2H, bytes);
  }
#endif
}

}  // namespace

PoolStats stats() noexcept {
  const AtomicPoolStats &s = atomic_stats();
  PoolStats out;
  out.h2d_bytes = s.h2d_bytes.load(std::memory_order_relaxed);
  out.h2d_calls = s.h2d_calls.load(std::memory_order_relaxed);
  out.h2d_time_s = static_cast<double>(s.h2d_ns.load(std::memory_order_relaxed)) * 1e-9;
  out.d2h_bytes = s.d2h_bytes.load(std::memory_order_relaxed);
  out.d2h_calls = s.d2h_calls.load(std::memory_order_relaxed);
  out.d2h_time_s = static_cast<double>(s.d2h_ns.load(std::memory_order_relaxed)) * 1e-9;
  out.d2d_bytes = s.d2d_bytes.load(std::memory_order_relaxed);
  out.d2d_calls = s.d2d_calls.load(std::memory_order_relaxed);
  out.d2d_time_s = static_cast<double>(s.d2d_ns.load(std::memory_order_relaxed)) * 1e-9;
  out.host_pool_hits = s.host_pool_hits.load(std::memory_order_relaxed);
  out.host_pool_misses = s.host_pool_misses.load(std::memory_order_relaxed);
  out.dev_pool_hits = s.dev_pool_hits.load(std::memory_order_relaxed);
  out.dev_pool_misses = s.dev_pool_misses.load(std::memory_order_relaxed);
  out.host_live_bytes = s.host_live_bytes.load(std::memory_order_relaxed);
  out.host_peak_bytes = s.host_peak_bytes.load(std::memory_order_relaxed);
  out.dev_live_bytes = s.dev_live_bytes.load(std::memory_order_relaxed);
  out.dev_peak_bytes = s.dev_peak_bytes.load(std::memory_order_relaxed);
  out.host_pinned_bytes = s.host_pinned_bytes.load(std::memory_order_relaxed);
  out.host_pinned_peak_bytes = s.host_pinned_peak_bytes.load(std::memory_order_relaxed);
  out.host_pin_registrations = s.host_pin_registrations.load(std::memory_order_relaxed);
  out.dev_managed_fallbacks = s.dev_managed_fallbacks.load(std::memory_order_relaxed);
  out.dev_managed_fallback_bytes = s.dev_managed_fallback_bytes.load(std::memory_order_relaxed);
  out.pressure_eviction_count = s.pressure_eviction_count.load(std::memory_order_relaxed);
  out.pressure_eviction_bytes = s.pressure_eviction_bytes.load(std::memory_order_relaxed);
  for (std::size_t g = 0; g < kNumTransferGroups; ++g) {
    out.groups[g].h2d_bytes = s.groups[g].h2d_bytes.load(std::memory_order_relaxed);
    out.groups[g].h2d_calls = s.groups[g].h2d_calls.load(std::memory_order_relaxed);
    out.groups[g].d2h_bytes = s.groups[g].d2h_bytes.load(std::memory_order_relaxed);
    out.groups[g].d2h_calls = s.groups[g].d2h_calls.load(std::memory_order_relaxed);
  }
  {
    HostPoolState &hp = host_pool();
    std::lock_guard<std::mutex> lock(hp.mtx);
    out.host_cached_bytes = static_cast<std::uint64_t>(hp.cached_bytes);
  }
  {
    out.dev_cached_bytes = static_cast<std::uint64_t>(device_pool_state().total_cached_bytes());
  }
  return out;
}

std::size_t compute_adaptive_pool_cap(std::size_t free_bytes, std::size_t total_bytes) noexcept {
  if (total_bytes == 0) {
    return 4096ull * kMiB;
  }
  const std::size_t ten_pct =
      std::clamp<std::size_t>(total_bytes / 10u, 256ull * kMiB, 8192ull * kMiB);
  const std::size_t half_free = free_bytes / 2u;
  const std::size_t raw = std::min(ten_pct, half_free);
  const std::size_t floored =
      std::max<std::size_t>(raw, std::min<std::size_t>(64ull * kMiB, half_free));
  return (floored / kMiB) * kMiB;
}

std::size_t compute_evict_low_water_bytes(std::size_t total_bytes,
                                          long long env_low_water_mb) noexcept {
  if (env_low_water_mb >= 0) {
    return static_cast<std::size_t>(env_low_water_mb) * kMiB;
  }
  return std::clamp<std::size_t>(total_bytes / 5u, 256ull * kMiB, 12288ull * kMiB);
}

std::size_t compute_evict_high_water_bytes(std::size_t total_bytes,
                                           long long env_low_water_mb) noexcept {
  const std::size_t low = compute_evict_low_water_bytes(total_bytes, env_low_water_mb);
  const std::size_t forty_pct = (total_bytes * 2u) / 5u;
  return std::max(low + (low / 2u), std::min(total_bytes, forty_pct));
}

bool should_pressure_evict_old_fields(int evict_mode, std::size_t free_bytes,
                                      std::size_t total_bytes, std::size_t resident_bytes,
                                      std::size_t min_level_bytes, bool vram_ok,
                                      long long env_low_water_mb, bool *evicting_state) noexcept {
  if (evict_mode == 0 || resident_bytes == 0) {
    if (evicting_state != nullptr) {
      *evicting_state = false;
    }
    return false;
  }
  if (evict_mode >= 2) {
    if (evicting_state != nullptr) {
      *evicting_state = true;
    }
    return true;
  }
  if (vram_ok && total_bytes > 0) {
    const std::size_t low_water = compute_evict_low_water_bytes(total_bytes, env_low_water_mb);
    const std::size_t high_water = compute_evict_high_water_bytes(total_bytes, env_low_water_mb);
    if (evicting_state != nullptr) {
      if (!*evicting_state && free_bytes < low_water) {
        *evicting_state = true;
      } else if (*evicting_state && free_bytes > high_water) {
        *evicting_state = false;
      }
      return *evicting_state;
    }
    return free_bytes < low_water;
  }
  return resident_bytes >= min_level_bytes;
}

bool query_vram_info(std::size_t *free_bytes, std::size_t *total_bytes) noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY) && \
    defined(__unix__)
  std::size_t fb = 0, tb = 0;
  if (!cuda_pin_runtime().query_vram_free(fb, tb)) {
    return false;
  }
  std::size_t expected_tot = 0;
  if (g_initial_vram_total_bytes.compare_exchange_strong(expected_tot, tb,
                                                         std::memory_order_acq_rel)) {
    g_initial_vram_free_bytes.store(fb, std::memory_order_release);
  }
  if (free_bytes != nullptr) {
    *free_bytes = fb;
  }
  if (total_bytes != nullptr) {
    *total_bytes = tb;
  }
  return true;
#else
  if (free_bytes != nullptr) {
    *free_bytes = 0;
  }
  if (total_bytes != nullptr) {
    *total_bytes = 0;
  }
  return false;
#endif
}

bool query_vram_info_cached([[maybe_unused]] std::size_t need_bytes, std::size_t *free_bytes,
                            std::size_t *total_bytes) noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY) && \
    defined(__unix__)
  std::size_t fb = 0, tb = 0;
  if (!cuda_pin_runtime().query_vram_free_cached(need_bytes, fb, tb)) {
    return false;
  }
  if (free_bytes != nullptr) {
    *free_bytes = fb;
  }
  if (total_bytes != nullptr) {
    *total_bytes = tb;
  }
  return true;
#else
  if (free_bytes != nullptr) {
    *free_bytes = 0;
  }
  if (total_bytes != nullptr) {
    *total_bytes = 0;
  }
  return false;
#endif
}

std::uint64_t vram_info_cached_call_count() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY) && \
    defined(__unix__)
  return cuda_pin_runtime().vram_cache.call_count();
#else
  return 0;
#endif
}

void record_pressure_eviction(std::size_t evicted_bytes) noexcept {
  if (evicted_bytes == 0) {
    return;
  }
  AtomicPoolStats &st = atomic_stats();
  st.pressure_eviction_count.fetch_add(1, std::memory_order_relaxed);
  st.pressure_eviction_bytes.fetch_add(static_cast<std::uint64_t>(evicted_bytes),
                                       std::memory_order_relaxed);
}

bool should_emit_swap_warning(const SwapWarningInputs &in) noexcept {
  if (in.warn_pct_threshold <= 0.0 && !in.final_summary) {
    return false;
  }
  const std::uint64_t win_bytes = in.win_h2d_bytes + in.win_d2h_bytes;
  const double win_xfer_s = in.win_h2d_s + in.win_d2h_s;
  const bool pct_hit =
      (in.warn_pct_threshold > 0.0 && (in.final_summary || in.window_wall_s >= 0.25) &&
       in.window_wall_s > 0.0 && win_bytes >= kMiB &&
       (100.0 * win_xfer_s / in.window_wall_s) >= in.warn_pct_threshold);
  const std::size_t usable_vram = (in.vram_info_valid && in.vram_initial_free_bytes > 0)
                                      ? in.vram_initial_free_bytes
                                      : (in.vram_info_valid ? in.vram_total_bytes : 0);
  const bool churn_hit =
      (usable_vram > 0 && win_bytes > 2u * static_cast<std::uint64_t>(usable_vram) &&
       in.win_evictions > 0);
  const bool uvm_hit = (in.win_managed_fallbacks > 0);
  return pct_hit || churn_hit || uvm_hit;
}

bool format_vram_swap_warning(const SwapWarningInputs &in, char *buf,
                              std::size_t buf_size) noexcept {
  if (buf == nullptr || buf_size == 0) {
    return false;
  }
  constexpr double kInvMiB = 1.0 / static_cast<double>(kMiB);
  constexpr double kInvGB = 1.0e-9;

  const std::uint64_t dev_tot = in.cum.dev_pool_hits + in.cum.dev_pool_misses;
  const double dev_hit_pct =
      (dev_tot > 0)
          ? (100.0 * static_cast<double>(in.cum.dev_pool_hits) / static_cast<double>(dev_tot))
          : 0.0;
  const double win_xfer_s = in.win_h2d_s + in.win_d2h_s;
  const double xfer_pct = (in.window_wall_s > 0.0) ? (100.0 * win_xfer_s / in.window_wall_s) : 0.0;
  const double est_slowdown =
      (in.window_wall_s > 0.0) ? (1.0 / std::max(1.0 - win_xfer_s / in.window_wall_s, 0.05)) : 1.0;
  const double win_h2d_gbs =
      (in.win_h2d_s > 0.0) ? (static_cast<double>(in.win_h2d_bytes) * kInvGB / in.win_h2d_s) : 0.0;
  const double win_d2h_gbs =
      (in.win_d2h_s > 0.0) ? (static_cast<double>(in.win_d2h_bytes) * kInvGB / in.win_d2h_s) : 0.0;

  // Identify top 3 swapping field groups in this window.
  struct GrpEntry {
    std::size_t idx = 0;
    std::uint64_t total_bytes = 0;
    std::uint64_t h2d_bytes = 0;
    std::uint64_t d2h_bytes = 0;
    std::uint64_t calls = 0;
  };
  std::array<GrpEntry, kNumTransferGroups> ranked{};
  for (std::size_t g = 0; g < kNumTransferGroups; ++g) {
    ranked[g] = {g, in.win_groups[g].h2d_bytes + in.win_groups[g].d2h_bytes,
                 in.win_groups[g].h2d_bytes, in.win_groups[g].d2h_bytes,
                 in.win_groups[g].h2d_calls + in.win_groups[g].d2h_calls};
  }
  std::sort(ranked.begin(), ranked.end(),
            [](const GrpEntry &a, const GrpEntry &b) { return a.total_bytes > b.total_bytes; });

  char top_grp_buf[256];
  std::size_t tg_off = 0;
  top_grp_buf[0] = '\0';
  for (int k = 0; k < 3; ++k) {
    if (ranked[k].total_bytes == 0 || tg_off >= sizeof(top_grp_buf)) {
      break;
    }
    const int n = std::snprintf(top_grp_buf + tg_off, sizeof(top_grp_buf) - tg_off,
                                "%s%s(%.1f MiB, %llu calls)", (k > 0) ? ", " : "",
                                kTransferGroupNames[ranked[k].idx],
                                static_cast<double>(ranked[k].total_bytes) * kInvMiB,
                                static_cast<unsigned long long>(ranked[k].calls));
    if (n <= 0) {
      break;
    }
    tg_off += std::min<std::size_t>(static_cast<std::size_t>(n), sizeof(top_grp_buf) - tg_off - 1);
  }
  if (tg_off == 0) {
    std::snprintf(top_grp_buf, sizeof(top_grp_buf), "none");
  }

  const std::size_t os_reserved = (in.vram_info_valid && in.vram_initial_free_bytes > 0 &&
                                   in.vram_total_bytes >= in.vram_initial_free_bytes)
                                      ? (in.vram_total_bytes - in.vram_initial_free_bytes)
                                      : 0;
  const char *tag = in.final_summary ? "FINAL" : "WINDOW";
  std::size_t off = 0;
  auto append = [&](const char *fmt, ...) {
    if (off >= buf_size) {
      return;
    }
    va_list args;
    va_start(args, fmt);
    const int n = std::vsnprintf(buf + off, buf_size - off, fmt, args);
    va_end(args);
    if (n > 0) {
      off += std::min<std::size_t>(static_cast<std::size_t>(n), buf_size - off - 1);
    }
  };

  append("[OMP_GPU_WARN] Rank %d excessive host-device swapping detected (%s, wall=%.3f s):\n",
         in.mpi_rank, tag, in.window_wall_s);
  if (in.vram_info_valid) {
    append(
        "  [1/3 Memory] VRAM total=%.1f MiB, free=%.1f MiB, os/display_reserved=%.1f MiB | "
        "DevPool live=%.1f MiB, cached=%.1f MiB, peak=%.1f MiB (%.1f%% hit) | "
        "ManagedFallback=%llu (%.1f MiB)\n",
        static_cast<double>(in.vram_total_bytes) * kInvMiB,
        static_cast<double>(in.vram_free_bytes) * kInvMiB,
        static_cast<double>(os_reserved) * kInvMiB,
        static_cast<double>(in.cum.dev_live_bytes) * kInvMiB,
        static_cast<double>(in.cum.dev_cached_bytes) * kInvMiB,
        static_cast<double>(in.cum.dev_peak_bytes) * kInvMiB, dev_hit_pct,
        static_cast<unsigned long long>(in.cum.dev_managed_fallbacks),
        static_cast<double>(in.cum.dev_managed_fallback_bytes) * kInvMiB);
  } else {
    append(
        "  [1/3 Memory] VRAM info unavailable | "
        "DevPool live=%.1f MiB, cached=%.1f MiB, peak=%.1f MiB (%.1f%% hit) | "
        "ManagedFallback=%llu (%.1f MiB)\n",
        static_cast<double>(in.cum.dev_live_bytes) * kInvMiB,
        static_cast<double>(in.cum.dev_cached_bytes) * kInvMiB,
        static_cast<double>(in.cum.dev_peak_bytes) * kInvMiB, dev_hit_pct,
        static_cast<unsigned long long>(in.cum.dev_managed_fallbacks),
        static_cast<double>(in.cum.dev_managed_fallback_bytes) * kInvMiB);
  }
  if (in.host_mem_valid) {
    append(
        "               HostPool live=%.1f MiB, peak=%.1f MiB | PinnedHost peak=%.1f MiB | "
        "NodeRAM used=%.1f / %.1f MiB (avail=%.1f MiB)\n",
        static_cast<double>(in.cum.host_live_bytes) * kInvMiB,
        static_cast<double>(in.cum.host_peak_bytes) * kInvMiB,
        static_cast<double>(in.cum.host_pinned_peak_bytes) * kInvMiB,
        static_cast<double>(in.host_total_bytes - in.host_avail_bytes) * kInvMiB,
        static_cast<double>(in.host_total_bytes) * kInvMiB,
        static_cast<double>(in.host_avail_bytes) * kInvMiB);
  } else {
    append("               HostPool live=%.1f MiB, peak=%.1f MiB | PinnedHost peak=%.1f MiB\n",
           static_cast<double>(in.cum.host_live_bytes) * kInvMiB,
           static_cast<double>(in.cum.host_peak_bytes) * kInvMiB,
           static_cast<double>(in.cum.host_pinned_peak_bytes) * kInvMiB);
  }
  append(
      "  [2/3 Traffic] Window H2D=%.2f MiB (%llu calls, %.1f ms, %.2f GB/s) | "
      "D2H=%.2f MiB (%llu calls, %.1f ms, %.2f GB/s) | Evictions=%llu (%.1f MiB)\n",
      static_cast<double>(in.win_h2d_bytes) * kInvMiB,
      static_cast<unsigned long long>(in.win_h2d_calls), in.win_h2d_s * 1e3, win_h2d_gbs,
      static_cast<double>(in.win_d2h_bytes) * kInvMiB,
      static_cast<unsigned long long>(in.win_d2h_calls), in.win_d2h_s * 1e3, win_d2h_gbs,
      static_cast<unsigned long long>(in.win_evictions),
      static_cast<double>(in.win_evict_bytes) * kInvMiB);
  append(
      "                Cumulative H2D=%.2f MiB (%llu calls) | D2H=%.2f MiB (%llu calls) | "
      "TopGroups: %s\n",
      static_cast<double>(in.cum.h2d_bytes) * kInvMiB,
      static_cast<unsigned long long>(in.cum.h2d_calls),
      static_cast<double>(in.cum.d2h_bytes) * kInvMiB,
      static_cast<unsigned long long>(in.cum.d2h_calls), top_grp_buf);
  append(
      "  [3/3 Impact] PCIe share=%.1f%% (threshold=%.1f%%), est_slowdown=%.2fx%s. "
      "Remediation: add GPUs/MPI ranks, or tune ENZO_VRAM_HEADROOM_MB / ENZO_EVICT_LOW_WATER_MB.\n",
      xfer_pct, in.warn_pct_threshold, est_slowdown,
      (in.win_managed_fallbacks > 0) ? " (+ UVM page-fault amplification)" : "");
  return off > 0;
}

bool check_vram_swap_warning(double window_wall_s, bool final_summary, int mpi_rank) noexcept {
  if (!enzo::target::gpu_active() && !final_summary) {
    return false;
  }
  const PoolStats cur = stats();
  SwapMonitorState &ms = swap_monitor_state();
  SwapWarningInputs in;
  in.mpi_rank = mpi_rank;
  in.final_summary = final_summary;
  in.window_wall_s = window_wall_s;
  in.warn_pct_threshold = swap_warn_pct_threshold();
  in.cum = cur;

  {
    std::lock_guard<std::mutex> lock(ms.mtx);
    if (final_summary) {
      in.win_h2d_bytes = cur.h2d_bytes;
      in.win_h2d_calls = cur.h2d_calls;
      in.win_h2d_s = cur.h2d_time_s;
      in.win_d2h_bytes = cur.d2h_bytes;
      in.win_d2h_calls = cur.d2h_calls;
      in.win_d2h_s = cur.d2h_time_s;
      in.win_evictions = cur.pressure_eviction_count;
      in.win_evict_bytes = cur.pressure_eviction_bytes;
      in.win_managed_fallbacks = cur.dev_managed_fallbacks;
      in.win_groups = cur.groups;
    } else {
      in.win_h2d_bytes = cur.h2d_bytes - ms.prev_h2d_bytes;
      in.win_h2d_calls = cur.h2d_calls - ms.prev_h2d_calls;
      in.win_h2d_s = std::max(0.0, cur.h2d_time_s - ms.prev_h2d_s);
      in.win_d2h_bytes = cur.d2h_bytes - ms.prev_d2h_bytes;
      in.win_d2h_calls = cur.d2h_calls - ms.prev_d2h_calls;
      in.win_d2h_s = std::max(0.0, cur.d2h_time_s - ms.prev_d2h_s);
      in.win_evictions = cur.pressure_eviction_count - ms.prev_evictions;
      in.win_evict_bytes = cur.pressure_eviction_bytes - ms.prev_evict_bytes;
      in.win_managed_fallbacks = cur.dev_managed_fallbacks - ms.prev_managed_fallbacks;
      for (std::size_t g = 0; g < kNumTransferGroups; ++g) {
        in.win_groups[g].h2d_bytes = cur.groups[g].h2d_bytes - ms.prev_groups[g].h2d_bytes;
        in.win_groups[g].h2d_calls = cur.groups[g].h2d_calls - ms.prev_groups[g].h2d_calls;
        in.win_groups[g].d2h_bytes = cur.groups[g].d2h_bytes - ms.prev_groups[g].d2h_bytes;
        in.win_groups[g].d2h_calls = cur.groups[g].d2h_calls - ms.prev_groups[g].d2h_calls;
      }
      ms.prev_h2d_bytes = cur.h2d_bytes;
      ms.prev_h2d_calls = cur.h2d_calls;
      ms.prev_h2d_s = cur.h2d_time_s;
      ms.prev_d2h_bytes = cur.d2h_bytes;
      ms.prev_d2h_calls = cur.d2h_calls;
      ms.prev_d2h_s = cur.d2h_time_s;
      ms.prev_evictions = cur.pressure_eviction_count;
      ms.prev_evict_bytes = cur.pressure_eviction_bytes;
      ms.prev_managed_fallbacks = cur.dev_managed_fallbacks;
      ms.prev_groups = cur.groups;
    }
  }

  std::size_t vfree = 0, vtot = 0;
  in.vram_info_valid = query_vram_info(&vfree, &vtot);
  in.vram_free_bytes = vfree;
  in.vram_total_bytes = vtot;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY)
  in.vram_initial_free_bytes = g_initial_vram_free_bytes.load(std::memory_order_acquire);
#endif
  in.host_mem_valid = read_host_meminfo(in.host_total_bytes, in.host_avail_bytes);

  if (!should_emit_swap_warning(in)) {
    return false;
  }

  if (!final_summary) {
    const double min_interval = swap_warn_interval_s();
    const auto now = std::chrono::steady_clock::now();
    std::lock_guard<std::mutex> lock(ms.mtx);
    if (ms.has_emitted_mid_run && min_interval > 0.0) {
      const double elapsed = std::chrono::duration<double>(now - ms.last_warn_tp).count();
      if (elapsed < min_interval) {
        return false;
      }
    }
    ms.has_emitted_mid_run = true;
    ms.last_warn_tp = now;
  }

  char buf[2048];
  if (format_vram_swap_warning(in, buf, sizeof(buf))) {
    std::fputs(buf, stderr);
    std::fflush(stderr);
    return true;
  }
  return false;
}

void reset_stats() noexcept {
  AtomicPoolStats &s = atomic_stats();
  s.h2d_bytes.store(0, std::memory_order_relaxed);
  s.h2d_calls.store(0, std::memory_order_relaxed);
  s.h2d_ns.store(0, std::memory_order_relaxed);
  s.d2h_bytes.store(0, std::memory_order_relaxed);
  s.d2h_calls.store(0, std::memory_order_relaxed);
  s.d2h_ns.store(0, std::memory_order_relaxed);
  s.d2d_bytes.store(0, std::memory_order_relaxed);
  s.d2d_calls.store(0, std::memory_order_relaxed);
  s.d2d_ns.store(0, std::memory_order_relaxed);
  s.host_pool_hits.store(0, std::memory_order_relaxed);
  s.host_pool_misses.store(0, std::memory_order_relaxed);
  s.dev_pool_hits.store(0, std::memory_order_relaxed);
  s.dev_pool_misses.store(0, std::memory_order_relaxed);
  s.host_peak_bytes.store(s.host_live_bytes.load(std::memory_order_relaxed),
                          std::memory_order_relaxed);
  s.dev_peak_bytes.store(s.dev_live_bytes.load(std::memory_order_relaxed),
                         std::memory_order_relaxed);
  s.host_pinned_peak_bytes.store(s.host_pinned_bytes.load(std::memory_order_relaxed),
                                 std::memory_order_relaxed);
  s.host_pin_registrations.store(0, std::memory_order_relaxed);
  s.dev_managed_fallbacks.store(0, std::memory_order_relaxed);
  s.dev_managed_fallback_bytes.store(0, std::memory_order_relaxed);
  s.pressure_eviction_count.store(0, std::memory_order_relaxed);
  s.pressure_eviction_bytes.store(0, std::memory_order_relaxed);
  for (std::size_t g = 0; g < kNumTransferGroups; ++g) {
    s.groups[g].h2d_bytes.store(0, std::memory_order_relaxed);
    s.groups[g].h2d_calls.store(0, std::memory_order_relaxed);
    s.groups[g].d2h_bytes.store(0, std::memory_order_relaxed);
    s.groups[g].d2h_calls.store(0, std::memory_order_relaxed);
  }
  {
    SwapMonitorState &ms = swap_monitor_state();
    std::lock_guard<std::mutex> lock(ms.mtx);
    ms.prev_h2d_bytes = 0;
    ms.prev_h2d_calls = 0;
    ms.prev_h2d_s = 0.0;
    ms.prev_d2h_bytes = 0;
    ms.prev_d2h_calls = 0;
    ms.prev_d2h_s = 0.0;
    ms.prev_evictions = 0;
    ms.prev_evict_bytes = 0;
    ms.prev_managed_fallbacks = 0;
    ms.prev_groups = {};
    ms.has_emitted_mid_run = false;
  }
}

void print_transfer_report(double total_wall_s) noexcept {
  const PoolStats s = stats();
  if (s.h2d_calls == 0 && s.d2h_calls == 0 && s.d2d_calls == 0 && s.dev_pool_misses == 0 &&
      s.dev_pool_hits == 0) {
    return;
  }
  constexpr double kInvMiB = 1.0 / (1024.0 * 1024.0);
  constexpr double kInvGB = 1.0e-9;
  const double h2d_mib = static_cast<double>(s.h2d_bytes) * kInvMiB;
  const double d2h_mib = static_cast<double>(s.d2h_bytes) * kInvMiB;
  const double d2d_mib = static_cast<double>(s.d2d_bytes) * kInvMiB;
  const double h2d_gbs =
      (s.h2d_time_s > 0.0) ? (static_cast<double>(s.h2d_bytes) * kInvGB / s.h2d_time_s) : 0.0;
  const double d2h_gbs =
      (s.d2h_time_s > 0.0) ? (static_cast<double>(s.d2h_bytes) * kInvGB / s.d2h_time_s) : 0.0;
  const double d2d_gbs =
      (s.d2d_time_s > 0.0) ? (static_cast<double>(s.d2d_bytes) * kInvGB / s.d2d_time_s) : 0.0;
  const double xfer_s = s.h2d_time_s + s.d2h_time_s;
  const double xfer_pct = (total_wall_s > 0.0) ? (100.0 * xfer_s / total_wall_s) : 0.0;

  const std::uint64_t dev_tot = s.dev_pool_hits + s.dev_pool_misses;
  const double dev_hit_pct =
      (dev_tot > 0) ? (100.0 * static_cast<double>(s.dev_pool_hits) / static_cast<double>(dev_tot))
                    : 0.0;
  const std::uint64_t host_tot = s.host_pool_hits + s.host_pool_misses;
  const double host_hit_pct =
      (host_tot > 0)
          ? (100.0 * static_cast<double>(s.host_pool_hits) / static_cast<double>(host_tot))
          : 0.0;

  std::printf(
      "[OMP_GPU_XFER] H2D: %8.3f MiB (%llu calls, %6.3f ms, %5.2f GB/s) | "
      "D2H: %8.3f MiB (%llu calls, %6.3f ms, %5.2f GB/s) | "
      "D2D: %8.3f MiB (%llu calls, %6.3f ms, %5.2f GB/s)\n",
      h2d_mib, static_cast<unsigned long long>(s.h2d_calls), s.h2d_time_s * 1e3, h2d_gbs, d2h_mib,
      static_cast<unsigned long long>(s.d2h_calls), s.d2h_time_s * 1e3, d2h_gbs, d2d_mib,
      static_cast<unsigned long long>(s.d2d_calls), s.d2d_time_s * 1e3, d2d_gbs);
  std::printf(
      "[OMP_GPU_POOL] DevPool: %llu hits / %llu misses (%.1f%% hit), PeakVRAM: %.2f MiB | "
      "HostPool: %llu hits / %llu misses (%.1f%% hit), PeakHost: %.2f MiB",
      static_cast<unsigned long long>(s.dev_pool_hits),
      static_cast<unsigned long long>(s.dev_pool_misses), dev_hit_pct,
      static_cast<double>(s.dev_peak_bytes) * kInvMiB,
      static_cast<unsigned long long>(s.host_pool_hits),
      static_cast<unsigned long long>(s.host_pool_misses), host_hit_pct,
      static_cast<double>(s.host_peak_bytes) * kInvMiB);
  if (s.host_pin_registrations > 0) {
    std::printf(" | PinnedHost: %.2f MiB (%llu regs)",
                static_cast<double>(s.host_pinned_peak_bytes) * kInvMiB,
                static_cast<unsigned long long>(s.host_pin_registrations));
  }
  const std::uint64_t mf = atomic_stats().dev_managed_fallbacks.load(std::memory_order_relaxed);
  if (mf > 0) {
    std::printf(" | ManagedFallback: %llu", static_cast<unsigned long long>(mf));
  }
  if (total_wall_s > 0.0) {
    std::printf(" | PCIe Share: %.2f%%", xfer_pct);
  }
  std::printf("\n");

  for (std::size_t g = 0; g < kNumTransferGroups; ++g) {
    if (s.groups[g].h2d_calls > 0 || s.groups[g].d2h_calls > 0) {
      std::printf(
          "[OMP_GPU_GRP]  %-12s H2D: %8.3f MiB (%6llu calls) | D2H: %8.3f MiB (%6llu calls)\n",
          kTransferGroupNames[g], static_cast<double>(s.groups[g].h2d_bytes) * kInvMiB,
          static_cast<unsigned long long>(s.groups[g].h2d_calls),
          static_cast<double>(s.groups[g].d2h_bytes) * kInvMiB,
          static_cast<unsigned long long>(s.groups[g].d2h_calls));
    }
  }
  std::fflush(stdout);
  if (total_wall_s > 0.0) {
    (void)check_vram_swap_warning(total_wall_s, /*final_summary=*/true, 0);
  }
}

std::size_t round_up_pool_bin(std::size_t bytes) noexcept {
  if (bytes == 0) {
    return 0;
  }
  // Every bin is a multiple of kHostPageBytes (4 KiB), ensuring exclusive OS
  // pages for CUDA host-memory registration and collapsing tiny bins (< 64 KiB)
  // into power-of-2 buckets for higher AMR slab reuse.
  if (bytes <= kHostPageBytes) {
    return kHostPageBytes;
  }
  if (bytes <= 65536) {
    std::size_t p2 = kHostPageBytes << 1;
    while (p2 < bytes) {
      p2 <<= 1;
    }
    return p2;
  }
  // Quarter-octave bins above 64 KiB (step >= 16 KiB, always page-aligned) cap
  // internal fragmentation at <= 25% while maintaining high reuse across AMR rebuilds.
  std::size_t p2 = 65536;
  while ((p2 << 1) != 0 && (p2 << 1) <= bytes) {
    p2 <<= 1;
  }
  const std::size_t step = p2 >> 2;
  return ((bytes + step - 1) / step) * step;
}

void *alloc_host_slab(std::size_t bytes) {
  if (bytes == 0) {
    return nullptr;
  }
  const std::size_t bin = round_up_pool_bin(bytes);
  const std::size_t max_reuse = bin + (bin >> 2);  // <= 1.25x best-fit reuse
  HostPoolState &pool = host_pool();
  {
    std::lock_guard<std::mutex> lock(pool.mtx);
    auto try_pop = [&](std::map<std::size_t, std::vector<void *>> &bins, bool is_pinned) -> void * {
      for (auto it = bins.lower_bound(bin); it != bins.end() && it->first <= max_reuse; ++it) {
        if (!it->second.empty()) {
          void *ptr = it->second.back();
          it->second.pop_back();
          const std::size_t actual_bin = it->first;
          pool.cached_bytes -= actual_bin;
          pool.live_slabs[ptr] = HostSlabRec{actual_bin, is_pinned, is_pinned};
          AtomicPoolStats &st = atomic_stats();
          st.host_pool_hits.fetch_add(1, std::memory_order_relaxed);
          const std::uint64_t live =
              st.host_live_bytes.fetch_add(static_cast<std::uint64_t>(actual_bin),
                                           std::memory_order_relaxed) +
              static_cast<std::uint64_t>(actual_bin);
          update_peak(st.host_peak_bytes, live);
          return ptr;
        }
      }
      return nullptr;
    };
    if (void *p = try_pop(pool.pinned_free_bins, true)) {
      return p;
    }
    if (void *p = try_pop(pool.pageable_free_bins, false)) {
      return p;
    }
  }

  void *ptr = nullptr;
  if (posix_memalign(&ptr, kHostPageBytes, bin) != 0 || ptr == nullptr) {
    trim_free_caches();
    if (posix_memalign(&ptr, kHostPageBytes, bin) != 0 || ptr == nullptr) {
      ENZO_VFAIL("EnzoDevicePool::alloc_host_slab failed for {} bytes (bin={}).\n", bytes, bin);
    }
  }
  {
    std::lock_guard<std::mutex> lock(pool.mtx);
    pool.live_slabs[ptr] = HostSlabRec{bin, false, false};
  }
  AtomicPoolStats &st = atomic_stats();
  st.host_pool_misses.fetch_add(1, std::memory_order_relaxed);
  const std::uint64_t live =
      st.host_live_bytes.fetch_add(static_cast<std::uint64_t>(bin), std::memory_order_relaxed) +
      static_cast<std::uint64_t>(bin);
  update_peak(st.host_peak_bytes, live);
  return ptr;
}

void free_host_slab(void *ptr, std::size_t bytes) noexcept {
  if (ptr == nullptr) {
    return;
  }
  if (bytes == 0) {
    std::free(ptr);
    return;
  }
  HostPoolState &pool = host_pool();
  std::size_t actual_bin = round_up_pool_bin(bytes);
  bool is_pinned = false;
  bool should_free = false;
  {
    std::unique_lock<std::mutex> lock(pool.mtx);
    pool.pin_cv.wait(lock, [&]() {
      auto cur = pool.live_slabs.find(ptr);
      return cur == pool.live_slabs.end() || !cur->second.pinning_in_flight;
    });
    auto it = pool.live_slabs.find(ptr);
    if (it != pool.live_slabs.end()) {
      actual_bin = it->second.bin;
      is_pinned = it->second.pinned;
      pool.live_slabs.erase(it);
    }
    atomic_stats().host_live_bytes.fetch_sub(static_cast<std::uint64_t>(actual_bin),
                                             std::memory_order_relaxed);
    const std::size_t host_cap = host_pool_max_cached_bytes();
    if (actual_bin <= host_cap / 2 && pool.cached_bytes + actual_bin <= host_cap) {
      auto &bins = is_pinned ? pool.pinned_free_bins : pool.pageable_free_bins;
      bins[actual_bin].push_back(ptr);
      pool.cached_bytes += actual_bin;
      return;
    }
    should_free = true;
  }
  if (should_free) {
    if (is_pinned) {
      unregister_pinned_ptr(ptr, actual_bin);
    }
    std::free(ptr);
  }
}

void pin_host_slab(const void *ptr) noexcept {
  maybe_pin_host_slab(ptr, kHostPageBytes);
}

void *alloc_device_slab([[maybe_unused]] std::size_t bytes) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY)
  if (bytes == 0 || !enzo::target::gpu_active()) {
    return nullptr;
  }
  const int dev = enzo::target::target_device();
  const std::size_t bin = round_up_pool_bin(bytes);
  const std::size_t max_reuse = bin + (bin >> 1);  // <= 1.5x best-fit reuse
#if defined(__unix__)
  const bool want_managed = force_managed_device_slabs();
#else
  const bool want_managed = false;
#endif
  DevicePoolState &pool = device_pool_state();

  // Shared bin/arena pop helper — releases bin mutex BEFORE insert_live (no nested locks).
  auto try_pop_pool = [&](std::mutex &mtx,
                          std::map<std::pair<int, std::size_t>, std::vector<DevFreeEntry>> &bins,
                          std::vector<DevArenaChunk> &arenas, std::size_t &cached_bytes,
                          std::size_t arena_max_slab, bool is_managed_flag) noexcept -> void * {
    void *found_ptr = nullptr;
    DevSlabRec found_rec{};
    {
      std::lock_guard<std::mutex> lock(mtx);
      for (auto it = bins.lower_bound({dev, bin});
           it != bins.end() && it->first.first == dev && it->first.second <= max_reuse; ++it) {
        if (!it->second.empty()) {
          const DevFreeEntry entry = it->second.back();
          it->second.pop_back();
          const std::size_t actual_bin = it->first.second;
          cached_bytes -= actual_bin;
          if (entry.from_arena) {
            for (DevArenaChunk &ch : arenas) {
              const auto *base_b = static_cast<const std::uint8_t *>(ch.base);
              const auto *p_b = static_cast<const std::uint8_t *>(entry.ptr);
              if (ch.base != nullptr && p_b >= base_b && p_b < base_b + ch.size) {
                ch.live_count++;
                break;
              }
            }
          }
          found_ptr = entry.ptr;
          found_rec = DevSlabRec{actual_bin, entry.from_arena, is_managed_flag};
          break;
        }
      }
      if (found_ptr == nullptr && bin <= arena_max_slab) {
        for (DevArenaChunk &ch : arenas) {
          if (ch.dev == dev && ch.used + bin <= ch.size) {
            void *ptr = static_cast<std::uint8_t *>(ch.base) + ch.used;
            ch.used += bin;
            ch.live_count++;
            found_ptr = ptr;
            found_rec = DevSlabRec{bin, true, is_managed_flag};
            break;
          }
        }
      }
    }
    if (found_ptr != nullptr) {
      pool.insert_live(found_ptr, found_rec);
      AtomicPoolStats &st = atomic_stats();
      st.dev_pool_hits.fetch_add(1, std::memory_order_relaxed);
      const std::uint64_t live =
          st.dev_live_bytes.fetch_add(static_cast<std::uint64_t>(found_rec.bin),
                                      std::memory_order_relaxed) +
          static_cast<std::uint64_t>(found_rec.bin);
      update_peak(st.dev_peak_bytes, live);
    }
    return found_ptr;
  };

  auto try_pop_managed = [&]() noexcept -> void * {
    return try_pop_pool(pool.managed_mtx, pool.managed_free_bins, pool.managed_arena_chunks,
                        pool.managed_cached_bytes, kManagedArenaMaxSlabBytes, true);
  };
  auto try_pop_native = [&]() noexcept -> void * {
    return try_pop_pool(pool.native_mtx, pool.free_bins, pool.arena_chunks,
                        pool.native_cached_bytes, kDevArenaMaxSlabBytes, false);
  };

  // Always prefer native VRAM bins when cached; only fall back to managed slabs
  // if explicitly requested or if native VRAM headroom check below fails.
  if (!want_managed) {
    if (void *np = try_pop_native()) {
      return np;
    }
  } else {
    if (void *mp = try_pop_managed()) {
      return mp;
    }
  }

  const bool prof = enzo_omp::profile_enabled();
  const double t0 = prof ? enzo_omp::profile_wtime() : 0.0;
  const std::size_t max_cached = device_pool_max_cached_bytes();
#if defined(__unix__)
  const std::size_t headroom = vram_headroom_bytes();
  auto has_vram_headroom = [&](std::size_t need) noexcept -> bool {
    if (headroom == 0) {
      return true;
    }
    std::size_t free_b = 0, total_b = 0;
    if (!cuda_pin_runtime().query_vram_free_cached(need, free_b, total_b)) {
      return true;
    }
    const std::size_t eff_headroom = std::min(headroom, total_b / 4u);
    const bool ok = (free_b >= need + eff_headroom);
    cuda_pin_runtime().vram_pressure_active.store(!ok, std::memory_order_relaxed);
    return ok;
  };
#else
  auto has_vram_headroom = [](std::size_t) noexcept -> bool { return true; };
#endif
  bool try_arena =
      (!want_managed && bin <= kDevArenaMaxSlabBytes && max_cached >= kDevArenaChunkBytes * 2);
  if (try_arena) {
    std::lock_guard<std::mutex> lock(pool.native_mtx);
    if (pool.arena_total_bytes + kDevArenaChunkBytes > (max_cached * 7u) / 8u) {
      try_arena = false;
    }
  }
  if (try_arena && !has_vram_headroom(kDevArenaChunkBytes)) {
    try_arena = false;
  }

  if (try_arena) {
    void *chunk_base = omp_target_alloc(kDevArenaChunkBytes, dev);
    if (chunk_base != nullptr) {
      void *d_ptr = chunk_base;
      {
        std::lock_guard<std::mutex> lock(pool.native_mtx);
        pool.arena_chunks.push_back(DevArenaChunk{chunk_base, kDevArenaChunkBytes, bin, 1, dev});
        pool.arena_total_bytes += kDevArenaChunkBytes;
      }
      pool.insert_live(d_ptr, DevSlabRec{bin, true, false});
      AtomicPoolStats &st = atomic_stats();
      st.dev_pool_misses.fetch_add(1, std::memory_order_relaxed);
      const std::uint64_t live =
          st.dev_live_bytes.fetch_add(static_cast<std::uint64_t>(bin), std::memory_order_relaxed) +
          static_cast<std::uint64_t>(bin);
      update_peak(st.dev_peak_bytes, live);
      if (prof) {
        enzo_omp::profile_add(enzo_omp::PROF_DEV_ALLOC, 0, enzo_omp::profile_wtime() - t0);
        enzo_omp::profile_add_bytes(enzo_omp::PROF_DEV_ALLOC, kDevArenaChunkBytes);
      }
      return d_ptr;
    }
  }

  void *d_ptr = nullptr;
  bool is_managed = false;
  bool from_managed_arena = false;
  bool spill_to_managed = want_managed;
#if defined(__unix__)
  if (!spill_to_managed && !has_vram_headroom(bin)) {
    {
      std::lock_guard<std::mutex> lock(pool.native_mtx);
      pool.release_native_locked(/*release_arenas=*/false);
    }
    {
      std::lock_guard<std::mutex> lock(pool.managed_mtx);
      pool.release_managed_locked(/*release_arenas=*/false, /*free_managed_cuda=*/true);
    }
    if (!has_vram_headroom(bin)) {
      spill_to_managed = true;
    }
  }
  if (spill_to_managed) {
    if (void *mp = try_pop_managed()) {
      return mp;
    }
    bool try_managed_arena = (bin <= kManagedArenaMaxSlabBytes && max_cached > 0);
    if (try_managed_arena) {
      static const std::size_t cached_host_tot = []() noexcept -> std::size_t {
        std::size_t tot = 0, avail = 0;
        return read_host_meminfo(tot, avail) ? tot : 0;
      }();
      const std::size_t managed_cap =
          (cached_host_tot > 0)
              ? std::min<std::size_t>(cached_host_tot / 4u, 32ull * 1024ull * kMiB)
              : std::max<std::size_t>(max_cached, 512ull * kMiB);
      std::lock_guard<std::mutex> lock(pool.managed_mtx);
      if (pool.managed_arena_total_bytes + kManagedArenaChunkBytes > managed_cap) {
        try_managed_arena = false;
      }
    }
    if (try_managed_arena) {
      void *chunk_base = cuda_pin_runtime().alloc_managed(kManagedArenaChunkBytes);
      if (chunk_base != nullptr) {
        {
          std::lock_guard<std::mutex> lock(pool.managed_mtx);
          pool.managed_arena_chunks.push_back(
              DevArenaChunk{chunk_base, kManagedArenaChunkBytes, bin, 1, dev});
          pool.managed_arena_total_bytes += kManagedArenaChunkBytes;
        }
        d_ptr = chunk_base;
        is_managed = true;
        from_managed_arena = true;
        AtomicPoolStats &st_m = atomic_stats();
        st_m.dev_managed_fallbacks.fetch_add(1, std::memory_order_relaxed);
        st_m.dev_managed_fallback_bytes.fetch_add(
            static_cast<std::uint64_t>(kManagedArenaChunkBytes), std::memory_order_relaxed);
      }
    }
    if (d_ptr == nullptr) {
      d_ptr = cuda_pin_runtime().alloc_managed(bin);
      if (d_ptr != nullptr) {
        is_managed = true;
        AtomicPoolStats &st_m = atomic_stats();
        st_m.dev_managed_fallbacks.fetch_add(1, std::memory_order_relaxed);
        st_m.dev_managed_fallback_bytes.fetch_add(static_cast<std::uint64_t>(bin),
                                                  std::memory_order_relaxed);
      }
    }
  }
#endif
  if (d_ptr == nullptr) {
    d_ptr = omp_target_alloc(bin, dev);
  }
  if (d_ptr == nullptr) {
    {
      std::lock_guard<std::mutex> lock(pool.native_mtx);
      pool.release_native_locked(/*release_arenas=*/false);
    }
    {
      std::lock_guard<std::mutex> lock(pool.managed_mtx);
      pool.release_managed_locked(/*release_arenas=*/false, /*free_managed_cuda=*/true);
    }
#if defined(__unix__)
    std::size_t free_b = 0, total_b = 0;
    if (!cuda_pin_runtime().query_vram_free(free_b, total_b) ||
        free_b >= bin + std::min(headroom, total_b / 4u)) {
      d_ptr = omp_target_alloc(bin, dev);
    }
    if (d_ptr == nullptr) {
      d_ptr = cuda_pin_runtime().alloc_managed(bin);
      if (d_ptr != nullptr) {
        is_managed = true;
        AtomicPoolStats &st_m = atomic_stats();
        st_m.dev_managed_fallbacks.fetch_add(1, std::memory_order_relaxed);
        st_m.dev_managed_fallback_bytes.fetch_add(static_cast<std::uint64_t>(bin),
                                                  std::memory_order_relaxed);
      }
    }
#else
    d_ptr = omp_target_alloc(bin, dev);
#endif
    if (d_ptr == nullptr) {
      ENZO_VFAIL("EnzoDevicePool::alloc_device_slab failed for {} bytes (bin={}) on device {}.\n",
                 bytes, bin, dev);
    }
  }
  pool.insert_live(d_ptr, DevSlabRec{bin, from_managed_arena, is_managed});
  AtomicPoolStats &st = atomic_stats();
  st.dev_pool_misses.fetch_add(1, std::memory_order_relaxed);
  const std::uint64_t live =
      st.dev_live_bytes.fetch_add(static_cast<std::uint64_t>(bin), std::memory_order_relaxed) +
      static_cast<std::uint64_t>(bin);
  update_peak(st.dev_peak_bytes, live);
  if (prof) {
    enzo_omp::profile_add(enzo_omp::PROF_DEV_ALLOC, 0, enzo_omp::profile_wtime() - t0);
    enzo_omp::profile_add_bytes(enzo_omp::PROF_DEV_ALLOC, bin);
  }
  return d_ptr;
#elif defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(ENZO_OMP_UNIFIED_MEMORY)
  if (bytes == 0 || !enzo::target::gpu_active()) {
    return nullptr;
  }
  return alloc_host_slab(bytes);
#else
  return nullptr;
#endif
}

void free_device_slab([[maybe_unused]] void *d_ptr, [[maybe_unused]] std::size_t bytes) noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY)
  if (d_ptr == nullptr) {
    return;
  }
  const int dev = enzo::target::target_device();
  if (bytes == 0) {
    omp_target_free(d_ptr, dev);
    return;
  }
  const std::size_t max_cached = device_pool_max_cached_bytes();
  DevicePoolState &pool = device_pool_state();
  std::size_t actual_bin = round_up_pool_bin(bytes);
  bool from_arena = false;
  bool is_managed = false;
  DevSlabRec rec{};
  if (pool.erase_live(d_ptr, rec)) {
    actual_bin = rec.bin;
    from_arena = rec.from_arena;
    is_managed = rec.is_managed;
  }
  atomic_stats().dev_live_bytes.fetch_sub(static_cast<std::uint64_t>(actual_bin),
                                          std::memory_order_relaxed);
  bool should_free = false;
  if (is_managed) {
    std::lock_guard<std::mutex> lock(pool.managed_mtx);
    if (from_arena) {
      for (DevArenaChunk &ch : pool.managed_arena_chunks) {
        const auto *base_b = static_cast<const std::uint8_t *>(ch.base);
        const auto *p_b = static_cast<const std::uint8_t *>(d_ptr);
        if (ch.base != nullptr && p_b >= base_b && p_b < base_b + ch.size) {
          if (ch.live_count > 0) {
            ch.live_count--;
          }
          break;
        }
      }
    }
    if (from_arena || (max_cached > 0 && actual_bin <= max_cached / 2 &&
                       pool.managed_cached_bytes + actual_bin <= max_cached)) {
      pool.managed_free_bins[{dev, actual_bin}].push_back(DevFreeEntry{d_ptr, from_arena, true});
      pool.managed_cached_bytes += actual_bin;
      return;
    }
    should_free = true;
  } else {
    std::lock_guard<std::mutex> lock(pool.native_mtx);
    if (from_arena) {
      for (DevArenaChunk &ch : pool.arena_chunks) {
        const auto *base_b = static_cast<const std::uint8_t *>(ch.base);
        const auto *p_b = static_cast<const std::uint8_t *>(d_ptr);
        if (ch.base != nullptr && p_b >= base_b && p_b < base_b + ch.size) {
          if (ch.live_count > 0) {
            ch.live_count--;
          }
          break;
        }
      }
    }
    if (from_arena || (max_cached > 0 && actual_bin <= max_cached / 2 &&
                       pool.native_cached_bytes + actual_bin <= max_cached)) {
      pool.free_bins[{dev, actual_bin}].push_back(DevFreeEntry{d_ptr, from_arena, false});
      pool.native_cached_bytes += actual_bin;
      return;
    }
    should_free = true;
  }
  if (should_free) {
    if (is_managed) {
#if defined(__unix__)
      cuda_pin_runtime().free_managed(d_ptr);
#endif
    } else {
      omp_target_free(d_ptr, dev);
    }
  }
#elif defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(ENZO_OMP_UNIFIED_MEMORY)
  if (d_ptr != nullptr) {
    free_host_slab(d_ptr, bytes);
  }
#endif
}

void prefetch_managed_to_device([[maybe_unused]] void *ptr,
                                [[maybe_unused]] std::size_t bytes) noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY) && \
    defined(__unix__)
  if (ptr == nullptr || bytes == 0 || !enzo::target::gpu_active() ||
      atomic_stats().dev_managed_fallbacks.load(std::memory_order_relaxed) == 0) {
    return;
  }
  if (device_pool_state().is_live_managed(ptr)) {
    cuda_pin_runtime().prefetch_to_device(ptr, bytes);
  }
#endif
}

bool warmup_device() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (!enzo::target::gpu_active()) {
    return false;
  }
  const int dev = enzo::target::target_device();
  int probe_ok = 0;
#pragma omp target map(from : probe_ok) device(dev)
  {
    probe_ok = 1;
  }
  if (probe_ok == 1) {
    std::size_t fb = 0, tb = 0;
    (void)query_vram_info(&fb, &tb);
  }
  return probe_ok == 1;
#else
  return false;
#endif
}

void zero_device_slab(void *d_ptr, std::size_t bytes) {
  if (d_ptr == nullptr || bytes == 0) {
    return;
  }
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::unified_memory_compiled() || !enzo::target::gpu_active() ||
      enzo::target::target_device() == enzo::target::host_device()) {
    std::memset(d_ptr, 0, bytes);
    return;
  }
  if (tls_batch_zero != nullptr) {
    tls_batch_zero->emplace_back(d_ptr, bytes);
    return;
  }
  if (tls_batch_h2d != nullptr) {
    tls_batch_h2d->push_back(ScopedBatchH2D::Item{d_ptr, nullptr, bytes, 0,
                                                  enzo::target::FieldGroupIndex::kCount});
    return;
  }
#if !defined(ENZO_OMP_UNIFIED_MEMORY) && defined(__unix__)
  if (cuda_pin_runtime().memset_zero_device(d_ptr, bytes)) {
    return;
  }
#endif
  const int dev = enzo::target::target_device();
  auto *raw = static_cast<unsigned char *>(d_ptr);
  if ((reinterpret_cast<std::uintptr_t>(raw) % alignof(std::uint64_t)) == 0) {
    const std::size_t n_words = bytes / sizeof(std::uint64_t);
    const std::size_t rem_offset = n_words * sizeof(std::uint64_t);
    const std::size_t n_items = n_words + ((rem_offset < bytes) ? 1 : 0);
    if (n_items > 0) {
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(raw) device(dev) \
    firstprivate(n_words, rem_offset, bytes, n_items)
      for (std::size_t i = 0; i < n_items; ++i) {
        if (i < n_words) {
          reinterpret_cast<std::uint64_t *>(raw)[i] = 0ULL;
        } else {
          for (std::size_t b = rem_offset; b < bytes; ++b) {
            raw[b] = 0U;
          }
        }
      }
    }
  } else {
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(raw) device(dev) \
    firstprivate(bytes)
    for (std::size_t b = 0; b < bytes; ++b) {
      raw[b] = 0U;
    }
  }
#else
  std::memset(d_ptr, 0, bytes);
#endif
}

void zero_device_slabs_batch(void *const *d_ptrs, const std::size_t *bytes, std::size_t count) {
  if (d_ptrs == nullptr || bytes == nullptr || count == 0) {
    return;
  }
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::unified_memory_compiled() || !enzo::target::gpu_active() ||
      enzo::target::target_device() == enzo::target::host_device()) {
    for (std::size_t i = 0; i < count; ++i) {
      if (d_ptrs[i] != nullptr && bytes[i] > 0) {
        std::memset(d_ptrs[i], 0, bytes[i]);
      }
    }
    return;
  }
  std::vector<ZeroSlabDesc> h_descs;
  std::vector<std::size_t> h_offs;
  h_descs.reserve(count);
  h_offs.reserve(count + 1);
  h_offs.push_back(0);
  std::size_t total_items = 0;
  for (std::size_t i = 0; i < count; ++i) {
    if (d_ptrs[i] == nullptr || bytes[i] == 0) {
      continue;
    }
    const std::size_t b = bytes[i];
    const bool aligned8 = ((reinterpret_cast<std::uintptr_t>(d_ptrs[i]) & 7u) == 0);
    const std::size_t nw = aligned8 ? (b / sizeof(std::uint64_t)) : 0;
    const std::size_t items =
        aligned8 ? ((b + sizeof(std::uint64_t) - 1) / sizeof(std::uint64_t)) : b;
    h_descs.push_back(ZeroSlabDesc{d_ptrs[i], b, total_items, nw});
    total_items += items;
    h_offs.push_back(total_items);
  }
  const std::size_t n_slabs = h_descs.size();
  if (n_slabs == 0 || total_items == 0) {
    return;
  }
  if (n_slabs == 1) {
    auto *saved = tls_batch_zero;
    tls_batch_zero = nullptr;
    zero_device_slab(h_descs[0].ptr, h_descs[0].bytes);
    tls_batch_zero = saved;
    return;
  }
  const std::size_t descs_bytes = n_slabs * sizeof(ZeroSlabDesc);
  const std::size_t offs_off = (descs_bytes + 15u) & ~std::size_t(15u);
  const std::size_t offs_bytes = (n_slabs + 1) * sizeof(std::size_t);
  const std::size_t pack_bytes = offs_off + offs_bytes;
  ScopedStagingBuffer stage(pack_bytes);
  std::memcpy(stage.host(), h_descs.data(), descs_bytes);
  std::memcpy(stage.host() + offs_off, h_offs.data(), offs_bytes);
  stage.upload(pack_bytes, 0, enzo::target::FieldGroupIndex::kCount);

  const auto *d_descs = reinterpret_cast<const ZeroSlabDesc *>(stage.device());
  const auto *d_offs = reinterpret_cast<const std::size_t *>(stage.device() + offs_off);
  const int dev = enzo::target::target_device();
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_descs, d_offs) \
    device(dev) firstprivate(n_slabs, total_items)
  for (std::size_t w = 0; w < total_items; ++w) {
    std::size_t lo = 0;
    std::size_t hi = n_slabs;
    while (lo + 1 < hi) {
      const std::size_t mid = lo + ((hi - lo) >> 1);
      if (d_offs[mid] <= w) {
        lo = mid;
      } else {
        hi = mid;
      }
    }
    const ZeroSlabDesc &sd = d_descs[lo];
    const std::size_t local = w - sd.word_offset;
    auto *raw = static_cast<unsigned char *>(sd.ptr);
    if (sd.n_words > 0) {
      if (local < sd.n_words) {
        reinterpret_cast<std::uint64_t *>(raw)[local] = 0ULL;
      } else {
        for (std::size_t b = sd.n_words * sizeof(std::uint64_t); b < sd.bytes; ++b) {
          raw[b] = 0U;
        }
      }
    } else if ((reinterpret_cast<std::uintptr_t>(raw) & 7u) == 0) {
      for (std::size_t b = 0; b < sd.bytes; ++b) {
        raw[b] = 0U;
      }
    } else {
      raw[local] = 0U;
    }
  }
#else
  for (std::size_t i = 0; i < count; ++i) {
    if (d_ptrs[i] != nullptr && bytes[i] > 0) {
      std::memset(d_ptrs[i], 0, bytes[i]);
    }
  }
#endif
}

ScopedBatchZero::ScopedBatchZero() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled() &&
      enzo::target::target_device() != enzo::target::host_device()) {
    prev_ = tls_batch_zero;
    tls_batch_zero = &items_;
    active_ = true;
  }
#endif
}

void ScopedBatchZero::flush() {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (!active_) {
    return;
  }
  tls_batch_zero = prev_;
  active_ = false;
  if (items_.size() == 1) {
    zero_device_slab(items_[0].first, items_[0].second);
  } else if (items_.size() > 1) {
    std::vector<void *> ptrs(items_.size());
    std::vector<std::size_t> szs(items_.size());
    for (std::size_t i = 0; i < items_.size(); ++i) {
      ptrs[i] = items_[i].first;
      szs[i] = items_[i].second;
    }
    zero_device_slabs_batch(ptrs.data(), szs.data(), items_.size());
  }
  items_.clear();
#else
  active_ = false;
  items_.clear();
#endif
}

ScopedBatchZero::~ScopedBatchZero() {
  try {
    flush();
  } catch (...) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (active_) {
      tls_batch_zero = prev_;
      active_ = false;
    }
    for (const auto &item : items_) {
      try {
        zero_device_slab(item.first, item.second);
      } catch (...) {
      }
    }
#else
    active_ = false;
#endif
    items_.clear();
  }
}

ScopedBatchH2D::ScopedBatchH2D([[maybe_unused]] bool only_if_inactive) noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY) && \
    defined(__unix__)
  if (only_if_inactive && tls_batch_h2d != nullptr) {
    return;
  }
  if (enzo::target::gpu_active() &&
      enzo::target::device_mode() != enzo::target::DeviceMode::kHostTargetTest &&
      enzo::target::target_device() != enzo::target::host_device()) {
    prev_ = tls_batch_h2d;
    tls_batch_h2d = &items_;
    active_ = true;
  }
#endif
}

void ScopedBatchH2D::flush() {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY) && \
    defined(__unix__)
  if (!active_) {
    return;
  }
  tls_batch_h2d = prev_;
  active_ = false;
  if (items_.empty()) {
    return;
  }
  const std::size_t n = items_.size();
  std::vector<CudaPinRuntime::BounceH2DReq> reqs(n);
  std::uint64_t total_bytes = 0;
  std::uint64_t h2d_count = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const Item &it = items_[i];
    const bool pinned = (it.h_src != nullptr) && is_host_slab_pinned(it.h_src);
    reqs[i] = CudaPinRuntime::BounceH2DReq{it.d_dst, it.h_src, it.bytes, pinned};
    if (it.h_src != nullptr) {
      total_bytes += static_cast<std::uint64_t>(it.bytes);
      ++h2d_count;
    }
  }
  const auto t0 = std::chrono::steady_clock::now();
  const bool ok = cuda_pin_runtime().async_h2d_batch(reqs.data(), n);
  const auto dt_ns =
      std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t0)
          .count();
  if (ok) {
    if (h2d_count > 0) {
      AtomicPoolStats &st = atomic_stats();
      st.h2d_bytes.fetch_add(total_bytes, std::memory_order_relaxed);
      st.h2d_calls.fetch_add(h2d_count, std::memory_order_relaxed);
      if (dt_ns > 0) {
        st.h2d_ns.fetch_add(static_cast<std::uint64_t>(dt_ns), std::memory_order_relaxed);
      }
      const bool prof = enzo_omp::profile_enabled();
      const double dt_s = static_cast<double>(dt_ns) * 1e-9;
      for (std::size_t i = 0; i < n; ++i) {
        const Item &it = items_[i];
        if (it.h_src == nullptr) {
          continue;
        }
        const std::size_t g = group_slot(it.group);
        st.groups[g].h2d_bytes.fetch_add(static_cast<std::uint64_t>(it.bytes),
                                         std::memory_order_relaxed);
        st.groups[g].h2d_calls.fetch_add(1, std::memory_order_relaxed);
        if (prof && total_bytes > 0) {
          const double frac = static_cast<double>(it.bytes) / static_cast<double>(total_bytes);
          enzo_omp::profile_add(enzo_omp::PROF_DEV_H2D, it.level, dt_s * frac);
          enzo_omp::profile_add_bytes(enzo_omp::PROF_DEV_H2D, it.bytes);
        }
      }
    }
  } else {
    for (const Item &it : items_) {
      if (it.h_src == nullptr) {
        zero_device_slab(it.d_dst, it.bytes);
      } else {
        memcpy_h2d_impl(it.d_dst, it.h_src, it.bytes, it.level, it.group, /*try_pin=*/true);
      }
    }
  }
  items_.clear();
#else
  active_ = false;
  items_.clear();
#endif
}

ScopedBatchH2D::~ScopedBatchH2D() {
  try {
    flush();
  } catch (...) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (active_) {
      tls_batch_h2d = prev_;
      active_ = false;
    }
#else
    active_ = false;
#endif
    items_.clear();
  }
}

void memcpy_h2d(void *d_dst, const void *h_src, std::size_t bytes, int level,
                enzo::target::FieldGroupIndex group) {
  memcpy_h2d_impl(d_dst, h_src, bytes, level, group, /*try_pin=*/true);
}

void memcpy_d2h(void *h_dst, const void *d_src, std::size_t bytes, int level,
                enzo::target::FieldGroupIndex group) {
  memcpy_d2h_impl(h_dst, d_src, bytes, level, group, /*try_pin=*/true);
}

void memcpy_d2d([[maybe_unused]] void *d_dst, [[maybe_unused]] const void *d_src,
                [[maybe_unused]] std::size_t bytes) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (bytes == 0 || d_dst == nullptr || d_src == nullptr || d_dst == d_src) {
    return;
  }
  if (enzo::target::unified_memory_compiled()) {
    std::memmove(d_dst, d_src, bytes);
    return;
  }
  const int dev = enzo::target::target_device();
  const auto t0 = std::chrono::steady_clock::now();
  const int rc = omp_target_memcpy(d_dst, const_cast<void *>(d_src), bytes, 0, 0, dev, dev);
  const auto dt_ns =
      std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t0)
          .count();
  if (rc != 0) {
    ENZO_VFAIL("EnzoDevicePool::memcpy_d2d failed (rc={}, bytes={}).\n", rc, bytes);
  }
  AtomicPoolStats &st = atomic_stats();
  st.d2d_bytes.fetch_add(static_cast<std::uint64_t>(bytes), std::memory_order_relaxed);
  st.d2d_calls.fetch_add(1, std::memory_order_relaxed);
  if (dt_ns > 0) {
    st.d2d_ns.fetch_add(static_cast<std::uint64_t>(dt_ns), std::memory_order_relaxed);
  }
#endif
}

ScopedStagingBuffer::ScopedStagingBuffer(std::size_t bytes) {
  if (bytes == 0) {
    return;
  }
  StagingPoolState &sp = staging_pool();
  const int cur_dev = enzo::target::gpu_active() ? enzo::target::target_device() : -1;
  StagingSlot local{};
  int chosen = -1;
  {
    std::lock_guard<std::mutex> lock(sp.mtx);
    int best_fit = -1;
    int largest_free = -1;
    for (int i = 0; i < static_cast<int>(sp.slots.size()); ++i) {
      const StagingSlot &s = sp.slots[static_cast<std::size_t>(i)];
      if (s.in_use) {
        continue;
      }
      if (s.cap >= bytes && s.dev == cur_dev) {
        if (best_fit < 0 || s.cap < sp.slots[static_cast<std::size_t>(best_fit)].cap) {
          best_fit = i;
        }
      }
      if (largest_free < 0 || s.cap > sp.slots[static_cast<std::size_t>(largest_free)].cap) {
        largest_free = i;
      }
    }
    chosen = (best_fit >= 0) ? best_fit : largest_free;
    if (chosen < 0) {
      chosen = static_cast<int>(sp.slots.size());
      sp.slots.push_back(StagingSlot{});
    }
    sp.slots[static_cast<std::size_t>(chosen)].in_use = true;
    local = sp.slots[static_cast<std::size_t>(chosen)];
  }

  if (local.cap < bytes || local.dev != cur_dev || local.h_ptr == nullptr ||
      local.d_ptr == nullptr) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY)
    if (local.d_ptr != nullptr && local.d_ptr != local.h_ptr) {
      omp_target_free(local.d_ptr, local.dev);
    }
#endif
    if (local.h_ptr != nullptr) {
      if (local.pinned) {
        unregister_pinned_ptr(local.h_ptr, local.cap);
      }
      std::free(local.h_ptr);
    }
    local.h_ptr = nullptr;
    local.d_ptr = nullptr;
    local.pinned = false;

    const std::size_t new_cap =
        std::max<std::size_t>(align_up_page(bytes), std::max<std::size_t>(65536, local.cap * 2));
    void *h_new = nullptr;
    if (posix_memalign(&h_new, kHostPageBytes, new_cap) != 0 || h_new == nullptr) {
      trim_free_caches();
      if (posix_memalign(&h_new, kHostPageBytes, new_cap) != 0 || h_new == nullptr) {
        std::lock_guard<std::mutex> lock(sp.mtx);
        sp.slots[static_cast<std::size_t>(chosen)] = StagingSlot{};
        ENZO_VFAIL("ScopedStagingBuffer host alloc failed for {} bytes.\n", new_cap);
      }
    }
    bool h_pinned = false;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY) && \
    defined(__unix__)
    const std::uint64_t max_pin = pinned_host_pool_max_bytes();
    if (cur_dev >= 0 && enzo::target::gpu_active() &&
        enzo::target::device_mode() != enzo::target::DeviceMode::kHostTargetTest && max_pin > 0) {
      AtomicPoolStats &st = atomic_stats();
      bool reserved = false;
      std::uint64_t cur = st.host_pinned_bytes.load(std::memory_order_relaxed);
      while (cur + static_cast<std::uint64_t>(new_cap) <= max_pin) {
        if (st.host_pinned_bytes.compare_exchange_weak(
                cur, cur + static_cast<std::uint64_t>(new_cap), std::memory_order_relaxed)) {
          reserved = true;
          break;
        }
      }
      if (reserved) {
        if (cuda_pin_runtime().register_host(h_new, new_cap)) {
          h_pinned = true;
          update_peak(st.host_pinned_peak_bytes, cur + static_cast<std::uint64_t>(new_cap));
          st.host_pin_registrations.fetch_add(1, std::memory_order_relaxed);
        } else {
          st.host_pinned_bytes.fetch_sub(static_cast<std::uint64_t>(new_cap),
                                         std::memory_order_relaxed);
        }
      }
    }
#endif
    void *d_new = h_new;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY)
    if (cur_dev >= 0 && enzo::target::gpu_active()) {
      const bool prof = enzo_omp::profile_enabled();
      const double t0 = prof ? enzo_omp::profile_wtime() : 0.0;
      d_new = omp_target_alloc(new_cap, cur_dev);
      if (d_new == nullptr) {
        trim_free_caches();
        d_new = omp_target_alloc(new_cap, cur_dev);
      }
      if (d_new == nullptr) {
        if (h_pinned) {
          unregister_pinned_ptr(h_new, new_cap);
        }
        std::free(h_new);
        std::lock_guard<std::mutex> lock(sp.mtx);
        sp.slots[static_cast<std::size_t>(chosen)] = StagingSlot{};
        ENZO_VFAIL("ScopedStagingBuffer device alloc failed for {} bytes.\n", new_cap);
      }
      if (prof) {
        enzo_omp::profile_add(enzo_omp::PROF_DEV_ALLOC, 0, enzo_omp::profile_wtime() - t0);
        enzo_omp::profile_add_bytes(enzo_omp::PROF_DEV_ALLOC, new_cap);
      }
    }
#endif
    local.h_ptr = h_new;
    local.d_ptr = d_new;
    local.cap = new_cap;
    local.dev = cur_dev;
    local.pinned = h_pinned;
    local.in_use = true;
    {
      std::lock_guard<std::mutex> lock(sp.mtx);
      sp.slots[static_cast<std::size_t>(chosen)] = local;
    }
  }

  slot_id_ = chosen;
  host_ = static_cast<std::uint8_t *>(local.h_ptr);
  device_ = static_cast<std::uint8_t *>(local.d_ptr);
  capacity_ = local.cap;
}

ScopedStagingBuffer::~ScopedStagingBuffer() noexcept {
  if (slot_id_ < 0) {
    return;
  }
  StagingPoolState &sp = staging_pool();
  std::lock_guard<std::mutex> lock(sp.mtx);
  if (static_cast<std::size_t>(slot_id_) < sp.slots.size()) {
    sp.slots[static_cast<std::size_t>(slot_id_)].in_use = false;
  }
}

void ScopedStagingBuffer::upload(std::size_t bytes, int level,
                                 enzo::target::FieldGroupIndex group) const {
  if (bytes == 0 || device_ == nullptr || host_ == nullptr || device_ == host_) {
    return;
  }
  memcpy_h2d_impl(device_, host_, bytes, level, group, /*try_pin=*/false);
}

void ScopedStagingBuffer::download(std::size_t bytes, int level,
                                   enzo::target::FieldGroupIndex group) const {
  if (bytes == 0 || device_ == nullptr || host_ == nullptr || device_ == host_) {
    return;
  }
  memcpy_d2h_impl(host_, device_, bytes, level, group, /*try_pin=*/false);
}

void ScopedStagingBuffer::upload_slice(std::size_t offset, std::size_t bytes, int level,
                                       enzo::target::FieldGroupIndex group) const {
  if (bytes == 0 || device_ == nullptr || host_ == nullptr || device_ == host_) {
    return;
  }
  memcpy_h2d_impl(device_ + offset, host_ + offset, bytes, level, group, /*try_pin=*/false);
}

void ScopedStagingBuffer::download_slice(std::size_t offset, std::size_t bytes, int level,
                                         enzo::target::FieldGroupIndex group) const {
  if (bytes == 0 || device_ == nullptr || host_ == nullptr || device_ == host_) {
    return;
  }
  memcpy_d2h_impl(host_ + offset, device_ + offset, bytes, level, group, /*try_pin=*/false);
}

void trim_device_free_caches() noexcept {
  DevicePoolState &dp = device_pool_state();
  {
    std::lock_guard<std::mutex> lock(dp.native_mtx);
    dp.release_native_locked(/*release_arenas=*/false);
  }
  {
    std::lock_guard<std::mutex> lock(dp.managed_mtx);
    dp.release_managed_locked(/*release_arenas=*/false, /*free_managed_cuda=*/true);
  }
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY) && \
    defined(__unix__)
  cuda_pin_runtime().invalidate_vram_cache();
  cuda_pin_runtime().vram_pressure_active.store(false, std::memory_order_relaxed);
#endif
}

void trim_free_caches() noexcept {
  {
    HostPoolState &hp = host_pool();
    std::lock_guard<std::mutex> lock(hp.mtx);
    hp.release_all_locked(/*unregister_cuda=*/true);
  }
  trim_device_free_caches();
}

std::size_t compute_finer_level_evict_low_water_bytes(std::size_t total_bytes,
                                                      std::size_t finer_baryon_bytes) noexcept {
  // Floor at 3 GiB and scale as 2x finer-level baryon footprint + 2.5 GiB workspace/headroom,
  // capped by the default 20% watermark so small GPUs do not thrash prematurely.
  const std::size_t default_low = compute_evict_low_water_bytes(total_bytes, -1);
  const std::size_t demand_low =
      std::max<std::size_t>(3072ull * kMiB, 2u * finer_baryon_bytes + 2560ull * kMiB);
  return std::min(default_low, demand_low);
}

int query_device_multiprocessor_count() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(__unix__)
  if (!enzo::target::gpu_active() ||
      enzo::target::device_mode() == enzo::target::DeviceMode::kHostTargetTest) {
    return 0;
  }
  const int dev = enzo::target::target_device();
#if !defined(ENZO_OMP_UNIFIED_MEMORY)
  CudaPinRuntime &rt = cuda_pin_runtime();
  if (rt.ensure_ready() && rt.fn_dev_get_attr != nullptr) {
    const int cudev = rt.retained_cudev_handle.load(std::memory_order_acquire);
    int sms = 0;
    if (cudev >= 0 &&
        rt.fn_dev_get_attr(&sms, CudaPinRuntime::kCuAttrMultiprocessorCount, cudev) == 0 &&
        sms > 0) {
      return sms;
    }
  }
#endif
  // Fallback for USM builds or AMD HIP devices.
  using CuInitFn = int (*)(unsigned int);
  using CuDevGetFn = int (*)(int *, int);
  using CuAttrFn = int (*)(int *, int, int);
  constexpr int kCuAttrSM = 16;
  constexpr int kHipAttrCU = 63;
  auto fn_init = reinterpret_cast<CuInitFn>(dlsym(RTLD_DEFAULT, "cuInit"));
  auto fn_dev = reinterpret_cast<CuDevGetFn>(dlsym(RTLD_DEFAULT, "cuDeviceGet"));
  auto fn_attr = reinterpret_cast<CuAttrFn>(dlsym(RTLD_DEFAULT, "cuDeviceGetAttribute"));
  if (!fn_init || !fn_dev || !fn_attr) {
    void *h = dlopen("libcuda.so.1", RTLD_LAZY | RTLD_GLOBAL);
    if (h != nullptr) {
      fn_init = reinterpret_cast<CuInitFn>(dlsym(h, "cuInit"));
      fn_dev = reinterpret_cast<CuDevGetFn>(dlsym(h, "cuDeviceGet"));
      fn_attr = reinterpret_cast<CuAttrFn>(dlsym(h, "cuDeviceGetAttribute"));
    }
  }
  if (fn_init && fn_dev && fn_attr && fn_init(0) == 0) {
    int cudev = 0;
    int sms = 0;
    if (fn_dev(&cudev, dev) == 0 && fn_attr(&sms, kCuAttrSM, cudev) == 0 && sms > 0) {
      return sms;
    }
  }
  using HipAttrFn = int (*)(int *, int, int);
  auto fn_hip = reinterpret_cast<HipAttrFn>(dlsym(RTLD_DEFAULT, "hipDeviceGetAttribute"));
  if (!fn_hip) {
    void *h = dlopen("libamdhip64.so", RTLD_LAZY | RTLD_GLOBAL);
    if (h != nullptr) {
      fn_hip = reinterpret_cast<HipAttrFn>(dlsym(h, "hipDeviceGetAttribute"));
    }
  }
  if (fn_hip) {
    int cus = 0;
    if (fn_hip(&cus, kHipAttrCU, dev) == 0 && cus > 0) {
      return cus;
    }
  }
  return 0;
#else
  return 0;
#endif
}

void shutdown() noexcept {
  enzo::cooling::free_device_tables();
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY) && \
    defined(__unix__)
  cuda_pin_runtime().release_bounce();
#endif
  staging_pool().release_all(/*unregister_cuda=*/true);
  {
    HostPoolState &hp = host_pool();
    std::lock_guard<std::mutex> lock(hp.mtx);
    hp.release_all_locked(/*unregister_cuda=*/true);
  }
  DevicePoolState &dp = device_pool_state();
  {
    std::lock_guard<std::mutex> lock(dp.native_mtx);
    dp.release_native_locked(/*release_arenas=*/true);
  }
  {
    std::lock_guard<std::mutex> lock(dp.managed_mtx);
    dp.release_managed_locked(/*release_arenas=*/true, /*free_managed_cuda=*/true);
  }
}

}  // namespace enzo::device_pool
