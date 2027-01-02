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

#if defined(__linux__)
#include <unistd.h>
#endif

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(__unix__)
#include <dlfcn.h>
#endif

#include "EnzoOpenMP.h"
#include "ErrorExceptions.h"
#include "graph/PdfDeviceKernels.h"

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

// Reads ENZO_HOST_POOL_MAX_MB once (bytes) to cap cached pageable/pinned host slabs;
// defaults to kDefaultHostPoolMaxCachedBytes when unset or invalid.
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
#if defined(__linux__)
    const long pages = sysconf(_SC_PHYS_PAGES);
    const long psize = sysconf(_SC_PAGE_SIZE);
    if (pages > 0 && psize > 0) {
      std::size_t avail_ram = static_cast<std::size_t>(pages) * static_cast<std::size_t>(psize);
      if (const char *sm = std::getenv("SLURM_MEM_PER_NODE"); sm != nullptr && sm[0] != '\0') {
        char *end = nullptr;
        const long long slurm_mb = std::strtoll(sm, &end, 10);
        if (end != sm && slurm_mb > 0) {
          avail_ram = std::min(avail_ram, static_cast<std::size_t>(slurm_mb) * kMiB);
        }
      }
      if (avail_ram >= (std::size_t(128) << 30)) {
        const std::size_t quarter_ram = avail_ram / 4u;
        const std::size_t scaled = std::min<std::size_t>(quarter_ram, 40960ull * kMiB);
        return std::max<std::size_t>(kDefaultHostPoolMaxCachedBytes, scaled);
      }
    }
#endif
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

// Returns the maximum cached device-pool footprint in bytes. Checks
// ENZO_DEVICE_POOL_MAX_MB first; otherwise caches an adaptive VRAM-based cap
// via query_vram_info, falling back to kDefaultDevicePoolMaxCachedBytes.
// Thread-safe via function-local static and acquire/release atomics.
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

// Returns the maximum CUDA-registered pinned host slab footprint in bytes.
// Checks ENZO_PINNED_HOST_POOL_MAX_MB first; otherwise caches an adaptive
// VRAM-based cap via query_vram_info, falling back to
// kDefaultPinnedHostPoolMaxBytes. Setting the env var to 0 disables pinning.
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
  // Cap at 8 threads to avoid saturating host memory bandwidth or fork overhead.
  const int copy_nt = std::min(8, enzo_omp::max_threads());
  if (bytes >= 262144u && copy_nt > 1 && !omp_in_parallel()) {
#pragma omp parallel num_threads(copy_nt)
    {
      const int tid = omp_get_thread_num();
      const int nt = omp_get_num_threads();
      const std::size_t beg =
          (bytes * static_cast<std::size_t>(tid)) / static_cast<std::size_t>(nt);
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
      // Partition total packed bytes across threads and locate the first chunk.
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
        // Stream intersecting chunk slices until past this thread's byte range.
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
  using CuMemHostAllocFn = int (*)(void **, std::size_t, unsigned int);
  using CuMemHostGetDevicePointerFn = int (*)(std::uint64_t *, void *, unsigned int);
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
  static constexpr std::size_t kBounceSlotBytes = 16ull * 1024ull * 1024ull;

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
  CuMemHostAllocFn fn_mem_host_alloc = nullptr;
  CuMemHostGetDevicePointerFn fn_mem_host_get_dev_ptr = nullptr;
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

  // Lazily loads libcuda.so.1 driver symbols and retains the primary CUDA
  // context for enzo::target::target_device() without introducing a link-time
  // dependency on libcuda. Used by host pinning, managed fallback allocations,
  // VRAM queries, async device memsets, and the pinned DMA bounce ring.
  //
  // State transitions under init_mtx: 0 (uninit) -> 1 (ready) or -1 (failed).
  // When target_device() changes after initialization, the new primary context
  // is retained before releasing the previous device handle.
  //
  // Steps:
  //   1. Lock-free fast-path check against gpu_active(), host-test mode, and
  //      the currently retained logical target device.
  //   2. Under init_mtx, dlopen libcuda.so.1 and resolve driver API entry
  //      points (falling back from _v2 to unversioned symbols where needed).
  //   3. Validate mandatory context/registration symbols and run cuInit(0).
  //   4. Retain the primary context for latest_dev, release any prior device
  //      handle, and publish state=1 with release semantics.
  //
  // Thread-safe; returns false permanently if libcuda or mandatory symbols are
  // unavailable (or transiently if retaining a new device context fails).
  bool ensure_ready() noexcept {
    // Step 1: lock-free fast path when target device matches retained context.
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
      // Step 2: reuse already-loaded libcuda.so.1 before opening locally.
      void *lib = dlopen("libcuda.so.1", RTLD_LAZY | RTLD_NOLOAD);
      if (lib == nullptr) {
        lib = dlopen("libcuda.so.1", RTLD_LAZY | RTLD_LOCAL);
      }
      if (lib == nullptr) {
        state.store(-1, std::memory_order_release);
        return false;
      }

      // Context management and pinned host registration entry points.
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
      // Managed allocation, VRAM free/total query, prefetch, and memset symbols.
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
      // Pinned bounce-ring allocation, stream, event, and async memcpy symbols.
      fn_mem_alloc_host = reinterpret_cast<CuMemAllocHostFn>(dlsym(lib, "cuMemAllocHost_v2"));
      if (fn_mem_alloc_host == nullptr) {
        fn_mem_alloc_host = reinterpret_cast<CuMemAllocHostFn>(dlsym(lib, "cuMemAllocHost"));
      }
      fn_mem_host_alloc = reinterpret_cast<CuMemHostAllocFn>(dlsym(lib, "cuMemHostAlloc"));
      fn_mem_host_get_dev_ptr =
          reinterpret_cast<CuMemHostGetDevicePointerFn>(dlsym(lib, "cuMemHostGetDevicePointer_v2"));
      if (fn_mem_host_get_dev_ptr == nullptr) {
        fn_mem_host_get_dev_ptr =
            reinterpret_cast<CuMemHostGetDevicePointerFn>(dlsym(lib, "cuMemHostGetDevicePointer"));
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

      // Step 3: fail permanently if core context/pin symbols or cuInit fail.
      if (fn_init == nullptr || fn_dev_get == nullptr || fn_retain == nullptr ||
          fn_ctx_get == nullptr || fn_ctx_set == nullptr || fn_register == nullptr ||
          fn_unregister == nullptr || fn_init(0) != 0) {
        state.store(-1, std::memory_order_release);
        return false;
      }
    }

    // Step 4: re-check device after init and retain its primary CUDA context.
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

  // Allocates a globally attached CUDA unified-memory buffer of `bytes` bytes
  // (CU_MEM_ATTACH_GLOBAL). Returns nullptr if unavailable or allocation fails.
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

  // Queries live device free/total VRAM bytes via cuMemGetInfo and refreshes
  // vram_cache with a monotonic steady_clock timestamp. Returns false on error.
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

  // Returns cached VRAM free/total bytes when valid for `need_bytes`, avoiding
  // per-allocation driver ioctls; refreshes via query_vram_free on cache miss.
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

  // Issues an asynchronous cuMemPrefetchAsync hint migrating [ptr, ptr+bytes)
  // to the retained CUDA device on the default stream; no-op if unavailable.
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

  // Allocates a 64-byte host-mapped zero-copy buffer accessible from both host
  // and GPU kernels (CU_MEMHOSTALLOC_DEVICEMAP = 0x02). Returns false if
  // unavailable so callers can fall back to a regular device slab.
  bool alloc_mapped_host_word(void *&h_out, void *&d_out) noexcept {
    h_out = nullptr;
    d_out = nullptr;
    if (!ensure_ready() || fn_mem_host_alloc == nullptr || fn_mem_host_get_dev_ptr == nullptr ||
        fn_mem_free_host == nullptr) {
      return false;
    }
    ensure_thread_ctx();
    void *hp = nullptr;
    constexpr unsigned int kCuMemHostAllocDeviceMap = 0x02u;
    if (fn_mem_host_alloc(&hp, 64u, kCuMemHostAllocDeviceMap) != 0 || hp == nullptr) {
      return false;
    }
    std::uint64_t dp = 0u;
    if (fn_mem_host_get_dev_ptr(&dp, hp, 0u) != 0 || dp == 0u) {
      (void)fn_mem_free_host(hp);
      return false;
    }
    h_out = hp;
    d_out = reinterpret_cast<void *>(static_cast<std::uintptr_t>(dp));
    return true;
  }

  void free_mapped_host_word(void *h_ptr) noexcept {
    if (h_ptr == nullptr || fn_mem_free_host == nullptr ||
        state.load(std::memory_order_acquire) != 1) {
      return;
    }
    ensure_thread_ctx();
    (void)fn_mem_free_host(h_ptr);
  }

  // Synchronously zeroes `bytes` at device pointer `d_ptr` via cuMemsetD8
  // followed by cuStreamSynchronize(nullptr). Returns false on driver failure.
  bool memset_zero_device(void *d_ptr, std::size_t bytes) noexcept {
    if (d_ptr == nullptr || bytes == 0 || !ensure_ready() || fn_memset_d8 == nullptr ||
        fn_stream_sync == nullptr) {
      return false;
    }
    ensure_thread_ctx();
    const std::uint64_t dptr = static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(d_ptr));
    if (fn_memset_d8(dptr, 0U, bytes) != 0) {
      return false;
    }
    return fn_stream_sync(nullptr) == 0;
  }

  // Lazily allocates the dedicated CUDA stream, 4 timing-disabled events, and
  // 4 pinned host slots (8 MiB each) for pipelined bounce-ring DMA transfers.
  // Caller must hold bounce_mtx. Latches bounce_failed=true on any failure.
  bool ensure_bounce_locked() noexcept {
    if (bounce_ready) {
      return true;
    }
    if (bounce_failed || !ensure_ready() || fn_mem_alloc_host == nullptr ||
        fn_mem_free_host == nullptr || fn_stream_create == nullptr ||
        fn_stream_destroy == nullptr || fn_event_create == nullptr || fn_event_destroy == nullptr ||
        fn_event_record == nullptr || fn_event_sync == nullptr || fn_memcpy_htod_async == nullptr ||
        fn_memcpy_dtoh_async == nullptr || fn_stream_sync == nullptr) {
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

  // Synchronizes bounce_stream and destroys all bounce-ring events, pinned
  // host slots, and the stream when CUDA runtime state is ready. Caller must
  // hold bounce_mtx; leaves bounce_ready=false.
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

  // Executes a batch of device zero-fills and H2D transfers on bounce_stream.
  //
  // Pipelined DMA design:
  //   Zero-fills (h_src == nullptr) are queued first so compute-engine memsets
  //   do not serialize behind PCIe DMA traffic. Pageable H2D payloads are packed
  //   into a 4-slot x 8 MiB pinned host ring (`bounce_buf`), copied into each
  //   slot via one OpenMP-parallel memcpy, and dispatched asynchronously with
  //   per-slot CUDA completion events (`bounce_ev`) so host fills overlap DMA.
  //
  // Steps:
  //   1. Issue all device-side zero-fills back-to-back on bounce_stream.
  //   2. Pack pageable H2D chunks into the current ring slot; dispatch each
  //      full slot (or flush before a pre-pinned direct DMA) via `SlotChunk`.
  //   3. Flush the trailing partial slot and synchronize bounce_stream.
  //
  // Serialized under bounce_mtx; caller must ensure target device pointers are
  // valid for the active CUDA context. Returns false after syncing on error.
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
      // Wait for prior DMA using this ring slot before overwriting host bytes.
      if (slot_busy[cur_slot]) {
        if (fn_event_sync(bounce_ev[cur_slot]) != 0) {
          return false;
        }
        slot_busy[cur_slot] = false;
      }
      // Fill the pinned slot in parallel, then queue every DMA back-to-back.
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
      // Pre-pinned sources bypass the bounce ring; drain queued chunks first
      // so transfer ordering relative to earlier requests is preserved.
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
      // Split pageable source across 8 MiB ring slots and flush whenever full.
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
    // Step 3: dispatch any trailing partial slot and wait for stream drain.
    if (!dispatch_cur_slot()) {
      (void)fn_stream_sync(bounce_stream);
      return false;
    }
    return fn_stream_sync(bounce_stream) == 0;
  }

  // Copies `bytes` from device `d_src` to pageable host buffer `h_dst` using
  // the 4-slot x 8 MiB pinned bounce ring. Up to kBounceSlots DMA reads run in
  // flight simultaneously on bounce_stream while completed slots are drained to
  // `h_dst` via parallel_host_memcpy. Serialized under bounce_mtx; returns
  // false after synchronizing bounce_stream on any driver error.
  bool async_d2h_bounce(void *h_dst, const void *d_src, std::size_t bytes) noexcept {
    if (h_dst == nullptr || d_src == nullptr || bytes == 0) {
      return true;
    }
    std::lock_guard<std::mutex> lock(bounce_mtx);
    if (!ensure_bounce_locked()) {
      return false;
    }
    ensure_thread_ctx();

    const std::uint64_t dptr = static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(d_src));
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
      // Keep up to kBounceSlots asynchronous D2H reads queued on bounce_stream.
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
      // Drain the oldest completed ring slot into pageable host memory.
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

// Returns target physical VRAM headroom in bytes (ENZO_VRAM_HEADROOM_MB or
// 1.5 GiB default, later capped at 25% of total VRAM by callers).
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

// Parses Linux /proc/meminfo for host RAM capacity (`total_bytes`) and
// reclaimable memory (`avail_bytes`, falling back to MemFree if MemAvailable
// is absent), converting kB entries to bytes. Returns false on non-Linux hosts
// or when either field cannot be read.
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
    // Convert /proc/meminfo entries reported in KiB (labeled "kB") to bytes.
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
  // Older kernels without MemAvailable fall back to MemFree.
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

// Reads ENZO_VRAM_SWAP_WARN_PCT once; returns 0 to disable mid-run warnings
// (env "off"/"OFF" or 0), defaulting to 25% of wall time spent in PCIe traffic.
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

// Reads ENZO_VRAM_SWAP_WARN_INTERVAL_S once; sets the minimum cooldown in
// seconds between mid-run VRAM swap warnings (default 30 s).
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

// Calls cuMemHostUnregister on a previously pinned host slab and subtracts its
// bin size (`bytes`) from the host_pinned_bytes atomic gauge.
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

std::atomic<bool> g_host_pool_alive{false};
std::atomic<bool> g_device_pool_alive{false};
std::atomic<bool> g_staging_pool_alive{false};

struct HostFreeEntry {
  void *ptr = nullptr;
  std::uint64_t busy_epoch = 0;
};

struct HostPoolState {
  std::mutex mtx;
  std::condition_variable pin_cv;
  std::map<std::size_t, std::vector<HostFreeEntry>> pinned_free_bins;
  std::map<std::size_t, std::vector<HostFreeEntry>> pageable_free_bins;
  std::unordered_map<const void *, HostSlabRec> live_slabs;
  std::size_t cached_bytes = 0;

  HostPoolState() noexcept { g_host_pool_alive.store(true, std::memory_order_release); }

  ~HostPoolState() {
    g_host_pool_alive.store(false, std::memory_order_release);
    release_all_locked(/*unregister_cuda=*/false);
  }

  // Releases all cached pinned and pageable host slabs back to the OS heap.
  // Caller must hold HostPoolState::mtx; pass unregister_cuda=false only during
  // static teardown when libcuda may already be unloaded.
  void release_all_locked(bool unregister_cuda) noexcept {
    for (auto &kv : pinned_free_bins) {
      const std::size_t b = kv.first;
      for (const HostFreeEntry &e : kv.second) {
        if (unregister_cuda) {
          unregister_pinned_ptr(e.ptr, b);
        }
        std::free(e.ptr);
      }
    }
    pinned_free_bins.clear();
    for (auto &kv : pageable_free_bins) {
      for (const HostFreeEntry &e : kv.second) {
        std::free(e.ptr);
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
  std::uint64_t busy_epoch = 0;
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
  std::vector<void *> open_arena_bases;
  std::size_t arena_total_bytes = 0;
  std::size_t native_cached_bytes = 0;

  std::mutex managed_mtx;
  std::map<std::pair<int, std::size_t>, std::vector<DevFreeEntry>> managed_free_bins;
  std::vector<DevArenaChunk> managed_arena_chunks;
  std::vector<void *> managed_open_arena_bases;
  std::size_t managed_arena_total_bytes = 0;
  std::size_t managed_cached_bytes = 0;

  LiveSlabShard live_shards[kLiveShards];

  DevicePoolState() noexcept { g_device_pool_alive.store(true, std::memory_order_release); }

  ~DevicePoolState() {
    g_device_pool_alive.store(false, std::memory_order_release);
    release_native_locked(/*release_arenas=*/true);
    release_managed_locked(/*release_arenas=*/true, /*free_managed_cuda=*/false);
  }

  // Binary-search a base-address-sorted DevArenaChunk vector in O(log N).
  static DevArenaChunk *find_arena_chunk(std::vector<DevArenaChunk> &chunks, void *p) noexcept {
    if (chunks.empty() || p == nullptr) {
      return nullptr;
    }
    const auto p_addr = reinterpret_cast<std::uintptr_t>(p);
    auto it = std::upper_bound(chunks.begin(), chunks.end(), p_addr,
                               [](std::uintptr_t addr, const DevArenaChunk &ch) noexcept {
                                 return addr < reinterpret_cast<std::uintptr_t>(ch.base);
                               });
    if (it == chunks.begin()) {
      return nullptr;
    }
    DevArenaChunk &ch = *(--it);
    const auto base_addr = reinterpret_cast<std::uintptr_t>(ch.base);
    if (ch.base != nullptr && p_addr >= base_addr && p_addr < base_addr + ch.size) {
      return &ch;
    }
    return nullptr;
  }

  static const DevArenaChunk *find_arena_chunk_const(const std::vector<DevArenaChunk> &chunks,
                                                     void *p) noexcept {
    if (chunks.empty() || p == nullptr) {
      return nullptr;
    }
    const auto p_addr = reinterpret_cast<std::uintptr_t>(p);
    auto it = std::upper_bound(chunks.begin(), chunks.end(), p_addr,
                               [](std::uintptr_t addr, const DevArenaChunk &ch) noexcept {
                                 return addr < reinterpret_cast<std::uintptr_t>(ch.base);
                               });
    if (it == chunks.begin()) {
      return nullptr;
    }
    const DevArenaChunk &ch = *(--it);
    const auto base_addr = reinterpret_cast<std::uintptr_t>(ch.base);
    if (ch.base != nullptr && p_addr >= base_addr && p_addr < base_addr + ch.size) {
      return &ch;
    }
    return nullptr;
  }

  static void insert_arena_chunk_sorted(std::vector<DevArenaChunk> &chunks,
                                        std::vector<void *> &open_bases, const DevArenaChunk &ch) {
    const auto base_addr = reinterpret_cast<std::uintptr_t>(ch.base);
    auto it = std::lower_bound(chunks.begin(), chunks.end(), base_addr,
                               [](const DevArenaChunk &a, std::uintptr_t addr) noexcept {
                                 return reinterpret_cast<std::uintptr_t>(a.base) < addr;
                               });
    chunks.insert(it, ch);
    if (ch.used + 256u <= ch.size) {
      open_bases.push_back(ch.base);
    }
  }

  static void rebuild_open_arena_bases(const std::vector<DevArenaChunk> &chunks,
                                       std::vector<void *> &open_bases) {
    open_bases.clear();
    for (const DevArenaChunk &ch : chunks) {
      if (ch.base != nullptr && ch.used + 256u <= ch.size) {
        open_bases.push_back(ch.base);
      }
    }
  }

  // Returns true if `p` falls inside an arena chunk with live_count == 0,
  // indicating its sub-allocated free-bin entry can be dropped with the chunk.
  static bool ptr_in_idle_arena(const std::vector<DevArenaChunk> &chunks, void *p) noexcept {
    const DevArenaChunk *ch = find_arena_chunk_const(chunks, p);
    return (ch != nullptr && ch->live_count == 0);
  }

  // Reclaims cached CUDA managed-memory slabs and optionally arena chunks.
  // Standalone slabs are freed immediately; arena sub-slabs are dropped when
  // `release_arenas` is true or their parent chunk has live_count == 0.
  // Pass free_managed_cuda=false only during static destructor teardown.
  // Caller must hold managed_mtx (must not hold native_mtx or live_shards).
  void release_managed_locked(bool release_arenas = false,
                              [[maybe_unused]] bool free_managed_cuda = true) noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    [[maybe_unused]] bool freed_any = false;
    for (auto &kv : managed_free_bins) {
      const std::size_t bin = kv.first.second;
      auto &vec = kv.second;
      std::size_t dst = 0;
      for (std::size_t i = 0; i < vec.size(); ++i) {
        // Free standalone slabs immediately; retain live-arena sub-slabs unless
        // tearing down all arenas.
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
      // Unconditional shutdown path: free every arena base regardless of count.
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
      managed_open_arena_bases.clear();
      managed_arena_total_bytes = 0;
    } else {
      // Pressure-trim path: compact away only completely idle arena chunks.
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
      rebuild_open_arena_bases(managed_arena_chunks, managed_open_arena_bases);
    }
#if !defined(ENZO_OMP_UNIFIED_MEMORY) && defined(__unix__)
    // Driver free changed available VRAM, so force the next headroom refresh.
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

  // Reclaims cached native VRAM slabs via omp_target_free and optionally frees
  // arena chunks. Standalone slabs are always freed; arena sub-slabs are
  // dropped when `release_arenas` is true or their parent chunk is idle.
  // Invalidates vram_cache when any memory is returned to the driver.
  // Caller must hold native_mtx (must not hold managed_mtx or live_shards).
  void release_native_locked(bool release_arenas = false) noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    [[maybe_unused]] bool freed_any = false;
    for (auto &kv : free_bins) {
      const int dev = kv.first.first;
      const std::size_t bin = kv.first.second;
      auto &vec = kv.second;
      std::size_t dst = 0;
      for (std::size_t i = 0; i < vec.size(); ++i) {
        // Free standalone VRAM slabs immediately; keep sub-slabs of busy arenas.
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
      // Shutdown path: unconditionally release every native arena chunk base.
      free_bins.clear();
      native_cached_bytes = 0;
      for (const DevArenaChunk &ch : arena_chunks) {
        if (ch.base != nullptr) {
          omp_target_free(ch.base, ch.dev);
          freed_any = true;
        }
      }
      arena_chunks.clear();
      open_arena_bases.clear();
      arena_total_bytes = 0;
    } else {
      // Pressure-trim path: return only chunks whose live_count has reached 0.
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
      rebuild_open_arena_bases(arena_chunks, open_arena_bases);
    }
#if !defined(ENZO_OMP_UNIFIED_MEMORY) && defined(__unix__)
    // Driver free changed available VRAM, so invalidate the cached query.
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

  // Returns total cached bytes across native and managed free bins by locking
  // native_mtx and managed_mtx sequentially (never nested).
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

  // Removes `ptr` from its hashed live-slab shard and writes its metadata into
  // `out`. Returns false if `ptr` was not tracked as a live device slab.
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
  std::uint64_t busy_epoch = 0;
};

struct StagingPoolState {
  std::mutex mtx;
  std::vector<StagingSlot> slots;

  StagingPoolState() noexcept { g_staging_pool_alive.store(true, std::memory_order_release); }

  ~StagingPoolState() {
    g_staging_pool_alive.store(false, std::memory_order_release);
    release_all(/*unregister_cuda=*/false);
  }

  // Frees all cached staging device/host pairs under StagingPoolState::mtx;
  // pass unregister_cuda=false only during static destructor teardown.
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

using enzo::pdf::ZeroSlabDesc;
#endif
thread_local ScopedBatchSlabFree *tls_batch_slab_free = nullptr;
static std::atomic<BatchZeroLauncherFn> g_batch_zero_launcher{nullptr};

DeviceStreamOps g_empty_stream_ops{};
std::atomic<const DeviceStreamOps *> g_active_stream_ops{&g_empty_stream_ops};
std::atomic<int> g_stream_ops_state{0};  // 0=uninit, 1=alive, -1=destroyed

struct StreamOpsRegistry {
  std::mutex mtx;
  DeviceStreamOps slots[2]{};
  std::size_t idx = 0;

  StreamOpsRegistry() noexcept { g_stream_ops_state.store(1, std::memory_order_release); }

  ~StreamOpsRegistry() {
    g_active_stream_ops.store(&g_empty_stream_ops, std::memory_order_release);
    g_stream_ops_state.store(-1, std::memory_order_release);
  }
};

StreamOpsRegistry &stream_ops_registry() noexcept {
  static StreamOpsRegistry reg;
  return reg;
}

inline bool stream_async_enabled() noexcept {
  const DeviceStreamOps &ops = device_stream_ops();
  return (ops.async_pipeline_enabled != nullptr) && ops.async_pipeline_enabled();
}

inline std::uint64_t stream_current_busy_epoch() noexcept {
  const DeviceStreamOps &ops = device_stream_ops();
  if (ops.has_dirty_stream != nullptr && ops.has_dirty_stream() &&
      ops.current_sync_epoch != nullptr) {
    return ops.current_sync_epoch();
  }
  return 0u;
}

inline bool stream_memcpy_h2d_async(void *d_dst, const void *h_src, std::size_t bytes) noexcept {
  const DeviceStreamOps &ops = device_stream_ops();
  return (ops.memcpy_h2d_async != nullptr) && ops.memcpy_h2d_async(d_dst, h_src, bytes);
}

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
inline bool stream_has_dirty() noexcept {
  const DeviceStreamOps &ops = device_stream_ops();
  return (ops.has_dirty_stream != nullptr) && ops.has_dirty_stream();
}

inline bool stream_memcpy_d2h_async(void *h_dst, const void *d_src, std::size_t bytes) noexcept {
  const DeviceStreamOps &ops = device_stream_ops();
  return (ops.memcpy_d2h_async != nullptr) && ops.memcpy_d2h_async(h_dst, d_src, bytes);
}

inline bool stream_memcpy_d2d_async(void *d_dst, const void *d_src, std::size_t bytes) noexcept {
  const DeviceStreamOps &ops = device_stream_ops();
  return (ops.memcpy_d2d_async != nullptr) && ops.memcpy_d2d_async(d_dst, d_src, bytes);
}

inline bool stream_memset_d8_async(void *d_dst, std::uint8_t val, std::size_t bytes) noexcept {
  const DeviceStreamOps &ops = device_stream_ops();
  return (ops.memset_d8_async != nullptr) && ops.memset_d8_async(d_dst, val, bytes);
}

#if !defined(ENZO_OMP_UNIFIED_MEMORY) && defined(__unix__)
// Returns true if `h_ptr` is a currently live host-pool slab that has been
// registered as CUDA page-locked (pinned) memory.
bool is_host_slab_pinned(const void *h_ptr) noexcept {
  if (h_ptr == nullptr) {
    return false;
  }
  HostPoolState &pool = host_pool();
  std::lock_guard<std::mutex> lock(pool.mtx);
  auto it = pool.live_slabs.find(h_ptr);
  return (it != pool.live_slabs.end()) && it->second.pinned;
}
#else
inline bool is_host_slab_pinned(const void *) noexcept {
  return false;
}
#endif
#endif

// Attempts one-shot CUDA page-locked registration (`cuMemHostRegister`) for a
// live host-pool slab `h_ptr` whose transfer size `xfer_bytes` is at least one
// 4 KiB page. Skips slabs already attempted, non-page-aligned bins, or when
// adding the slab's bin size would exceed pinned_host_pool_max_bytes().
//
// Releases HostPoolState::mtx during the driver call while holding
// pinning_in_flight=true so free_host_slab waits on pin_cv instead of freeing
// memory mid-registration. If the slab disappears before completion, the
// registration is immediately undone.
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
  // Atomically check eligibility and mark pinning_in_flight under pool.mtx so
  // concurrent free_host_slab waits on pin_cv while libcuda runs unlocked.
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

  // Invoke cuMemHostRegister outside pool.mtx, then clear in-flight flag and
  // wake any waiter in free_host_slab.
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
  // Undo registration if the slab vanished concurrently; else update peak stats.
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

// Transfers `bytes` from host `h_src` to device `d_dst`, attributing bytes,
// calls, and elapsed time to `group` and optional profiler bucket `level`.
// Defers into tls_batch_h2d when a ScopedBatchH2D is active on this thread;
// otherwise routes large unpinned transfers through the pinned bounce ring when
// `try_pin` is true, falling back to synchronous omp_target_memcpy.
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
  // For small/medium pageable host sources (<= 64 KiB), CUDA cuMemcpyHtoDAsync copies
  // synchronously out of h_src into driver staging before returning while staying 100%
  // async and stream-ordered on the graph backend stream (zero cross-stream sync!).
  if (bytes <= 65536u && stream_async_enabled() && !is_host_slab_pinned(h_src) &&
      stream_memcpy_h2d_async(d_dst, h_src, bytes)) {
    done_via_bounce = true;
  }
  if (!done_via_bounce) {
    sync_async_stream_if_dirty();
  }
#if !defined(ENZO_OMP_UNIFIED_MEMORY) && defined(__unix__)
  // Route >= 64 KiB unpinned host payloads through the pinned DMA bounce ring.
  if (!done_via_bounce && bytes >= 65536u && try_pin && !is_host_slab_pinned(h_src)) {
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
  // Record aggregate, per-group, and optional profiler H2D telemetry.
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

// Transfers `bytes` from device `d_src` to host `h_dst`, attributing bytes,
// calls, and elapsed time to `group` and optional profiler bucket `level`.
// Routes >= 64 KiB unpinned destinations through the pipelined bounce ring when
// `try_pin` is true, falling back to synchronous omp_target_memcpy.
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
  // Stream-ordered direct D2H + 1 sync on the active graph backend stream avoids
  // double-syncing (sync graph stream + OpenMP stream 0 omp_target_memcpy).
  if (stream_async_enabled() && (bytes < 65536u || is_host_slab_pinned(h_dst)) &&
      stream_memcpy_d2h_async(h_dst, d_src, bytes)) {
    sync_async_stream_if_dirty();
    done_via_bounce = true;
  }
  if (!done_via_bounce) {
    sync_async_stream_if_dirty();
  }
#if !defined(ENZO_OMP_UNIFIED_MEMORY) && defined(__unix__)
  // Route >= 64 KiB unpinned destinations through the async bounce ring.
  if (!done_via_bounce && try_pin && bytes >= 65536u && !is_host_slab_pinned(h_dst)) {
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
  // Record aggregate, per-group, and optional profiler D2H telemetry.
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

void upload_bytes_impl(void *d_dst, const void *h_src, std::size_t bytes, int level,
                       enzo::target::FieldGroupIndex group) {
  if (bytes == 0 || d_dst == nullptr || h_src == nullptr || d_dst == h_src) {
    return;
  }
  if (enzo::target::unified_memory_compiled()) {
    std::memcpy(d_dst, h_src, bytes);
    return;
  }
  if (stream_async_enabled() && stream_memcpy_h2d_async(d_dst, h_src, bytes)) {
    return;
  }
  memcpy_h2d_impl(d_dst, h_src, bytes, level, group, /*try_pin=*/false);
}

}  // namespace

// Returns a point-in-time snapshot of cumulative transfer, pool hit/miss,
// live/peak memory, pinning, managed-fallback, eviction, and per-group stats.
// Atomic counters are read with relaxed ordering (non-atomic cross-field
// snapshot); cached byte counts are read under their respective pool mutexes.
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
  // Copy per-field-group transfer counters before sampling locked cache sizes.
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

// Computes the adaptive device/pinned cache cap (MiB-aligned bytes) as
// min(clamp(10% total, 256 MiB, 8 GiB), free/2), floored at min(64 MiB, free/2).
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
  if (env_low_water_mb >= 0) {
    return std::min(total_bytes, low * 2u);
  }
  const std::size_t forty_pct = (total_bytes * 2u) / 5u;
  return std::max(low + (low / 2u), std::min(total_bytes, forty_pct));
}

// Decides whether old baryon/MHD fields should be evicted from VRAM under
// `evict_mode` (0=never, 1=watermark hysteresis, >=2=always). When
// `evicting_state` is non-null in mode 1, latches on below low_water and off
// above high_water to prevent thrashing; falls back to resident_bytes >=
// min_level_bytes when VRAM telemetry is unavailable. All sizes are in bytes.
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

// Queries live device free and total VRAM (bytes) via cuMemGetInfo, bypassing
// vram_cache and capturing the initial baseline once for swap diagnostics.
// Writes 0 and returns false when CUDA VRAM queries are unavailable.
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

// Returns cached free and total VRAM (bytes) when the cached sample satisfies
// `need_bytes` within the cache TTL, otherwise refreshing via cuMemGetInfo.
// Writes 0 and returns false when CUDA VRAM queries are unavailable.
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

// Returns the number of cached VRAM queries served by vram_cache (diagnostic
// counter for tests verifying ioctl amortization); 0 without CUDA offload.
std::uint64_t vram_info_cached_call_count() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY) && \
    defined(__unix__)
  return cuda_pin_runtime().vram_cache.call_count();
#else
  return 0;
#endif
}

// Increments cumulative pressure-eviction count and byte counters atomically
// (no-op when `evicted_bytes` is 0). Thread-safe with relaxed ordering.
void record_pressure_eviction(std::size_t evicted_bytes) noexcept {
  if (evicted_bytes == 0) {
    return;
  }
  AtomicPoolStats &st = atomic_stats();
  st.pressure_eviction_count.fetch_add(1, std::memory_order_relaxed);
  st.pressure_eviction_bytes.fetch_add(static_cast<std::uint64_t>(evicted_bytes),
                                       std::memory_order_relaxed);
}

// Evaluates whether a VRAM swap warning should fire based on three triggers:
// PCIe transfer time share >= warn_pct_threshold (min 1 MiB, >= 0.25 s mid-run
// window), eviction churn exceeding 2x usable VRAM, or any managed fallback.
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

// Formats a three-section "[OMP_GPU_WARN]" diagnostic into caller buffer `buf`
// (size `buf_size` bytes) summarizing memory occupancy, window/cumulative PCIe
// traffic with top swapping field groups, and estimated slowdown/remediation.
//
// Slowdown estimate: 1 / max(1 - xfer_time / wall_time, 0.05), capped at 20x.
//
// Steps:
//   1. Compute hit rates, PCIe wall-time share, slowdown, and decimal GB/s.
//   2. Sort transfer groups by window bytes and format the top 3 contributors.
//   3. Append header and [1/3 Memory] VRAM/HostPool/NodeRAM occupancy lines.
//   4. Append [2/3 Traffic] and [3/3 Impact] lines with remediation hints.
//
// Host-only, lock-free, noexcept; returns false only when buf is null/empty.
bool format_vram_swap_warning(const SwapWarningInputs &in, char *buf,
                              std::size_t buf_size) noexcept {
  if (buf == nullptr || buf_size == 0) {
    return false;
  }
  constexpr double kInvMiB = 1.0 / static_cast<double>(kMiB);
  constexpr double kInvGB = 1.0e-9;

  // Step 1: derive hit rate, PCIe wall-time share, slowdown cap, and GB/s.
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

  // Step 2: rank transfer groups by window bytes and format top 3 names.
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

  // Step 3: set up bounded vsnprintf appender and emit header + [1/3 Memory].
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

  // Emit header and [1/3 Memory] block (VRAM/DevPool/ManagedFallback).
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
    // Include Linux /proc/meminfo node RAM usage when available.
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
  // Step 4: emit [2/3 Traffic] window/cumulative totals and [3/3 Impact].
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

// Samples transfer/eviction counters over `window_wall_s` seconds (or full
// cumulative totals when `final_summary` is true), pairs them with live VRAM
// and host RAM info, and prints a rate-limited diagnostic to stderr tagged with
// `mpi_rank` when should_emit_swap_warning triggers.
//
// Updates SwapMonitorState window baselines under ms.mtx on mid-run calls;
// returns true if a warning message was written to stderr.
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
    // Compute window deltas and advance baseline atomically under ms.mtx.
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
      // Mid-run call: subtract prior baseline and advance SwapMonitorState.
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

  // Sample live VRAM and host /proc/meminfo before testing warning thresholds.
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

// Zeroes cumulative transfer, pool hit/miss, eviction, and per-group counters
// plus SwapMonitorState delta baselines. Peak gauges are re-seeded to current
// live byte counts (rather than 0) so active allocations remain accounted for.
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
  // Reset per-field-group transfer counters and mid-run swap delta baselines.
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

// Prints cumulative H2D/D2H/D2D transfer bandwidth, device/host pool hit rates,
// peak residency, pinning/managed-fallback counts, and per-group breakdowns to
// stdout. When `total_wall_s > 0`, also reports PCIe wall-time share and runs
// the final VRAM swap-warning check. No-op when no GPU pool activity occurred.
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

  // Emit aggregate PCIe/D2D bandwidth and pool hit-rate summary lines.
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

  // Emit one breakdown line per active field group, then run final swap check.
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

// Maps a requested slab size (bytes) to a 4 KiB page-aligned pool bin size.
// Returns 0 for 0 bytes, power-of-2 buckets in (4 KiB, 64 KiB], and
// quarter-octave buckets above 64 KiB to bound internal fragmentation <= 25%.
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

// Allocates a page-aligned host slab of at least `bytes` bytes from the host
// pool. Searches pinned free bins before pageable free bins using <= 1.25x
// best-fit reuse, falling back to posix_memalign (with one trim_free_caches
// retry on OOM). Records the slab in live_slabs and updates peak gauges.
// Throws via ENZO_VFAIL on allocation failure; thread-safe under HostPoolState.
void *alloc_host_slab(std::size_t bytes) {
  if (bytes == 0) {
    return nullptr;
  }
  const std::size_t bin = round_up_pool_bin(bytes);
  HostPoolState &pool = host_pool();
#if !(defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD))
  // CPU-only fast path: exact-bin lookup avoids live_slabs unordered_map node
  // alloc/erase, pin_cv checks, and pinned_free_bins traversal on every slab.
  {
    std::lock_guard<std::mutex> lock(pool.mtx);
    auto it = pool.pageable_free_bins.find(bin);
    if (it != pool.pageable_free_bins.end() && !it->second.empty()) {
      void *ptr = it->second.back().ptr;
      it->second.pop_back();
      pool.cached_bytes -= bin;
      AtomicPoolStats &st = atomic_stats();
      st.host_pool_hits.fetch_add(1, std::memory_order_relaxed);
      const std::uint64_t live =
          st.host_live_bytes.fetch_add(static_cast<std::uint64_t>(bin), std::memory_order_relaxed) +
          static_cast<std::uint64_t>(bin);
      update_peak(st.host_peak_bytes, live);
      return ptr;
    }
  }
  void *ptr = nullptr;
  if (posix_memalign(&ptr, kHostPageBytes, bin) != 0 || ptr == nullptr) {
    trim_free_caches();
    if (posix_memalign(&ptr, kHostPageBytes, bin) != 0 || ptr == nullptr) {
      ENZO_VFAIL("EnzoDevicePool::alloc_host_slab failed for {} bytes (bin={}).\n", bytes, bin);
    }
  }
  AtomicPoolStats &st = atomic_stats();
  st.host_pool_misses.fetch_add(1, std::memory_order_relaxed);
  const std::uint64_t live =
      st.host_live_bytes.fetch_add(static_cast<std::uint64_t>(bin), std::memory_order_relaxed) +
      static_cast<std::uint64_t>(bin);
  update_peak(st.host_peak_bytes, live);
  return ptr;
#else
  const std::size_t max_reuse = bin + (bin >> 2);  // <= 1.25x best-fit reuse
  auto try_alloc_host_from_pool = [&](bool *saw_busy_out) -> void * {
    const std::uint64_t cur_ep = stream_current_busy_epoch();
    std::lock_guard<std::mutex> lock(pool.mtx);
    // Prefer already-pinned slabs within 1.25x of bin size to preserve DMA speed.
    auto try_pop = [&](std::map<std::size_t, std::vector<HostFreeEntry>> &bins,
                       bool is_pinned) -> void * {
      for (auto it = bins.lower_bound(bin); it != bins.end() && it->first <= max_reuse; ++it) {
        auto &vec = it->second;
        for (std::size_t idx = vec.size(); idx > 0; --idx) {
          const HostFreeEntry &fe = vec[idx - 1];
          if (cur_ep != 0u && fe.busy_epoch == cur_ep) {
            if (saw_busy_out != nullptr) {
              *saw_busy_out = true;
            }
            continue;
          }
          void *ptr = fe.ptr;
          vec[idx - 1] = vec.back();
          vec.pop_back();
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
    return nullptr;
  };
  bool saw_busy_host = false;
  if (void *p = try_alloc_host_from_pool(&saw_busy_host)) {
    return p;
  }
  // Only synchronize the async GPU stream when a pooled slab in the matching
  // size bin was actually skipped due to an in-flight epoch; never stall the
  // GPU on a cold host pool miss where no busy slab existed.
  if (saw_busy_host && stream_has_dirty()) {
    sync_async_stream_if_dirty();
    if (void *p = try_alloc_host_from_pool(nullptr)) {
      return p;
    }
  }

  // Cache miss: allocate fresh page-aligned backing (retrying once after trim).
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
#endif
}

// Returns a host-pool slab `ptr` (requested size `bytes`) to its matching
// pinned or pageable free bin when under host_pool_max_cached_bytes() and no
// larger than half the cap; otherwise unregisters (if pinned) and frees it.
// Waits on pin_cv if maybe_pin_host_slab is currently registering `ptr`.
void free_host_slab(void *ptr, std::size_t bytes) noexcept {
  if (ptr == nullptr) {
    return;
  }
  if (bytes == 0) {
    std::free(ptr);
    return;
  }
  if (!g_host_pool_alive.load(std::memory_order_acquire)) {
    return;
  }
  if (tls_batch_slab_free != nullptr) {
    tls_batch_slab_free->enqueue_host(ptr, bytes);
    return;
  }
  HostPoolState &pool = host_pool();
  std::size_t actual_bin = round_up_pool_bin(bytes);
#if !(defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD))
  atomic_stats().host_live_bytes.fetch_sub(static_cast<std::uint64_t>(actual_bin),
                                           std::memory_order_relaxed);
  const std::size_t host_cap = host_pool_max_cached_bytes();
  if (actual_bin <= host_cap / 2) {
    std::lock_guard<std::mutex> lock(pool.mtx);
    if (pool.cached_bytes + actual_bin <= host_cap) {
      pool.pageable_free_bins[actual_bin].push_back(HostFreeEntry{ptr, 0u});
      pool.cached_bytes += actual_bin;
      return;
    }
  }
  std::free(ptr);
  return;
#else
  bool is_pinned = false;
  bool should_free = false;
  {
    std::unique_lock<std::mutex> lock(pool.mtx);
    // Single lookup + wait only if a concurrent cuMemHostRegister is in flight.
    auto it = pool.live_slabs.find(ptr);
    while (it != pool.live_slabs.end() && it->second.pinning_in_flight) {
      pool.pin_cv.wait(lock);
      it = pool.live_slabs.find(ptr);
    }
    if (it != pool.live_slabs.end()) {
      actual_bin = it->second.bin;
      is_pinned = it->second.pinned;
      pool.live_slabs.erase(it);
    }
    atomic_stats().host_live_bytes.fetch_sub(static_cast<std::uint64_t>(actual_bin),
                                             std::memory_order_relaxed);
    // Retain slabs <= half the cache cap; oversized or over-cap slabs are freed.
    // Only pinned slabs can be referenced asynchronously by in-flight CUDA DMA;
    // pageable host slabs never need busy_epoch or GPU stream synchronization.
    const std::size_t host_cap = host_pool_max_cached_bytes();
    if (actual_bin <= host_cap / 2 && pool.cached_bytes + actual_bin <= host_cap) {
      const std::uint64_t bep = is_pinned ? stream_current_busy_epoch() : 0u;
      auto &bins = is_pinned ? pool.pinned_free_bins : pool.pageable_free_bins;
      bins[actual_bin].push_back(HostFreeEntry{ptr, bep});
      pool.cached_bytes += actual_bin;
      return;
    }
    should_free = true;
  }
  if (should_free) {
    if (is_pinned) {
      sync_async_stream_if_dirty();
      unregister_pinned_ptr(ptr, actual_bin);
    }
    std::free(ptr);
  }
#endif
}

void pin_host_slab(const void *ptr) noexcept {
  maybe_pin_host_slab(ptr, kHostPageBytes);
}

// Allocates a device slab of at least `bytes` bytes for the active target
// device (delegates to alloc_host_slab in unified-memory builds, returns
// nullptr when GPU offload is disabled).
//
// Tiered VRAM residency & lock ordering:
//   Slabs up to 8 MiB (native) or 4 MiB (managed) sub-allocate from 64 MiB
//   bump-pointer arenas to amortize driver allocation overhead. Headroom keeps
//   min(ENZO_VRAM_HEADROOM_MB or 1.5 GiB, total_vram / 4) free for driver and
//   libomptarget buffers. native_mtx, managed_mtx, and live_shards[i].mtx are
//   never nested.
//
// Steps:
//   1. Attempt <= 1.5x best-fit free-bin pop or arena bump-slice from the
//      preferred pool (native VRAM unless ENZO_CUDA_MANAGED_DEVICE is set).
//   2. Check VRAM headroom and try allocating a new 64 MiB native arena chunk
//      (capped at 7/8 of device_pool_max_cached_bytes()).
//   3. On headroom pressure, trim idle native/managed caches; if pressure
//      persists, spill to managed memory (arena capped at min(host RAM / 4,
//      32 GiB), else standalone cuMemAllocManaged).
//   4. Allocate standalone native VRAM via omp_target_alloc (with pressure
//      trim and managed fallback on failure), register in live_shards, and
//      update peak/profile telemetry; throws via ENZO_VFAIL if all paths fail.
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

  // Step 1: shared bin/arena pop helper; releases bin mutex BEFORE
  // insert_live to preserve strict non-nested lock ordering.
  auto try_pop_pool = [&](std::mutex &mtx,
                          std::map<std::pair<int, std::size_t>, std::vector<DevFreeEntry>> &bins,
                          std::vector<DevArenaChunk> &arenas, std::vector<void *> &open_bases,
                          std::size_t &cached_bytes, std::size_t arena_max_slab,
                          bool is_managed_flag, bool *saw_busy_out) noexcept -> void * {
    void *found_ptr = nullptr;
    DevSlabRec found_rec{};
    const std::uint64_t cur_ep = stream_current_busy_epoch();
    {
      std::lock_guard<std::mutex> lock(mtx);
      // Scan free bins within [bin, 1.5*bin] on this device for best-fit reuse.
      for (auto it = bins.lower_bound({dev, bin});
           it != bins.end() && it->first.first == dev && it->first.second <= max_reuse; ++it) {
        auto &vec = it->second;
        for (std::size_t idx = vec.size(); idx > 0; --idx) {
          if (cur_ep != 0u && vec[idx - 1].busy_epoch == cur_ep) {
            if (saw_busy_out != nullptr) {
              *saw_busy_out = true;
            }
            continue;
          }
          const DevFreeEntry entry = vec[idx - 1];
          vec[idx - 1] = vec.back();
          vec.pop_back();
          const std::size_t actual_bin = it->first.second;
          cached_bytes -= actual_bin;
          if (entry.from_arena) {
            if (DevArenaChunk *ch = DevicePoolState::find_arena_chunk(arenas, entry.ptr)) {
              ch->live_count++;
            }
          }
          found_ptr = entry.ptr;
          found_rec = DevSlabRec{actual_bin, entry.from_arena, is_managed_flag};
          break;
        }
        if (found_ptr != nullptr) {
          break;
        }
      }
      // If no recycled bin fits, bump-allocate from an open arena chunk in O(open_chunks * log N).
      if (found_ptr == nullptr && bin <= arena_max_slab && !open_bases.empty()) {
        for (std::size_t oi = 0; oi < open_bases.size();) {
          DevArenaChunk *ch = DevicePoolState::find_arena_chunk(arenas, open_bases[oi]);
          if (ch == nullptr || ch->used + 256u > ch->size) {
            open_bases[oi] = open_bases.back();
            open_bases.pop_back();
            continue;
          }
          if (ch->dev == dev && ch->used + bin <= ch->size) {
            void *ptr = static_cast<std::uint8_t *>(ch->base) + ch->used;
            ch->used += bin;
            ch->live_count++;
            if (ch->used + 256u > ch->size) {
              open_bases[oi] = open_bases.back();
              open_bases.pop_back();
            }
            found_ptr = ptr;
            found_rec = DevSlabRec{bin, true, is_managed_flag};
            break;
          }
          ++oi;
        }
      }
    }
    // Register live slab and update hit/live/peak counters outside bin mutex.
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

  auto try_pop_managed = [&](bool *saw_busy = nullptr) noexcept -> void * {
    return try_pop_pool(pool.managed_mtx, pool.managed_free_bins, pool.managed_arena_chunks,
                        pool.managed_open_arena_bases, pool.managed_cached_bytes,
                        kManagedArenaMaxSlabBytes, true, saw_busy);
  };
  auto try_pop_native = [&](bool *saw_busy = nullptr) noexcept -> void * {
    return try_pop_pool(pool.native_mtx, pool.free_bins, pool.arena_chunks, pool.open_arena_bases,
                        pool.native_cached_bytes, kDevArenaMaxSlabBytes, false, saw_busy);
  };

  // Always prefer native VRAM bins when cached; only fall back to managed slabs
  // if explicitly requested or if native VRAM headroom check below fails.
  auto try_pop_with_sync = [&](auto &&pop_fn) noexcept -> void * {
    bool saw_busy = false;
    if (void *p = pop_fn(&saw_busy)) {
      return p;
    }
    if (saw_busy && stream_has_dirty()) {
      sync_async_stream_if_dirty();
      if (void *p = pop_fn(nullptr)) {
        return p;
      }
    }
    return nullptr;
  };
  if (void *p =
          want_managed ? try_pop_with_sync(try_pop_managed) : try_pop_with_sync(try_pop_native)) {
    return p;
  }

  // Step 2: check VRAM headroom (cached) and grow native arena if allowed.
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
  // Reserve native arena chunks only up to 7/8 of device_pool_max_cached_bytes.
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

  // Allocate a new 64 MiB native chunk and hand back its leading slice.
  if (try_arena) {
    void *chunk_base = omp_target_alloc(kDevArenaChunkBytes, dev);
    if (chunk_base != nullptr) {
      void *d_ptr = chunk_base;
      {
        std::lock_guard<std::mutex> lock(pool.native_mtx);
        DevicePoolState::insert_arena_chunk_sorted(
            pool.arena_chunks, pool.open_arena_bases,
            DevArenaChunk{chunk_base, kDevArenaChunkBytes, bin, 1, dev});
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

  // Step 3: under VRAM pressure, trim idle caches before spilling to UVM.
  void *d_ptr = nullptr;
  bool is_managed = false;
  bool from_managed_arena = false;
  bool spill_to_managed = want_managed;
#if defined(__unix__)
  if (!spill_to_managed && !has_vram_headroom(bin)) {
    // Ensure no in-flight async graph/direct kernels still reference free-bin slabs before
    // releasing standalone VRAM allocations back to the CUDA driver.
    sync_async_stream_if_dirty();
    // Release idle pool free bins first so warm VRAM/graph caches are not evicted
    // unnecessarily when DevPool itself is holding gigabytes of reusable free slabs.
    {
      std::lock_guard<std::mutex> lock(pool.native_mtx);
      pool.release_native_locked(/*release_arenas=*/false);
    }
    {
      std::lock_guard<std::mutex> lock(pool.managed_mtx);
      pool.release_managed_locked(/*release_arenas=*/false, /*free_managed_cuda=*/true);
    }
    if (!has_vram_headroom(bin)) {
      evict_registered_vram_caches();
      sync_async_stream_if_dirty();
      {
        std::lock_guard<std::mutex> lock(pool.native_mtx);
        pool.release_native_locked(/*release_arenas=*/false);
      }
      {
        std::lock_guard<std::mutex> lock(pool.managed_mtx);
        pool.release_managed_locked(/*release_arenas=*/false, /*free_managed_cuda=*/true);
      }
    }
    if (!has_vram_headroom(bin)) {
      spill_to_managed = true;
    }
  }
  if (spill_to_managed) {
    if (void *mp = try_pop_managed()) {
      return mp;
    }
    // Cap managed arenas at min(25% host RAM, 32 GiB) to guard against OOM.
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
    // Prefer 64 MiB managed arena chunks; fall back to standalone allocation.
    if (try_managed_arena) {
      void *chunk_base = cuda_pin_runtime().alloc_managed(kManagedArenaChunkBytes);
      if (chunk_base != nullptr) {
        {
          std::lock_guard<std::mutex> lock(pool.managed_mtx);
          DevicePoolState::insert_arena_chunk_sorted(
              pool.managed_arena_chunks, pool.managed_open_arena_bases,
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
  // Step 4: standalone native alloc, pressure-trim retry, and live accounting.
  if (d_ptr == nullptr) {
    d_ptr = omp_target_alloc(bin, dev);
  }
  if (d_ptr == nullptr) {
    sync_async_stream_if_dirty();
    evict_registered_vram_caches();
    sync_async_stream_if_dirty();
    {
      std::lock_guard<std::mutex> lock(pool.native_mtx);
      pool.release_native_locked(/*release_arenas=*/false);
    }
    {
      std::lock_guard<std::mutex> lock(pool.managed_mtx);
      pool.release_managed_locked(/*release_arenas=*/false, /*free_managed_cuda=*/true);
    }
#if defined(__unix__)
    // Retry native alloc only if fresh VRAM headroom allows; else spill to UVM.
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
  // Register allocated slab in live_shards and update miss/peak/profile stats.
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

// Returns a device slab `d_ptr` (requested size `bytes`) to its native or
// managed free bin (delegates to free_host_slab under unified memory). Arena
// sub-slabs decrement their parent chunk's live_count and always return to the
// bin for chunk reuse; standalone slabs return only when <= half the cache cap
// and within device_pool_max_cached_bytes(), otherwise freeing outside locks.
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
  if (!g_device_pool_alive.load(std::memory_order_acquire)) {
    return;
  }
  if (tls_batch_slab_free != nullptr) {
    tls_batch_slab_free->enqueue_dev(d_ptr, bytes);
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
  auto recycle_into_pool =
      [&](std::mutex &mtx, std::map<std::pair<int, std::size_t>, std::vector<DevFreeEntry>> &bins,
          std::vector<DevArenaChunk> &arenas, std::size_t &cached_bytes,
          bool managed_flag) noexcept -> bool {
    // Decrement arena chunk refcount in O(log N) and recycle or schedule standalone free.
    std::lock_guard<std::mutex> lock(mtx);
    if (from_arena) {
      if (DevArenaChunk *ch = DevicePoolState::find_arena_chunk(arenas, d_ptr)) {
        if (ch->live_count > 0) {
          ch->live_count--;
        }
      }
    }
    if (from_arena || (max_cached > 0 && actual_bin <= max_cached / 2 &&
                       cached_bytes + actual_bin <= max_cached)) {
      const std::uint64_t bep = stream_current_busy_epoch();
      bins[{dev, actual_bin}].push_back(DevFreeEntry{d_ptr, from_arena, managed_flag, bep});
      cached_bytes += actual_bin;
      return true;
    }
    return false;
  };
  const bool recycled =
      is_managed ? recycle_into_pool(pool.managed_mtx, pool.managed_free_bins,
                                     pool.managed_arena_chunks, pool.managed_cached_bytes, true)
                 : recycle_into_pool(pool.native_mtx, pool.free_bins, pool.arena_chunks,
                                     pool.native_cached_bytes, false);
  if (recycled) {
    return;
  }
  // Free oversized standalone allocations after releasing pool mutexes.
  sync_async_stream_if_dirty();
  if (is_managed) {
#if defined(__unix__)
    cuda_pin_runtime().free_managed(d_ptr);
#endif
  } else {
    omp_target_free(d_ptr, dev);
  }
#elif defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(ENZO_OMP_UNIFIED_MEMORY)
  if (d_ptr != nullptr) {
    free_host_slab(d_ptr, bytes);
  }
#endif
}

// Prefetches `[ptr, ptr + bytes)` to the active GPU when any managed-memory
// fallback slab exists and `ptr` is currently tracked as a live managed slab.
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

// Launches a trivial 1-scalar OpenMP target probe to initialize the GPU
// context ahead of timed work and captures initial VRAM info via
// query_vram_info. Returns true if the target probe executed on device.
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

// Zero-fills `bytes` at device pointer `d_ptr`. Uses std::memset on host or
// unified memory, defers into tls_batch_zero / tls_batch_h2d when active, tries
// driver cuMemsetD8 first, and otherwise runs an OpenMP target loop (64-bit
// word stores when 8-byte aligned, byte stores otherwise).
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
    tls_batch_h2d->push_back(
        ScopedBatchH2D::Item{d_ptr, nullptr, bytes, 0, enzo::target::FieldGroupIndex::kCount});
    return;
  }
  if (stream_async_enabled() && stream_memset_d8_async(d_ptr, 0u, bytes)) {
    return;
  }
  sync_async_stream_if_dirty();
#if !defined(ENZO_OMP_UNIFIED_MEMORY) && defined(__unix__)
  if (cuda_pin_runtime().memset_zero_device(d_ptr, bytes)) {
    return;
  }
#endif
  const int dev = enzo::target::target_device();
  auto *raw = static_cast<unsigned char *>(d_ptr);
  // Fallback OpenMP target zero kernel: 64-bit stores for 8B-aligned slabs.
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

void register_batch_zero_launcher(BatchZeroLauncherFn fn) noexcept {
  g_batch_zero_launcher.store(fn, std::memory_order_release);
}

void register_device_stream_ops(const DeviceStreamOps &ops) noexcept {
  if (g_stream_ops_state.load(std::memory_order_acquire) < 0) {
    g_active_stream_ops.store(&g_empty_stream_ops, std::memory_order_release);
    return;
  }
  StreamOpsRegistry &reg = stream_ops_registry();
  std::lock_guard<std::mutex> lock(reg.mtx);
  const std::size_t next = (reg.idx + 1u) & 1u;
  reg.slots[next] = ops;
  reg.idx = next;
  g_active_stream_ops.store(&reg.slots[next], std::memory_order_release);
}

const DeviceStreamOps &device_stream_ops() noexcept {
  const DeviceStreamOps *p = g_active_stream_ops.load(std::memory_order_acquire);
  return (p != nullptr) ? *p : g_empty_stream_ops;
}

void sync_async_stream_if_dirty() noexcept {
  const DeviceStreamOps &ops = device_stream_ops();
  if (ops.sync_if_dirty != nullptr) {
    ops.sync_if_dirty();
  }
}

// Zero-fills `count` device buffers in one OpenMP target launch (or sequential
// std::memset on host/USM builds). Builds a compact descriptor list and
// prefix-sum work-item offset array on the host, uploads them via
// ScopedStagingBuffer with 16-byte aligned section offsets, and maps each GPU
// thread to its owning slab via binary search over `d_offs`.
//
// 8-byte-aligned slabs emit 64-bit word stores plus any trailing tail bytes;
// unaligned slabs emit byte stores. Single-slab batches bypass staging and
// delegate directly to zero_device_slab.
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
  // Build slab descriptors and prefix-sum work-item offsets (64-bit words when
  // 8-byte aligned, raw bytes otherwise).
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
  // Bypass staging overhead for a single slab; temporarily clear tls_batch_zero
  // so zero_device_slab executes immediately instead of re-enqueueing.
  if (n_slabs == 1) {
    auto *saved = tls_batch_zero;
    tls_batch_zero = nullptr;
    zero_device_slab(h_descs[0].ptr, h_descs[0].bytes);
    tls_batch_zero = saved;
    return;
  }
  // Pack descriptors and 16B-aligned offset table into one H2D staging upload.
  const std::size_t descs_bytes = n_slabs * sizeof(ZeroSlabDesc);
  const std::size_t offs_off = (descs_bytes + 15u) & ~std::size_t(15u);
  const std::size_t offs_bytes = (n_slabs + 1) * sizeof(std::size_t);
  const std::size_t pack_bytes = offs_off + offs_bytes;
  ScopedStagingBuffer stage(pack_bytes);
  std::memcpy(stage.host(), h_descs.data(), descs_bytes);
  std::memcpy(stage.host() + offs_off, h_offs.data(), offs_bytes);

  const auto *d_descs = reinterpret_cast<const ZeroSlabDesc *>(stage.device());
  const auto *d_offs = reinterpret_cast<const std::size_t *>(stage.device() + offs_off);
  if (auto fn = g_batch_zero_launcher.load(std::memory_order_acquire);
      fn != nullptr &&
      fn(stage.device(), stage.host(), pack_bytes, d_descs, d_offs, n_slabs, total_items)) {
    return;
  }
  stage.upload(pack_bytes, 0, enzo::target::FieldGroupIndex::kCount);
  sync_async_stream_if_dirty();
  const int dev = enzo::target::target_device();
  // Binary-search d_offs per global work item to locate its target slab.
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_descs, d_offs) \
    device(dev) firstprivate(n_slabs, total_items)
  for (std::size_t w = 0; w < total_items; ++w) {
    enzo::pdf::zero_slabs_batch_item(d_descs, d_offs, n_slabs, w);
  }
#else
  for (std::size_t i = 0; i < count; ++i) {
    if (d_ptrs[i] != nullptr && bytes[i] > 0) {
      std::memset(d_ptrs[i], 0, bytes[i]);
    }
  }
#endif
}

// Installs this scope's queue as tls_batch_zero (saving any outer scope) so
// subsequent zero_device_slab calls coalesce until flush() or destruction.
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

// Restores the enclosing tls_batch_zero queue and dispatches queued zero-fills
// via zero_device_slab (1 item) or zero_device_slabs_batch (>1 items). No-op
// when already flushed or inactive on host/unified-memory builds.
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

// Flushes any remaining queued zero-fills, falling back to per-item
// zero_device_slab on exception so destructors never terminate and
// tls_batch_zero is always restored.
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

// Installs this scope's queue as tls_batch_h2d on discrete-GPU offload builds;
// when `only_if_inactive` is true and a batch is already open, becomes a no-op
// so nested helpers coalesce into the caller's batch.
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

// Restores the enclosing tls_batch_h2d queue and submits all queued H2D copies
// and zero-fills through CudaPinRuntime::async_h2d_batch.
//
// On success, attributes aggregate H2D bytes, call count, and elapsed time,
// distributing wall time proportionally by byte share across each item's
// field group and profiler level. On bounce-ring failure, replays every item
// sequentially via zero_device_slab / memcpy_h2d_impl to preserve semantics.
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
  bool ok = false;
  // Fast zero-sync stream-ordered path on the active graph backend stream whenever all
  // batched transfers are zero-fills or <= 64 KiB payloads (CUDA copies <= 64 KiB pageable
  // payloads synchronously into its command buffer before returning, keeping h_src safe
  // without stalling the GPU pipeline via sync_async_stream_if_dirty()).
  const DeviceStreamOps &ops = device_stream_ops();
  if (stream_async_enabled() && ops.memset_d8_async != nullptr && ops.memcpy_h2d_async != nullptr) {
    bool all_small_or_zero = true;
    for (std::size_t i = 0; i < n; ++i) {
      if (reqs[i].h_src != nullptr && reqs[i].bytes > 65536u) {
        all_small_or_zero = false;
        break;
      }
    }
    if (all_small_or_zero) {
      thread_local std::uint8_t tls_small_pageable[65536];
      bool all_enq = true;
      for (std::size_t i = 0; i < n; ++i) {
        if (reqs[i].bytes == 0u) {
          continue;
        }
        if (reqs[i].h_src == nullptr) {
          if (!ops.memset_d8_async(reqs[i].d_dst, 0u, reqs[i].bytes)) {
            all_enq = false;
            break;
          }
        } else {
          const void *src_p = reqs[i].h_src;
          if (reqs[i].is_pinned) {
            std::memcpy(tls_small_pageable, src_p, reqs[i].bytes);
            src_p = tls_small_pageable;
          }
          if (!ops.memcpy_h2d_async(reqs[i].d_dst, src_p, reqs[i].bytes)) {
            all_enq = false;
            break;
          }
        }
      }
      if (all_enq) {
        ok = true;
      }
    }
  }
  if (!ok) {
    sync_async_stream_if_dirty();
  }
  if (!ok) {
    // Batch >= 8 zero-fills into a single enzo_zero_slabs_batch kernel launch on the
    // active compute stream so thousands of zero fields overlap concurrently with PCIe
    // H2D DMA on bounce_stream instead of issuing thousands of cuMemsetD8Async calls.
    std::size_t num_zeros = 0;
    for (std::size_t i = 0; i < n; ++i) {
      if (reqs[i].h_src == nullptr && reqs[i].d_dst != nullptr && reqs[i].bytes > 0) {
        ++num_zeros;
      }
    }
    if (num_zeros >= 8 && g_batch_zero_launcher.load(std::memory_order_acquire) != nullptr) {
      thread_local std::vector<void *> z_ptrs;
      thread_local std::vector<std::size_t> z_bytes;
      thread_local std::vector<CudaPinRuntime::BounceH2DReq> h2d_only;
      z_ptrs.clear();
      z_bytes.clear();
      h2d_only.clear();
      z_ptrs.reserve(num_zeros);
      z_bytes.reserve(num_zeros);
      h2d_only.reserve(n - num_zeros);
      for (std::size_t i = 0; i < n; ++i) {
        if (reqs[i].h_src == nullptr && reqs[i].d_dst != nullptr && reqs[i].bytes > 0) {
          z_ptrs.push_back(reqs[i].d_dst);
          z_bytes.push_back(reqs[i].bytes);
        } else if (reqs[i].h_src != nullptr && reqs[i].d_dst != nullptr && reqs[i].bytes > 0) {
          h2d_only.push_back(reqs[i]);
        }
      }
      // Dispatch single batched zero kernel on the active backend stream, then stream H2D
      // DMA concurrently on bounce_stream.
      zero_device_slabs_batch(z_ptrs.data(), z_bytes.data(), z_ptrs.size());
      ok = h2d_only.empty() ? true
                            : cuda_pin_runtime().async_h2d_batch(h2d_only.data(), h2d_only.size());
    } else {
      ok = cuda_pin_runtime().async_h2d_batch(reqs.data(), n);
    }
  }
  const auto dt_ns =
      std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t0)
          .count();
  // Attribute batch elapsed time across field groups and profiler levels by
  // byte fraction; ignore zero-fill entries (h_src == nullptr) in H2D totals.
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
    // Bounce ring unavailable or failed: replay items synchronously in order.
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

// Flushes pending batched H2D transfers and swallows exceptions so destructors
// never terminate while guaranteeing tls_batch_h2d is restored.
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

ScopedBatchSlabFree::ScopedBatchSlabFree() noexcept {
  prev_ = tls_batch_slab_free;
  tls_batch_slab_free = this;
  active_ = true;
}

ScopedBatchSlabFree::~ScopedBatchSlabFree() noexcept {
  flush();
}

void ScopedBatchSlabFree::flush() noexcept {
  if (!active_) {
    return;
  }
  tls_batch_slab_free = prev_;
  active_ = false;

  // 1) Batch-return host slabs under a single HostPool::mtx acquisition and free
  //    over-cap pageable slabs in parallel OpenMP outside all locks.
  if (!host_items_.empty() && g_host_pool_alive.load(std::memory_order_acquire)) {
    HostPoolState &pool = host_pool();
    const std::size_t host_cap = host_pool_max_cached_bytes();
    std::vector<void *> pageable_to_free;
    std::vector<std::pair<void *, std::size_t>> pinned_to_free;
    std::uint64_t live_sub = 0;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    const std::uint64_t dirty_ep = stream_current_busy_epoch();
    {
      std::unique_lock<std::mutex> lock(pool.mtx);
      for (const auto &it_item : host_items_) {
        void *ptr = it_item.first;
        std::size_t actual_bin = round_up_pool_bin(it_item.second);
        bool is_pinned = false;
        auto it = pool.live_slabs.find(ptr);
        while (it != pool.live_slabs.end() && it->second.pinning_in_flight) {
          pool.pin_cv.wait(lock);
          it = pool.live_slabs.find(ptr);
        }
        if (it != pool.live_slabs.end()) {
          actual_bin = it->second.bin;
          is_pinned = it->second.pinned;
          pool.live_slabs.erase(it);
        }
        live_sub += static_cast<std::uint64_t>(actual_bin);
        if (actual_bin <= host_cap / 2 && pool.cached_bytes + actual_bin <= host_cap) {
          const std::uint64_t bep = is_pinned ? dirty_ep : 0u;
          auto &bins = is_pinned ? pool.pinned_free_bins : pool.pageable_free_bins;
          bins[actual_bin].push_back(HostFreeEntry{ptr, bep});
          pool.cached_bytes += actual_bin;
        } else if (is_pinned) {
          pinned_to_free.emplace_back(ptr, actual_bin);
        } else {
          pageable_to_free.push_back(ptr);
        }
      }
    }
    atomic_stats().host_live_bytes.fetch_sub(live_sub, std::memory_order_relaxed);
    if (!pinned_to_free.empty()) {
      sync_async_stream_if_dirty();
      for (const auto &pf : pinned_to_free) {
        unregister_pinned_ptr(pf.first, pf.second);
        std::free(pf.first);
      }
    }
    if (!pageable_to_free.empty()) {
      const std::size_t nf = pageable_to_free.size();
#ifdef _OPENMP
      const bool par_free = (nf >= 32 && enzo_omp::max_threads() > 1 && !omp_in_parallel());
#pragma omp parallel for if (par_free) schedule(static)
#endif
      for (std::size_t fi = 0; fi < nf; ++fi) {
        std::free(pageable_to_free[fi]);
      }
    }
#else
    {
      std::lock_guard<std::mutex> lock(pool.mtx);
      for (const auto &it_item : host_items_) {
        const std::size_t actual_bin = round_up_pool_bin(it_item.second);
        live_sub += static_cast<std::uint64_t>(actual_bin);
        if (actual_bin <= host_cap / 2 && pool.cached_bytes + actual_bin <= host_cap) {
          pool.pageable_free_bins[actual_bin].push_back(HostFreeEntry{it_item.first, 0u});
          pool.cached_bytes += actual_bin;
        } else {
          pageable_to_free.push_back(it_item.first);
        }
      }
    }
    atomic_stats().host_live_bytes.fetch_sub(live_sub, std::memory_order_relaxed);
    for (void *p : pageable_to_free) {
      std::free(p);
    }
#endif
  }
  host_items_.clear();

  // 2) Batch-return discrete device slabs under a single native_mtx / managed_mtx lock.
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY)
  if (!dev_items_.empty() && g_device_pool_alive.load(std::memory_order_acquire)) {
    const int dev = enzo::target::target_device();
    const std::size_t max_cached = device_pool_max_cached_bytes();
    DevicePoolState &pool = device_pool_state();
    struct DevFreeRec {
      void *ptr;
      std::size_t bin;
      bool from_arena;
      bool is_managed;
    };
    std::vector<DevFreeRec> native_recs;
    std::vector<DevFreeRec> managed_recs;
    native_recs.reserve(dev_items_.size());
    std::uint64_t dev_live_sub = 0;
    for (const auto &it_item : dev_items_) {
      void *d_ptr = it_item.first;
      std::size_t actual_bin = round_up_pool_bin(it_item.second);
      bool from_arena = false;
      bool is_managed = false;
      DevSlabRec rec{};
      if (pool.erase_live(d_ptr, rec)) {
        actual_bin = rec.bin;
        from_arena = rec.from_arena;
        is_managed = rec.is_managed;
      }
      dev_live_sub += static_cast<std::uint64_t>(actual_bin);
      if (is_managed) {
        managed_recs.push_back(DevFreeRec{d_ptr, actual_bin, from_arena, true});
      } else {
        native_recs.push_back(DevFreeRec{d_ptr, actual_bin, from_arena, false});
      }
    }
    atomic_stats().dev_live_bytes.fetch_sub(dev_live_sub, std::memory_order_relaxed);
    const std::uint64_t bep = stream_current_busy_epoch();
    std::vector<void *> native_to_free;
    if (!native_recs.empty()) {
      std::lock_guard<std::mutex> lock(pool.native_mtx);
      DevArenaChunk *last_ch = nullptr;
      for (const auto &r : native_recs) {
        if (r.from_arena) {
          DevArenaChunk *ch = nullptr;
          if (last_ch != nullptr &&
              static_cast<const char *>(r.ptr) >= static_cast<const char *>(last_ch->base) &&
              static_cast<const char *>(r.ptr) <
                  static_cast<const char *>(last_ch->base) + last_ch->size) {
            ch = last_ch;
          } else {
            ch = DevicePoolState::find_arena_chunk(pool.arena_chunks, r.ptr);
            last_ch = ch;
          }
          if (ch != nullptr && ch->live_count > 0) {
            ch->live_count--;
          }
        }
        if (r.from_arena || (max_cached > 0 && r.bin <= max_cached / 2 &&
                             pool.native_cached_bytes + r.bin <= max_cached)) {
          pool.free_bins[{dev, r.bin}].push_back(DevFreeEntry{r.ptr, r.from_arena, false, bep});
          pool.native_cached_bytes += r.bin;
        } else {
          native_to_free.push_back(r.ptr);
        }
      }
    }
    std::vector<void *> managed_to_free;
    if (!managed_recs.empty()) {
      std::lock_guard<std::mutex> lock(pool.managed_mtx);
      for (const auto &r : managed_recs) {
        if (r.from_arena) {
          if (DevArenaChunk *ch =
                  DevicePoolState::find_arena_chunk(pool.managed_arena_chunks, r.ptr)) {
            if (ch->live_count > 0) {
              ch->live_count--;
            }
          }
        }
        if (r.from_arena || (max_cached > 0 && r.bin <= max_cached / 2 &&
                             pool.managed_cached_bytes + r.bin <= max_cached)) {
          pool.managed_free_bins[{dev, r.bin}].push_back(
              DevFreeEntry{r.ptr, r.from_arena, true, bep});
          pool.managed_cached_bytes += r.bin;
        } else {
          managed_to_free.push_back(r.ptr);
        }
      }
    }
    if (!native_to_free.empty() || !managed_to_free.empty()) {
      sync_async_stream_if_dirty();
      for (void *p : native_to_free) {
        omp_target_free(p, dev);
      }
#if defined(__unix__)
      for (void *p : managed_to_free) {
        cuda_pin_runtime().free_managed(p);
      }
#endif
    }
  }
#endif
  dev_items_.clear();
}

void memcpy_h2d(void *d_dst, const void *h_src, std::size_t bytes, int level,
                enzo::target::FieldGroupIndex group) {
  memcpy_h2d_impl(d_dst, h_src, bytes, level, group, /*try_pin=*/true);
}

void memcpy_d2h(void *h_dst, const void *d_src, std::size_t bytes, int level,
                enzo::target::FieldGroupIndex group) {
  memcpy_d2h_impl(h_dst, d_src, bytes, level, group, /*try_pin=*/true);
}

// Copies `bytes` between two device pointers `d_src` and `d_dst` on the active
// target device via omp_target_memcpy (std::memmove under unified memory) and
// records aggregate D2D byte, call, and duration counters. Throws via
// ENZO_VFAIL if omp_target_memcpy returns a nonzero error code.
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
  bool done_async = false;
  if (stream_async_enabled() && stream_memcpy_d2d_async(d_dst, d_src, bytes)) {
    done_async = true;
  }
  if (!done_async) {
    sync_async_stream_if_dirty();
  }
  if (!done_async) {
    const int rc = omp_target_memcpy(d_dst, const_cast<void *>(d_src), bytes, 0, 0, dev, dev);
    if (rc != 0) {
      ENZO_VFAIL("EnzoDevicePool::memcpy_d2d failed (rc={}, bytes={}).\n", rc, bytes);
    }
  }
  const auto dt_ns =
      std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t0)
          .count();
  AtomicPoolStats &st = atomic_stats();
  st.d2d_bytes.fetch_add(static_cast<std::uint64_t>(bytes), std::memory_order_relaxed);
  st.d2d_calls.fetch_add(1, std::memory_order_relaxed);
  if (dt_ns > 0) {
    st.d2d_ns.fetch_add(static_cast<std::uint64_t>(dt_ns), std::memory_order_relaxed);
  }
#endif
}

void record_external_h2d([[maybe_unused]] std::size_t bytes,
                         [[maybe_unused]] enzo::target::FieldGroupIndex group) noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (bytes == 0) {
    return;
  }
  AtomicPoolStats &st = atomic_stats();
  st.h2d_bytes.fetch_add(static_cast<std::uint64_t>(bytes), std::memory_order_relaxed);
  st.h2d_calls.fetch_add(1, std::memory_order_relaxed);
  const std::size_t g = group_slot(group);
  st.groups[g].h2d_bytes.fetch_add(static_cast<std::uint64_t>(bytes), std::memory_order_relaxed);
  st.groups[g].h2d_calls.fetch_add(1, std::memory_order_relaxed);
#endif
}

void record_external_d2h([[maybe_unused]] std::size_t bytes,
                         [[maybe_unused]] enzo::target::FieldGroupIndex group) noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (bytes == 0) {
    return;
  }
  AtomicPoolStats &st = atomic_stats();
  st.d2h_bytes.fetch_add(static_cast<std::uint64_t>(bytes), std::memory_order_relaxed);
  st.d2h_calls.fetch_add(1, std::memory_order_relaxed);
  const std::size_t g = group_slot(group);
  st.groups[g].d2h_bytes.fetch_add(static_cast<std::uint64_t>(bytes), std::memory_order_relaxed);
  st.groups[g].d2h_calls.fetch_add(1, std::memory_order_relaxed);
#endif
}

// Acquires a reusable host+device staging slot of at least `bytes` bytes for
// the active target device (host-only pointer aliasing when GPU offload is
// disabled or compiled with unified memory).
//
// Steps:
//   1. Under StagingPoolState::mtx, claim the smallest idle slot with matching
//      device and cap >= bytes, else the largest idle slot, else append a new
//      slot marked in_use=true.
//   2. If the claimed slot is missing, wrong-device, or undersized, tear down
//      its old buffers and allocate page-aligned host memory sized to
//      max(align_up_page(bytes), max(64 KiB, 2 * old_cap)).
//   3. On discrete-GPU Linux builds, CAS-reserve pinned_host_pool_max_bytes()
//      headroom and attempt CUDA host registration for zero-bounce DMA.
//   4. Allocate paired device memory via omp_target_alloc (with one cache-trim
//      retry) and publish the initialized slot under StagingPoolState::mtx.
//
// Throws via ENZO_VFAIL on unrecoverable host or device OOM after resetting
// the slot so it is not leaked. Thread-safe across concurrent callers.
ScopedStagingBuffer::ScopedStagingBuffer(std::size_t bytes) {
  if (bytes == 0) {
    return;
  }
  // Step 1: pick best-fit idle slot (same device, cap >= bytes) or largest,
  // skipping any slot still referenced by an in-flight async graph stream op.
  StagingPoolState &sp = staging_pool();
  const int cur_dev = enzo::target::gpu_active() ? enzo::target::target_device() : -1;
  StagingSlot local{};
  int chosen = -1;
  for (int attempt = 0; attempt < 2; ++attempt) {
    const std::uint64_t cur_ep = stream_current_busy_epoch();
    bool need_sync_retry = false;
    {
      std::lock_guard<std::mutex> lock(sp.mtx);
      int best_fit = -1;
      int largest_free = -1;
      for (int i = 0; i < static_cast<int>(sp.slots.size()); ++i) {
        const StagingSlot &s = sp.slots[static_cast<std::size_t>(i)];
        if (s.in_use || (cur_ep != 0u && s.busy_epoch == cur_ep)) {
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
        // Scale async staging-slot ceiling hardware-agnostically with GPU VRAM so deep
        // multi-stage async subcycles never hit mid-pipeline sync stalls on large-VRAM GPUs.
        static const std::size_t soft_slot_cap = []() noexcept -> std::size_t {
          std::size_t total_b = 0;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY)
          total_b = g_initial_vram_total_bytes.load(std::memory_order_acquire);
#endif
          if (total_b == 0u) {
            std::size_t free_b = 0;
            if (!query_vram_info_cached(0u, &free_b, &total_b) || total_b == 0u) {
              return 32u;
            }
          }
          constexpr std::size_t k16GiB = std::size_t(16) * 1024u * 1024u * 1024u;
          constexpr std::size_t k32GiB = std::size_t(32) * 1024u * 1024u * 1024u;
          if (total_b <= k16GiB) {
            return 32u;
          }
          if (total_b <= k32GiB) {
            return 64u;
          }
          return 128u;
        }();
        if (attempt == 0 && cur_ep != 0u && sp.slots.size() >= soft_slot_cap) {
          need_sync_retry = true;
        } else {
          chosen = static_cast<int>(sp.slots.size());
          sp.slots.push_back(StagingSlot{});
        }
      }
      if (!need_sync_retry) {
        sp.slots[static_cast<std::size_t>(chosen)].in_use = true;
        sp.slots[static_cast<std::size_t>(chosen)].busy_epoch = 0u;
        local = sp.slots[static_cast<std::size_t>(chosen)];
      }
    }
    if (!need_sync_retry) {
      break;
    }
    sync_async_stream_if_dirty();
  }

  if (local.cap < bytes || local.dev != cur_dev || local.h_ptr == nullptr ||
      local.d_ptr == nullptr) {
    // Step 2: release stale buffers and grow page-aligned host buffer by >= 2x.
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
    // Step 3: CAS-reserve pinned byte budget before calling cuMemHostRegister.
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
    // Step 4: allocate paired device slab (retry once after cache trim).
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
    // Publish initialized slot under sp.mtx and cache raw pointers on `this`.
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

// Releases the acquired staging slot back to the idle pool (in_use=false)
// while retaining its host/device buffers and pinning state for reuse.
ScopedStagingBuffer::~ScopedStagingBuffer() noexcept {
  if (slot_id_ < 0 || !g_staging_pool_alive.load(std::memory_order_acquire)) {
    return;
  }
  const std::uint64_t bep = stream_current_busy_epoch();
  StagingPoolState &sp = staging_pool();
  std::lock_guard<std::mutex> lock(sp.mtx);
  if (static_cast<std::size_t>(slot_id_) < sp.slots.size()) {
    sp.slots[static_cast<std::size_t>(slot_id_)].busy_epoch = bep;
    sp.slots[static_cast<std::size_t>(slot_id_)].in_use = false;
  }
}

void ScopedStagingBuffer::upload(std::size_t bytes, int level,
                                 enzo::target::FieldGroupIndex group) const {
  upload_bytes_impl(device_, host_, bytes, level, group);
}

void ScopedStagingBuffer::upload_to(void *d_dst, std::size_t bytes, int level,
                                    enzo::target::FieldGroupIndex group) const {
  upload_bytes_impl(d_dst, host_, bytes, level, group);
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
  if (device_ == nullptr || host_ == nullptr) {
    return;
  }
  upload_bytes_impl(device_ + offset, host_ + offset, bytes, level, group);
}

void ScopedStagingBuffer::download_slice(std::size_t offset, std::size_t bytes, int level,
                                         enzo::target::FieldGroupIndex group) const {
  if (bytes == 0 || device_ == nullptr || host_ == nullptr || device_ == host_) {
    return;
  }
  memcpy_d2h_impl(host_ + offset, device_ + offset, bytes, level, group, /*try_pin=*/false);
}

// Frees idle non-arena slabs and empty arena chunks from both native and
// managed device pools, evicting registered static VRAM caches and
// invalidating vram_cache / clearing pressure latch.
void trim_device_free_caches() noexcept {
  sync_async_stream_if_dirty();
  evict_registered_vram_caches();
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

// Unregisters and frees all idle host-pool slabs, then trims idle native and
// managed device-pool caches via trim_device_free_caches().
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

// Queries the active GPU's streaming multiprocessor (SM) or compute unit (CU)
// count for team-count sizing. Uses the retained CudaPinRuntime handle first,
// then falls back to dlopen/dlsym on libcuda.so.1 (USM builds, attribute 16)
// and libamdhip64.so (AMD HIP devices, attribute 63). Returns 0 if unavailable
// or when running in host-target test mode.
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
  // AMD ROCm/HIP fallback: query hipDeviceAttributeMultiprocessorCount (63).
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

bool query_device_pci_bus_id(char *out_buf, std::size_t buf_len) noexcept {
  if (out_buf == nullptr || buf_len < 16u) {
    return false;
  }
  out_buf[0] = '\0';
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(__unix__)
  if (!enzo::target::gpu_active() ||
      enzo::target::device_mode() == enzo::target::DeviceMode::kHostTargetTest) {
    return false;
  }
  const int dev = enzo::target::target_device();
  using CuInitFn = int (*)(unsigned int);
  using CuDevGetFn = int (*)(int *, int);
  using CuPciFn = int (*)(char *, int, int);
  auto fn_init = reinterpret_cast<CuInitFn>(dlsym(RTLD_DEFAULT, "cuInit"));
  auto fn_dev = reinterpret_cast<CuDevGetFn>(dlsym(RTLD_DEFAULT, "cuDeviceGet"));
  auto fn_pci = reinterpret_cast<CuPciFn>(dlsym(RTLD_DEFAULT, "cuDeviceGetPCIBusId"));
  if (!fn_init || !fn_dev || !fn_pci) {
    void *h = dlopen("libcuda.so.1", RTLD_LAZY | RTLD_GLOBAL);
    if (h != nullptr) {
      fn_init = reinterpret_cast<CuInitFn>(dlsym(h, "cuInit"));
      fn_dev = reinterpret_cast<CuDevGetFn>(dlsym(h, "cuDeviceGet"));
      fn_pci = reinterpret_cast<CuPciFn>(dlsym(h, "cuDeviceGetPCIBusId"));
    }
  }
  if (fn_init && fn_dev && fn_pci && fn_init(0u) == 0) {
    int cudev = 0;
    if (fn_dev(&cudev, dev) == 0 && fn_pci(out_buf, static_cast<int>(buf_len), cudev) == 0 &&
        out_buf[0] != '\0') {
      out_buf[buf_len - 1u] = '\0';
      return true;
    }
  }
  using HipPciFn = int (*)(char *, int, int);
  auto fn_hip_pci = reinterpret_cast<HipPciFn>(dlsym(RTLD_DEFAULT, "hipDeviceGetPCIBusId"));
  if (!fn_hip_pci) {
    void *h = dlopen("libamdhip64.so", RTLD_LAZY | RTLD_GLOBAL);
    if (h != nullptr) {
      fn_hip_pci = reinterpret_cast<HipPciFn>(dlsym(h, "hipDeviceGetPCIBusId"));
    }
  }
  if (fn_hip_pci && fn_hip_pci(out_buf, static_cast<int>(buf_len), dev) == 0 &&
      out_buf[0] != '\0') {
    out_buf[buf_len - 1u] = '\0';
    return true;
  }
  return false;
#else
  return false;
#endif
}

// Releases all GPU and pinned-host resources cleanly before process exit or
// runtime teardown: cooling device tables, DMA bounce ring, staging buffers,
// host pool slabs, and native/managed device arenas.
// Safe while CUDA/OpenMP runtimes remain active (unregisters pinned pages).
void shutdown() noexcept {
  evict_registered_vram_caches();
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

namespace {

struct VramCacheEvictorRegistry {
  std::mutex mtx;
  std::vector<void (*)() noexcept> callbacks;
  std::vector<void (*)(int) noexcept> level_callbacks;
  std::atomic<bool> in_progress{false};
  std::atomic<std::uint64_t> eviction_gen{0u};
};

VramCacheEvictorRegistry &vram_cache_evictor_registry() {
  static VramCacheEvictorRegistry reg;
  return reg;
}

struct LevelEpochInvalidatorRegistry {
  std::atomic<std::uint64_t> global_gen{1u};
  std::array<std::atomic<std::uint64_t>, MAX_DEPTH_OF_HIERARCHY> level_gen{};
  std::mutex mtx;
  std::vector<void (*)() noexcept> callbacks;

  LevelEpochInvalidatorRegistry() noexcept {
    for (auto &g : level_gen) {
      g.store(1u, std::memory_order_relaxed);
    }
  }
};

LevelEpochInvalidatorRegistry &level_epoch_registry() {
  static LevelEpochInvalidatorRegistry reg;
  return reg;
}

struct DeferredGpuErrorRegistry {
  std::mutex mtx;
  std::vector<void (*)()> flushers;
  std::atomic<int> window_depth{0};
};

DeferredGpuErrorRegistry &deferred_error_registry() {
  static DeferredGpuErrorRegistry reg;
  return reg;
}

}  // namespace

void register_vram_cache_evictor(void (*cb)() noexcept) {
  if (cb == nullptr) {
    return;
  }
  auto &reg = vram_cache_evictor_registry();
  std::lock_guard<std::mutex> lock(reg.mtx);
  for (auto existing : reg.callbacks) {
    if (existing == cb) {
      return;
    }
  }
  reg.callbacks.push_back(cb);
}

void evict_registered_vram_caches() noexcept {
  auto &reg = vram_cache_evictor_registry();
  bool expected = false;
  if (!reg.in_progress.compare_exchange_strong(expected, true, std::memory_order_acq_rel)) {
    return;
  }
  reg.eviction_gen.fetch_add(1u, std::memory_order_acq_rel);
  sync_async_stream_if_dirty();
  std::vector<void (*)() noexcept> cbs;
  {
    std::lock_guard<std::mutex> lock(reg.mtx);
    cbs = reg.callbacks;
  }
  for (auto cb : cbs) {
    if (cb != nullptr) {
      cb();
    }
  }
  reg.in_progress.store(false, std::memory_order_release);
}

void register_vram_cache_level_evictor(void (*cb)(int min_level) noexcept) {
  if (cb == nullptr) {
    return;
  }
  auto &reg = vram_cache_evictor_registry();
  std::lock_guard<std::mutex> lock(reg.mtx);
  for (auto existing : reg.level_callbacks) {
    if (existing == cb) {
      return;
    }
  }
  reg.level_callbacks.push_back(cb);
}

void evict_registered_vram_caches_from_level(int min_level) noexcept {
  auto &reg = vram_cache_evictor_registry();
  bool expected = false;
  if (!reg.in_progress.compare_exchange_strong(expected, true, std::memory_order_acq_rel)) {
    return;
  }
  reg.eviction_gen.fetch_add(1u, std::memory_order_acq_rel);
  sync_async_stream_if_dirty();
  std::vector<void (*)(int) noexcept> cbs;
  {
    std::lock_guard<std::mutex> lock(reg.mtx);
    cbs = reg.level_callbacks;
  }
  const int ml = std::max(0, min_level);
  for (auto cb : cbs) {
    if (cb != nullptr) {
      cb(ml);
    }
  }
  reg.in_progress.store(false, std::memory_order_release);
}

std::uint64_t vram_eviction_generation() noexcept {
  return vram_cache_evictor_registry().eviction_gen.load(std::memory_order_acquire);
}

std::size_t vram_cache_budget_bytes(double fraction, std::size_t max_cap_bytes,
                                    std::size_t min_free_margin_bytes) noexcept {
  if (max_cap_bytes == 0u || fraction <= 0.0) {
    return 0u;
  }
  std::size_t free_b = 0u;
  std::size_t total_b = 0u;
  if (!query_vram_info_cached(0u, &free_b, &total_b) || total_b == 0u) {
    return max_cap_bytes;
  }
  std::size_t eff_free = free_b;
  if (g_device_pool_alive.load(std::memory_order_acquire)) {
    DevicePoolState &dp = device_pool_state();
    std::lock_guard<std::mutex> lock(dp.native_mtx);
    eff_free = std::min(total_b, free_b + dp.native_cached_bytes);
  }
  const std::size_t floor_margin = std::min(min_free_margin_bytes, total_b / 4u);
  if (eff_free < floor_margin || eff_free < total_b / 10u) {
    return 0u;
  }
  const double raw = static_cast<double>(total_b) * fraction;
  const std::size_t scaled =
      (raw >= static_cast<double>(max_cap_bytes)) ? max_cap_bytes : static_cast<std::size_t>(raw);
  return std::min(max_cap_bytes, scaled);
}

int vram_cache_max_slots(int default_slots) noexcept {
  if (default_slots <= 1) {
    return default_slots;
  }
  std::size_t total_b = 0u;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY)
  total_b = g_initial_vram_total_bytes.load(std::memory_order_acquire);
#endif
  if (total_b == 0u) {
    std::size_t free_b = 0u;
    if (!query_vram_info_cached(0u, &free_b, &total_b) || total_b == 0u) {
      return default_slots;
    }
  }
  constexpr std::size_t k4GiB = std::size_t(4) * 1024u * 1024u * 1024u;
  constexpr std::size_t k16GiB = std::size_t(16) * 1024u * 1024u * 1024u;
  if (total_b <= k4GiB) {
    return std::min(default_slots, 8);
  }
  if (total_b <= k16GiB) {
    return std::min(default_slots, 16);
  }
  return default_slots;
}

std::uint64_t level_epoch_cache_generation(int level) noexcept {
  auto &reg = level_epoch_registry();
  if (level >= 0 && level < MAX_DEPTH_OF_HIERARCHY) {
    return reg.level_gen[static_cast<std::size_t>(level)].load(std::memory_order_acquire);
  }
  return reg.global_gen.load(std::memory_order_acquire);
}

void register_level_epoch_cache_invalidator(void (*cb)() noexcept) {
  if (cb == nullptr) {
    return;
  }
  auto &reg = level_epoch_registry();
  std::lock_guard<std::mutex> lock(reg.mtx);
  for (auto existing : reg.callbacks) {
    if (existing == cb) {
      return;
    }
  }
  reg.callbacks.push_back(cb);
}

void invalidate_level_epoch_caches(int min_level) noexcept {
  auto &reg = level_epoch_registry();
  reg.global_gen.fetch_add(1u, std::memory_order_acq_rel);
  const int start_l = std::max(0, min_level);
  for (int l = start_l; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    reg.level_gen[static_cast<std::size_t>(l)].fetch_add(1u, std::memory_order_acq_rel);
  }
#ifdef _OPENMP
  if (omp_in_parallel()) {
    return;
  }
#endif
  std::vector<void (*)() noexcept> cbs;
  {
    std::lock_guard<std::mutex> lock(reg.mtx);
    cbs = reg.callbacks;
  }
  for (auto cb : cbs) {
    if (cb != nullptr) {
      cb();
    }
  }
}

void MappedDeviceErrorFlag::ensure(int cur_dev) {
  if (d_ptr != nullptr && dev == cur_dev) {
    return;
  }
  release();
  dev = cur_dev;
  if (!enzo::target::gpu_active() || enzo::target::unified_memory_compiled() ||
      enzo::target::device_mode() == enzo::target::DeviceMode::kHostTargetTest) {
    h_ptr = static_cast<std::int32_t *>(alloc_host_slab(sizeof(std::int32_t)));
    *h_ptr = 0;
    d_ptr = h_ptr;
    zero_copy = true;
    cuda_host_alloc = false;
    return;
  }
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY) && \
    defined(__unix__)
  void *hp = nullptr;
  void *dp = nullptr;
  if (cuda_pin_runtime().alloc_mapped_host_word(hp, dp)) {
    h_ptr = static_cast<std::int32_t *>(hp);
    d_ptr = static_cast<std::int32_t *>(dp);
    __atomic_store_n(h_ptr, std::int32_t(0), __ATOMIC_RELEASE);
    zero_copy = true;
    cuda_host_alloc = true;
    return;
  }
#endif
  h_ptr = nullptr;
  d_ptr = static_cast<std::int32_t *>(alloc_device_slab(sizeof(std::int32_t)));
  zero_device_slab(d_ptr, sizeof(std::int32_t));
  zero_copy = false;
  cuda_host_alloc = false;
}

void MappedDeviceErrorFlag::release() noexcept {
  if (pin_count > 0) {
    return;
  }
  if (d_ptr == nullptr && h_ptr == nullptr) {
    dev = -1;
    zero_copy = false;
    cuda_host_alloc = false;
    return;
  }
  if (cuda_host_alloc) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY) && \
    defined(__unix__)
    cuda_pin_runtime().free_mapped_host_word(h_ptr);
#endif
  } else if (zero_copy) {
    if (h_ptr != nullptr) {
      free_host_slab(h_ptr, sizeof(std::int32_t));
    }
  } else if (d_ptr != nullptr) {
    free_device_slab(d_ptr, sizeof(std::int32_t));
  }
  h_ptr = nullptr;
  d_ptr = nullptr;
  dev = -1;
  zero_copy = false;
  cuda_host_alloc = false;
}

void MappedDeviceErrorFlag::clear() noexcept {
  if (d_ptr == nullptr) {
    return;
  }
  if (zero_copy && h_ptr != nullptr) {
    __atomic_store_n(h_ptr, std::int32_t(0), __ATOMIC_RELEASE);
  } else {
    zero_device_slab(d_ptr, sizeof(std::int32_t));
  }
}

std::int32_t MappedDeviceErrorFlag::read_and_clear() noexcept {
  if (d_ptr == nullptr) {
    return 0;
  }
  if (zero_copy && h_ptr != nullptr) {
    const std::int32_t v = __atomic_load_n(h_ptr, __ATOMIC_ACQUIRE);
    if (v != 0) {
      __atomic_store_n(h_ptr, std::int32_t(0), __ATOMIC_RELEASE);
    }
    return v;
  }
  std::int32_t v = 0;
  memcpy_d2h(&v, d_ptr, sizeof(std::int32_t), 0, enzo::target::FieldGroupIndex::kCount);
  if (v != 0) {
    zero_device_slab(d_ptr, sizeof(std::int32_t));
  }
  return v;
}

void register_deferred_gpu_error_flusher(void (*cb)()) {
  if (cb == nullptr) {
    return;
  }
  auto &reg = deferred_error_registry();
  std::lock_guard<std::mutex> lock(reg.mtx);
  for (auto existing : reg.flushers) {
    if (existing == cb) {
      return;
    }
  }
  reg.flushers.push_back(cb);
}

void flush_deferred_gpu_error_checks() {
  auto &reg = deferred_error_registry();
  std::vector<void (*)()> cbs;
  {
    std::lock_guard<std::mutex> lock(reg.mtx);
    cbs = reg.flushers;
  }
  for (auto cb : cbs) {
    if (cb != nullptr) {
      cb();
    }
  }
}

bool in_deferred_gpu_error_window() noexcept {
  return deferred_error_registry().window_depth.load(std::memory_order_acquire) > 0;
}

ScopedDeferredGpuErrorWindow::ScopedDeferredGpuErrorWindow() noexcept {
  deferred_error_registry().window_depth.fetch_add(1, std::memory_order_acq_rel);
}

ScopedDeferredGpuErrorWindow::~ScopedDeferredGpuErrorWindow() noexcept {
  deferred_error_registry().window_depth.fetch_sub(1, std::memory_order_acq_rel);
}

}  // namespace enzo::device_pool
