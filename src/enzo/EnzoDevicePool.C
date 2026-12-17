/***********************************************************************
/
/  OPENMP HOST/DEVICE SLAB MEMORY POOL & TRACKED DATA TRANSFERS
/
************************************************************************/

#include "EnzoDevicePool.h"

#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <mutex>
#include <utility>
#include <vector>

#include "EnzoOpenMP.h"
#include "ErrorExceptions.h"

namespace enzo::cooling {
void free_device_tables() noexcept;
}  // namespace enzo::cooling

namespace enzo::device_pool {

namespace {

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY)
constexpr std::size_t kDefaultHostPoolMaxCachedBytes = 4096ull * 1024ull * 1024ull;
#else
constexpr std::size_t kDefaultHostPoolMaxCachedBytes = 256ull * 1024ull * 1024ull;
#endif

std::size_t host_pool_max_cached_bytes() noexcept {
  static std::size_t cap = []() noexcept -> std::size_t {
    const char *env = std::getenv("ENZO_HOST_POOL_MAX_MB");
    if (env != nullptr && env[0] != '\0') {
      char *end = nullptr;
      const long long mb = std::strtoll(env, &end, 10);
      if (end != env && mb >= 0) {
        return static_cast<std::size_t>(mb) * 1024ull * 1024ull;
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

std::size_t device_pool_max_cached_bytes() noexcept {
  static std::size_t cap = []() noexcept -> std::size_t {
    const char *env = std::getenv("ENZO_DEVICE_POOL_MAX_MB");
    if (env != nullptr && env[0] != '\0') {
      char *end = nullptr;
      const long long mb = std::strtoll(env, &end, 10);
      if (end != env && mb >= 0) {
        return static_cast<std::size_t>(mb) * 1024ull * 1024ull;
      }
    }
    return kDefaultDevicePoolMaxCachedBytes;
  }();
  return cap;
}
#endif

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
  AtomicGroupStats groups[kNumTransferGroups];
};

struct HostPoolState {
  std::mutex mtx;
  std::map<std::size_t, std::vector<void *>> free_bins;
  std::size_t cached_bytes = 0;

  ~HostPoolState() { release_all_locked(); }

  void release_all_locked() noexcept {
    for (auto &kv : free_bins) {
      for (void *p : kv.second) {
        std::free(p);
      }
    }
    free_bins.clear();
    cached_bytes = 0;
  }
};

struct DevicePoolState {
  std::mutex mtx;
  std::map<std::pair<int, std::size_t>, std::vector<void *>> free_bins;
  std::size_t cached_bytes = 0;

  ~DevicePoolState() { release_all_locked(); }

  void release_all_locked() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    for (auto &kv : free_bins) {
      const int dev = kv.first.first;
      for (void *p : kv.second) {
        omp_target_free(p, dev);
      }
    }
#endif
    free_bins.clear();
    cached_bytes = 0;
  }
};

AtomicPoolStats &atomic_stats() noexcept {
  static AtomicPoolStats s;
  return s;
}

HostPoolState &host_pool() noexcept {
  static HostPoolState p;
  return p;
}

DevicePoolState &device_pool_state() noexcept {
  static DevicePoolState p;
  return p;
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
  for (std::size_t g = 0; g < kNumTransferGroups; ++g) {
    out.groups[g].h2d_bytes = s.groups[g].h2d_bytes.load(std::memory_order_relaxed);
    out.groups[g].h2d_calls = s.groups[g].h2d_calls.load(std::memory_order_relaxed);
    out.groups[g].d2h_bytes = s.groups[g].d2h_bytes.load(std::memory_order_relaxed);
    out.groups[g].d2h_calls = s.groups[g].d2h_calls.load(std::memory_order_relaxed);
  }
  return out;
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
  for (std::size_t g = 0; g < kNumTransferGroups; ++g) {
    s.groups[g].h2d_bytes.store(0, std::memory_order_relaxed);
    s.groups[g].h2d_calls.store(0, std::memory_order_relaxed);
    s.groups[g].d2h_bytes.store(0, std::memory_order_relaxed);
    s.groups[g].d2h_calls.store(0, std::memory_order_relaxed);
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
}

std::size_t round_up_pool_bin(std::size_t bytes) noexcept {
  if (bytes == 0) {
    return 0;
  }
  const std::size_t aligned =
      ((bytes + enzo::target::kSlabAlignBytes - 1) / enzo::target::kSlabAlignBytes) *
      enzo::target::kSlabAlignBytes;
  if (aligned <= 4096) {
    return ((aligned + 511) / 512) * 512;
  }
  // Quarter-octave bins above 4 KiB cap internal fragmentation at <= 25% while
  // achieving high reuse across AMR RebuildHierarchy grid sizes.
  std::size_t p2 = 4096;
  while ((p2 << 1) != 0 && (p2 << 1) <= aligned) {
    p2 <<= 1;
  }
  const std::size_t step = p2 >> 2;
  return ((aligned + step - 1) / step) * step;
}

void *alloc_host_slab(std::size_t bytes) {
  if (bytes == 0) {
    return nullptr;
  }
  const std::size_t bin = round_up_pool_bin(bytes);
  HostPoolState &pool = host_pool();
  {
    std::lock_guard<std::mutex> lock(pool.mtx);
    auto it = pool.free_bins.find(bin);
    if (it != pool.free_bins.end() && !it->second.empty()) {
      void *ptr = it->second.back();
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
  if (posix_memalign(&ptr, enzo::target::kSlabAlignBytes, bin) != 0 || ptr == nullptr) {
    trim_free_caches();
    if (posix_memalign(&ptr, enzo::target::kSlabAlignBytes, bin) != 0 || ptr == nullptr) {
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
}

void free_host_slab(void *ptr, std::size_t bytes) noexcept {
  if (ptr == nullptr) {
    return;
  }
  if (bytes == 0) {
    std::free(ptr);
    return;
  }
  const std::size_t bin = round_up_pool_bin(bytes);
  atomic_stats().host_live_bytes.fetch_sub(static_cast<std::uint64_t>(bin),
                                           std::memory_order_relaxed);
  HostPoolState &pool = host_pool();
  std::lock_guard<std::mutex> lock(pool.mtx);
  const std::size_t host_cap = host_pool_max_cached_bytes();
  if (bin <= host_cap / 2 && pool.cached_bytes + bin <= host_cap) {
    pool.free_bins[bin].push_back(ptr);
    pool.cached_bytes += bin;
    return;
  }
  std::free(ptr);
}

void *alloc_device_slab([[maybe_unused]] std::size_t bytes) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_OMP_UNIFIED_MEMORY)
  if (bytes == 0 || !enzo::target::gpu_active()) {
    return nullptr;
  }
  const int dev = enzo::target::target_device();
  const std::size_t bin = round_up_pool_bin(bytes);
  const std::pair<int, std::size_t> key{dev, bin};
  DevicePoolState &pool = device_pool_state();
  {
    std::lock_guard<std::mutex> lock(pool.mtx);
    auto it = pool.free_bins.find(key);
    if (it != pool.free_bins.end() && !it->second.empty()) {
      void *ptr = it->second.back();
      it->second.pop_back();
      pool.cached_bytes -= bin;
      AtomicPoolStats &st = atomic_stats();
      st.dev_pool_hits.fetch_add(1, std::memory_order_relaxed);
      const std::uint64_t live =
          st.dev_live_bytes.fetch_add(static_cast<std::uint64_t>(bin), std::memory_order_relaxed) +
          static_cast<std::uint64_t>(bin);
      update_peak(st.dev_peak_bytes, live);
      return ptr;
    }
  }

  const bool prof = enzo_omp::profile_enabled();
  const double t0 = prof ? enzo_omp::profile_wtime() : 0.0;
  void *d_ptr = omp_target_alloc(bin, dev);
  if (d_ptr == nullptr) {
    {
      std::lock_guard<std::mutex> lock(pool.mtx);
      pool.release_all_locked();
    }
    d_ptr = omp_target_alloc(bin, dev);
    if (d_ptr == nullptr) {
      ENZO_VFAIL("EnzoDevicePool::alloc_device_slab failed for {} bytes (bin={}) on device {}.\n",
                 bytes, bin, dev);
    }
  }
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
  const std::size_t bin = round_up_pool_bin(bytes);
  atomic_stats().dev_live_bytes.fetch_sub(static_cast<std::uint64_t>(bin),
                                          std::memory_order_relaxed);
  const std::size_t max_cached = device_pool_max_cached_bytes();
  DevicePoolState &pool = device_pool_state();
  std::lock_guard<std::mutex> lock(pool.mtx);
  if (max_cached > 0 && bin <= max_cached / 2 && pool.cached_bytes + bin <= max_cached) {
    pool.free_bins[{dev, bin}].push_back(d_ptr);
    pool.cached_bytes += bin;
    return;
  }
  omp_target_free(d_ptr, dev);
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

void memcpy_h2d([[maybe_unused]] void *d_dst, [[maybe_unused]] const void *h_src,
                [[maybe_unused]] std::size_t bytes, [[maybe_unused]] Eint level,
                [[maybe_unused]] enzo::target::FieldGroupIndex group) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (bytes == 0 || d_dst == nullptr || h_src == nullptr) {
    return;
  }
  if (enzo::target::unified_memory_compiled() || d_dst == h_src) {
    return;
  }
  const auto t0 = std::chrono::steady_clock::now();
  const int rc = omp_target_memcpy(d_dst, const_cast<void *>(h_src), bytes, 0, 0,
                                   enzo::target::target_device(), enzo::target::host_device());
  const auto dt_ns =
      std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t0)
          .count();
  if (rc != 0) {
    ENZO_VFAIL("EnzoDevicePool::memcpy_h2d failed (rc={}, bytes={}).\n", rc, bytes);
  }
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

void memcpy_d2h([[maybe_unused]] void *h_dst, [[maybe_unused]] const void *d_src,
                [[maybe_unused]] std::size_t bytes, [[maybe_unused]] Eint level,
                [[maybe_unused]] enzo::target::FieldGroupIndex group) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (bytes == 0 || h_dst == nullptr || d_src == nullptr) {
    return;
  }
  if (enzo::target::unified_memory_compiled() || h_dst == d_src) {
    return;
  }
  const auto t0 = std::chrono::steady_clock::now();
  const int rc = omp_target_memcpy(h_dst, const_cast<void *>(d_src), bytes, 0, 0,
                                   enzo::target::host_device(), enzo::target::target_device());
  const auto dt_ns =
      std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t0)
          .count();
  if (rc != 0) {
    ENZO_VFAIL("EnzoDevicePool::memcpy_d2h failed (rc={}, bytes={}).\n", rc, bytes);
  }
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

void memcpy_d2d([[maybe_unused]] void *d_dst, [[maybe_unused]] const void *d_src,
                [[maybe_unused]] std::size_t bytes) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (bytes == 0 || d_dst == nullptr || d_src == nullptr || d_dst == d_src) {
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

void trim_free_caches() noexcept {
  {
    HostPoolState &hp = host_pool();
    std::lock_guard<std::mutex> lock(hp.mtx);
    hp.release_all_locked();
  }
  {
    DevicePoolState &dp = device_pool_state();
    std::lock_guard<std::mutex> lock(dp.mtx);
    dp.release_all_locked();
  }
}

void shutdown() noexcept {
  enzo::cooling::free_device_tables();
  trim_free_caches();
}

}  // namespace enzo::device_pool
