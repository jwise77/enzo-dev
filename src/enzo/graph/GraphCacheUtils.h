/***********************************************************************
/
/  SHARED GPU GRAPH CACHE, CONFIGURATION, STAGING RING, & LRU UTILITIES
/
/  PURPOSE:
/    Centralizes environment-variable configuration (`GraphTuningConfig`),
/    FNV-1a key hashing, stream-epoch hazard synchronization, fast async
/    H2D slice uploads, 4-slot persistent pinned staging rings
/    (`AsyncStagingRing`), one-time cache lifecycle registration
/    (`GraphCacheLifecycle`), VRAM-budgeted LRU eviction, and per-level
/    persistent VRAM epoch slot caches (`LevelEpochSlotCache`).
/
************************************************************************/

#ifndef ENZO_GRAPH_GRAPH_CACHE_UTILS_H_
#define ENZO_GRAPH_GRAPH_CACHE_UTILS_H_

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <optional>

#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "graph/GpuGraphBackend.h"

namespace enzo::graph {

// ---------------------------------------------------------------------------
// Environment variable parsing & centralized tuning knobs
// ---------------------------------------------------------------------------

// Parses an integer environment variable `name`, returning `default_val` when unset or empty.
inline int parse_env_int(const char *name, int default_val) noexcept {
  const char *v = std::getenv(name);
  if (v == nullptr || v[0] == '\0') {
    return default_val;
  }
  char *end = nullptr;
  const long parsed = std::strtol(v, &end, 10);
  return (end != nullptr && end != v) ? static_cast<int>(parsed) : default_val;
}

// Parses a 64-bit integer environment variable `name`, returning `default_val` when unset/invalid.
inline std::int64_t parse_env_i64(const char *name, std::int64_t default_val) noexcept {
  const char *v = std::getenv(name);
  if (v == nullptr || v[0] == '\0') {
    return default_val;
  }
  char *end = nullptr;
  const long long parsed = std::strtoll(v, &end, 10);
  return (end != nullptr && end != v) ? static_cast<std::int64_t>(parsed) : default_val;
}

// Parses a double environment variable `name`, returning `default_val` when unset or invalid.
inline double parse_env_double(const char *name, double default_val) noexcept {
  const char *v = std::getenv(name);
  if (v == nullptr || v[0] == '\0') {
    return default_val;
  }
  char *end = nullptr;
  const double parsed = std::strtod(v, &end);
  return (end != nullptr && end != v) ? parsed : default_val;
}

// Parses a boolean toggle environment variable (`0`/`false`/`off` -> false, else true).
inline bool parse_env_bool(const char *name, bool default_val) noexcept {
  const char *v = std::getenv(name);
  if (v == nullptr || v[0] == '\0') {
    return default_val;
  }
  if (v[0] == '0' || v[0] == 'f' || v[0] == 'F' || v[0] == 'n' || v[0] == 'N') {
    return false;
  }
  return true;
}

// Centralized accessors for GPU command-graph and host-free runtime tuning env vars.
// Each getter caches its first read so hot paths pay zero `getenv()` overhead.
struct GraphTuningConfig {
  // Parses an explicit MiB override env var for cached PPM/MG graph scratch.
  // Returns std::nullopt when unset or < 0 (dynamic VRAM-proportional budget),
  // while honoring 0 as an explicit 0-byte cache cap.
  static std::optional<std::size_t> parse_graph_cache_max_bytes(const char *env_name) noexcept {
    const std::int64_t mb = parse_env_i64(env_name, -1);
    if (mb < 0) {
      return std::nullopt;
    }
    return static_cast<std::size_t>(mb) * std::size_t(1024) * std::size_t(1024);
  }

  // Optional user byte ceiling for cached PPM/MG graph scratch (`ENZO_GRAPH_CACHE_MAX_MB`).
  // Returns std::nullopt when unset or < 0 so callers apply their dynamic VRAM fraction,
  // while honoring `ENZO_GRAPH_CACHE_MAX_MB=0` as an explicit 0-byte cache cap.
  static std::optional<std::size_t> graph_cache_max_bytes_override() noexcept {
    static const std::optional<std::size_t> bytes =
        parse_graph_cache_max_bytes("ENZO_GRAPH_CACHE_MAX_MB");
    return bytes;
  }

  // Minimum hits before building a cached PPM level graph (`ENZO_GRAPH_PPM_MIN_USES`, default 6).
  static int ppm_min_uses() noexcept {
    static const int val = std::max(1, parse_env_int("ENZO_GRAPH_PPM_MIN_USES", 6));
    return val;
  }

  // Max active cells per SM eligible for PPM graph caching (`ENZO_GRAPH_PPM_MAX_CELLS_PER_SM`).
  static std::int64_t ppm_max_cells_per_sm() noexcept {
    static const std::int64_t val =
        parse_env_i64("ENZO_GRAPH_PPM_MAX_CELLS_PER_SM", std::int64_t(65536));
    return val;
  }

  // Minimum hits before building a cached MG level graph (`ENZO_GRAPH_MG_MIN_USES`, default 1).
  static int mg_min_uses() noexcept {
    static const int val = std::max(1, parse_env_int("ENZO_GRAPH_MG_MIN_USES", 1));
    return val;
  }

  // Max patches per SM eligible for MG graph caching (`ENZO_GRAPH_MG_MAX_PATCHES_PER_SM`).
  static std::int64_t mg_max_patches_per_sm(bool is_cuda) noexcept {
    static const std::int64_t cuda_val =
        parse_env_i64("ENZO_GRAPH_MG_MAX_PATCHES_PER_SM", std::int64_t(6));
    static const std::int64_t other_val =
        parse_env_i64("ENZO_GRAPH_MG_MAX_PATCHES_PER_SM", std::int64_t(1));
    return is_cuda ? cuda_val : other_val;
  }

  // Maximum GPU ticks per host-free burst launch (`ENZO_HOST_FREE_BURST_TICKS`).
  // Preserves distinct historical defaults: 16 for legacy pure-PPM subtrees, 64 for full-physics.
  static int host_free_burst_ticks_pure_ppm() noexcept {
    static const int val = std::clamp(parse_env_int("ENZO_HOST_FREE_BURST_TICKS", 16), 1, 256);
    return val;
  }

  static int host_free_burst_ticks_full_physics() noexcept {
    static const int val = std::clamp(parse_env_int("ENZO_HOST_FREE_BURST_TICKS", 64), 1, 512);
    return val;
  }

  // Cooperative multi-SM MG straggler patch settings (default auto = -1 / 0).
  static int mg_coop_k() noexcept {
    static const int val = parse_env_int("ENZO_MG_COOP_K", -1);
    return val;
  }

  static int mg_coop_min_cells() noexcept {
    static const int val = parse_env_int("ENZO_MG_COOP_MIN_CELLS", 24576);
    return val;
  }

  static int mg_l15_coop_k() noexcept {
    static const int val = parse_env_int("ENZO_MG_L15_COOP_K", -1);
    return val;
  }

  static bool mg_l15_coop_k_overridden() noexcept {
    static const bool val = []() noexcept {
      const char *env = std::getenv("ENZO_MG_L15_COOP_K");
      return (env != nullptr && env[0] != '\0');
    }();
    return val;
  }

  static int mg_l15_coop_min_cells() noexcept {
    static const int val = parse_env_int("ENZO_MG_L15_COOP_MIN_CELLS", 49152);
    return val;
  }

  static int mg_l15_coop_max_waves() noexcept {
    static const int val = std::clamp(parse_env_int("ENZO_MG_L15_COOP_MAX_WAVES", 16), 1, 64);
    return val;
  }

  static int mg_l15_coop_extra_min_cells() noexcept {
    static const int val = parse_env_int("ENZO_MG_L15_COOP_EXTRA_MIN_CELLS", 262144);
    return val;
  }
};

// ---------------------------------------------------------------------------
// FNV-1a 64-bit structural key hashing
// ---------------------------------------------------------------------------

inline constexpr std::uint64_t kFnv1aOffsetBasis = 14695981039346656037ULL;
inline constexpr std::uint64_t kFnv1aPrime = 1099511628211ULL;

inline std::uint64_t fnv1a_bytes(std::uint64_t h, const void *data, std::size_t n) noexcept {
  const auto *p = static_cast<const std::uint8_t *>(data);
  for (std::size_t i = 0; i < n; ++i) {
    h ^= static_cast<std::uint64_t>(p[i]);
    h *= kFnv1aPrime;
  }
  return h;
}

template <typename T>
inline std::uint64_t fnv1a_pod(std::uint64_t h, const T &val) noexcept {
  return fnv1a_bytes(h, &val, sizeof(T));
}

// ---------------------------------------------------------------------------
// Stream-epoch hazard sync & fast async H2D slice upload
// ---------------------------------------------------------------------------

// Synchronizes the active async driver stream iff `epoch` matches the currently in-flight
// dirty stream epoch, preventing host-side overwrite of a pending async H2D source buffer.
inline void wait_if_host_epoch_busy(std::uint64_t epoch) noexcept {
  if (epoch != 0u && has_dirty_stream() && epoch == current_sync_epoch()) {
    sync_active_backend_if_dirty();
  }
}

// Uploads a contiguous slice `[offset, offset + bytes)` from `pack`'s host staging buffer to
// its device buffer using the lowest-latency path available:
//   1. 4-quarter circular pinned H2D ring (`upload_h2d_ring_async`) — zero stall on host mutation.
//   2. Direct stream-ordered `memcpy_h2d_async` (records `host_dma_epoch` for caller hazard check).
//   3. Synchronous `StagingPack::upload_slice` fallback (used for USM or non-async backends).
inline void upload_slice_async_fast(
    GpuGraphBackend *be, enzo::staging::StagingPack &pack, std::size_t offset, std::size_t bytes,
    std::uint64_t &host_dma_epoch, int level = 0,
    enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) noexcept {
  if (bytes == 0u || pack.host_base() == nullptr || pack.device_base() == nullptr) {
    return;
  }
  if (!enzo::target::unified_memory_compiled() && be != nullptr) {
    std::uint8_t *d_dst = pack.device_base() + offset;
    const std::uint8_t *h_src = pack.host_base() + offset;
    if (upload_h2d_ring_async(be, d_dst, h_src, bytes)) {
      return;
    }
    if (be->memcpy_h2d_async(d_dst, h_src, bytes)) {
      host_dma_epoch = has_dirty_stream() ? current_sync_epoch() : 0u;
      return;
    }
  }
  enzo::staging::Slice<std::uint8_t> s{offset, bytes, bytes};
  pack.upload_slice(s, level, group);
}

// ---------------------------------------------------------------------------
// Persistent N-slot 128B-aligned async host/device staging ring
// ---------------------------------------------------------------------------

// Provides a reusable N-slot persistent host+device staging ring for fire-and-forget async
// direct launches (`Grid_AddToBoundaryFluxes`, `Grid_ComovingExpansionTerms`, etc.). Each slot
// tracks the `busy_epoch` of the stream submission reading it and grows monotonically (2x)
// on demand while keeping host and device allocations 128-byte aligned.
template <std::size_t kSlots = 4>
class AsyncStagingRing {
  static_assert(kSlots >= 1, "AsyncStagingRing requires at least 1 slot");

 public:
  struct Slot {
    std::uint8_t *h_buf = nullptr;
    std::uint8_t *d_buf = nullptr;
    std::size_t cap = 0;
    std::uint64_t busy_epoch = 0;

    std::uint8_t *device_or_host() const noexcept {
      return (d_buf != nullptr && !enzo::target::unified_memory_compiled()) ? d_buf : h_buf;
    }
  };

  AsyncStagingRing() = default;

  ~AsyncStagingRing() noexcept { release_all(); }

  AsyncStagingRing(const AsyncStagingRing &) = delete;
  AsyncStagingRing &operator=(const AsyncStagingRing &) = delete;

  // Acquires an idle slot sized to at least `need_bytes` (aligned to 128B). Prefers a slot
  // whose `busy_epoch` is not currently in flight; syncs the async stream only when every
  // slot is busy on the current epoch.
  Slot *acquire(std::size_t need_bytes) {
    const std::size_t aligned = enzo::staging::align128(need_bytes);
    if (aligned == 0u) {
      return nullptr;
    }
    const std::uint64_t cur_ep = has_dirty_stream() ? current_sync_epoch() : 0u;
    std::size_t chosen = cursor_;
    bool found_idle = false;
    for (std::size_t k = 0; k < kSlots; ++k) {
      const std::size_t idx = (cursor_ + k) % kSlots;
      if (cur_ep == 0u || slots_[idx].busy_epoch != cur_ep) {
        chosen = idx;
        found_idle = true;
        break;
      }
    }
    if (!found_idle) {
      sync_active_backend_if_dirty();
      for (std::size_t k = 0; k < kSlots; ++k) {
        slots_[k].busy_epoch = 0u;
      }
    }
    cursor_ = (chosen + 1u) % kSlots;
    Slot &s = slots_[chosen];
    const bool need_discrete_dev =
        enzo::target::gpu_active() && !enzo::target::unified_memory_compiled();
    if (s.cap < aligned || (need_discrete_dev && s.d_buf == nullptr)) {
      const std::size_t prev_cap = s.cap;
      if (s.busy_epoch != 0u) {
        wait_if_host_epoch_busy(s.busy_epoch);
        s.busy_epoch = 0u;
      }
      release_slot(s);
      const std::size_t new_cap =
          enzo::staging::align128(std::max(aligned, std::max(prev_cap * 2u, std::size_t(4096))));
      s.h_buf = static_cast<std::uint8_t *>(enzo::device_pool::alloc_host_slab(new_cap));
      if (s.h_buf != nullptr && need_discrete_dev) {
        enzo::device_pool::pin_host_slab(s.h_buf);
        s.d_buf = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(new_cap));
      }
      if (s.h_buf == nullptr || (need_discrete_dev && s.d_buf == nullptr)) {
        release_slot(s);
        return nullptr;
      }
      s.cap = new_cap;
    }
    return &s;
  }

  // Tags `s` as busy on the current async stream epoch after a fire-and-forget submission.
  static void mark_busy(Slot *s) noexcept {
    if (s != nullptr) {
      s->busy_epoch = has_dirty_stream() ? current_sync_epoch() : 0u;
    }
  }

  void release_all() noexcept {
    for (std::size_t k = 0; k < kSlots; ++k) {
      release_slot(slots_[k]);
    }
  }

 private:
  static void release_slot(Slot &s) noexcept {
    if (s.d_buf != nullptr) {
      enzo::device_pool::free_device_slab(s.d_buf, s.cap);
      s.d_buf = nullptr;
    }
    if (s.h_buf != nullptr) {
      enzo::device_pool::free_host_slab(s.h_buf, s.cap);
      s.h_buf = nullptr;
    }
    s.cap = 0;
    s.busy_epoch = 0;
  }

  Slot slots_[kSlots]{};
  std::size_t cursor_ = 0;
};

// ---------------------------------------------------------------------------
// Unified graph cache lifecycle registration & LRU/level eviction helpers
// ---------------------------------------------------------------------------

// Encapsulates the static-teardown alive guard and one-time registration of global/level
// cache invalidators, VRAM evictors, and OpenMP profile reporters across graph caches.
class GraphCacheLifecycle {
 public:
  GraphCacheLifecycle() noexcept = default;
  ~GraphCacheLifecycle() noexcept { alive_.store(false, std::memory_order_release); }

  GraphCacheLifecycle(const GraphCacheLifecycle &) = delete;
  GraphCacheLifecycle &operator=(const GraphCacheLifecycle &) = delete;

  bool is_alive() const noexcept { return alive_.load(std::memory_order_acquire); }

  // Registers non-null callbacks at most once per process (thread-safe).
  void register_once(void (*invalidate_all_fn)() noexcept,
                     void (*invalidate_level_fn)(int) noexcept, void (*vram_evict_fn)() noexcept,
                     void (*profile_fn)() noexcept) noexcept {
    std::call_once(reg_once_, [&]() {
      if (invalidate_all_fn != nullptr) {
        register_cache_invalidator(invalidate_all_fn);
      }
      if (invalidate_level_fn != nullptr) {
        register_level_cache_invalidator(invalidate_level_fn);
      }
      if (vram_evict_fn != nullptr) {
        enzo::device_pool::register_vram_cache_evictor(vram_evict_fn);
      }
      if (profile_fn != nullptr) {
        enzo_omp::register_profile_reporter(profile_fn);
      }
    });
  }

 private:
  std::atomic<bool> alive_{true};
  std::once_flag reg_once_{};
};

// Sums cached VRAM bytes across an entry container via `bytes_fn(entry)`.
template <typename Container, typename BytesFn>
inline std::size_t sum_cached_vram_bytes(const Container &entries, BytesFn &&bytes_fn) noexcept {
  std::size_t total = 0;
  for (const auto &entry : entries) {
    total += static_cast<std::size_t>(bytes_fn(entry));
  }
  return total;
}

// Evicts least-recently-used entries (`last_use_fn(entry)`) from `entries` until
// `total_vram + incoming_bytes <= budget_bytes` (or `entries` is empty).
template <typename Container, typename BytesFn, typename LastUseFn, typename DestroyFn>
inline void evict_lru_for_vram_budget(Container &entries, std::size_t incoming_bytes,
                                      std::size_t budget_bytes, BytesFn &&bytes_fn,
                                      LastUseFn &&last_use_fn, DestroyFn &&destroy_fn) noexcept {
  if (budget_bytes == 0u) {
    for (auto &entry : entries) {
      destroy_fn(entry);
    }
    entries.clear();
    return;
  }
  while (!entries.empty() &&
         sum_cached_vram_bytes(entries, bytes_fn) + incoming_bytes > budget_bytes) {
    auto victim = entries.begin();
    for (auto it = entries.begin(); it != entries.end(); ++it) {
      if (last_use_fn(*it) < last_use_fn(*victim)) {
        victim = it;
      }
    }
    destroy_fn(*victim);
    entries.erase(victim);
  }
}

// Erases every entry in `entries` whose `level_fn(entry) < 0 || level_fn(entry) >= min_level`,
// invoking `destroy_fn(entry)` before removal. Returns number of evicted entries.
template <typename Container, typename LevelFn, typename DestroyFn>
inline std::size_t invalidate_entries_from_level(Container &entries, int min_level,
                                                 LevelFn &&level_fn,
                                                 DestroyFn &&destroy_fn) noexcept {
  std::size_t evicted = 0;
  for (auto it = entries.begin(); it != entries.end();) {
    const int lvl = level_fn(*it);
    if (lvl < 0 || lvl >= min_level) {
      destroy_fn(*it);
      it = entries.erase(it);
      ++evicted;
    } else {
      ++it;
    }
  }
  return evicted;
}

// ---------------------------------------------------------------------------
// Reusable per-level persistent VRAM epoch slot cache (`LevelEpochSlotCache`)
// ---------------------------------------------------------------------------

// Unifies Enzo's fixed-capacity associative per-level persistent VRAM caches (32-slot LRU
// scaled by `vram_cache_max_slots`, keyed by AMR level + epoch generation, with safe
// full/level invalidation and `in_use` pin protection). `Entry` must expose:
//   - `bool valid`, `bool in_use`, `int level`, `std::uint64_t epoch_gen`,
//     `std::uint64_t last_use`, `void release() noexcept`.
template <typename Entry, int kDefaultSlots = 32>
class LevelEpochSlotCache {
 public:
  static constexpr int kCapacity = kDefaultSlots;

  LevelEpochSlotCache() = default;
  ~LevelEpochSlotCache() noexcept {
    alive_.store(false, std::memory_order_release);
    clear_all();
  }

  LevelEpochSlotCache(const LevelEpochSlotCache &) = delete;
  LevelEpochSlotCache &operator=(const LevelEpochSlotCache &) = delete;

  bool is_alive() const noexcept { return alive_.load(std::memory_order_acquire); }

  int active_slot_limit() const noexcept {
    const int lim = enzo::device_pool::vram_cache_max_slots(kDefaultSlots);
    return std::clamp(lim, 1, kDefaultSlots);
  }

  std::uint64_t next_tick() noexcept { return ++clock_; }

  Entry &slot(int idx) noexcept { return slots_[idx]; }
  const Entry &slot(int idx) const noexcept { return slots_[idx]; }

  // Finds a valid entry matching `pred(const Entry &)` whose cached `epoch_gen` still
  // matches `level_epoch_cache_generation(entry.level)`. Updates `last_use` on hit.
  template <typename Pred>
  Entry *find_hit(int level, Pred &&pred) noexcept {
    const std::uint64_t cur_gen = enzo::device_pool::level_epoch_cache_generation(level);
    const int limit = active_slot_limit();
    for (int i = 0; i < limit; ++i) {
      Entry &e = slots_[i];
      if (!e.valid || e.level != level || e.epoch_gen != cur_gen) {
        continue;
      }
      if (pred(e)) {
        e.last_use = next_tick();
        return &e;
      }
    }
    return nullptr;
  }

  // Selects an unused, stale-epoch, or least-recently-used unpinned slot within
  // `active_slot_limit()`, releasing any previous contents cleanly and stamping
  // `(level, cur_gen, last_use)`.
  Entry &acquire_victim(int level) noexcept {
    const int limit = active_slot_limit();
    int victim = -1;
    for (int i = 0; i < limit; ++i) {
      const Entry &e = slots_[i];
      if (e.in_use) {
        continue;
      }
      if (!e.valid) {
        victim = i;
        break;
      }
      if (e.epoch_gen != enzo::device_pool::level_epoch_cache_generation(e.level)) {
        victim = i;
        break;
      }
      if (victim < 0 || e.last_use < slots_[victim].last_use) {
        victim = i;
      }
    }
    if (victim < 0) {
      for (int i = limit; i < kDefaultSlots; ++i) {
        if (!slots_[i].in_use) {
          victim = i;
          break;
        }
      }
    }
    if (victim < 0) {
      victim = 0;
    }
    Entry &out = slots_[victim];
    out.release();
    out.level = level;
    out.epoch_gen = enzo::device_pool::level_epoch_cache_generation(level);
    out.last_use = next_tick();
    return out;
  }

  // Releases every unpinned slot in the cache.
  void clear_all() noexcept {
    for (int i = 0; i < kDefaultSlots; ++i) {
      if (slots_[i].valid && !slots_[i].in_use) {
        slots_[i].release();
      }
    }
  }

  // Releases every unpinned slot at AMR level `>= min_level` (or untagged `level < 0`).
  void clear_from_level(int min_level) noexcept {
    for (int i = 0; i < kDefaultSlots; ++i) {
      if (slots_[i].valid && !slots_[i].in_use &&
          (slots_[i].level < 0 || slots_[i].level >= min_level)) {
        slots_[i].release();
      }
    }
  }

  // Registers VRAM full & per-level evictors once per process.
  void register_evictors_once(void (*evict_all_fn)() noexcept,
                              void (*evict_level_fn)(int) noexcept) noexcept {
    std::call_once(reg_once_, [&]() {
      if (evict_all_fn != nullptr) {
        enzo::device_pool::register_vram_cache_evictor(evict_all_fn);
      }
      if (evict_level_fn != nullptr) {
        enzo::device_pool::register_vram_cache_level_evictor(evict_level_fn);
      }
    });
  }

 private:
  Entry slots_[kDefaultSlots]{};
  std::uint64_t clock_ = 0;
  std::atomic<bool> alive_{true};
  std::once_flag reg_once_{};
};

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_GRAPH_CACHE_UTILS_H_
