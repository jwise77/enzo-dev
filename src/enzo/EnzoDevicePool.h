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
#include <cstddef>
#include <cstdint>
#include <cstring>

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
  std::uint64_t dev_live_bytes = 0;
  std::uint64_t dev_peak_bytes = 0;
  std::array<GroupTransferStats, kNumTransferGroups> groups{};
};

PoolStats stats() noexcept;
void reset_stats() noexcept;
void print_transfer_report(double total_wall_s = 0.0) noexcept;

std::size_t round_up_pool_bin(std::size_t bytes) noexcept;

void *alloc_host_slab(std::size_t bytes);
void free_host_slab(void *ptr, std::size_t bytes) noexcept;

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
bool warmup_device() noexcept;
void zero_device_slab(void *d_ptr, std::size_t bytes);

void memcpy_h2d(void *d_dst, const void *h_src, std::size_t bytes, Eint level = 0,
                enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount);
void memcpy_d2h(void *h_dst, const void *d_src, std::size_t bytes, Eint level = 0,
                enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount);
void memcpy_d2d(void *d_dst, const void *d_src, std::size_t bytes);

void trim_free_caches() noexcept;
void shutdown() noexcept;

}  // namespace enzo::device_pool

#endif  // ENZO_DEVICE_POOL_H_
