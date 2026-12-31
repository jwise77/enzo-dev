#ifndef ENZO_INCLUDE_ENZO_EXEC_H_
#define ENZO_INCLUDE_ENZO_EXEC_H_

#include <atomic>
#include <cstdint>
#include <cstring>
#include <type_traits>

#include "EnzoTarget.h"
#include "EnzoTypes.h"

namespace enzo::exec {

struct ExecPolicy {
  bool allow_gpu = true;
  int min_parallel_work = 4096;
  int cpu_threads = 0;
};

struct BrickDescriptor {
  int patch_id;
  int i0;
  int j0;
  int k0;
  int ni;
  int nj;
  int nk;
};

struct BrickView {
  const BrickDescriptor *h_bricks = nullptr;
  const BrickDescriptor *d_bricks = nullptr;
  int num_bricks = 0;
  int total_cells = 0;
  std::int32_t *h_err_flag = nullptr;
  std::int32_t *d_err_flag = nullptr;
};

// OpenMP target region for device-side atomic error latching.
ENZO_BEGIN_DECLARE_TARGET
// Atomically records a nonzero error code into err_ptr (if non-null) from CPU or GPU threads.
// Uses atomic write (last nonzero writer wins) to avoid data races without locking.
inline void latch_device_error(std::int32_t *err_ptr, std::int32_t code) noexcept {
  if (err_ptr != nullptr && code != 0) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
    *err_ptr = code;
  }
}
ENZO_END_DECLARE_TARGET

namespace detail {

// Optional pre-offload hook registered by GpuGraphBackend to flush any pending
// async direct CUDA stream work before libomptarget OpenMP offload launches.
inline std::atomic<void (*)() noexcept> &pre_omp_offload_hook() noexcept {
  static std::atomic<void (*)() noexcept> fn{nullptr};
  return fn;
}

inline void invoke_pre_omp_offload_hook() noexcept {
  if (auto fn = pre_omp_offload_hook().load(std::memory_order_acquire)) {
    fn();
  }
}

#if defined(__GNUC__) && !defined(__clang__) && !defined(__NVCOMPILER)
template <typename K>
struct OffloadCallable {
  alignas(K) unsigned char data[sizeof(K) > 0 ? sizeof(K) : 1];
  ENZO_BEGIN_DECLARE_TARGET
  inline K get() const noexcept {
    alignas(K) unsigned char tmp[sizeof(K) > 0 ? sizeof(K) : 1];
    __builtin_memcpy(tmp, data, sizeof(K));
    K fn = *reinterpret_cast<const K *>(tmp);
    return fn;
  }
  ENZO_END_DECLARE_TARGET
};
template <typename K>
inline OffloadCallable<K> wrap_offload_callable(const K &k) noexcept {
  OffloadCallable<K> fn{};
  std::memcpy(fn.data, &k, sizeof(K));
  return fn;
}
#else
template <typename K>
struct OffloadCallable {
  K kernel;
  ENZO_BEGIN_DECLARE_TARGET
  inline const K &get() const noexcept { return kernel; }
  ENZO_END_DECLARE_TARGET
};
template <typename K>
inline OffloadCallable<K> wrap_offload_callable(const K &k) noexcept {
  return OffloadCallable<K>{k};
}
#endif
}  // namespace detail

// Dispatches kernel(i) for i in [0, n) using 32-bit indices on the active OpenMP GPU target
// when allowed, or on CPU threads when n >= policy.min_parallel_work and not already parallel.
// KernelT must be trivially copyable (POD structs and raw pointers only).
template <typename KernelT>
inline void parallel_for_1d(int n, [[maybe_unused]] ExecPolicy policy, KernelT kernel) {
  static_assert(std::is_trivially_copyable_v<KernelT>,
                "Offloadable kernels must capture only POD structs and raw pointers");
  if (n <= 0) {
    return;
  }

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active() && policy.allow_gpu) {
    detail::invoke_pre_omp_offload_hook();
    const int dev = enzo::target::target_device();
    const auto fn = detail::wrap_offload_callable(kernel);
#pragma omp target teams distribute parallel for device(dev) firstprivate(fn, n)
    for (int i = 0; i < n; ++i) {
      fn.get()(i);
    }
    return;
  }
#endif

#ifdef _OPENMP
  const int nt = (policy.cpu_threads > 0) ? policy.cpu_threads : omp_get_max_threads();
#pragma omp parallel for schedule(static) \
    num_threads(nt) if (n > 1 && n >= policy.min_parallel_work && nt > 1 && !omp_in_parallel())
#endif
  for (int i = 0; i < n; ++i) {
    kernel(i);
  }
}

// 64-bit index overload of parallel_for_1d for loops exceeding 32-bit INT_MAX elements.
// Shares the same OpenMP target offload and CPU static-schedule fallback rules as the int form.
// KernelT must be trivially copyable (POD structs and raw pointers only).
template <typename KernelT>
inline void parallel_for_1d(std::int64_t n, [[maybe_unused]] ExecPolicy policy, KernelT kernel) {
  static_assert(std::is_trivially_copyable_v<KernelT>,
                "Offloadable kernels must capture only POD structs and raw pointers");
  if (n <= 0) {
    return;
  }

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active() && policy.allow_gpu) {
    detail::invoke_pre_omp_offload_hook();
    const int dev = enzo::target::target_device();
    const auto fn = detail::wrap_offload_callable(kernel);
#pragma omp target teams distribute parallel for device(dev) firstprivate(fn, n)
    for (std::int64_t i = 0; i < n; ++i) {
      fn.get()(i);
    }
    return;
  }
#endif

#ifdef _OPENMP
  const int nt = (policy.cpu_threads > 0) ? policy.cpu_threads : omp_get_max_threads();
#pragma omp parallel for schedule(static) \
    num_threads(nt) if (n > 1 && n >= policy.min_parallel_work && nt > 1 && !omp_in_parallel())
#endif
  for (std::int64_t i = 0; i < n; ++i) {
    kernel(i);
  }
}

// Reduces min(kernel(i)) over i in [0, n) starting from identity_val (returns identity_val if
// n <= 0). Runs grid-stride workers on the GPU when active and allowed, else static OpenMP CPU
// reduction. KernelT must be trivially copyable and ScalarT must be arithmetic.
template <typename ScalarT, typename KernelT>
inline ScalarT parallel_reduce_min(int n, ScalarT identity_val, [[maybe_unused]] ExecPolicy policy,
                                   KernelT kernel) {
  static_assert(std::is_trivially_copyable_v<KernelT>,
                "Offloadable kernels must capture only POD structs and raw pointers");
  static_assert(std::is_arithmetic_v<ScalarT>, "Reduction scalar must be arithmetic");
  ScalarT acc = identity_val;
  if (n <= 0) {
    return acc;
  }

  // GPU grid-stride reduction caps concurrency at 8192 workers to amortize atomic/tree combine.
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active() && policy.allow_gpu) {
    detail::invoke_pre_omp_offload_hook();
    const int dev = enzo::target::target_device();
    constexpr int kMaxWorkers = 8192;
    const int nw = (n < kMaxWorkers) ? n : kMaxWorkers;
    const auto fn = detail::wrap_offload_callable(kernel);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    reduction(min : acc) firstprivate(fn, n, nw, identity_val)
    for (int wid = 0; wid < nw; ++wid) {
      ScalarT local = identity_val;
      for (int i = wid; i < n; i += nw) {
        const ScalarT val = fn.get()(i);
        if (val < local) {
          local = val;
        }
      }
      if (local < acc) {
        acc = local;
      }
    }
    return acc;
  }
#endif

  // CPU fallback avoids nested teams and serializes small loops below policy.min_parallel_work.
#ifdef _OPENMP
  const int nt = (policy.cpu_threads > 0) ? policy.cpu_threads : omp_get_max_threads();
#pragma omp parallel for schedule(static) reduction(min : acc) \
    num_threads(nt) if (n > 1 && n >= policy.min_parallel_work && nt > 1 && !omp_in_parallel())
#endif
  for (int i = 0; i < n; ++i) {
    const ScalarT val = kernel(i);
    if (val < acc) {
      acc = val;
    }
  }
  return acc;
}

// Reduces max(kernel(i)) over i in [0, n) starting from identity_val (returns identity_val if
// n <= 0). Runs grid-stride workers on the GPU when active and allowed, else static OpenMP CPU
// reduction. KernelT must be trivially copyable and ScalarT must be arithmetic.
template <typename ScalarT, typename KernelT>
inline ScalarT parallel_reduce_max(int n, ScalarT identity_val, [[maybe_unused]] ExecPolicy policy,
                                   KernelT kernel) {
  static_assert(std::is_trivially_copyable_v<KernelT>,
                "Offloadable kernels must capture only POD structs and raw pointers");
  static_assert(std::is_arithmetic_v<ScalarT>, "Reduction scalar must be arithmetic");
  ScalarT acc = identity_val;
  if (n <= 0) {
    return acc;
  }

  // GPU grid-stride reduction caps concurrency at 8192 workers to amortize atomic/tree combine.
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active() && policy.allow_gpu) {
    detail::invoke_pre_omp_offload_hook();
    const int dev = enzo::target::target_device();
    constexpr int kMaxWorkers = 8192;
    const int nw = (n < kMaxWorkers) ? n : kMaxWorkers;
    const auto fn = detail::wrap_offload_callable(kernel);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    reduction(max : acc) firstprivate(fn, n, nw, identity_val)
    for (int wid = 0; wid < nw; ++wid) {
      ScalarT local = identity_val;
      for (int i = wid; i < n; i += nw) {
        const ScalarT val = fn.get()(i);
        if (val > local) {
          local = val;
        }
      }
      if (local > acc) {
        acc = local;
      }
    }
    return acc;
  }
#endif

  // CPU fallback avoids nested teams and serializes small loops below policy.min_parallel_work.
#ifdef _OPENMP
  const int nt = (policy.cpu_threads > 0) ? policy.cpu_threads : omp_get_max_threads();
#pragma omp parallel for schedule(static) reduction(max : acc) \
    num_threads(nt) if (n > 1 && n >= policy.min_parallel_work && nt > 1 && !omp_in_parallel())
#endif
  for (int i = 0; i < n; ++i) {
    const ScalarT val = kernel(i);
    if (val > acc) {
      acc = val;
    }
  }
  return acc;
}

// Sums kernel(i) over i in [0, n) from identity_zero (returns identity_zero if n <= 0).
// Dispatches capped grid-stride GPU workers when active and allowed, else static OpenMP CPU
// reduction. KernelT must be trivially copyable and ScalarT must be arithmetic.
template <typename ScalarT, typename KernelT>
inline ScalarT parallel_reduce_sum(int n, ScalarT identity_zero, [[maybe_unused]] ExecPolicy policy,
                                   KernelT kernel) {
  static_assert(std::is_trivially_copyable_v<KernelT>,
                "Offloadable kernels must capture only POD structs and raw pointers");
  static_assert(std::is_arithmetic_v<ScalarT>, "Reduction scalar must be arithmetic");
  ScalarT acc = identity_zero;
  if (n <= 0) {
    return acc;
  }

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active() && policy.allow_gpu) {
    detail::invoke_pre_omp_offload_hook();
    const int dev = enzo::target::target_device();
    constexpr int kMaxWorkers = 8192;
    const int nw = (n < kMaxWorkers) ? n : kMaxWorkers;
    const auto fn = detail::wrap_offload_callable(kernel);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) reduction(+ : acc) \
    firstprivate(fn, n, nw, identity_zero)
    for (int wid = 0; wid < nw; ++wid) {
      ScalarT local = identity_zero;
      for (int i = wid; i < n; i += nw) {
        local += fn.get()(i);
      }
      acc += local;
    }
    return acc;
  }
#endif

#ifdef _OPENMP
  const int nt = (policy.cpu_threads > 0) ? policy.cpu_threads : omp_get_max_threads();
#pragma omp parallel for schedule(static) reduction(+ : acc) \
    num_threads(nt) if (n > 1 && n >= policy.min_parallel_work && nt > 1 && !omp_in_parallel())
#endif
  for (int i = 0; i < n; ++i) {
    acc += kernel(i);
  }
  return acc;
}

// Executes a brick-batched kernel over batch.num_bricks using one GPU team per brick
// (exec_team) or dynamic-scheduled CPU threads with cacheline-aligned per-thread scratch
// (exec_cpu_simd). BrickKernelT must be trivially copyable and ScratchT trivially defaultable.
template <typename ScratchT, typename BrickKernelT>
inline void for_each_brick(const BrickView &batch, [[maybe_unused]] ExecPolicy policy,
                           BrickKernelT kernel) {
  static_assert(std::is_trivially_copyable_v<BrickKernelT>,
                "Offloadable brick kernels must capture only POD structs and raw pointers");
  static_assert(std::is_trivially_default_constructible_v<ScratchT>,
                "Brick scratch workspace must be trivially default constructible");
  const int n_bricks = batch.num_bricks;
  if (n_bricks <= 0) {
    return;
  }

  // GPU path maps one OpenMP team to each brick descriptor with pre-mapped device pointers.
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active() && policy.allow_gpu) {
    detail::invoke_pre_omp_offload_hook();
    const int dev = enzo::target::target_device();
    const BrickDescriptor *d_bricks = batch.d_bricks;
    std::int32_t *d_err = batch.d_err_flag;
    const auto fn = detail::wrap_offload_callable(kernel);
#pragma omp target teams distribute device(dev) is_device_ptr(d_bricks, d_err) \
    firstprivate(fn, n_bricks)
    for (int b = 0; b < n_bricks; ++b) {
      ScratchT scratch;
      fn.get().exec_team(d_bricks[b], scratch, d_err);
    }
    return;
  }
#endif

  // CPU path allocates one cacheline-aligned scratch per thread to avoid false sharing.
  const BrickDescriptor *h_bricks = batch.h_bricks;
  std::int32_t *h_err = batch.h_err_flag;
#ifdef _OPENMP
  const int nt = (policy.cpu_threads > 0) ? policy.cpu_threads : omp_get_max_threads();
#pragma omp parallel num_threads(                                                            \
        nt) if ((n_bricks > 1 || batch.total_cells >= policy.min_parallel_work) && nt > 1 && \
                    !omp_in_parallel())
#endif
  {
    ENZO_CACHELINE_ALIGNED ScratchT scratch;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
    for (int b = 0; b < n_bricks; ++b) {
      kernel.exec_cpu_simd(h_bricks[b], scratch, h_err);
    }
  }
}

}  // namespace enzo::exec

#endif  // ENZO_INCLUDE_ENZO_EXEC_H_
