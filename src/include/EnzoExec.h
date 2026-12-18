#ifndef ENZO_INCLUDE_ENZO_EXEC_H_
#define ENZO_INCLUDE_ENZO_EXEC_H_

#include <cstdint>
#include <cstring>
#include <type_traits>

#include "EnzoTarget.h"
#include "EnzoTypes.h"

namespace enzo::exec {

struct ExecPolicy {
  bool allow_gpu = true;
  enzo::Int min_parallel_work = 4096;
  int cpu_threads = 0;
};

struct BrickDescriptor {
  enzo::Int patch_id;
  enzo::Int i0;
  enzo::Int j0;
  enzo::Int k0;
  enzo::Int ni;
  enzo::Int nj;
  enzo::Int nk;
};

struct BrickView {
  const BrickDescriptor *h_bricks = nullptr;
  const BrickDescriptor *d_bricks = nullptr;
  enzo::Int num_bricks = 0;
  enzo::Int total_cells = 0;
  std::int32_t *h_err_flag = nullptr;
  std::int32_t *d_err_flag = nullptr;
};

ENZO_BEGIN_DECLARE_TARGET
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

template <typename KernelT>
inline void parallel_for_1d(enzo::Int n, [[maybe_unused]] ExecPolicy policy, KernelT kernel) {
  static_assert(std::is_trivially_copyable_v<KernelT>,
                "Offloadable kernels must capture only POD structs and raw pointers");
  if (n <= 0) {
    return;
  }

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active() && policy.allow_gpu) {
    const int dev = enzo::target::target_device();
    const auto fn = detail::wrap_offload_callable(kernel);
#pragma omp target teams distribute parallel for device(dev) firstprivate(fn, n)
    for (enzo::Int i = 0; i < n; ++i) {
      fn.get()(i);
    }
    return;
  }
#endif

#ifdef _OPENMP
  const int nt = (policy.cpu_threads > 0) ? policy.cpu_threads : omp_get_max_threads();
#pragma omp parallel for schedule(static) \
    num_threads(nt) if (n >= policy.min_parallel_work && nt > 1 && !omp_in_parallel())
#endif
  for (enzo::Int i = 0; i < n; ++i) {
    kernel(i);
  }
}

template <typename ScalarT, typename KernelT>
inline ScalarT parallel_reduce_min(enzo::Int n, ScalarT identity_val,
                                   [[maybe_unused]] ExecPolicy policy, KernelT kernel) {
  static_assert(std::is_trivially_copyable_v<KernelT>,
                "Offloadable kernels must capture only POD structs and raw pointers");
  static_assert(std::is_arithmetic_v<ScalarT>, "Reduction scalar must be arithmetic");
  ScalarT acc = identity_val;
  if (n <= 0) {
    return acc;
  }

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active() && policy.allow_gpu) {
    const int dev = enzo::target::target_device();
    constexpr enzo::Int kMaxWorkers = 8192;
    const enzo::Int nw = (n < kMaxWorkers) ? n : kMaxWorkers;
    const auto fn = detail::wrap_offload_callable(kernel);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    reduction(min : acc) firstprivate(fn, n, nw, identity_val)
    for (enzo::Int wid = 0; wid < nw; ++wid) {
      ScalarT local = identity_val;
      for (enzo::Int i = wid; i < n; i += nw) {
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

#ifdef _OPENMP
  const int nt = (policy.cpu_threads > 0) ? policy.cpu_threads : omp_get_max_threads();
#pragma omp parallel for schedule(static) reduction(min : acc) \
    num_threads(nt) if (n >= policy.min_parallel_work && nt > 1 && !omp_in_parallel())
#endif
  for (enzo::Int i = 0; i < n; ++i) {
    const ScalarT val = kernel(i);
    if (val < acc) {
      acc = val;
    }
  }
  return acc;
}

template <typename ScalarT, typename KernelT>
inline ScalarT parallel_reduce_max(enzo::Int n, ScalarT identity_val,
                                   [[maybe_unused]] ExecPolicy policy, KernelT kernel) {
  static_assert(std::is_trivially_copyable_v<KernelT>,
                "Offloadable kernels must capture only POD structs and raw pointers");
  static_assert(std::is_arithmetic_v<ScalarT>, "Reduction scalar must be arithmetic");
  ScalarT acc = identity_val;
  if (n <= 0) {
    return acc;
  }

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active() && policy.allow_gpu) {
    const int dev = enzo::target::target_device();
    constexpr enzo::Int kMaxWorkers = 8192;
    const enzo::Int nw = (n < kMaxWorkers) ? n : kMaxWorkers;
    const auto fn = detail::wrap_offload_callable(kernel);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    reduction(max : acc) firstprivate(fn, n, nw, identity_val)
    for (enzo::Int wid = 0; wid < nw; ++wid) {
      ScalarT local = identity_val;
      for (enzo::Int i = wid; i < n; i += nw) {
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

#ifdef _OPENMP
  const int nt = (policy.cpu_threads > 0) ? policy.cpu_threads : omp_get_max_threads();
#pragma omp parallel for schedule(static) reduction(max : acc) \
    num_threads(nt) if (n >= policy.min_parallel_work && nt > 1 && !omp_in_parallel())
#endif
  for (enzo::Int i = 0; i < n; ++i) {
    const ScalarT val = kernel(i);
    if (val > acc) {
      acc = val;
    }
  }
  return acc;
}

template <typename ScalarT, typename KernelT>
inline ScalarT parallel_reduce_sum(enzo::Int n, ScalarT identity_zero,
                                   [[maybe_unused]] ExecPolicy policy, KernelT kernel) {
  static_assert(std::is_trivially_copyable_v<KernelT>,
                "Offloadable kernels must capture only POD structs and raw pointers");
  static_assert(std::is_arithmetic_v<ScalarT>, "Reduction scalar must be arithmetic");
  ScalarT acc = identity_zero;
  if (n <= 0) {
    return acc;
  }

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active() && policy.allow_gpu) {
    const int dev = enzo::target::target_device();
    constexpr enzo::Int kMaxWorkers = 8192;
    const enzo::Int nw = (n < kMaxWorkers) ? n : kMaxWorkers;
    const auto fn = detail::wrap_offload_callable(kernel);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) reduction(+ : acc) \
    firstprivate(fn, n, nw, identity_zero)
    for (enzo::Int wid = 0; wid < nw; ++wid) {
      ScalarT local = identity_zero;
      for (enzo::Int i = wid; i < n; i += nw) {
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
    num_threads(nt) if (n >= policy.min_parallel_work && nt > 1 && !omp_in_parallel())
#endif
  for (enzo::Int i = 0; i < n; ++i) {
    acc += kernel(i);
  }
  return acc;
}

template <typename ScratchT, typename BrickKernelT>
inline void for_each_brick(const BrickView &batch, [[maybe_unused]] ExecPolicy policy,
                           BrickKernelT kernel) {
  static_assert(std::is_trivially_copyable_v<BrickKernelT>,
                "Offloadable brick kernels must capture only POD structs and raw pointers");
  static_assert(std::is_trivially_default_constructible_v<ScratchT>,
                "Brick scratch workspace must be trivially default constructible");
  const enzo::Int n_bricks = batch.num_bricks;
  if (n_bricks <= 0) {
    return;
  }

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active() && policy.allow_gpu) {
    const int dev = enzo::target::target_device();
    const BrickDescriptor *d_bricks = batch.d_bricks;
    std::int32_t *d_err = batch.d_err_flag;
    const auto fn = detail::wrap_offload_callable(kernel);
#pragma omp target teams distribute device(dev) is_device_ptr(d_bricks, d_err) \
    firstprivate(fn, n_bricks)
    for (enzo::Int b = 0; b < n_bricks; ++b) {
      ScratchT scratch;
      fn.get().exec_team(d_bricks[b], scratch, d_err);
    }
    return;
  }
#endif

  const BrickDescriptor *h_bricks = batch.h_bricks;
  std::int32_t *h_err = batch.h_err_flag;
#ifdef _OPENMP
  const int nt = (policy.cpu_threads > 0) ? policy.cpu_threads : omp_get_max_threads();
#pragma omp parallel num_threads(                                                            \
        nt) if ((n_bricks > 1 || batch.total_cells >= policy.min_parallel_work) && nt > 1 && \
                    !omp_in_parallel())
#endif
  {
    alignas(64) ScratchT scratch;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
    for (enzo::Int b = 0; b < n_bricks; ++b) {
      kernel.exec_cpu_simd(h_bricks[b], scratch, h_err);
    }
  }
}

}  // namespace enzo::exec

#endif  // ENZO_INCLUDE_ENZO_EXEC_H_
