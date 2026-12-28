#ifndef ENZO_INCLUDE_ENZO_TRAITS_H_
#define ENZO_INCLUDE_ENZO_TRAITS_H_

#include "EnzoTypes.h"
#include "EnzoTarget.h"

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <type_traits>

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <hdf5.h>

#if defined(USE_LIBYT) && defined(YT_INT)
#include <vector>
#endif
#endif  // !defined(ENZO_GPU_GRAPH_DEVICE)

namespace enzo {

#if !defined(ENZO_GPU_GRAPH_DEVICE)

// --- MPI Datatype & Count Traits ---
#ifdef USE_MPI
template <typename T>
inline MPI_Datatype mpi_type() noexcept {
  using U = std::remove_cv_t<T>;
  if constexpr (std::is_same_v<U, std::int32_t>)
    return MPI_INT32_T;
  else if constexpr (std::is_same_v<U, std::int64_t>)
    return MPI_INT64_T;
  else if constexpr (std::is_same_v<U, long>)
    return (sizeof(long) == 4) ? MPI_INT32_T : MPI_INT64_T;
  else if constexpr (std::is_same_v<U, long long>)
    return MPI_LONG_LONG_INT;
  else if constexpr (std::is_same_v<U, std::uint32_t>)
    return MPI_UINT32_T;
  else if constexpr (std::is_same_v<U, std::uint64_t>)
    return MPI_UINT64_T;
  else if constexpr (std::is_same_v<U, unsigned long>)
    return (sizeof(unsigned long) == 4) ? MPI_UINT32_T : MPI_UINT64_T;
  else if constexpr (std::is_same_v<U, unsigned long long>)
    return MPI_UNSIGNED_LONG_LONG;
  else if constexpr (std::is_same_v<U, float>)
    return MPI_FLOAT;
  else if constexpr (std::is_same_v<U, double>)
    return MPI_DOUBLE;
  else if constexpr (std::is_same_v<U, long double>)
    return MPI_LONG_DOUBLE;
  else if constexpr (std::is_same_v<U, char> || std::is_same_v<U, unsigned char>)
    return MPI_BYTE;
  else
    static_assert(!std::is_same_v<T, T>, "Unsupported type for enzo::mpi_type<T>()");
}

// Narrow an integer count n to 32-bit MPI int, aborting on negative values or INT_MAX
// overflow to prevent silent wraparound in MPI calls. Host-only (requires USE_MPI).
template <typename T>
inline int mpi_count(T n) noexcept {
  if constexpr (std::is_signed_v<T>) {
    if (n < T(0)) {
      std::fprintf(stderr, "enzo::mpi_count: negative count %lld\n", static_cast<long long>(n));
      std::abort();
    }
  }
  if (static_cast<std::uint64_t>(n) > static_cast<std::uint64_t>(std::numeric_limits<int>::max())) {
    std::fprintf(stderr, "enzo::mpi_count: count %llu exceeds INT_MAX\n",
                 static_cast<unsigned long long>(n));
    std::abort();
  }
  return static_cast<int>(n);
}
#endif  // USE_MPI

// --- HDF5 Memory & File Datatype Traits ---
template <typename T>
inline hid_t hdf5_mem_type() noexcept {
  using U = std::remove_cv_t<T>;
  if constexpr (std::is_same_v<U, std::int32_t>)
    return H5T_NATIVE_INT32;
  else if constexpr (std::is_same_v<U, std::int64_t>)
    return H5T_NATIVE_INT64;
  else if constexpr (std::is_same_v<U, long long>)
    return H5T_NATIVE_LLONG;
  else if constexpr (std::is_same_v<U, std::uint32_t>)
    return H5T_NATIVE_UINT32;
  else if constexpr (std::is_same_v<U, std::uint64_t>)
    return H5T_NATIVE_UINT64;
  else if constexpr (std::is_same_v<U, unsigned long long>)
    return H5T_NATIVE_ULLONG;
  else if constexpr (std::is_same_v<U, float>)
    return H5T_NATIVE_FLOAT;
  else if constexpr (std::is_same_v<U, double>)
    return H5T_NATIVE_DOUBLE;
  else if constexpr (std::is_same_v<U, long double>)
    return H5T_NATIVE_LDOUBLE;
  else
    static_assert(!std::is_same_v<T, T>, "Unsupported type for enzo::hdf5_mem_type<T>()");
}

// Map an in-memory integer or floating-point type T (cv-qualifiers stripped) to its canonical
// big-endian HDF5 on-disk datatype for cross-endian checkpoint portability. long double uses
// H5T_NATIVE_LDOUBLE because no portable big-endian extended-precision HDF5 type exists.
// Host-only; fails at compile time for unsupported T.
template <typename T>
inline hid_t hdf5_file_type() noexcept {
  using U = std::remove_cv_t<T>;
  if constexpr (std::is_same_v<U, std::int32_t>)
    return H5T_STD_I32BE;
  else if constexpr (std::is_same_v<U, std::int64_t> || std::is_same_v<U, long long>)
    return H5T_STD_I64BE;
  else if constexpr (std::is_same_v<U, std::uint32_t>)
    return H5T_STD_U32BE;
  else if constexpr (std::is_same_v<U, std::uint64_t> || std::is_same_v<U, unsigned long long>)
    return H5T_STD_U64BE;
  else if constexpr (std::is_same_v<U, float>)
    return H5T_IEEE_F32BE;
  else if constexpr (std::is_same_v<U, double>)
    return H5T_IEEE_F64BE;
  else if constexpr (std::is_same_v<U, long double>)
    return H5T_NATIVE_LDOUBLE;
  else
    static_assert(!std::is_same_v<T, T>, "Unsupported type for enzo::hdf5_file_type<T>()");
}

// Preserves legacy COMPACT_IO semantics: FP32 baryon fields are stored as IEEE F64BE unless COMPACT_IO.
inline hid_t hdf5_file_real_type() noexcept {
#if defined(CONFIG_BFLOAT_4) && !defined(COMPACT_IO)
  return H5T_IEEE_F64BE;
#else
  return hdf5_file_type<Real>();
#endif
}

// --- NumPy & libyt Datatype Traits ---
#if defined(USE_PYTHON) && defined(NPY_FLOAT)
template <typename T>
inline int numpy_type() noexcept {
  using U = std::remove_cv_t<T>;
  if constexpr (std::is_same_v<U, std::int32_t>)
    return NPY_INT32;
  else if constexpr (std::is_same_v<U, std::int64_t>)
    return NPY_INT64;
  else if constexpr (std::is_same_v<U, long long>)
    return NPY_LONGLONG;
  else if constexpr (std::is_same_v<U, float>)
    return NPY_FLOAT;
  else if constexpr (std::is_same_v<U, double>)
    return NPY_DOUBLE;
  else if constexpr (std::is_same_v<U, long double>)
    return NPY_LONGDOUBLE;
  else
    static_assert(!std::is_same_v<T, T>, "Unsupported type for enzo::numpy_type<T>()");
}
#endif

#if defined(USE_LIBYT) && defined(YT_INT)
// Map a C++ integer or floating-point type T (cv-qualifiers stripped) to libyt's yt_dtype
// enumerator for in-situ Python field registration. Dispatches std::int64_t between YT_LONG
// (LP64) and YT_LONGLONG (LLP64) to match libyt's ABI. Host-only (USE_LIBYT && YT_INT);
// fails at compile time for unsupported T.
template <typename T>
inline yt_dtype libyt_type() noexcept {
  using U = std::remove_cv_t<T>;
  if constexpr (std::is_same_v<U, std::int32_t>) {
    return YT_INT;
  } else if constexpr (std::is_same_v<U, std::int64_t>) {
    if constexpr (std::is_same_v<std::int64_t, long>)
      return YT_LONG;
    else
      return YT_LONGLONG;
  } else if constexpr (std::is_same_v<U, long long>) {
    return YT_LONGLONG;
  } else if constexpr (std::is_same_v<U, float>) {
    return YT_FLOAT;
  } else if constexpr (std::is_same_v<U, double>) {
    return YT_DOUBLE;
  } else if constexpr (std::is_same_v<U, long double>) {
    return YT_LONGDOUBLE;
  } else {
    static_assert(!std::is_same_v<T, T>, "Unsupported type for enzo::libyt_type<T>()");
  }
}

// Register a named array of len user parameters val of type T with the matching libyt
// yt_set_UserParameter* C API call and return its status code. Down-casts long double entries
// into a temporary double buffer because libyt has no extended-precision setter, and selects
// Long vs LongLong for std::int64_t by platform type identity. Host-only (USE_LIBYT && YT_INT).
template <typename T>
inline int set_libyt_user_param(const char *name, int len, T *val) {
  using U = std::remove_cv_t<T>;
  if constexpr (std::is_same_v<U, float>) {
    return yt_set_UserParameterFloat(name, len, val);
  } else if constexpr (std::is_same_v<U, double>) {
    return yt_set_UserParameterDouble(name, len, val);
  } else if constexpr (std::is_same_v<U, long double>) {
    std::vector<double> tmp(len);
    for (int k = 0; k < len; ++k)
      tmp[k] = static_cast<double>(val[k]);
    return yt_set_UserParameterDouble(name, len, tmp.data());
  } else if constexpr (std::is_same_v<U, std::int32_t>) {
    return yt_set_UserParameterInt(name, len, val);
  } else if constexpr (std::is_same_v<U, std::int64_t>) {
    if constexpr (std::is_same_v<std::int64_t, long>) {
      return yt_set_UserParameterLong(name, len, val);
    } else {
      return yt_set_UserParameterLongLong(name, len, val);
    }
  } else if constexpr (std::is_same_v<U, long long>) {
    return yt_set_UserParameterLongLong(name, len, val);
  } else {
    static_assert(!std::is_same_v<T, T>, "Unsupported type for enzo::set_libyt_user_param<T>()");
  }
}
#endif

#endif  // !defined(ENZO_GPU_GRAPH_DEVICE)

// --- Precision-Preserving Math Helpers ---
// Device-callable inline overloads exported to OpenMP target offload & GPU graph regions.
ENZO_BEGIN_DECLARE_TARGET

template <typename A, typename B>
ENZO_HD constexpr auto min(A a, B b) noexcept -> std::common_type_t<A, B> {
  using C = std::common_type_t<A, B>;
  return static_cast<C>(a) < static_cast<C>(b) ? static_cast<C>(a) : static_cast<C>(b);
}

template <typename A, typename B, typename C, typename... Rest>
ENZO_HD constexpr auto min(A a, B b, C c, Rest... rest) noexcept
    -> std::common_type_t<A, B, C, Rest...> {
  return min(min(a, b), c, rest...);
}

template <typename A, typename B>
ENZO_HD constexpr auto max(A a, B b) noexcept -> std::common_type_t<A, B> {
  using C = std::common_type_t<A, B>;
  return static_cast<C>(a) > static_cast<C>(b) ? static_cast<C>(a) : static_cast<C>(b);
}

template <typename A, typename B, typename C, typename... Rest>
ENZO_HD constexpr auto max(A a, B b, C c, Rest... rest) noexcept
    -> std::common_type_t<A, B, C, Rest...> {
  return max(max(a, b), c, rest...);
}

template <typename T>
ENZO_HD constexpr int sign(T a) noexcept {
  return (a > T(0)) ? 1 : -1;
}

template <typename IntT = int, typename RealT>
ENZO_HD constexpr IntT nint(RealT a) noexcept {
  return static_cast<IntT>(a + RealT(0.5) * static_cast<RealT>(sign(a)));
}

template <typename T>
ENZO_HD inline T abs(T x) noexcept {
#if defined(ENZO_GRAPH_OPENCL_CPP)
  if constexpr (std::is_integral_v<T>) {
    return (x < T(0)) ? -x : x;
  } else {
    return fabs(x);
  }
#else
  return std::abs(x);
#endif
}

template <typename T>
ENZO_HD inline T exp(T x) noexcept {
#if defined(ENZO_GRAPH_OPENCL_CPP)
  return ::exp(x);
#else
  return std::exp(x);
#endif
}

template <typename T>
ENZO_HD inline T log(T x) noexcept {
#if defined(ENZO_GRAPH_OPENCL_CPP)
  return ::log(x);
#else
  return std::log(x);
#endif
}

template <typename T>
ENZO_HD inline T log10(T x) noexcept {
#if defined(ENZO_GRAPH_OPENCL_CPP)
  return ::log10(x);
#else
  return std::log10(x);
#endif
}

template <typename T>
ENZO_HD inline T modf(T x, T *iptr) noexcept {
#if defined(ENZO_GRAPH_OPENCL_CPP)
  return ::modf(x, iptr);
#else
  return std::modf(x, iptr);
#endif
}

// Precision-preserving square-root wrapper for host and GPU target device code. Casts
// integral inputs to double while preserving float, double, or long double precision.
template <typename T>
ENZO_HD inline auto sqrt(T x) noexcept {
#if defined(ENZO_GRAPH_OPENCL_CPP)
  if constexpr (std::is_integral_v<T>) {
    return ::sqrt(static_cast<Real>(x));
  } else {
    return ::sqrt(x);
  }
#else
  if constexpr (std::is_integral_v<T>) {
    return std::sqrt(static_cast<double>(x));
  } else {
    return std::sqrt(x);
  }
#endif
}

// Precision-preserving power wrapper for host and GPU target device code. Promotes
// integral operands to double and casts both operands to one common floating-point type
// (float, double, or long double) to avoid ambiguous or unintended double promotion.
template <typename X, typename Y>
ENZO_HD inline auto pow(X x, Y y) noexcept {
#if defined(ENZO_GRAPH_OPENCL_CPP)
  using PX = std::conditional_t<std::is_integral_v<X>, Real, X>;
  using PY = std::conditional_t<std::is_integral_v<Y>, Real, Y>;
  using F = std::common_type_t<PX, PY>;
  return ::pow(static_cast<F>(x), static_cast<F>(y));
#else
  using PX = std::conditional_t<std::is_integral_v<X>, double, X>;
  using PY = std::conditional_t<std::is_integral_v<Y>, double, Y>;
  using Common = std::common_type_t<PX, PY>;
  using F = std::conditional_t<std::is_same_v<Common, long double>, long double,
                               std::conditional_t<std::is_same_v<Common, float>, float, double> >;
  return std::pow(static_cast<F>(x), static_cast<F>(y));
#endif
}

ENZO_END_DECLARE_TARGET

#undef ENZO_HOST_DEVICE

}  // namespace enzo

#endif  // ENZO_INCLUDE_ENZO_TRAITS_H_
