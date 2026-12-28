/***********************************************************************
/
/  STANDALONE GPU GRAPH DEVICE STANDARD COMPATIBILITY HEADER
/
/  PURPOSE:
/    Bridges minimal C++ std:: types, type traits, math helpers, and
/    compile-time Enzo enum constants when compiling single-source physics
/    headers into offline GPU graph device modules:
/      - Intel Level Zero SPIR-V (`clang++ -x cl -cl-std=CLC++2021`)
/      - NVIDIA CUDA (`clang++ -x cuda --cuda-device-only`)
/      - AMD HIP (`clang++ -x hip --offload-device-only`)
/
/    Never included in normal host or OpenMP offload builds unless
/    ENZO_GPU_GRAPH_DEVICE is defined.
/
************************************************************************/

#ifndef ENZO_INCLUDE_ENZO_GRAPH_DEVICE_STD_H_
#define ENZO_INCLUDE_ENZO_GRAPH_DEVICE_STD_H_

#if defined(ENZO_GPU_GRAPH_DEVICE)

#if defined(ENZO_GPU_GRAPH_LEVEL_ZERO) && \
    (defined(__OPENCL_VERSION__) || defined(__OPENCL_CPP_VERSION__))

#define ENZO_GRAPH_OPENCL_CPP 1

namespace std {

using size_t = ::size_t;
using ptrdiff_t = ::ptrdiff_t;
using int8_t = signed char;
using uint8_t = unsigned char;
using int16_t = short;
using uint16_t = unsigned short;
using int32_t = int;
using uint32_t = unsigned int;
using int64_t = long;
using uint64_t = unsigned long;

template <typename T, T V>
struct integral_constant {
  static constexpr T value = V;
  using value_type = T;
  using type = integral_constant;
  constexpr operator value_type() const noexcept { return value; }
};

using true_type = integral_constant<bool, true>;
using false_type = integral_constant<bool, false>;

template <typename T>
struct remove_cv {
  using type = T;
};
template <typename T>
struct remove_cv<const T> {
  using type = T;
};
template <typename T>
struct remove_cv<volatile T> {
  using type = T;
};
template <typename T>
struct remove_cv<const volatile T> {
  using type = T;
};
template <typename T>
using remove_cv_t = typename remove_cv<T>::type;

template <typename A, typename B>
struct is_same : false_type {};
template <typename A>
struct is_same<A, A> : true_type {};
template <typename A, typename B>
inline constexpr bool is_same_v = is_same<A, B>::value;

template <bool Cond, typename T, typename F>
struct conditional {
  using type = T;
};
template <typename T, typename F>
struct conditional<false, T, F> {
  using type = F;
};
template <bool Cond, typename T, typename F>
using conditional_t = typename conditional<Cond, T, F>::type;

template <typename T>
struct is_integral_base : false_type {};
template <>
struct is_integral_base<bool> : true_type {};
template <>
struct is_integral_base<char> : true_type {};
template <>
struct is_integral_base<signed char> : true_type {};
template <>
struct is_integral_base<unsigned char> : true_type {};
template <>
struct is_integral_base<short> : true_type {};
template <>
struct is_integral_base<unsigned short> : true_type {};
template <>
struct is_integral_base<int> : true_type {};
template <>
struct is_integral_base<unsigned int> : true_type {};
template <>
struct is_integral_base<long> : true_type {};
template <>
struct is_integral_base<unsigned long> : true_type {};
template <>
struct is_integral_base<long long> : true_type {};
template <>
struct is_integral_base<unsigned long long> : true_type {};

template <typename T>
inline constexpr bool is_integral_v = is_integral_base<remove_cv_t<T>>::value;

template <typename... Ts>
struct common_type;
template <typename T>
struct common_type<T> {
  using type = remove_cv_t<T>;
};
template <typename A, typename B>
struct common_type<A, B> {
  using type = remove_cv_t<decltype(true ? static_cast<A>(0) : static_cast<B>(0))>;
};
template <typename A, typename B, typename C, typename... Rest>
struct common_type<A, B, C, Rest...> {
  using type = typename common_type<typename common_type<A, B>::type, C, Rest...>::type;
};
template <typename... Ts>
using common_type_t = typename common_type<Ts...>::type;

}  // namespace std

#else  // CUDA or HIP device-only compilation

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <type_traits>

#endif  // ENZO_GPU_GRAPH_LEVEL_ZERO

// Minimal Enzo compile-time constants needed by device-only physics headers
// without pulling macros_and_parameters.h / typedefs.h / global_data.h.
#ifndef MAX_DIMENSION
#define MAX_DIMENSION 3
#endif
#ifndef PRE_SMOOTH
#define PRE_SMOOTH 2
#endif
#ifndef POST_SMOOTH
#define POST_SMOOTH 3
#endif
#ifndef NUM_CYCLES
#define NUM_CYCLES 1
#endif

// Match canonical enum values in src/enzo/typedefs.h (verified by static_assert on host).
#ifndef ENZO_GRAPH_DEVICE_ENUMS_DEFINED
#define ENZO_GRAPH_DEVICE_ENUMS_DEFINED 1
inline constexpr int PPM_DirectEuler = 0;
inline constexpr int Zeus_Hydro = 2;
inline constexpr int HD_RK = 3;
inline constexpr int MHD_RK = 4;
inline constexpr int TwoShock = 0;
inline constexpr int PPM = 0;
#endif

// IEEE-754 binary64 storage bridge for FP32-only Intel SPIR-V GPUs (e.g., Iris Xe Gen12LP).
// Preserves exact 8-byte struct ABI with host `double` pointers/fields without emitting
// `OpCapability Float64` in SPIR-V when `CONFIG_BFLOAT_4` is active.
#if defined(ENZO_GRAPH_OPENCL_CPP) && defined(CONFIG_BFLOAT_4)
#define ENZO_GRAPH_F64_AS_U64 1
namespace enzo::graph_f64 {
using Slot = std::uint64_t;
inline float to_float(std::uint64_t bits) noexcept {
  const std::uint32_t sign = static_cast<std::uint32_t>((bits >> 32) & 0x80000000ULL);
  const std::int32_t exp64 = static_cast<std::int32_t>((bits >> 52) & 0x7FFULL);
  const std::uint64_t frac64 = bits & 0x000FFFFFFFFFFFFFULL;
  std::uint32_t out_bits = 0u;
  if (exp64 == 0x7FF) {
    const std::uint32_t frac32 = static_cast<std::uint32_t>(frac64 >> 29);
    out_bits = sign | 0x7F800000u | frac32 | ((frac64 != 0ULL) ? 0x00400000u : 0u);
  } else if (exp64 > 0) {
    const std::int32_t exp32 = exp64 - 1023 + 127;
    if (exp32 >= 255) {
      out_bits = sign | 0x7F800000u;
    } else if (exp32 > 0) {
      out_bits = sign | (static_cast<std::uint32_t>(exp32) << 23) |
                 static_cast<std::uint32_t>(frac64 >> 29);
    }
  }
  return as_float(out_bits);
}
inline float bit_cast_u32_to_float(std::uint32_t u) noexcept {
  return as_float(u);
}
}  // namespace enzo::graph_f64
#endif

#endif  // ENZO_GPU_GRAPH_DEVICE

#endif  // ENZO_INCLUDE_ENZO_GRAPH_DEVICE_STD_H_
