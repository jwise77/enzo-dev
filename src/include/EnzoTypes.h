#ifndef ENZO_INCLUDE_ENZO_TYPES_H_
#define ENZO_INCLUDE_ENZO_TYPES_H_

#if defined(ENZO_GPU_GRAPH_DEVICE)
#include "EnzoGraphDeviceStd.h"
#else
#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>
#endif

#include "EnzoCompilerAttributes.h"

namespace enzo {

// --- Baryon / hydro / physics floating-point precision (ENZO_PRECISION) ---
#if defined(CONFIG_BFLOAT_4)
using Real = float;
inline constexpr int real_bits = 32;
#elif defined(CONFIG_BFLOAT_8)
using Real = double;
inline constexpr int real_bits = 64;
#else
#error "EnzoTypes.h: Must define exactly one of CONFIG_BFLOAT_4 or CONFIG_BFLOAT_8."
#endif

// --- High-precision coordinate & time precision (ENZO_PARTICLES) ---
#if defined(CONFIG_PFLOAT_4)
using Coord = float;
inline constexpr int coord_bits = 32;
inline constexpr int coord_print_digits = 8;
#elif defined(CONFIG_PFLOAT_8)
using Coord = double;
inline constexpr int coord_bits = 64;
inline constexpr int coord_print_digits = 14;
#elif defined(CONFIG_PFLOAT_16)
using Coord = long double;
inline constexpr int coord_bits = 128;
inline constexpr int coord_print_digits = 21;
#else
#error \
    "EnzoTypes.h: Must define exactly one of CONFIG_PFLOAT_4, CONFIG_PFLOAT_8, or CONFIG_PFLOAT_16."
#endif

#if defined(CONFIG_BFLOAT_8) && defined(CONFIG_PFLOAT_4)
#error "Invalid precision: ENZO_PARTICLES (32) must be >= ENZO_PRECISION (64)."
#endif

// --- Fixed 32-bit simulation & Fortran integer ABI ---
static_assert(sizeof(int) == 4, "Enzo requires 32-bit int");
static_assert(sizeof(unsigned int) == 4, "Enzo requires 32-bit unsigned int");

// --- Unconditional 64-bit particle ID & global particle count integer ---
using ParticleID = std::int64_t;
inline constexpr int pint_bits = 64;

// --- Compile-time invariants ---
static_assert(sizeof(Real) == (real_bits / 8), "Real byte size mismatch");
static_assert(sizeof(ParticleID) == 8, "ParticleID must be 64-bit");
static_assert(sizeof(Coord) >= sizeof(Real),
              "Coordinate precision (ENZO_PARTICLES) must be >= baryon precision (ENZO_PRECISION)");

// --- Precision-appropriate numerical tolerances ---
#if !(defined(ENZO_GRAPH_OPENCL_CPP) && defined(CONFIG_BFLOAT_4))
template <typename T>
inline constexpr T tolerance = T(0);
template <>
inline constexpr float tolerance<float> = 1e-6f;
template <>
inline constexpr double tolerance<double> = 1e-12;
template <>
inline constexpr long double tolerance<long double> = 1e-16L;
#endif

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_GPU_GRAPH_DEVICE)
#if _OPENMP >= 202011
#pragma omp begin declare target
#else
#pragma omp declare target
#endif
#endif
#ifdef CONFIG_BFLOAT_4
inline constexpr Real real_epsilon = 1e-6f;
#else
inline constexpr Real real_epsilon = 1e-12;
#endif
#if defined(CONFIG_PFLOAT_4)
inline constexpr Coord coord_epsilon = 1e-6f;
#elif defined(CONFIG_PFLOAT_16)
inline constexpr Coord coord_epsilon = 1e-16L;
#else
inline constexpr Coord coord_epsilon = 1e-12;
#endif

// IEEE-754 bit-level finiteness test immune to `-fopenmp-target-fast` (`-ffinite-math-only`)
// optimizations that can fold relational `x != x` checks away on GPU targets.
// Uses `__builtin_bit_cast` on 32-bit float and 64-bit double exponent masks; falls back to
// `static_cast<double>` for wider `long double`.
template <typename T>
#if defined(__CUDACC__) || defined(__HIP__)
__host__ __device__
#endif
    inline bool is_finite_bits(T val) noexcept {
  if constexpr (sizeof(T) == 4) {
    const std::uint32_t bits = __builtin_bit_cast(std::uint32_t, val);
    return (bits & 0x7F800000u) != 0x7F800000u;
  } else if constexpr (sizeof(T) == 8) {
    const std::uint64_t bits = __builtin_bit_cast(std::uint64_t, val);
    return (bits & 0x7FF0000000000000ULL) != 0x7FF0000000000000ULL;
  } else {
    const double dval = static_cast<double>(val);
    const std::uint64_t bits = __builtin_bit_cast(std::uint64_t, dval);
    return (bits & 0x7FF0000000000000ULL) != 0x7FF0000000000000ULL;
  }
}
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_GPU_GRAPH_DEVICE)
#pragma omp end declare target
#endif

}  // namespace enzo

#if defined(ENZO_GPU_GRAPH_DEVICE)
using Real = enzo::Real;
using Coord = enzo::Coord;
using FLOAT = enzo::Coord;
using PINT = enzo::ParticleID;
#endif

#endif  // ENZO_INCLUDE_ENZO_TYPES_H_
