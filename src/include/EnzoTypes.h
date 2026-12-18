#ifndef ENZO_INCLUDE_ENZO_TYPES_H_
#define ENZO_INCLUDE_ENZO_TYPES_H_

#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>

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

// --- Configurable simulation & Fortran integer precision (ENZO_INTEGERS) ---
#if defined(SMALL_INTS)
using Int = std::int32_t;
using UInt = std::uint32_t;
inline constexpr int int_bits = 32;
#elif defined(LARGE_INTS)
using Int = std::int64_t;
using UInt = std::uint64_t;
inline constexpr int int_bits = 64;
#else
#error "EnzoTypes.h: Must define exactly one of SMALL_INTS or LARGE_INTS."
#endif

// --- Particle ID & global particle count integer (ENZO_PARTICLE_IDS) ---
#if defined(CONFIG_PINT_4)
using ParticleID = std::int32_t;
inline constexpr int pint_bits = 32;
#elif defined(CONFIG_PINT_8)
using ParticleID = std::int64_t;
inline constexpr int pint_bits = 64;
#else
#error "EnzoTypes.h: Must define exactly one of CONFIG_PINT_4 or CONFIG_PINT_8."
#endif

// --- Inits precision (ENZO_INITS_PRECISION) ---
#if defined(INITS32)
using InitsReal = float;
#elif defined(INITS64)
using InitsReal = double;
#else
using InitsReal = Real;
#endif

// --- Compile-time invariants ---
static_assert(sizeof(Real) == (real_bits / 8), "Real byte size mismatch");
static_assert(sizeof(Int) == (int_bits / 8), "Int byte size mismatch");
static_assert(sizeof(ParticleID) == (pint_bits / 8), "ParticleID byte size mismatch");
static_assert(sizeof(Coord) >= sizeof(Real),
              "Coordinate precision (ENZO_PARTICLES) must be >= baryon precision (ENZO_PRECISION)");

// --- Precision-appropriate numerical tolerances ---
template <typename T>
inline constexpr T tolerance = T(0);
template <>
inline constexpr float tolerance<float> = 1e-6f;
template <>
inline constexpr double tolerance<double> = 1e-12;
template <>
inline constexpr long double tolerance<long double> = 1e-16L;

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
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
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp end declare target
#endif

}  // namespace enzo

#endif  // ENZO_INCLUDE_ENZO_TYPES_H_
