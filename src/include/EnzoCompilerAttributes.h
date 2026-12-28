#ifndef ENZO_INCLUDE_ENZO_COMPILER_ATTRIBUTES_H_
#define ENZO_INCLUDE_ENZO_COMPILER_ATTRIBUTES_H_

#if defined(ENZO_GPU_GRAPH_DEVICE)
#include "EnzoGraphDeviceStd.h"
#else
#include <cstddef>
#endif

// ---------------------------------------------------------------------------
// Portable Compiler Function & Pointer Attributes
// ---------------------------------------------------------------------------

// Prevents the compiler from inlining a cold, diagnostic, or register-heavy
// fallback helper into a hot CPU SIMD or GPU offload loop, keeping register
// pressure low on the primary fast path.
#if defined(__GNUC__) || defined(__clang__)
#define ENZO_NOINLINE [[gnu::noinline]]
#elif defined(_MSC_VER)
#define ENZO_NOINLINE __declspec(noinline)
#else
#define ENZO_NOINLINE
#endif

// Underlying C/C++ pointer non-aliasing qualifier. Use enzo::RestrictPtr<T>
// in C++ signatures and local pointer bindings instead of raw __restrict__.
#if defined(__GNUC__) || defined(__clang__)
#define ENZO_RESTRICT_QUAL __restrict__
#elif defined(_MSC_VER)
#define ENZO_RESTRICT_QUAL __restrict
#else
#define ENZO_RESTRICT_QUAL
#endif

namespace enzo {

// Hardware cache-line size (in bytes) used to align per-thread scratch
// buffers and lookup tables, preventing CPU OpenMP false sharing and matching
// 512-bit SIMD vector alignment boundaries.
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#if _OPENMP >= 202011
#pragma omp begin declare target
#else
#pragma omp declare target
#endif
#endif
inline constexpr std::size_t kCacheLineBytes = 64;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp end declare target
#endif

// Non-aliasing pointer alias: promises the compiler that memory accessed
// through this pointer does not overlap with memory mutated through other
// pointers in the same scope, enabling SIMD vectorization and GPU register
// load hoisting without redundant memory reloads.
// Example:
//   enzo::RestrictPtr<Real> dst = ...;
//   enzo::RestrictPtr<const Real> src = ...;
template <typename T>
using RestrictPtr = T *ENZO_RESTRICT_QUAL;

// Cache-line-aligned value wrapper for per-thread accumulators and local
// scratch objects, isolating adjacent instances onto distinct cache lines.
template <typename T, std::size_t Align = kCacheLineBytes>
struct alignas(Align) CacheAligned {
  T value{};
};

}  // namespace enzo

// Struct/variable alignment specifier for 64-byte cache-line / SIMD alignment
// (e.g., `struct ENZO_CACHELINE_ALIGNED LineScratch { ... };`).
#define ENZO_CACHELINE_ALIGNED alignas(::enzo::kCacheLineBytes)

#endif  // ENZO_INCLUDE_ENZO_COMPILER_ATTRIBUTES_H_
