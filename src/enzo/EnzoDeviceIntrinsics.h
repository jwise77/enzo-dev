/***********************************************************************
/
/  LOW-LEVEL TARGET DEVICE INTRINSICS, BARRIERS, WARP REDUCTIONS, &
/  FAST 32-BIT RECIPROCAL INTEGER DIVISION
/
/  PURPOSE:
/    Centralizes vendor-specific GPU hardware primitives so physics and
/    solver translation units (MultigridSolver, RateCoolKernels,
/    PotentialBatchTypes, etc.) never embed raw PTX/AMDGCN inline
/    assembly or Barrett-division magic arithmetic directly.
/
/  NOTE:
/    Header-firewalled: do not include from macros_and_parameters.h,
/    Grid.h, or global_data.h.
/
************************************************************************/

#ifndef ENZO_DEVICE_INTRINSICS_H_
#define ENZO_DEVICE_INTRINSICS_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cstddef>
#include <cstdint>
#endif

#include "EnzoTarget.h"
#include "EnzoTypes.h"

namespace enzo::device {

// Reciprocal-multiplication descriptor for fast unsigned 32-bit integer
// division by a runtime-constant positive divisor `d`:
//   - If `d` is a power of two (2^shift), `magic == 0` and quotient = x >> shift.
//   - Otherwise quotient = ((uint64_t(x) * magic) >> 32) >> shift.
struct FastDiv32 {
  std::uint32_t magic = 0;
  std::uint32_t shift = 0;
};

// Host-side factory for FastDiv32 (valid for 1 <= d_in <= 2^31 - 1).
inline FastDiv32 make_fast_div32(int d_in) noexcept {
  const std::uint32_t d = (d_in > 1) ? static_cast<std::uint32_t>(d_in) : 1u;
  std::uint32_t sh = 0;
  while ((1ULL << sh) < d) {
    ++sh;
  }
  if ((1u << sh) == d) {
    return FastDiv32{0u, sh};
  }
  const std::uint64_t m = ((1ULL << (32 + sh - 1)) / d) + 1ULL;
  return FastDiv32{static_cast<std::uint32_t>(m), sh - 1};
}

// Persistent cross-SM cooperative barrier counters stored in device global memory.
// Callers must initialize both fields to 0 before launching the persistent grid
// and pass a per-thread local `epoch` initialized to 0.
struct CooperativeBarrierState {
  int bar_cnt = 0;
  int bar_epoch = 0;
};

#if defined(__clang__) || defined(__GNUC__)
#define ENZO_DEV_ALWAYS_INLINE [[gnu::always_inline]] ENZO_HD inline
#else
#define ENZO_DEV_ALWAYS_INLINE ENZO_HD inline
#endif

#if defined(__clang__)
#define ENZO_DEV_NO_UNROLL _Pragma("clang loop unroll(disable)")
#else
#define ENZO_DEV_NO_UNROLL
#endif

// Device-callable L2-coherent loads/stores, fast division, barriers, and warp reductions.
ENZO_BEGIN_DECLARE_TARGET

// ---------------------------------------------------------------------------
// L1-bypassing L2-coherent loads and stores for cross-SM data exchange.
//
// Inside a persistent cooperative GPU kernel, teams may modify boundary
// cells on one SM and read them on another SM after `grid_barrier()`.
// Standard loads can hit stale per-SM L1 lines; `load_coherent` emits
// `ld.volatile` and `store_coherent` emits `st.volatile` on NVPTX to bypass
// per-SM L1 caches via L2, with relaxed atomics on AMDGCN.
// ---------------------------------------------------------------------------
template <typename T>
ENZO_DEV_ALWAYS_INLINE T load_coherent(const T *p) noexcept {
#if defined(__NVPTX__)
  static_assert(sizeof(T) == 4 || sizeof(T) == 8,
                "load_coherent expects a 4- or 8-byte scalar type");
  if constexpr (sizeof(T) == 4) {
    std::uint32_t v = 0;
    asm volatile("ld.volatile.u32 %0, [%1];" : "=r"(v) : "l"(p) : "memory");
    return __builtin_bit_cast(T, v);
  } else {
    std::uint64_t v = 0;
    asm volatile("ld.volatile.u64 %0, [%1];" : "=l"(v) : "l"(p) : "memory");
    return __builtin_bit_cast(T, v);
  }
#elif defined(__AMDGCN__)
  return __atomic_load_n(p, __ATOMIC_RELAXED);
#else
  return *p;
#endif
}

// L1-bypassing L2-coherent store for 4- or 8-byte scalars (`st.volatile` on NVPTX, relaxed
// atomic store on AMDGCN) paired with `load_coherent()` across persistent `grid_barrier()`.
template <typename PtrT, typename ValT>
ENZO_DEV_ALWAYS_INLINE void store_coherent(PtrT *p, ValT val) noexcept {
#if defined(__NVPTX__)
  static_assert(sizeof(ValT) == 4 || sizeof(ValT) == 8,
                "store_coherent expects a 4- or 8-byte scalar type");
  if constexpr (sizeof(ValT) == 4) {
    const std::uint32_t v = __builtin_bit_cast(std::uint32_t, val);
    asm volatile("st.volatile.u32 [%0], %1;" : : "l"(p), "r"(v) : "memory");
  } else {
    const std::uint64_t v = __builtin_bit_cast(std::uint64_t, val);
    asm volatile("st.volatile.u64 [%0], %1;" : : "l"(p), "l"(v) : "memory");
  }
#elif defined(__AMDGCN__)
  __atomic_store_n(p, val, __ATOMIC_RELAXED);
#else
  *p = val;
#endif
}

// ---------------------------------------------------------------------------
// Fast 32-bit reciprocal division and 3D index unflattening
// ---------------------------------------------------------------------------
ENZO_DEV_ALWAYS_INLINE int fast_div_q(int x, const FastDiv32 &f) noexcept {
  const std::uint32_t ux = static_cast<std::uint32_t>(x);
  if (f.magic == 0u) {
    return static_cast<int>(ux >> f.shift);
  }
  const std::uint32_t hi = static_cast<std::uint32_t>(
      (static_cast<std::uint64_t>(ux) * static_cast<std::uint64_t>(f.magic)) >> 32);
  return static_cast<int>(hi >> f.shift);
}

// Fixed-point Q15 partition index: floor((n * frac) / 2^15).
ENZO_DEV_ALWAYS_INLINE int fast_q15_idx(int n, std::uint32_t frac) noexcept {
  return static_cast<int>((static_cast<std::uint64_t>(static_cast<std::uint32_t>(n)) *
                           static_cast<std::uint64_t>(frac)) >>
                          15);
}

// Unflattens row-major 3D index `flat` into `(i, j, k)` using precomputed `FastDiv32`
// reciprocals `fd1` (divisor `d1`) and `fpl` (divisor `plane = d1 * d2`) to avoid div ops.
ENZO_DEV_ALWAYS_INLINE void unflatten_3d_fast(int flat, int d1, int plane, const FastDiv32 &fd1,
                                              const FastDiv32 &fpl, int &i, int &j,
                                              int &k) noexcept {
  k = fast_div_q(flat, fpl);
  const int rem = flat - k * plane;
  j = fast_div_q(rem, fd1);
  i = rem - j * d1;
}

// ---------------------------------------------------------------------------
// Intra-team and cross-SM cooperative barriers
// ---------------------------------------------------------------------------
ENZO_DEV_ALWAYS_INLINE void team_barrier() noexcept {
#if defined(ENZO_GRAPH_OPENCL_CPP)
  work_group_barrier(CLK_LOCAL_MEM_FENCE | CLK_GLOBAL_MEM_FENCE);
#elif defined(__NVPTX__)
  asm volatile("bar.sync 0;" : : : "memory");
#elif defined(__AMDGCN__)
  __builtin_amdgcn_s_barrier();
#elif defined(_OPENMP)
#pragma omp barrier
#endif
}

#if !defined(ENZO_GRAPH_OPENCL_CPP)
// Sense-reversing global barrier across `n_teams` co-resident GPU CTAs/teams.
// Precondition: caller MUST launch <= 1 resident team per SM/CU (verified by
// query_device_multiprocessor_count) so spinning teams never deadlock waiting
// for an unscheduled team. Any global-memory writes made visible across this
// barrier must be read via load_coherent() or flushed via store_coherent().
ENZO_DEV_ALWAYS_INLINE void grid_barrier(int *bar_cnt, int *bar_epoch, int n_teams, int tid,
                                         int &epoch) noexcept {
  team_barrier();
  if (n_teams <= 1) {
    ++epoch;
    return;
  }
// Team leader (`tid == 0`) executes sense-reversing global arrival via `membar.gl` + atomics.
#if defined(__NVPTX__)
  if (tid == 0) {
    asm volatile("membar.gl;" : : : "memory");
    const int cur_ep = load_coherent(bar_epoch);
    std::uint32_t arrived = 0u;
    asm volatile("atom.add.u32 %0, [%1], 1;" : "=r"(arrived) : "l"(bar_cnt) : "memory");
    if (((arrived + 1u) % static_cast<std::uint32_t>(n_teams)) == 0u) {
      asm volatile("membar.gl;" : : : "memory");
      int prev_ep = 0;
      asm volatile("atom.add.s32 %0, [%1], 1;" : "=r"(prev_ep) : "l"(bar_epoch) : "memory");
    } else {
      while (load_coherent(bar_epoch) == cur_ep) {
      }
    }
    asm volatile("membar.gl;" : : : "memory");
  }
// Portable release-acquire atomic barrier fallback for AMDGCN and host builds.
#else
  if (tid == 0) {
    __atomic_thread_fence(__ATOMIC_RELEASE);
    const int cur_ep = __atomic_load_n(bar_epoch, __ATOMIC_ACQUIRE);
    const std::uint32_t arrived =
        __atomic_fetch_add(reinterpret_cast<std::uint32_t *>(bar_cnt), 1u, __ATOMIC_ACQ_REL);
    if (((arrived + 1u) % static_cast<std::uint32_t>(n_teams)) == 0u) {
      __atomic_fetch_add(bar_epoch, 1, __ATOMIC_RELEASE);
    } else {
      while (__atomic_load_n(bar_epoch, __ATOMIC_ACQUIRE) == cur_ep) {
      }
    }
    __atomic_thread_fence(__ATOMIC_ACQUIRE);
  }
#endif
  // Advance caller-local barrier epoch and release follower lanes from the team barrier.
  ++epoch;
  team_barrier();
}

ENZO_DEV_ALWAYS_INLINE void grid_barrier(CooperativeBarrierState &st, int n_teams, int tid,
                                         int &epoch) noexcept {
  grid_barrier(&st.bar_cnt, &st.bar_epoch, n_teams, tid, epoch);
}
#endif  // !defined(ENZO_GRAPH_OPENCL_CPP)

// ---------------------------------------------------------------------------
// Relaxed 32-bit atomic fetch-add for dynamic GPU work-stealing queues.
// ---------------------------------------------------------------------------
ENZO_DEV_ALWAYS_INLINE int atomic_fetch_add_i32(int *ptr, int val) noexcept {
#if defined(ENZO_GRAPH_OPENCL_CPP)
  return atomic_fetch_add_explicit(reinterpret_cast<volatile atomic_int *>(ptr), val,
                                   memory_order_relaxed);
#elif defined(__NVPTX__)
  int old_val = 0;
  asm volatile("atom.add.s32 %0, [%1], %2;" : "=r"(old_val) : "l"(ptr), "r"(val) : "memory");
  return old_val;
#elif defined(__AMDGCN__) || defined(__GNUC__) || defined(__clang__)
  return __atomic_fetch_add(ptr, val, __ATOMIC_RELAXED);
#else
  int old_val = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
  {
    old_val = *ptr;
    *ptr += val;
  }
  return old_val;
#endif
}

// IEEE-754 bit-level finiteness test immune to `-fopenmp-target-fast` (`-ffinite-math-only`)
// optimizations that can fold relational `x != x` checks away on GPU targets.
// Delegates to single-source `enzo::is_finite_bits` in `EnzoTypes.h`.
template <typename T>
ENZO_DEV_ALWAYS_INLINE bool is_finite_bits(T val) noexcept {
  return enzo::is_finite_bits(val);
}

// Atomic maximum for non-negative finite floating-point scalars (`val >= 0`).
// Non-negative IEEE-754 bit patterns compare identically to floating-point order, allowing
// lock-free integer atomic max on NVPTX SM >= 3.5 and CAS fallback on host/other targets.
// Early-returns on non-finite or `!(val > 0)` inputs (protecting against `-0.0` sign-bit
// poisoning where `0x80000000` / `0x8000000000000000` would dominate positive bit patterns).
template <typename T>
ENZO_DEV_ALWAYS_INLINE void atomic_max_nonneg_real(T *ptr, T val) noexcept {
  if (!is_finite_bits(val) || !(val > T(0))) {
    return;
  }
#if defined(__NVPTX__)
  if constexpr (sizeof(T) == 4) {
    const std::uint32_t uv = __builtin_bit_cast(std::uint32_t, val);
    std::uint32_t old = 0u;
    asm volatile("atom.global.max.u32 %0, [%1], %2;"
                 : "=r"(old)
                 : "l"(reinterpret_cast<std::uint32_t *>(ptr)), "r"(uv)
                 : "memory");
  } else if constexpr (sizeof(T) == 8) {
    const std::uint64_t uv = __builtin_bit_cast(std::uint64_t, val);
    std::uint64_t old = 0u;
    asm volatile("atom.global.max.u64 %0, [%1], %2;"
                 : "=l"(old)
                 : "l"(reinterpret_cast<std::uint64_t *>(ptr)), "l"(uv)
                 : "memory");
  }
#elif defined(__GNUC__) || defined(__clang__)
  // Host GCC/Clang CAS loop compares non-negative IEEE-754 bit patterns directly.
  if constexpr (sizeof(T) == 4) {
    auto *uptr = reinterpret_cast<std::uint32_t *>(ptr);
    const std::uint32_t uv = __builtin_bit_cast(std::uint32_t, val);
    std::uint32_t cur = __atomic_load_n(uptr, __ATOMIC_RELAXED);
    while (uv > cur &&
           !__atomic_compare_exchange_n(uptr, &cur, uv, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
    }
  } else if constexpr (sizeof(T) == 8) {
    auto *uptr = reinterpret_cast<std::uint64_t *>(ptr);
    const std::uint64_t uv = __builtin_bit_cast(std::uint64_t, val);
    std::uint64_t cur = __atomic_load_n(uptr, __ATOMIC_RELAXED);
    while (uv > cur &&
           !__atomic_compare_exchange_n(uptr, &cur, uv, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
    }
  } else {
#ifdef _OPENMP
#pragma omp critical(enzo_atomic_max_ld)
#endif
    if (val > *ptr) {
      *ptr = val;
    }
  }
#else
#ifdef _OPENMP
#pragma omp critical(enzo_atomic_max_real)
#endif
  if (val > *ptr) {
    *ptr = val;
  }
#endif
}

// Atomic unsigned 32-bit fetch-add for warp-max telemetry on CPU and GPU targets.
ENZO_DEV_ALWAYS_INLINE void atomic_add_u32(std::uint32_t *ptr, std::uint32_t val) noexcept {
#if defined(ENZO_GRAPH_OPENCL_CPP)
  atomic_fetch_add_explicit(reinterpret_cast<volatile atomic_uint *>(ptr), val,
                            memory_order_relaxed);
#elif defined(__NVPTX__)
  std::uint32_t old = 0u;
  asm volatile("atom.global.add.u32 %0, [%1], %2;" : "=r"(old) : "l"(ptr), "r"(val) : "memory");
#elif defined(__AMDGCN__) || defined(__GNUC__) || defined(__clang__)
  __atomic_fetch_add(ptr, val, __ATOMIC_RELAXED);
#else
#ifdef _OPENMP
#pragma omp atomic update
#endif
  *ptr += val;
#endif
}

// Atomic unsigned 64-bit fetch-add for histogram accumulation on CPU and GPU targets.
ENZO_DEV_ALWAYS_INLINE void atomic_add_u64(std::uint64_t *ptr, std::uint64_t val) noexcept {
#if defined(__NVPTX__)
  std::uint64_t old = 0u;
  asm volatile("atom.global.add.u64 %0, [%1], %2;" : "=l"(old) : "l"(ptr), "l"(val) : "memory");
#elif defined(__AMDGCN__) || defined(__GNUC__) || defined(__clang__)
  __atomic_fetch_add(ptr, val, __ATOMIC_RELAXED);
#else
#ifdef _OPENMP
#pragma omp atomic update
#endif
  *ptr += val;
#endif
}

// ---------------------------------------------------------------------------
// Warp-level primitives and reductions (NVPTX SM >= 6.1 safe, with host stubs)
// ---------------------------------------------------------------------------
ENZO_DEV_ALWAYS_INLINE std::uint32_t warp_active_mask() noexcept {
#if defined(__NVPTX__)
  std::uint32_t mask = 0u;
  asm volatile("activemask.b32 %0;" : "=r"(mask));
  return mask;
#else
  return 1u;
#endif
}

ENZO_DEV_ALWAYS_INLINE std::int32_t warp_lane_id() noexcept {
#if defined(__NVPTX__)
  return __nvvm_read_ptx_sreg_laneid();
#else
  return 0;
#endif
}

ENZO_DEV_ALWAYS_INLINE void warp_sync([[maybe_unused]] std::uint32_t mask = 0xFFFFFFFFu) noexcept {
#if defined(__NVPTX__)
  __nvvm_bar_warp_sync(mask);
#endif
}

ENZO_DEV_ALWAYS_INLINE std::int32_t warp_shfl_idx_i32([[maybe_unused]] std::uint32_t mask,
                                                      std::int32_t val,
                                                      [[maybe_unused]] int src_lane,
                                                      [[maybe_unused]] int width = 32) noexcept {
#if defined(__NVPTX__)
  return __nvvm_shfl_sync_idx_i32(mask, val, src_lane, width - 1);
#else
  return val;
#endif
}

ENZO_DEV_ALWAYS_INLINE std::int32_t warp_shfl_up_i32([[maybe_unused]] std::uint32_t mask,
                                                     std::int32_t val, [[maybe_unused]] int delta,
                                                     [[maybe_unused]] int width = 32) noexcept {
#if defined(__NVPTX__)
  const int clamp = ((32 - width) << 8);
  return __nvvm_shfl_sync_up_i32(mask, val, delta, clamp);
#else
  return val;
#endif
}

ENZO_DEV_ALWAYS_INLINE std::int32_t warp_shfl_bfly_i32([[maybe_unused]] std::uint32_t mask,
                                                       std::int32_t val,
                                                       [[maybe_unused]] int lane_mask,
                                                       [[maybe_unused]] int width = 32) noexcept {
#if defined(__NVPTX__)
  return __nvvm_shfl_sync_bfly_i32(mask, val, lane_mask, width - 1);
#else
  return val;
#endif
}

ENZO_DEV_ALWAYS_INLINE std::uint32_t warp_ballot_nz([[maybe_unused]] std::uint32_t mask,
                                                    int pred) noexcept {
#if defined(__NVPTX__)
  return static_cast<std::uint32_t>(__nvvm_vote_ballot_sync(mask, pred != 0));
#else
  return (pred != 0) ? 1u : 0u;
#endif
}

// Returns a bitmask of active lanes in `mask` holding the same integer `val`.
// Uses hardware `match.any.sync` on Volta+ (SM >= 7.0) and a uniform O(unique)
// shuffle+ballot loop on Pascal (SM < 7.0) so sm_61 compiles and runs safely.
ENZO_DEV_ALWAYS_INLINE std::uint32_t warp_match_any_i32(
    std::uint32_t mask, [[maybe_unused]] std::int32_t val) noexcept {
#if defined(__NVPTX__) && defined(__CUDA_ARCH__) && (__CUDA_ARCH__ >= 700)
  return static_cast<std::uint32_t>(__nvvm_match_any_sync_i32(mask, val));
#elif defined(__NVPTX__)
  std::uint32_t rem = mask;
  std::uint32_t peers = 0u;
  while (rem != 0u) {
    const int src = __builtin_ctz(rem);
    const std::int32_t sv = __nvvm_shfl_sync_idx_i32(mask, val, src, 31);
    const std::uint32_t eq = static_cast<std::uint32_t>(__nvvm_vote_ballot_sync(mask, sv == val));
    if (sv == val) {
      peers = eq;
    }
    rem &= ~eq;
  }
  return peers;
#else
  return (mask != 0u) ? 1u : 0u;
#endif
}

ENZO_DEV_ALWAYS_INLINE std::int32_t warp_reduce_sum_i32(
    std::int32_t val, [[maybe_unused]] std::uint32_t mask = 0xFFFFFFFFu) noexcept {
#if defined(__NVPTX__)
  for (int off = 16; off >= 1; off >>= 1) {
    val += __nvvm_shfl_sync_bfly_i32(mask, val, off, 31);
  }
#endif
  return val;
}

ENZO_DEV_ALWAYS_INLINE std::uint32_t warp_reduce_or_u32(
    std::uint32_t val, [[maybe_unused]] std::uint32_t mask = 0xFFFFFFFFu) noexcept {
#if defined(__NVPTX__)
  for (int off = 16; off >= 1; off >>= 1) {
    val |= static_cast<std::uint32_t>(
        __nvvm_shfl_sync_bfly_i32(mask, static_cast<std::int32_t>(val), off, 31));
  }
#endif
  return val;
}

#if defined(__NVPTX__)
ENZO_DEV_ALWAYS_INLINE float warp_reduce_sum_f32_full(float val) noexcept {
  for (int off = 16; off >= 1; off >>= 1) {
    val += __nvvm_shfl_sync_bfly_f32(0xFFFFFFFFu, val, off, 31);
  }
  return val;
}
#endif

// Reduces a pair of team-local scalar accumulators `(loc_a, loc_b)` to thread 0
// `(out_a, out_b)` using scratch buffers `t_a[actual_nth]`, `t_b[actual_nth]`.
// Uses two-stage NVPTX warp-shuffle butterfly for FP32 power-of-warp teams.
template <typename PtrScalarT, typename ScalarT, typename OutA, typename OutB>
ENZO_DEV_ALWAYS_INLINE void team_reduce_pair_sum(PtrScalarT *t_a, PtrScalarT *t_b, ScalarT loc_a,
                                                 ScalarT loc_b, int tid, int actual_nth,
                                                 OutA &out_a, OutB &out_b) noexcept {
// NVPTX two-stage warp-shuffle butterfly for 4-byte scalars on warp-multiple teams <= 1024.
#if defined(__NVPTX__)
  if constexpr (sizeof(ScalarT) == 4) {
    if (actual_nth >= 32 && (actual_nth & 31) == 0 && actual_nth <= 1024) {
      const float s_a = warp_reduce_sum_f32_full(static_cast<float>(loc_a));
      const float s_b = warp_reduce_sum_f32_full(static_cast<float>(loc_b));
      const int lane = tid & 31;
      const int warp = tid >> 5;
      const int nwarps = actual_nth >> 5;
      if (lane == 0) {
        t_a[warp] = static_cast<ScalarT>(s_a);
        t_b[warp] = static_cast<ScalarT>(s_b);
      }
      team_barrier();
      // Second stage aggregates per-warp partial sums from `t_a`/`t_b` inside warp 0.
      if (tid < 32) {
        const float w_a =
            warp_reduce_sum_f32_full((tid < nwarps) ? static_cast<float>(t_a[tid]) : 0.0f);
        const float w_b =
            warp_reduce_sum_f32_full((tid < nwarps) ? static_cast<float>(t_b[tid]) : 0.0f);
        if (tid == 0) {
          out_a = static_cast<ScalarT>(w_a);
          out_b = static_cast<ScalarT>(w_b);
        }
      }
      return;
    }
  }
#endif
  // Portable shared-memory two-phase fold (`ENZO_DEV_NO_UNROLL` limits register usage).
  t_a[tid] = loc_a;
  t_b[tid] = loc_b;
  team_barrier();
  if (tid < 32) {
    ScalarT s_a = ScalarT(0);
    ScalarT s_b = ScalarT(0);
    ENZO_DEV_NO_UNROLL
    for (int k = tid; k < actual_nth; k += 32) {
      s_a += t_a[k];
      s_b += t_b[k];
    }
    t_a[tid] = s_a;
    t_b[tid] = s_b;
  }
  team_barrier();
  // Final lane-0 sum over up to 32 folded partial sums into `(out_a, out_b)`.
  if (tid == 0) {
    const int nlanes = (actual_nth < 32) ? actual_nth : 32;
    ScalarT s_a = ScalarT(0);
    ScalarT s_b = ScalarT(0);
    ENZO_DEV_NO_UNROLL
    for (int k = 0; k < nlanes; ++k) {
      s_a += t_a[k];
      s_b += t_b[k];
    }
    out_a = s_a;
    out_b = s_b;
  }
}

// Accumulates per-item warp-max counts into `d_counts[item_idx]`.
// Fast path: full uniform warp emits a single atomic add from lane 0.
// Fallback: partial or tile-straddling warp segments contiguous runs of
// `item_idx` on the lowest active lane via `shfl.sync.idx`.
ENZO_HD inline void warp_accumulate_segmented_max_u32(std::uint32_t *d_counts,
                                                      std::int32_t item_idx,
                                                      std::uint32_t lane_val) noexcept {
  if (d_counts == nullptr) {
    return;
  }
#if defined(__NVPTX__)
  const std::uint32_t active = warp_active_mask();
  if (active == 0u) {
    return;
  }
  const std::int32_t my_lane = warp_lane_id();
  // Full-warp butterfly checks uniform `item_idx` (`id_min == id_max`) for 1 atomic/warp.
  if (active == 0xFFFFFFFFu) {
    std::int32_t vmax = static_cast<std::int32_t>(lane_val);
    std::int32_t id_min = item_idx;
    std::int32_t id_max = item_idx;
    for (int offset = 16; offset >= 1; offset >>= 1) {
      const std::int32_t ov = __nvvm_shfl_sync_bfly_i32(0xFFFFFFFFu, vmax, offset, 31);
      const std::int32_t omin = __nvvm_shfl_sync_bfly_i32(0xFFFFFFFFu, id_min, offset, 31);
      const std::int32_t omax = __nvvm_shfl_sync_bfly_i32(0xFFFFFFFFu, id_max, offset, 31);
      if (ov > vmax) {
        vmax = ov;
      }
      if (omin < id_min) {
        id_min = omin;
      }
      if (omax > id_max) {
        id_max = omax;
      }
    }
    if (id_min == id_max) {
      if (my_lane == 0 && vmax > 0 && item_idx >= 0) {
        atomic_add_u32(&d_counts[item_idx], static_cast<std::uint32_t>(vmax));
      }
      return;
    }
  }
  // Partial or mixed-item warps: leader scans active lanes and flushes 1 atomic per run.
  const std::int32_t leader = __builtin_ctz(active);
  const std::int32_t v_self = static_cast<std::int32_t>(lane_val);
  std::uint32_t rem = active;
  std::int32_t cur_id = -1;
  std::int32_t cur_max = 0;
  while (rem != 0u) {
    const std::int32_t src = __builtin_ctz(rem);
    rem &= (rem - 1u);
    const std::int32_t s_id = __nvvm_shfl_sync_idx_i32(active, item_idx, src, 31);
    const std::int32_t s_v = __nvvm_shfl_sync_idx_i32(active, v_self, src, 31);
    if (my_lane == leader && s_id >= 0 && s_v > 0) {
      if (s_id == cur_id) {
        if (s_v > cur_max) {
          cur_max = s_v;
        }
      } else {
        if (cur_id >= 0 && cur_max > 0) {
          atomic_add_u32(&d_counts[cur_id], static_cast<std::uint32_t>(cur_max));
        }
        cur_id = s_id;
        cur_max = s_v;
      }
    }
  }
  // Flush the trailing segmented run after draining all bits in `active`.
  if (my_lane == leader && cur_id >= 0 && cur_max > 0) {
    atomic_add_u32(&d_counts[cur_id], static_cast<std::uint32_t>(cur_max));
  }
// Non-NVPTX fallback updates `d_counts[item_idx]` directly per active lane.
#else
  if (lane_val > 0u && item_idx >= 0) {
    atomic_add_u32(&d_counts[item_idx], lane_val);
  }
#endif
}

// Attributes the active warp's maximum count across mixed `item_idx` lanes to
// the lane achieving that maximum (tie-breaking by lowest lane ID) with one
// atomic add per warp.
ENZO_HD inline void warp_accumulate_argmax_u32(std::uint32_t *d_counts, std::int32_t item_idx,
                                               std::uint32_t lane_val) noexcept {
  if (d_counts == nullptr) {
    return;
  }
#if defined(__NVPTX__)
  const std::uint32_t active = warp_active_mask();
  if (active == 0u) {
    return;
  }
  const std::int32_t my_lane = warp_lane_id();
  std::int32_t vmax = static_cast<std::int32_t>(lane_val);
  std::int32_t best_lane = my_lane;
  // Full-warp argmax butterfly tracks `(vmax, best_lane)` with lowest-lane tie-breaking.
  if (active == 0xFFFFFFFFu) {
    for (int offset = 16; offset >= 1; offset >>= 1) {
      const std::int32_t other_v = __nvvm_shfl_sync_bfly_i32(0xFFFFFFFFu, vmax, offset, 31);
      const std::int32_t other_l = __nvvm_shfl_sync_bfly_i32(0xFFFFFFFFu, best_lane, offset, 31);
      if (other_v > vmax || (other_v == vmax && other_l < best_lane)) {
        vmax = other_v;
        best_lane = other_l;
      }
    }
    if (vmax > 0 && my_lane == best_lane && item_idx >= 0) {
      atomic_add_u32(&d_counts[item_idx], static_cast<std::uint32_t>(vmax));
    }
    return;
  }
  // Partial-warp fallback: leader walks active lanes via `shfl.sync.idx` for strict max.
  const std::int32_t leader = __builtin_ctz(active);
  std::uint32_t rem = active;
  std::int32_t win_v = 0;
  std::int32_t win_id = -1;
  while (rem != 0u) {
    const std::int32_t src = __builtin_ctz(rem);
    rem &= (rem - 1u);
    const std::int32_t s_id = __nvvm_shfl_sync_idx_i32(active, item_idx, src, 31);
    const std::int32_t s_v = __nvvm_shfl_sync_idx_i32(active, vmax, src, 31);
    if (my_lane == leader && s_v > win_v && s_id >= 0) {
      win_v = s_v;
      win_id = s_id;
    }
  }
  if (my_lane == leader && win_v > 0 && win_id >= 0) {
    atomic_add_u32(&d_counts[win_id], static_cast<std::uint32_t>(win_v));
  }
// Non-NVPTX fallback updates `d_counts[item_idx]` directly per active lane.
#else
  if (lane_val > 0u && item_idx >= 0) {
    atomic_add_u32(&d_counts[item_idx], lane_val);
  }
#endif
}

#if !defined(ENZO_GPU_GRAPH_DEVICE)
// Warp-coalesced floating-point atomic addition into `*dst`. On NVPTX FP32, merges
// active lanes targeting the identical address via `match.any.sync` + `shfl.sync` so
// heavily contended coarsened deposits (e.g. L4..L12 -> L0 GMF) issue 1 atomic per
// distinct target cell per warp instead of 32 colliding atomics.
template <typename ScalarT>
ENZO_DEV_ALWAYS_INLINE void warp_atomic_add_coalesced(ScalarT *dst, ScalarT val) noexcept {
  if (val == ScalarT(0)) {
    return;
  }
#if defined(__NVPTX__)
  if constexpr (sizeof(ScalarT) == 4) {
    const std::uint32_t active = warp_active_mask();
    if (active == 0u) {
      return;
    }
    const std::uintptr_t addr = reinterpret_cast<std::uintptr_t>(dst);
    const std::int32_t addr_lo = static_cast<std::int32_t>(addr & 0xFFFFFFFFu);
    const std::int32_t addr_hi = static_cast<std::int32_t>(addr >> 32);
    const std::uint32_t peers =
        warp_match_any_i32(active, addr_lo) & warp_match_any_i32(active, addr_hi);
    const std::int32_t my_lane = warp_lane_id();
    if (active == 0xFFFFFFFFu && peers == 0xFFFFFFFFu) {
      const float sum = warp_reduce_sum_f32_full(static_cast<float>(val));
      if (my_lane == 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
        *dst += static_cast<ScalarT>(sum);
      }
      return;
    }
    const std::int32_t leader = __builtin_ctz(peers);
    const std::int32_t my_bits = __builtin_bit_cast(std::int32_t, static_cast<float>(val));
    float sum = 0.0f;
    std::uint32_t rem = peers;
    while (rem != 0u) {
      const std::int32_t src = __builtin_ctz(rem);
      rem &= (rem - 1u);
      const std::int32_t bits = __nvvm_shfl_sync_idx_i32(peers, my_bits, src, 31);
      if (my_lane == leader) {
        sum += __builtin_bit_cast(float, bits);
      }
    }
    if (my_lane == leader) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
      *dst += static_cast<ScalarT>(sum);
    }
    return;
  }
#endif
#ifdef _OPENMP
#pragma omp atomic update
#endif
  *dst += val;
}
#endif  // !defined(ENZO_GPU_GRAPH_DEVICE)

ENZO_END_DECLARE_TARGET

}  // namespace enzo::device

#endif  // ENZO_DEVICE_INTRINSICS_H_
