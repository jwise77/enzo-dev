/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU MORAY PAUSED-RAY & SUPERSOURCE KERNEL HELPERS
/
/  PURPOSE:
/    Pure-value `ENZO_HD` device item helpers shared verbatim between:
/      - `src/enzo/rt/PausedRayMerger.C` & `MorayDeviceKernels.h` (OpenMP/CPU)
/      - `src/enzo/graph/EnzoGraphKernels_Moray_Impl.h` (CUDA/HIP/L0 blobs)
/
************************************************************************/

#ifndef ENZO_RT_PAUSED_RAY_DEVICE_KERNELS_H_
#define ENZO_RT_PAUSED_RAY_DEVICE_KERNELS_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cstddef>
#include <cstdint>
#include <cstring>
#endif

#include "EnzoDeviceIntrinsics.h"
#include "EnzoTarget.h"
#include "EnzoBoxGeometry.h"
#include "EnzoDeviceIntrinsics.h"
#include "EnzoTypes.h"
#include "PhotonPackage.h"
#include "rt/MorayDeviceKernels.h"

namespace enzo::rt::detail {

ENZO_BEGIN_DECLARE_TARGET

ENZO_HD inline std::uint64_t splitmix64_hash(std::uint64_t x) noexcept {
  x += 0x9e3779b97f4a7c15ull;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
  return x ^ (x >> 31);
}

ENZO_HD inline std::uint64_t hash_paused_ray_key(std::int64_t ipix, std::int32_t sid,
                                                 std::int32_t lvl, std::int32_t type,
                                                 std::int32_t fid, enzo::Real energy) noexcept {
  std::uint32_t ebits = 0;
  if constexpr (sizeof(enzo::Real) == 4) {
    const float ef = static_cast<float>(energy);
    ebits = __builtin_bit_cast(std::uint32_t, ef);
  } else {
    const double dv = static_cast<double>(energy);
    const std::uint64_t ed = __builtin_bit_cast(std::uint64_t, dv);
    ebits = static_cast<std::uint32_t>(ed ^ (ed >> 32));
  }
  const std::uint64_t k0 = static_cast<std::uint64_t>(ipix);
  const std::uint64_t k1 =
      (static_cast<std::uint64_t>(static_cast<std::uint32_t>(sid))) |
      (static_cast<std::uint64_t>(static_cast<std::uint32_t>(fid) & 0x3FFFFFu) << 32) |
      (static_cast<std::uint64_t>(static_cast<std::uint32_t>(lvl) & 0x1Fu) << 54) |
      (static_cast<std::uint64_t>(static_cast<std::uint32_t>(type) & 0x1Fu) << 59);
  return splitmix64_hash(k0 ^ splitmix64_hash(k1 ^ static_cast<std::uint64_t>(ebits)));
}

ENZO_HD inline bool paused_ray_keys_match(const PhotonSoAConstView &v, std::int32_t a,
                                          std::int64_t ipix_b, std::int32_t sid_b,
                                          std::int32_t lvl_b, std::int32_t type_b,
                                          std::int32_t fid_b, enzo::Real energy_b) noexcept {
  return v.ipix[a] == ipix_b && v.SuperSourceID[a] == sid_b && v.level[a] == lvl_b &&
         v.Type[a] == type_b && v.GridFlatID[a] == fid_b && v.Energy[a] == energy_b;
}

ENZO_HD inline std::int32_t paused_atomic_cas_i32(std::int32_t *ptr, std::int32_t expected,
                                                  std::int32_t desired) noexcept {
#if defined(ENZO_GPU_GRAPH_DEVICE) && (defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__))
  return static_cast<std::int32_t>(
      atomicCAS(reinterpret_cast<int *>(ptr), static_cast<int>(expected), static_cast<int>(desired)));
#elif defined(ENZO_GPU_GRAPH_LEVEL_ZERO) && \
    (defined(__OPENCL_VERSION__) || defined(__OPENCL_CPP_VERSION__))
  auto *ap = reinterpret_cast<volatile global atomic_int *>(to_global(ptr));
  int exp_i = static_cast<int>(expected);
  atomic_compare_exchange_strong_explicit(ap, &exp_i, static_cast<int>(desired),
                                          memory_order_relaxed, memory_order_relaxed);
  return static_cast<std::int32_t>(exp_i);
#else
  std::int32_t exp_v = expected;
  __atomic_compare_exchange_n(ptr, &exp_v, desired, false, __ATOMIC_RELAXED, __ATOMIC_RELAXED);
  return exp_v;
#endif
}

ENZO_HD inline std::int32_t paused_atomic_load_i32(const std::int32_t *ptr) noexcept {
#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__) && defined(__CUDA_ARCH__) && \
    (__CUDA_ARCH__ >= 700)
  std::int32_t val;
  asm volatile("ld.relaxed.gpu.global.s32 %0, [%1];" : "=r"(val) : "l"(ptr) : "memory");
  return val;
#elif defined(ENZO_GPU_GRAPH_DEVICE) && (defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__))
  return static_cast<std::int32_t>(
      atomicAdd(reinterpret_cast<int *>(const_cast<std::int32_t *>(ptr)), 0));
#elif defined(ENZO_GPU_GRAPH_LEVEL_ZERO) && \
    (defined(__OPENCL_VERSION__) || defined(__OPENCL_CPP_VERSION__))
  auto *ap = reinterpret_cast<volatile global atomic_int *>(
      to_global(const_cast<std::int32_t *>(ptr)));
  return static_cast<std::int32_t>(atomic_load_explicit(ap, memory_order_relaxed));
#else
  return __atomic_load_n(ptr, __ATOMIC_RELAXED);
#endif
}

ENZO_HD inline void paused_atomic_add_f64(double *ptr, double val) noexcept {
#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__) && defined(__CUDA_ARCH__) && \
    (__CUDA_ARCH__ >= 700)
  asm volatile("red.relaxed.gpu.global.add.f64 [%0], %1;" : : "l"(ptr), "d"(val) : "memory");
#elif defined(ENZO_GPU_GRAPH_DEVICE) && (defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__))
  atomicAdd(ptr, val);
#elif defined(ENZO_GPU_GRAPH_LEVEL_ZERO) && \
    (defined(__OPENCL_VERSION__) || defined(__OPENCL_CPP_VERSION__))
  auto *ap = reinterpret_cast<volatile global atomic_ulong *>(to_global(ptr));
  std::uint64_t expected = atomic_load_explicit(ap, memory_order_relaxed);
  for (;;) {
    const double next_d = as_double(expected) + val;
    const std::uint64_t desired = as_ulong(next_d);
    if (atomic_compare_exchange_weak_explicit(ap, &expected, desired, memory_order_relaxed,
                                              memory_order_relaxed)) {
      break;
    }
  }
#else
#ifdef _OPENMP
#pragma omp atomic update
#endif
  *ptr += val;
#endif
}

template <bool RouteRemote = false>
[[gnu::always_inline]] ENZO_HD inline void regrid_paused_ray_item(
    const enzo_rt::MorayStepParams *d_prm,
                                           const enzo_rt::RTDeviceGridCtx *d_grid_ctx,
                                           const PhotonSoAView &paused_v, std::int32_t n_begin,
                                           std::int32_t k, std::int32_t *d_counters,
                                           const PhotonSoAView *remote_v = nullptr,
                                           std::int32_t remote_cap = 0) noexcept {
  const std::size_t ri = static_cast<std::size_t>(n_begin + k);
  if (paused_v.SourcePositionDiff[ri] >= enzo::Real(0.0)) {
    return;
  }
  const enzo_rt::MorayStepParams &prm = *d_prm;
  const std::int32_t cur_fid = paused_v.GridFlatID[ri];
  if (cur_fid < 0 || cur_fid >= prm.total_grids) {
    paused_v.Photons[ri] = enzo::Real(0.0);
    paused_v.SourcePositionDiff[ri] = enzo::Real(0.0);
    paused_v.GridFlatID[ri] = -1;
    paused_v.SuperSourceID[ri] = -1;
    return;
  }
  const enzo_rt::RayDirData rd =
      enzo_rt::LookupRayDirDevice(prm.ray_table, paused_v.level[ri], paused_v.ipix[ri]);
  const enzo_rt::RegridResult rr = enzo_rt::DeviceRegridPausedVal(
      d_grid_ctx[cur_fid], d_grid_ctx, prm, cur_fid, paused_v.SuperSourceID[ri],
      paused_v.SourcePositionX[ri], paused_v.SourcePositionY[ri], paused_v.SourcePositionZ[ri],
      paused_v.Radius[ri], rd.dir_vec[0], rd.dir_vec[1], rd.dir_vec[2]);
  if (rr.alive && rr.dst_fid >= 0 && rr.dst_fid < prm.total_grids) {
    if constexpr (RouteRemote) {
      if (remote_v != nullptr && (!d_grid_ctx[rr.dst_fid].is_local ||
                                  d_grid_ctx[rr.dst_fid].is_secondary_replica)) {
        enzo_rt::DevicePushPhotonSlot(*remote_v, remote_cap, d_counters, enzo_rt::kCntRemote, 2,
                                      paused_v.Photons[ri], rr.radius, rr.sx, rr.sy, rr.sz, rr.ipix,
                                      rr.level, paused_v.Type[ri], paused_v.Energy[ri],
                                      paused_v.CrossSection[ri], paused_v.ColumnDensity[ri],
                                      enzo::Real(0.0), paused_v.EmissionTimeInterval[ri],
                                      paused_v.EmissionTime[ri], rr.cur_time,
                                      paused_v.SuperSourceID[ri], -1 - rr.dst_fid);
        paused_v.Photons[ri] = enzo::Real(0.0);
        paused_v.SourcePositionDiff[ri] = enzo::Real(0.0);
        paused_v.GridFlatID[ri] = -1;
        paused_v.SuperSourceID[ri] = -1;
        return;
      }
    }
    paused_v.Radius[ri] = rr.radius;
    paused_v.SourcePositionX[ri] = rr.sx;
    paused_v.SourcePositionY[ri] = rr.sy;
    paused_v.SourcePositionZ[ri] = rr.sz;
    paused_v.ipix[ri] = rr.ipix;
    paused_v.level[ri] = rr.level;
    paused_v.SourcePositionDiff[ri] = enzo::Real(0.0);
    paused_v.CurrentTime[ri] = rr.cur_time;
    paused_v.GridFlatID[ri] = rr.dst_fid;
  } else {
    paused_v.Photons[ri] = enzo::Real(0.0);
    paused_v.SourcePositionDiff[ri] = enzo::Real(0.0);
    paused_v.GridFlatID[ri] = -1;
    paused_v.SuperSourceID[ri] = -1;
    if (rr.err != 0 && d_counters != nullptr) {
      d_counters[enzo_rt::kCntErr] = 5;
    }
  }
}

template <bool InPlace = false>
[[gnu::always_inline]] ENZO_HD inline void hash_accum_paused_item(
    const PhotonSoAConstView &paused_cv,
                                           std::int32_t chunk_beg, std::int32_t k,
                                           std::int32_t hash_mask, std::int32_t *d_head_ray,
                                           std::int32_t *d_touched_slots, double *d_sum_photons,
                                           double *d_sum_w_edti, double *d_sum_w_col,
                                           std::int32_t *d_counts, const std::uint8_t *d_ready_mask,
                                           std::int32_t ss_count, const PhotonSoAView &unready_v,
                                           std::int32_t unready_cap,
                                           enzo::Real *d_paused_phot_rw = nullptr) noexcept {
  const std::int32_t ri = chunk_beg + k;
  const enzo::Real phot = paused_cv.Photons[ri];
  if (phot <= enzo::Real(0.0)) {
    return;
  }
  const std::int32_t sid = paused_cv.SuperSourceID[ri];
  if (d_ready_mask != nullptr) {
    const bool is_ready = (sid >= 0 && sid < ss_count) ? (d_ready_mask[sid] != 0) : true;
    if (!is_ready) {
      if constexpr (InPlace) {
        if (d_counts[1] == 0) {
          d_counts[1] = 1;
        }
      } else {
        const std::int32_t upos = enzo::device::atomic_fetch_add_i32(&d_counts[1], 1);
        if (upos < unready_cap) {
          enzo_rt::copy_photon_slot(unready_v, static_cast<std::size_t>(upos), paused_cv,
                                    static_cast<std::size_t>(ri));
        }
      }
      return;
    }
  }
  if constexpr (InPlace) {
    if (d_paused_phot_rw != nullptr) {
      d_paused_phot_rw[ri] = enzo::Real(0.0);
    }
  }

  const std::int64_t ipix = paused_cv.ipix[ri];
  const std::int32_t lvl = paused_cv.level[ri];
  const std::int32_t typ = paused_cv.Type[ri];
  const std::int32_t fid = paused_cv.GridFlatID[ri];
  const enzo::Real energy = paused_cv.Energy[ri];

  std::int32_t slot = static_cast<std::int32_t>(
      hash_paused_ray_key(ipix, sid, lvl, typ, fid, energy) & static_cast<std::uint64_t>(hash_mask));

  for (std::int32_t probe = 0; probe <= hash_mask; ++probe) {
    std::int32_t cur = paused_atomic_load_i32(&d_head_ray[slot]);
    if (cur == -1) {
      const std::int32_t prev = paused_atomic_cas_i32(&d_head_ray[slot], -1, ri);
      if (prev == -1) {
        const std::int32_t u_idx = enzo::device::atomic_fetch_add_i32(&d_counts[0], 1);
        d_touched_slots[u_idx] = slot;
        cur = ri;
      } else {
        cur = prev;
      }
    }

    if (cur == ri || paused_ray_keys_match(paused_cv, cur, ipix, sid, lvl, typ, fid, energy)) {
      const double w = static_cast<double>(phot);
      const double wedti = w * static_cast<double>(paused_cv.EmissionTimeInterval[ri]);
      const double wcol = w * static_cast<double>(paused_cv.ColumnDensity[ri]);
      paused_atomic_add_f64(&d_sum_photons[slot], w);
      paused_atomic_add_f64(&d_sum_w_edti[slot], wedti);
      if (wcol != 0.0) {
        paused_atomic_add_f64(&d_sum_w_col[slot], wcol);
      }
      break;
    }
    slot = (slot + 1) & hash_mask;
  }
}

ENZO_HD inline double rt_fast_div_f64(double a, double b) noexcept {
#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__)
  double y;
  asm("rcp.approx.ftz.f64 %0, %1;" : "=d"(y) : "d"(b));
  y = fma(y, fma(-b, y, 1.0), y);
  y = fma(y, fma(-b, y, 1.0), y);
  const double q = a * y;
  return fma(fma(-b, q, a), y, q);
#else
  return a / b;
#endif
}

[[gnu::always_inline]] ENZO_HD inline void compact_merged_item(
    const PhotonSoAConstView &paused_cv,
                                        const PhotonSoAView &out_v, std::int32_t out_offset,
                                        std::int32_t u, const std::int32_t *d_touched_slots,
                                        std::int32_t *d_head_ray, double *d_sum_photons,
                                        double *d_sum_w_edti, double *d_sum_w_col,
                                        const std::int32_t *d_ss_parent,
                                        const std::uint8_t *d_ss_valid, std::int32_t ss_count,
                                        std::int32_t adv_flag) noexcept {
  const std::int32_t slot = d_touched_slots[u];
  const std::int32_t rep = d_head_ray[slot];
  const double sum_p = d_sum_photons[slot];
  const double sum_dt = d_sum_w_edti[slot];
  const double sum_c = d_sum_w_col[slot];

  d_head_ray[slot] = -1;
  d_sum_photons[slot] = 0.0;
  d_sum_w_edti[slot] = 0.0;
  d_sum_w_col[slot] = 0.0;

  const double inv_p = (sum_p > 0.0) ? rt_fast_div_f64(1.0, sum_p) : 0.0;
  const enzo::Coord merged_edti = (sum_p > 0.0) ? static_cast<enzo::Coord>(sum_dt * inv_p)
                                                : paused_cv.EmissionTimeInterval[rep];
  const enzo::Real merged_col =
      (sum_p > 0.0) ? static_cast<enzo::Real>(sum_c * inv_p) : paused_cv.ColumnDensity[rep];
  const std::int32_t sid = paused_cv.SuperSourceID[rep];
  const std::int32_t next_sid =
      (adv_flag == 0) ? sid
                      : ((sid >= 0 && sid < ss_count && d_ss_valid != nullptr &&
                          d_ss_valid[sid] != 0 && d_ss_parent != nullptr)
                             ? d_ss_parent[sid]
                             : -1);

  enzo_rt::write_photon_slot(
      out_v, static_cast<std::size_t>(out_offset + u), static_cast<enzo::Real>(sum_p),
      paused_cv.Radius[rep], paused_cv.SourcePositionX[rep], paused_cv.SourcePositionY[rep],
      paused_cv.SourcePositionZ[rep], paused_cv.ipix[rep], paused_cv.level[rep],
      paused_cv.Type[rep], paused_cv.Energy[rep], paused_cv.CrossSection[rep], merged_col,
      enzo::Real(0.0), merged_edti, paused_cv.EmissionTime[rep], paused_cv.CurrentTime[rep],
      next_sid, paused_cv.GridFlatID[rep]);
}

struct RTZeroGridJob {
  enzo::Real *d_slab = nullptr;
  std::int64_t fstride = 0;
  std::uint64_t field_mask = 0;
  std::int32_t size = 0;
};

struct alignas(16) RTZeroVec16 {
  std::uint64_t lo = 0ull;
  std::uint64_t hi = 0ull;
};

ENZO_HD inline int ctz64_rt(std::uint64_t x) noexcept {
#if defined(__CUDA_ARCH__)
  return __ffsll(static_cast<long long>(x)) - 1;
#elif defined(__GNUC__) || defined(__clang__)
  return __builtin_ctzll(x);
#else
  int c = 0;
  while ((x & 1ull) == 0ull) {
    x >>= 1;
    ++c;
  }
  return c;
#endif
}

[[gnu::always_inline]] ENZO_HD inline void rt_zero_vec16_item_job(const RTZeroGridJob &job,
                                                                  std::int32_t v) noexcept {
  constexpr std::int32_t kElemsPerVec = static_cast<std::int32_t>(16u / sizeof(enzo::Real));
  const std::int32_t nvec = (job.size + kElemsPerVec - 1) / kElemsPerVec;
  if (v < nvec) {
    const std::int64_t vstride = job.fstride / kElemsPerVec;
    auto *const vslab = reinterpret_cast<RTZeroVec16 *>(job.d_slab);
    const RTZeroVec16 z{};
    std::uint64_t m = job.field_mask;
    while (m != 0ull) {
      const int f = ctz64_rt(m);
      m &= (m - 1ull);
      vslab[static_cast<std::int64_t>(f) * vstride + v] = z;
    }
  }
}

[[gnu::always_inline]] ENZO_HD inline void rt_zero_vec16_item(const RTZeroGridJob *d_jobs,
                                                              std::int32_t job_idx,
                                                              std::int32_t v) noexcept {
  rt_zero_vec16_item_job(d_jobs[job_idx], v);
}

struct RTFinalizeSlimDesc {
  enzo::Real *d_slab = nullptr;
  std::int64_t field_stride = 0;
  enzo::Real factor = enzo::Real(1);
  std::int32_t dim0 = 0, dim1 = 0;
  std::int32_t gs0 = 0, gs1 = 0, gs2 = 0;
  std::int32_t nx = 0, nxy = 0, nact = 0;
  enzo::device::FastDiv32 fd_nx{};
  enzo::device::FastDiv32 fd_nxy{};
  std::int32_t max_kph_idx = -1;
  std::int16_t f_hi = -1, f_hei = -1, f_heii = -1, f_h2i = -1, f_hm = -1, f_h2ii = -1;
  std::int16_t f_kphHI = -1, f_gamma = -1, f_kphHeI = -1, f_kphHeII = -1;
  std::int16_t f_kdissH2I = -1, f_kphHM = -1, f_kdissH2II = -1;
  std::uint8_t do_he = 0;
  std::uint8_t do_ms2 = 0;
  std::uint8_t do_kdiss = 0;
};

ENZO_HD inline enzo::Real safe_rt_div(enzo::Real num, double denom) noexcept {
  if (num == enzo::Real(0) || denom <= 0.0)
    return enzo::Real(0);
  if constexpr (sizeof(enzo::Real) == 4) {
    if (denom >= 1.0e-30 && denom <= 1.0e30) {
      float q = static_cast<float>(num) / static_cast<float>(denom);
      if (q > 1.0e35f)
        q = 1.0e35f;
      else if (q < -1.0e35f)
        q = -1.0e35f;
      return static_cast<enzo::Real>(q);
    }
  }
  constexpr double kMaxVal = (sizeof(enzo::Real) == 4) ? 1.0e35 : 1.0e300;
  double q = rt_fast_div_f64(static_cast<double>(num), denom);
  if (q > kMaxVal)
    q = kMaxVal;
  else if (q < -kMaxVal)
    q = -kMaxVal;
  return static_cast<enzo::Real>(q);
}

ENZO_HD inline enzo::Real safe_rt_scale(enzo::Real num, float inv_f, double denom_d,
                                        bool use_f) noexcept {
  if (num == enzo::Real(0) || denom_d <= 0.0)
    return enzo::Real(0);
  if constexpr (sizeof(enzo::Real) == 4) {
    if (use_f) {
      float q = static_cast<float>(num) * inv_f;
      if (q > 1.0e35f)
        q = 1.0e35f;
      else if (q < -1.0e35f)
        q = -1.0e35f;
      return static_cast<enzo::Real>(q);
    }
  }
  return safe_rt_div(num, denom_d);
}

[[gnu::always_inline]] ENZO_HD inline void finalize_rt_cell(
    std::size_t index, double d_factor, bool do_he, bool do_ms2, bool do_kdiss,
    const enzo::Real *hi, enzo::Real *kphHI, enzo::Real *gamma, const enzo::Real *hei,
    enzo::Real *kphHeI, const enzo::Real *heii, enzo::Real *kphHeII, const enzo::Real *h2i,
    enzo::Real *kdissH2I, const enzo::Real *hm, enzo::Real *kphHM, const enzo::Real *h2ii,
    enzo::Real *kdissH2II) noexcept {
  const enzo::Real kph_v = kphHI[index];
  const enzo::Real gam_v = gamma[index];
  if (kph_v != enzo::Real(0) || gam_v != enzo::Real(0)) {
    if constexpr (sizeof(enzo::Real) == 4) {
      const float denom_f = static_cast<float>(d_factor) * static_cast<float>(hi[index]);
      if (denom_f >= 1.0e-30f && denom_f <= 1.0e30f) {
        const float inv_hi = 1.0f / denom_f;
        if (kph_v != enzo::Real(0)) {
          float q = static_cast<float>(kph_v) * inv_hi;
          if (q > 1.0e35f)
            q = 1.0e35f;
          else if (q < -1.0e35f)
            q = -1.0e35f;
          kphHI[index] = static_cast<enzo::Real>(q);
        }
        if (gam_v != enzo::Real(0)) {
          float q = static_cast<float>(gam_v) * inv_hi;
          if (q > 1.0e35f)
            q = 1.0e35f;
          else if (q < -1.0e35f)
            q = -1.0e35f;
          gamma[index] = static_cast<enzo::Real>(q);
        }
      } else {
        const double denom_hi = d_factor * static_cast<double>(hi[index]);
        if (kph_v != enzo::Real(0)) {
          kphHI[index] = safe_rt_div(kph_v, denom_hi);
        }
        if (gam_v != enzo::Real(0)) {
          gamma[index] = safe_rt_div(gam_v, denom_hi);
        }
      }
    } else {
      const double denom_hi = d_factor * static_cast<double>(hi[index]);
      if (kph_v != enzo::Real(0)) {
        kphHI[index] = safe_rt_div(kph_v, denom_hi);
      }
      if (gam_v != enzo::Real(0)) {
        gamma[index] = safe_rt_div(gam_v, denom_hi);
      }
    }
  }

  if (do_he) {
    const enzo::Real kph1_v = kphHeI[index];
    if (kph1_v != enzo::Real(0)) {
      if constexpr (sizeof(enzo::Real) == 4) {
        const float denom_f = 0.25f * static_cast<float>(d_factor) * static_cast<float>(hei[index]);
        if (denom_f >= 1.0e-30f && denom_f <= 1.0e30f) {
          float q = static_cast<float>(kph1_v) / denom_f;
          if (q > 1.0e35f)
            q = 1.0e35f;
          else if (q < -1.0e35f)
            q = -1.0e35f;
          kphHeI[index] = static_cast<enzo::Real>(q);
        } else {
          kphHeI[index] = safe_rt_div(kph1_v, 0.25 * d_factor * static_cast<double>(hei[index]));
        }
      } else {
        kphHeI[index] = safe_rt_div(kph1_v, 0.25 * d_factor * static_cast<double>(hei[index]));
      }
    }
    const enzo::Real kph2_v = kphHeII[index];
    if (kph2_v != enzo::Real(0)) {
      if constexpr (sizeof(enzo::Real) == 4) {
        const float denom_f =
            0.25f * static_cast<float>(d_factor) * static_cast<float>(heii[index]);
        if (denom_f >= 1.0e-30f && denom_f <= 1.0e30f) {
          float q = static_cast<float>(kph2_v) / denom_f;
          if (q > 1.0e35f)
            q = 1.0e35f;
          else if (q < -1.0e35f)
            q = -1.0e35f;
          kphHeII[index] = static_cast<enzo::Real>(q);
        } else {
          kphHeII[index] = safe_rt_div(kph2_v, 0.25 * d_factor * static_cast<double>(heii[index]));
        }
      } else {
        kphHeII[index] = safe_rt_div(kph2_v, 0.25 * d_factor * static_cast<double>(heii[index]));
      }
    }
  }
  if (do_ms2) {
    if (do_kdiss) {
      const enzo::Real kd_v = kdissH2I[index];
      if (kd_v != enzo::Real(0)) {
        kdissH2I[index] = safe_rt_div(kd_v, d_factor * static_cast<double>(h2i[index]));
      }
    }
    if (kphHM != nullptr && hm != nullptr) {
      const enzo::Real hm_v = kphHM[index];
      if (hm_v != enzo::Real(0)) {
        kphHM[index] = safe_rt_div(hm_v, d_factor * static_cast<double>(hm[index]));
      }
    }
    if (kdissH2II != nullptr && h2ii != nullptr) {
      const enzo::Real kd2_v = kdissH2II[index];
      if (kd2_v != enzo::Real(0)) {
        kdissH2II[index] = safe_rt_div(kd2_v, d_factor * static_cast<double>(h2ii[index]));
      }
    }
  }
}

[[gnu::always_inline]] ENZO_HD inline void rt_finalize_slim_item_desc(
    const RTFinalizeSlimDesc &d, enzo::Real *d_hi_max, std::int32_t lo,
    std::int32_t rem) noexcept {
  if (rem >= d.nact) {
    return;
  }
  int ii = 0, jj = 0, kk = 0;
  enzo::device::unflatten_3d_fast(rem, d.nx, d.nxy, d.fd_nx, d.fd_nxy, ii, jj, kk);
  const std::size_t index =
      enzo::geo::grid_offset_3d(ii + d.gs0, jj + d.gs1, kk + d.gs2, d.dim0, d.dim1);

  enzo::Real *const slab = d.d_slab;
  const std::int64_t fs = d.field_stride;
  const bool do_he = (d.do_he != 0);
  const bool do_ms2 = (d.do_ms2 != 0);
  const bool do_kdiss = (d.do_kdiss != 0);
  const bool do_kph_hm = (do_ms2 && d.f_kphHM >= 0 && d.f_hm >= 0);
  const bool do_kdiss_h2ii = (do_ms2 && d.f_kdissH2II >= 0 && d.f_h2ii >= 0);
  const enzo::Real *hi_ptr = slab + static_cast<std::int64_t>(d.f_hi) * fs;
  finalize_rt_cell(
      index, static_cast<double>(d.factor), do_he, do_ms2, do_kdiss, hi_ptr,
      slab + static_cast<std::int64_t>(d.f_kphHI) * fs,
      slab + static_cast<std::int64_t>(d.f_gamma) * fs,
      do_he ? (slab + static_cast<std::int64_t>(d.f_hei) * fs) : nullptr,
      do_he ? (slab + static_cast<std::int64_t>(d.f_kphHeI) * fs) : nullptr,
      do_he ? (slab + static_cast<std::int64_t>(d.f_heii) * fs) : nullptr,
      do_he ? (slab + static_cast<std::int64_t>(d.f_kphHeII) * fs) : nullptr,
      do_kdiss ? (slab + static_cast<std::int64_t>(d.f_h2i) * fs) : nullptr,
      do_kdiss ? (slab + static_cast<std::int64_t>(d.f_kdissH2I) * fs) : nullptr,
      do_kph_hm ? (slab + static_cast<std::int64_t>(d.f_hm) * fs) : nullptr,
      do_kph_hm ? (slab + static_cast<std::int64_t>(d.f_kphHM) * fs) : nullptr,
      do_kdiss_h2ii ? (slab + static_cast<std::int64_t>(d.f_h2ii) * fs) : nullptr,
      do_kdiss_h2ii ? (slab + static_cast<std::int64_t>(d.f_kdissH2II) * fs) : nullptr);
  if (d_hi_max != nullptr && static_cast<std::int32_t>(index) == d.max_kph_idx) {
    d_hi_max[lo] = hi_ptr[index];
  }
}

[[gnu::always_inline]] ENZO_HD inline void rt_finalize_slim_item(const RTFinalizeSlimDesc *d_descs,
                                                                 enzo::Real *d_hi_max,
                                                                 std::int32_t lo,
                                                                 std::int32_t rem) noexcept {
  rt_finalize_slim_item_desc(d_descs[lo], d_hi_max, lo, rem);
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::rt::detail

#endif  // ENZO_RT_PAUSED_RAY_DEVICE_KERNELS_H_
