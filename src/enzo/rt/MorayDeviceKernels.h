/***********************************************************************
/
/  MORAY RADIATIVE TRANSFER GPU DEVICE KERNELS (PORTABLE OPENMP TARGET)
/
/  PURPOSE:
/    Single-source pure-SPMD OpenMP target wavefront & Amanatides-Woo
/    3D DDA transport engine for Moray adaptive ray tracing:
/      - Contiguous single-slab pooled DevicePhotonQueue (128B aligned)
/      - Persistent GPU HealpixRayTableDeviceCache (0 B/step H2D)
/      - Zero-spill, zero-malloc/free pure-SPMD wavefront kernels:
/          * Fast HI-only specialized kernel (low register count, max occupancy)
/          * General multi-frequency / X-ray / LW / IR / clustering kernel
/      - Pure-SPMD batched I-front max-reduction kernel (deterministic, 0 CAS)
/
************************************************************************/
#ifndef ENZO_RT_MORAY_DEVICE_KERNELS_H_
#define ENZO_RT_MORAY_DEVICE_KERNELS_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "cooling/PhotoelectricHeating.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/GpuGraphBackend.h"
#include "graph/SbcGraphRuntime.h"
#endif
#endif

#include "EnzoGraphDeviceStd.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"
#include "PhotonPackage.h"
#include "RadiativeTransferRayTables.h"
#include "phys_constants.h"

#if defined(ENZO_GPU_GRAPH_DEVICE)
#if defined(__clang__) || defined(__GNUC__)
#define ENZO_MORAY_INLINE [[gnu::always_inline]] ENZO_HD inline
#else
#define ENZO_MORAY_INLINE ENZO_HD inline
#endif
#elif defined(__GNUC__) || defined(__clang__)
#define ENZO_MORAY_INLINE __attribute__((always_inline)) inline
#else
#define ENZO_MORAY_INLINE inline
#endif

#if defined(__CUDACC__) || defined(__HIP__) || defined(__GNUC__) || defined(__clang__)
#define ENZO_MORAY_RESTRICT __restrict__
#else
#define ENZO_MORAY_RESTRICT
#endif

#define ENZO_MORAY_SOA_FIELDS(X)       \
  X(enzo::Real, Photons)               \
  X(enzo::Coord, Radius)               \
  X(enzo::Coord, SourcePositionX)      \
  X(enzo::Coord, SourcePositionY)      \
  X(enzo::Coord, SourcePositionZ)      \
  X(std::int64_t, ipix)                \
  X(std::int32_t, level)               \
  X(std::int32_t, Type)                \
  X(enzo::Real, Energy)                \
  X(enzo_rt::RtF64Slot, CrossSection)  \
  X(enzo::Real, ColumnDensity)         \
  X(enzo::Real, SourcePositionDiff)    \
  X(enzo::Coord, EmissionTimeInterval) \
  X(enzo::Coord, EmissionTime)         \
  X(enzo::Coord, CurrentTime)          \
  X(std::int32_t, SuperSourceID)       \
  X(std::int32_t, GridFlatID)

namespace enzo_rt {

// Enter OpenMP target-declare region for inline photon-slot and DDA helpers.
ENZO_BEGIN_DECLARE_TARGET

// Copy all SoA photon attributes from a read-only view slot into a writable destination slot.
// Device/host inline helper used by queue compaction, append, and staging-buffer copy kernels.
ENZO_MORAY_INLINE void copy_photon_slot(const PhotonSoAView &dst, std::size_t dst_idx,
                                        const PhotonSoAConstView &src,
                                        std::size_t src_idx) noexcept {
#define ENZO_MORAY_COPY_SLOT(Type, Name) dst.Name[dst_idx] = src.Name[src_idx];
  ENZO_MORAY_SOA_FIELDS(ENZO_MORAY_COPY_SLOT)
#undef ENZO_MORAY_COPY_SLOT
}

ENZO_MORAY_INLINE void copy_photon_slot(const PhotonSoAView &dst, std::size_t dst_idx,
                                        const PhotonSoAView &src, std::size_t src_idx) noexcept {
#define ENZO_MORAY_COPY_SLOT_M(Type, Name) dst.Name[dst_idx] = src.Name[src_idx];
  ENZO_MORAY_SOA_FIELDS(ENZO_MORAY_COPY_SLOT_M)
#undef ENZO_MORAY_COPY_SLOT_M
}

ENZO_MORAY_INLINE PhotonSoAConstView make_const_view(const PhotonSoAView &v) noexcept {
  PhotonSoAConstView cv;
#define ENZO_MORAY_MAKE_CV(Type, Name) cv.Name = v.Name;
  ENZO_MORAY_SOA_FIELDS(ENZO_MORAY_MAKE_CV)
#undef ENZO_MORAY_MAKE_CV
  return cv;
}

// Write all scalar attributes of a photon package into SoA slot dst_idx.
// Inputs preserve code units (Radius/SourcePosition in box length, Emission/CurrentTime in code
// time, Energy in eV, CrossSection in cm^2, ColumnDensity in cm^-2); caller checks dst_idx.
// Safe for concurrent SPMD device/host execution when dst_idx is uniquely claimed per ray.
ENZO_MORAY_INLINE void write_photon_slot(const PhotonSoAView &dst, std::size_t dst_idx,
                                         enzo::Real photons, enzo::Coord radius, enzo::Coord sx,
                                         enzo::Coord sy, enzo::Coord sz, std::int64_t ipix,
                                         std::int32_t level, std::int32_t type, enzo::Real energy,
                                         RtF64Slot xsec, enzo::Real col, enzo::Real sdiff,
                                         enzo::Coord edti, enzo::Coord et, enzo::Coord ct,
                                         std::int32_t ssid, std::int32_t gfid) noexcept {
  dst.Photons[dst_idx] = photons;
  dst.Radius[dst_idx] = radius;
  dst.SourcePositionX[dst_idx] = sx;
  dst.SourcePositionY[dst_idx] = sy;
  dst.SourcePositionZ[dst_idx] = sz;
  dst.ipix[dst_idx] = ipix;
  dst.level[dst_idx] = level;
  dst.Type[dst_idx] = type;
  dst.Energy[dst_idx] = energy;
  dst.CrossSection[dst_idx] = xsec;
  dst.ColumnDensity[dst_idx] = col;
  dst.SourcePositionDiff[dst_idx] = sdiff;
  dst.EmissionTimeInterval[dst_idx] = edti;
  dst.EmissionTime[dst_idx] = et;
  dst.CurrentTime[dst_idx] = ct;
  dst.SuperSourceID[dst_idx] = ssid;
  dst.GridFlatID[dst_idx] = gfid;
}

inline constexpr enzo::Real kDevThresholdDB36 = enzo::Real(1.0e14);
inline constexpr enzo::Real kDevThresholdDB37 = enzo::Real(5.0e14);

inline constexpr std::int32_t kPhotonHI = 0;
inline constexpr std::int32_t kPhotonHeI = 1;
inline constexpr std::int32_t kPhotonHeII = 2;
inline constexpr std::int32_t kPhotonLW = 3;
inline constexpr std::int32_t kPhotonIR = 4;
inline constexpr std::int32_t kPhotonXRay = 5;
inline constexpr std::int32_t kPhotonH2II = 6;
inline constexpr std::int32_t kPhotonFUV = 8;

// Shared encoding for both LevelCache::cached_state and RTDeviceGridCtx::all_self_marker
// so host cache states and device context flags can never invert HasSlab vs UnknownLazy.
enum class SubgridMarkerState : std::uint8_t {
  HasSlab = 0,
  AllSelf = 1,
  UnknownLazy = 2,
};

inline constexpr std::uint8_t kSubgridMarkerHasSlab =
    static_cast<std::uint8_t>(SubgridMarkerState::HasSlab);
inline constexpr std::uint8_t kSubgridMarkerAllSelf =
    static_cast<std::uint8_t>(SubgridMarkerState::AllSelf);
inline constexpr std::uint8_t kSubgridMarkerUnknownLazy =
    static_cast<std::uint8_t>(SubgridMarkerState::UnknownLazy);

// Compact per-global-grid POD descriptor (1 device baryon base pointer + int16 field indices).
struct RTDeviceGridCtx {
  std::int32_t level = 0;
  std::int32_t grid_num = 0;
  std::int32_t proc = 0;
  std::int32_t parent_fid = -1;
  std::int32_t size = 0;

  std::int32_t GridDimension[3] = {0, 0, 0};
  std::int32_t GridStartIndex[3] = {0, 0, 0};
  std::int32_t GridEndIndex[3] = {0, 0, 0};
  std::int32_t offset[3] = {1, 1, 1};

  enzo::Coord GridLeftEdge[3] = {0, 0, 0};
  enzo::Coord GridRightEdge[3] = {0, 0, 0};
  enzo::Coord dx[3] = {0, 0, 0};
  enzo::Coord inv_dx[3] = {0, 0, 0};
  enzo::Coord dxhalf[3] = {0, 0, 0};

  enzo::Real dx0 = enzo::Real(0);
  enzo::Real dxhalf0 = enzo::Real(0);
  enzo::Coord Volume_inv = enzo::Coord(1);
  enzo::Coord Area_inv = enzo::Coord(1);
  enzo::Real MinimumPhotonFlux = enzo::Real(0);

  std::int64_t field_stride = 0;
  enzo::Real *d_baryon_slab = nullptr;
  const std::int32_t *d_subgrid_marker = nullptr;  // nullptr if kSubgridMarkerAllSelf
  std::uint8_t *d_ifront_mask = nullptr;
  const enzo::Real *d_temp_h2_shield = nullptr;
  const enzo::Real *d_temp_compton = nullptr;

  std::int16_t f_dens = -1;
  std::int16_t f_hi = -1;
  std::int16_t f_hei = -1;
  std::int16_t f_heii = -1;
  std::int16_t f_h2i = -1;
  std::int16_t f_hii = -1;
  std::int16_t f_hm = -1;
  std::int16_t f_h2ii = -1;
  std::int16_t f_de = -1;
  std::int16_t f_kph0 = -1;
  std::int16_t f_kph1 = -1;
  std::int16_t f_kph2 = -1;
  std::int16_t f_gamma = -1;
  std::int16_t f_kdissH2I = -1;
  std::int16_t f_kphHM = -1;
  std::int16_t f_kdissH2II = -1;
  std::int16_t f_rpres0 = -1;
  std::int16_t f_rpres1 = -1;
  std::int16_t f_rpres2 = -1;
  std::int16_t f_ray_seg = -1;
  std::int16_t f_metal = -1;
  std::int16_t f_sn_colour = -1;
  std::int16_t f_fuv_rate = -1;

  std::uint8_t is_local = 0;
  std::uint8_t is_secondary_replica = 0;
  std::uint8_t valid = 0;
  std::uint8_t periodic_allowed = 0;
  std::uint8_t all_self_marker = kSubgridMarkerHasSlab;
};

// Step-invariant transport parameters (uploaded to device and passed via is_device_ptr).
struct MorayStepParams {
  enzo::Real LengthUnits = enzo::Real(1);
  enzo::Real DensityUnits = enzo::Real(1);
  enzo::Real VelocityUnits = enzo::Real(1);
  enzo::Real LightSpeed = enzo::Real(1);
  enzo::Real c_inv = enzo::Real(1);
  enzo::Real ConvertToProperNumberDensity = enzo::Real(1);
  enzo::Coord PhotonTime = enzo::Coord(0);
  enzo::Coord dtPhoton = enzo::Coord(0);
  enzo::Coord TransportEndTime = enzo::Coord(0);
  enzo::Coord WalkEndTime = enzo::Coord(0);
  enzo::Coord SplitWithinRadius = enzo::Coord(2);
  enzo::Coord DomainLeftEdge[3] = {0, 0, 0};
  enzo::Coord DomainRightEdge[3] = {1, 1, 1};
  enzo::Real DomainWidth[3] = {1, 1, 1};
  RtF64Slot rp_unit_denom = ENZO_PHOTON_F64_ONE;
  RtF64Slot fuv_code_factor = ENZO_PHOTON_F64_ZERO;
  enzo::Real h_mass_frac = enzo::Real(0.76);
  enzo::Real RadiationPressureScale = enzo::Real(1);
  enzo::Coord RadiativeTransferPhotonMergeRadius = enzo::Coord(0);
  enzo::Real RadiativeTransferFluxBackgroundLimit = enzo::Real(0);
  enzo::Real kphHI_bg = enzo::Real(0);
  enzo::Real kphHeI_bg = enzo::Real(0);
  enzo::Real kphHeII_bg = enzo::Real(0);
  enzo::Real kdissH2I_bg = enzo::Real(0);
  enzo::Real kphHM_bg = enzo::Real(0);

  std::int32_t total_grids = 0;
  std::int32_t MultiSpecies = 0;
  std::int32_t RadiativeTransferPeriodicBoundary = 0;
  std::int32_t RadiativeTransferAdaptiveTimestep = 0;
  std::int32_t RadiativeTransferHydrogenOnly = 0;
  std::int32_t RadiativeTransferUseH2Shielding = 0;
  std::int32_t RadiativeTransferH2ShieldType = 0;
  std::int32_t RadiativeTransferH2IIDiss = 0;
  std::int32_t RadiativeTransferSourceClustering = 0;
  std::int32_t RadiativeTransferHIIRestrictedTimestep = 0;
  std::int32_t RadiationPressure = 0;
  std::int32_t RadiationXRaySecondaryIon = 0;
  std::int32_t RadiationXRayComptonHeating = 0;
  std::int32_t RadiationFieldType = 0;
  std::int32_t geo_correction = 1;
  std::int32_t has_source_radius = 0;

  static constexpr int kMaxMorayLevels = 64;
  enzo::Real level_min_flux[kMaxMorayLevels] = {};

  HealpixRayTableDeviceView ray_table;
  SuperSourceDeviceView ss_table;
};

// Counters array indices: [0]=next, [1]=remote, [2]=finished, [3]=paused, [4]=err
inline constexpr int kCntNext = 0;
inline constexpr int kCntRemote = 1;
inline constexpr int kCntFinished = 2;
inline constexpr int kCntPaused = 3;
inline constexpr int kCntErr = 4;
inline constexpr int kCntNeedGrid = 5;
inline constexpr int kNumCounters = 6;

ENZO_MORAY_INLINE std::int32_t DeviceSubgridMarkerAt(const RTDeviceGridCtx &ctx,
                                                     std::int32_t cur_fid,
                                                     std::int32_t cidx) noexcept {
  return (ctx.all_self_marker == kSubgridMarkerAllSelf)
             ? cur_fid
             : ((ctx.d_subgrid_marker != nullptr) ? ctx.d_subgrid_marker[cidx] : -1);
}

template <typename T>
ENZO_MORAY_INLINE T DeviceLoadRO(const T *ptr) noexcept {
#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__) && defined(__CUDA_ARCH__) && \
    (__CUDA_ARCH__ >= 350)
  return __ldg(ptr);
#else
  return *ptr;
#endif
}

// Atomically accumulate val into *dst when non-zero (avoids redundant atomic traffic on GPU).
// Used for photoionization, heating, dissociation, ray segments, and radiation pressure.
ENZO_MORAY_INLINE void DeviceAtomicAdd(enzo::Real *dst, enzo::Real val) noexcept {
  if (val == enzo::Real(0.0))
    return;
#if defined(ENZO_GRAPH_OPENCL_CPP)
  if constexpr (sizeof(enzo::Real) == 4) {
    volatile global unsigned int *ap =
        reinterpret_cast<volatile global unsigned int *>(to_global(dst));
    unsigned int old_u = *ap;
    for (;;) {
      const unsigned int desired = as_uint(as_float(old_u) + static_cast<float>(val));
      const unsigned int prev = atomic_cmpxchg(ap, old_u, desired);
      if (prev == old_u) {
        break;
      }
      old_u = prev;
    }
  } else {
    volatile atomic_ulong *ap = reinterpret_cast<volatile atomic_ulong *>(dst);
    std::uint64_t expected = atomic_load_explicit(ap, memory_order_relaxed);
    for (;;) {
      const double next_d = as_double(expected) + static_cast<double>(val);
      const std::uint64_t desired = as_ulong(next_d);
      if (atomic_compare_exchange_weak_explicit(ap, &expected, desired, memory_order_relaxed,
                                                memory_order_relaxed)) {
        break;
      }
    }
  }
#elif defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__)
  if constexpr (sizeof(enzo::Real) == 4) {
    const float fv = static_cast<float>(val);
#if defined(__CUDA_ARCH__) && (__CUDA_ARCH__ >= 700)
    asm volatile("red.relaxed.gpu.global.add.f32 [%0], %1;" : : "l"(dst), "f"(fv));
#else
    asm volatile("red.global.add.f32 [%0], %1;" : : "l"(dst), "f"(fv));
#endif
  } else {
    const double dv = static_cast<double>(val);
#if defined(__CUDA_ARCH__) && (__CUDA_ARCH__ >= 700)
    asm volatile("red.relaxed.gpu.global.add.f64 [%0], %1;" : : "l"(dst), "d"(dv));
#elif defined(__CUDA_ARCH__) && (__CUDA_ARCH__ >= 600)
    asm volatile("red.global.add.f64 [%0], %1;" : : "l"(dst), "d"(dv));
#else
    atomicAdd(dst, val);
#endif
  }
#elif defined(ENZO_GPU_GRAPH_DEVICE) && (defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__))
  atomicAdd(dst, val);
#else
#ifdef _OPENMP
#pragma omp atomic update
#endif
  *dst += val;
#endif
}

ENZO_MORAY_INLINE std::int32_t DeviceAtomicFetchAddInt(std::int32_t *dst,
                                                       std::int32_t delta) noexcept {
#if defined(ENZO_GRAPH_OPENCL_CPP)
  return atomic_add(reinterpret_cast<volatile global int *>(to_global(dst)), delta);
#elif defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__) && defined(__CUDA_ARCH__) && \
    (__CUDA_ARCH__ >= 700)
  std::int32_t prev = 0;
  asm volatile("atom.relaxed.gpu.global.add.s32 %0, [%2], %3;"
               : "=r"(prev), "+m"(*dst)
               : "l"(dst), "r"(delta));
  return prev;
#elif defined(ENZO_GPU_GRAPH_DEVICE) && (defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__))
  return atomicAdd(dst, delta);
#else
  std::int32_t prev = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
  {
    prev = *dst;
    *dst += delta;
  }
  return prev;
#endif
}

ENZO_MORAY_INLINE void DeviceAtomicWriteInt(std::int32_t *dst, std::int32_t val) noexcept {
#if defined(ENZO_GRAPH_OPENCL_CPP)
  atomic_xchg(reinterpret_cast<volatile global int *>(to_global(dst)), val);
#elif defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__) && defined(__CUDA_ARCH__) && \
    (__CUDA_ARCH__ >= 700)
  asm volatile("st.relaxed.gpu.global.s32 [%1], %2;" : "=m"(*dst) : "l"(dst), "r"(val));
#elif defined(ENZO_GPU_GRAPH_DEVICE) && (defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__))
  atomicExch(dst, val);
#else
#ifdef _OPENMP
#pragma omp atomic write
#endif
  *dst = val;
#endif
}

ENZO_MORAY_INLINE void DeviceAtomicAddU64(unsigned long long *dst,
                                          unsigned long long delta) noexcept {
#if defined(ENZO_GRAPH_OPENCL_CPP)
  // Portable 32-bit carry-propagating atomic increment for little-endian u64 counters
  // so FP32/Gen12LP Intel GPUs without generic Int64Atomics execute natively.
  volatile global unsigned int *words =
      reinterpret_cast<volatile global unsigned int *>(to_global(dst));
  const unsigned int lo_add = static_cast<unsigned int>(delta & 0xFFFFFFFFULL);
  const unsigned int hi_add = static_cast<unsigned int>(delta >> 32);
  const unsigned int prev_lo = atomic_add(&words[0], lo_add);
  const unsigned int carry = (prev_lo + lo_add < prev_lo) ? 1u : 0u;
  if (hi_add + carry != 0u) {
    atomic_add(&words[1], hi_add + carry);
  }
#elif defined(ENZO_GPU_GRAPH_DEVICE) && (defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__))
  atomicAdd(dst, delta);
#else
#ifdef _OPENMP
#pragma omp atomic update
#endif
  *dst += delta;
#endif
}

// Atomically reserve one slot in d_counters[cnt_idx] and write a photon package into dst_v.
// On overflow or null buffer pointer, records err_code into d_counters[kCntErr] without writing
// past cap. All fields are stored in code units except Energy (eV), CrossSection (cm^2), and
// ColumnDensity (cm^-2). Callable from concurrent SPMD OpenMP host or target threads.
ENZO_MORAY_INLINE void DevicePushPhotonSlot(
    const PhotonSoAView &dst_v, std::int32_t cap, std::int32_t *d_counters, int cnt_idx,
    std::int32_t err_code, enzo::Real photons, enzo::Coord radius, enzo::Coord sx, enzo::Coord sy,
    enzo::Coord sz, std::int64_t ipix, std::int32_t level, std::int32_t type, enzo::Real energy,
    RtF64Slot xsec, enzo::Real col, enzo::Real sdiff, enzo::Coord edti, enzo::Coord et,
    enzo::Coord ct, std::int32_t ssid, std::int32_t gfid) noexcept {
#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__) && defined(__CUDA_ARCH__) && \
    (__CUDA_ARCH__ >= 700)
  const unsigned int act = __activemask();
  const unsigned int peer = __match_any_sync(act, cnt_idx);
  const int lane = static_cast<int>(threadIdx.x & 31u);
  const int leader = __ffs(static_cast<int>(peer)) - 1;
  const int rank = __popc(peer & ((1u << lane) - 1u));
  std::int32_t base = 0;
  if (lane == leader) {
    base = DeviceAtomicFetchAddInt(&d_counters[cnt_idx], __popc(peer));
  }
  const std::int32_t pos = __shfl_sync(peer, base, leader) + rank;
#else
  const std::int32_t pos = DeviceAtomicFetchAddInt(&d_counters[cnt_idx], 1);
#endif
  if (pos < cap && dst_v.Photons != nullptr) {
    write_photon_slot(dst_v, static_cast<std::size_t>(pos), photons, radius, sx, sy, sz, ipix,
                      level, type, energy, xsec, col, sdiff, edti, et, ct, ssid, gfid);
  } else {
    DeviceAtomicWriteInt(&d_counters[kCntErr], err_code);
  }
}

// Atomically reserve four contiguous slots in the next-wavefront queue for a 1->4 HEALPix
// adaptive ray split, dividing Photons equally (0.25x) across nested children ipix*4 + [0..3]
// at level + 1 while copying position, time, spectrum, and source metadata verbatim. Sets
// d_counters[kCntErr] = 3 on overflow; safe for concurrent SPMD host/device threads.
ENZO_MORAY_INLINE void DevicePushSplitChildren(
    const PhotonSoAView &nxt_v, std::int32_t next_cap, std::int32_t *d_counters, enzo::Real photons,
    enzo::Coord radius, enzo::Coord sx, enzo::Coord sy, enzo::Coord sz, std::int64_t ipix,
    std::int32_t level, std::int32_t type, enzo::Real energy, RtF64Slot xsec, enzo::Real col,
    enzo::Real sdiff, enzo::Coord edti, enzo::Coord et, enzo::Coord ct, std::int32_t ssid,
    std::int32_t gfid) noexcept {
#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__) && defined(__CUDA_ARCH__) && \
    (__CUDA_ARCH__ >= 700)
  const unsigned int act = __activemask();
  const int lane = static_cast<int>(threadIdx.x & 31u);
  const int leader = __ffs(static_cast<int>(act)) - 1;
  const int rank = __popc(act & ((1u << lane) - 1u));
  std::int32_t base = 0;
  if (lane == leader) {
    base = DeviceAtomicFetchAddInt(&d_counters[kCntNext], 4 * __popc(act));
  }
  const std::int32_t pos = __shfl_sync(act, base, leader) + 4 * rank;
#else
  const std::int32_t pos = DeviceAtomicFetchAddInt(&d_counters[kCntNext], 4);
#endif
  if (pos + 4 <= next_cap) {
    const std::int64_t nip = ipix * 4;
    const enzo::Real cp = enzo::Real(0.25) * photons;
    const std::int32_t clvl = level + 1;
    for (std::int32_t cr = 0; cr < 4; cr++) {
      write_photon_slot(nxt_v, static_cast<std::size_t>(pos + cr), cp, radius, sx, sy, sz, nip + cr,
                        clvl, type, energy, xsec, col, sdiff, edti, et, ct, ssid, gfid);
    }
  } else {
    DeviceAtomicWriteInt(&d_counters[kCntErr], 3);
  }
}

// Pure-value return struct for scalar-register initial DDA voxel localization
// (zero address escapes!)
struct DeviceDDALocResult {
  bool in_ghost = false;
  std::int32_t g0 = 0;
  std::int32_t g1 = 0;
  std::int32_t g2 = 0;
  enzo::Coord cl0 = enzo::Coord(0);
  enzo::Coord cl1 = enzo::Coord(0);
  enzo::Coord cl2 = enzo::Coord(0);
};

// Pure-value scalar-register Amanatides-Woo 3D DDA state
struct DeviceDDAState {
  std::int32_t g0 = 0, g1 = 0, g2 = 0;
  std::int32_t cidx = 0;
  std::int32_t sc1 = 0, sc2 = 0;
  enzo::Coord s_curr = enzo::Coord(0);
  enzo::Coord tm0 = HugeRayDist(), tm1 = HugeRayDist(), tm2 = HugeRayDist();
  enzo::Coord td0 = HugeRayDist(), td1 = HugeRayDist(), td2 = HugeRayDist();
  enzo::Real eps_tie = enzo::Real(0);
};

// Locate the initial 3D grid cell (including ghost zones) containing ray point s + r_rad * u.
// Inputs are code-unit source coordinates (s0, s1, s2), unit direction (ux, uy, uz), integer
// direction signs (dx/dy/dz_dir), and ray radius r_rad. Returns DeviceDDALocResult by value
// (zero address escapes for register SROA, maxLOCAL = 0) with cell indices (g0, g1, g2) and
// left-edge coordinates (cl0, cl1, cl2); in_ghost is false if outside GridDimension.
ENZO_MORAY_INLINE DeviceDDALocResult DeviceLocateInitialDDACellVal(
    const RTDeviceGridCtx &ctx, enzo::Coord s0, enzo::Coord s1, enzo::Coord s2, enzo::Coord ux,
    enzo::Coord uy, enzo::Coord uz, std::int32_t dx_dir, std::int32_t dy_dir, std::int32_t dz_dir,
    enzo::Coord r_rad) noexcept {
  DeviceDDALocResult loc;
  // Convert current ray tip s + r_rad * u from code coordinates to integer cell indices.
  const enzo::Coord rx = s0 + r_rad * ux;
  const enzo::Coord ry = s1 + r_rad * uy;
  const enzo::Coord rz = s2 + r_rad * uz;
  loc.g0 = ctx.GridStartIndex[0] +
           static_cast<std::int32_t>(RtFloor((rx - ctx.GridLeftEdge[0]) * ctx.inv_dx[0]));
  loc.g1 = ctx.GridStartIndex[1] +
           static_cast<std::int32_t>(RtFloor((ry - ctx.GridLeftEdge[1]) * ctx.inv_dx[1]));
  loc.g2 = ctx.GridStartIndex[2] +
           static_cast<std::int32_t>(RtFloor((rz - ctx.GridLeftEdge[2]) * ctx.inv_dx[2]));
  bool in_ghost = (loc.g0 >= 0 && loc.g0 < ctx.GridDimension[0] && loc.g1 >= 0 &&
                   loc.g1 < ctx.GridDimension[1] && loc.g2 >= 0 && loc.g2 < ctx.GridDimension[2]);
  if (in_ghost) {
    // Shift backward by one voxel when a negative-going ray sits exactly on a cell left face
    // so traversal enters the downstream cell instead of emitting a zero-length segment.
    loc.cl0 =
        ctx.GridLeftEdge[0] + static_cast<enzo::Coord>(loc.g0 - ctx.GridStartIndex[0]) * ctx.dx[0];
    if (rx == loc.cl0 && dx_dir < 0) {
      loc.g0 -= 1;
      loc.cl0 -= ctx.dx[0];
      if (loc.g0 < 0)
        in_ghost = false;
    }
    loc.cl1 =
        ctx.GridLeftEdge[1] + static_cast<enzo::Coord>(loc.g1 - ctx.GridStartIndex[1]) * ctx.dx[1];
    if (ry == loc.cl1 && dy_dir < 0) {
      loc.g1 -= 1;
      loc.cl1 -= ctx.dx[1];
      if (loc.g1 < 0)
        in_ghost = false;
    }
    loc.cl2 =
        ctx.GridLeftEdge[2] + static_cast<enzo::Coord>(loc.g2 - ctx.GridStartIndex[2]) * ctx.dx[2];
    if (rz == loc.cl2 && dz_dir < 0) {
      loc.g2 -= 1;
      loc.cl2 -= ctx.dx[2];
      if (loc.g2 < 0)
        in_ghost = false;
    }
  }
  loc.in_ghost = in_ghost;
  return loc;
}

// Initialize pure-value Amanatides-Woo 3D DDA traversal state from a localized starting cell.
// Inputs supply grid spacing/strides (ctx), localized voxel (loc), direction signs, inverse and
// absolute-inverse direction cosines (iux..iuz, aux..auz), source coordinates (s0..s2), and
// current ray radius r_rad in code length. Returns DeviceDDAState by value for register SROA.
ENZO_MORAY_INLINE DeviceDDAState DeviceInitDDAStateVal(
    const RTDeviceGridCtx &ctx, const DeviceDDALocResult &loc, std::int32_t dx_dir,
    std::int32_t dy_dir, std::int32_t dz_dir, enzo::Coord iux, enzo::Coord iuy, enzo::Coord iuz,
    enzo::Coord aux, enzo::Coord auy, enzo::Coord auz, enzo::Coord s0, enzo::Coord s1,
    enzo::Coord s2, enzo::Coord r_rad) noexcept {
  DeviceDDAState dda;
  // Seed integer voxel indices, flattened slab offset, ray radius, and signed strides.
  dda.g0 = loc.g0;
  dda.g1 = loc.g1;
  dda.g2 = loc.g2;
  dda.cidx = loc.g0 + loc.g1 * ctx.offset[1] + loc.g2 * ctx.offset[2];
  dda.s_curr = r_rad;
  dda.sc1 = dy_dir * ctx.offset[1];
  dda.sc2 = dz_dir * ctx.offset[2];
  // Compute parametric distance tm* to the first exit face and face-to-face step td* per axis;
  // clamp tm* >= r_rad so roundoff cannot pull the initial crossing behind the ray tip.
  if (dx_dir != 0) {
    const enzo::Coord tr = ((loc.cl0 + ((dx_dir > 0) ? ctx.dx[0] : enzo::Coord(0))) - s0) * iux;
    dda.tm0 = (tr > r_rad) ? tr : r_rad;
    dda.td0 = ctx.dx[0] * aux;
  }
  if (dy_dir != 0) {
    const enzo::Coord tr = ((loc.cl1 + ((dy_dir > 0) ? ctx.dx[1] : enzo::Coord(0))) - s1) * iuy;
    dda.tm1 = (tr > r_rad) ? tr : r_rad;
    dda.td1 = ctx.dx[1] * auy;
  }
  if (dz_dir != 0) {
    const enzo::Coord tr = ((loc.cl2 + ((dz_dir > 0) ? ctx.dx[2] : enzo::Coord(0))) - s2) * iuz;
    dda.tm2 = (tr > r_rad) ? tr : r_rad;
    dda.td2 = ctx.dx[2] * auz;
  }
  const enzo::Coord dxmin = enzo::min(ctx.dx[0], enzo::min(ctx.dx[1], ctx.dx[2]));
  dda.eps_tie = static_cast<enzo::Real>(RelTol() * dxmin);
  return dda;
}

ENZO_MORAY_INLINE enzo::Coord DeviceNextDDAFace(const DeviceDDAState &dda) noexcept {
  return enzo::min(dda.tm0, enzo::min(dda.tm1, dda.tm2));
}

// Advance Amanatides-Woo 3D DDA state across the exit face at parametric distance s_face.
// Advances all axes within eps_tie of s_face simultaneously so corner/edge crossings do not
// produce degenerate zero-length segments; updates voxel indices, flat offset, cell centers,
// and next-face distances in place (pure register state, host/device inline).
ENZO_MORAY_INLINE void DeviceAdvanceDDA(DeviceDDAState &dda, std::int32_t dx_dir,
                                        std::int32_t dy_dir, std::int32_t dz_dir,
                                        enzo::Coord s_face) noexcept {
  const enzo::Coord s_tie = s_face + static_cast<enzo::Coord>(dda.eps_tie);
  const bool h0 = (dx_dir != 0) && (dda.tm0 <= s_tie);
  const bool h1 = (dy_dir != 0) && (dda.tm1 <= s_tie);
  const bool h2 = (dz_dir != 0) && (dda.tm2 <= s_tie);
  // Primary multi-axis advance for faces hit within eps_tie of s_face.
  if (h0) {
    dda.g0 += dx_dir;
    dda.cidx += dx_dir;
    dda.tm0 += dda.td0;
  }
  if (h1) {
    dda.g1 += dy_dir;
    dda.cidx += dda.sc1;
    dda.tm1 += dda.td1;
  }
  if (h2) {
    dda.g2 += dz_dir;
    dda.cidx += dda.sc2;
    dda.tm2 += dda.td2;
  }
  // Fallback guard: if rounding prevented any tie match, step the minimum active tm* axis.
  if (!h0 && !h1 && !h2) {
    if (dda.tm0 <= dda.tm1 && dda.tm0 <= dda.tm2 && dx_dir != 0) {
      dda.g0 += dx_dir;
      dda.cidx += dx_dir;
      dda.tm0 += dda.td0;
    } else if (dda.tm1 <= dda.tm2 && dy_dir != 0) {
      dda.g1 += dy_dir;
      dda.cidx += dda.sc1;
      dda.tm1 += dda.td1;
    } else if (dz_dir != 0) {
      dda.g2 += dz_dir;
      dda.cidx += dda.sc2;
      dda.tm2 += dda.td2;
    }
  }
}

// Compute the Wise & Abel (2011) geometric smoothing factor sf2 in [0.25, 1] for a ray segment.
// Evaluates midpoint margin em relative to cubic cell half-width dxhalf0 against the beam
// half-width hc = 0.5 * dtheta * max(s_face, eps) (all coordinates/widths in code units),
// returning sf^2 = (0.5 + 0.5 * em / hc)^2 when the beam straddles a cell boundary.
ENZO_MORAY_INLINE enzo::Real DeviceEvalGeoCorrection(enzo::Coord oldr, enzo::Coord ddr,
                                                     enzo::Coord s_face, enzo::Coord s0,
                                                     enzo::Coord s1, enzo::Coord s2, enzo::Coord ux,
                                                     enzo::Coord uy, enzo::Coord uz,
                                                     enzo::Coord cc0, enzo::Coord cc1,
                                                     enzo::Coord cc2, enzo::Real dxhalf0,
                                                     enzo::Real half_dt, enzo::Coord eps) noexcept {
  const enzo::Coord mid = oldr + enzo::Coord(0.5) * ddr;
  const enzo::Real m0 = static_cast<enzo::Real>(enzo::abs(s0 + mid * ux - cc0));
  const enzo::Real m1 = static_cast<enzo::Real>(enzo::abs(s1 + mid * uy - cc1));
  const enzo::Real m2 = static_cast<enzo::Real>(enzo::abs(s2 + mid * uz - cc2));
  const enzo::Real em = dxhalf0 - enzo::max(m0, enzo::max(m1, m2));
  const enzo::Real hc = half_dt * static_cast<enzo::Real>(enzo::max(s_face, eps));
  enzo::Real sf2 = enzo::Real(1.0);
  if (em < hc) {
    const enzo::Real sf = enzo::Real(0.5) + enzo::Real(0.5) * FastDivReal(em, hc);
    sf2 = sf * sf;
  }
  return sf2;
}

ENZO_MORAY_INLINE enzo::Real DeviceEvalGeoCorrectionRel(
    const RTDeviceGridCtx &ctx, std::int32_t g0_rel, std::int32_t g1_rel, std::int32_t g2_rel,
    enzo::Coord oldr, enzo::Coord ddr, enzo::Coord s_face, enzo::Coord s0, enzo::Coord s1,
    enzo::Coord s2, enzo::Coord ux, enzo::Coord uy, enzo::Coord uz, enzo::Real half_dt,
    enzo::Coord eps) noexcept {
  const enzo::Coord cc0 =
      ctx.GridLeftEdge[0] + static_cast<enzo::Coord>(g0_rel) * ctx.dx[0] + ctx.dxhalf[0];
  const enzo::Coord cc1 =
      ctx.GridLeftEdge[1] + static_cast<enzo::Coord>(g1_rel) * ctx.dx[1] + ctx.dxhalf[1];
  const enzo::Coord cc2 =
      ctx.GridLeftEdge[2] + static_cast<enzo::Coord>(g2_rel) * ctx.dx[2] + ctx.dxhalf[2];
  return DeviceEvalGeoCorrection(oldr, ddr, s_face, s0, s1, s2, ux, uy, uz, cc0, cc1, cc2,
                                 ctx.dxhalf0, half_dt, eps);
}

ENZO_MORAY_INLINE enzo::Real DeviceEvalGeoCorrection(
    const RTDeviceGridCtx &ctx, std::int32_t g0, std::int32_t g1, std::int32_t g2, enzo::Coord oldr,
    enzo::Coord ddr, enzo::Coord s_face, enzo::Coord s0, enzo::Coord s1, enzo::Coord s2,
    enzo::Coord ux, enzo::Coord uy, enzo::Coord uz, enzo::Real half_dt, enzo::Coord eps) noexcept {
  return DeviceEvalGeoCorrectionRel(ctx, g0 - ctx.GridStartIndex[0], g1 - ctx.GridStartIndex[1],
                                    g2 - ctx.GridStartIndex[2], oldr, ddr, s_face, s0, s1, s2, ux,
                                    uy, uz, half_dt, eps);
}

ENZO_MORAY_INLINE enzo::Real DeviceAttenuatePhotons(enzo::Real r_phot, enzo::Real tau) noexcept {
  return r_phot * FastOneMinusExpNeg(tau);
}

ENZO_MORAY_INLINE enzo::Real DeviceAttenuatePhotonsXRay(enzo::Real r_phot,
                                                        enzo::Real tau) noexcept {
  return (tau > kTauThickLimit) ? ((enzo::Real(1.0) + RealEps()) * r_phot)
                                : (r_phot * FastOneMinusExpNeg(tau));
}

struct DepositHIResult {
  enzo::Real dP = enzo::Real(0);
  enzo::Real dcol = enzo::Real(0);
};

// Attenuate HI ray along segment ddr (code length) with sig0 = sigma_HI * length_units (code
// cm^2/length) and convert_ndens = proper H number density factor. Atomically adds geometric-
// corrected ionization and photoheating rates (f1 = 1/edti, ex0 in eV/code time) and returns
// absorbed photon count dP plus proper column density increment dcol [cm^-2].
ENZO_MORAY_INLINE DepositHIResult DeviceDepositHIAndHeat(
    enzo::Real *dst_kph0, enzo::Real *dst_gamma, enzo::Real f_hi_val, enzo::Real convert_ndens,
    enzo::Coord ddr, enzo::Coord sig0, enzo::Real r_phot, enzo::Real sf2, enzo::Coord f1,
    enzo::Coord ex0, enzo::Real length_units) noexcept {
  const enzo::Real ddr_r = static_cast<enzo::Real>(ddr);
  const enzo::Real tdens = f_hi_val * convert_ndens;
  const enzo::Real taua = tdens * ddr_r * static_cast<enzo::Real>(sig0);
  const enzo::Real dP = DeviceAttenuatePhotons(r_phot, taua);
  const enzo::Real dP1 = dP * sf2;
  const enzo::Real dkph = dP1 * static_cast<enzo::Real>(f1);
  const enzo::Real dgam = dP1 * static_cast<enzo::Real>(ex0);
  DeviceAtomicAdd(dst_kph0, dkph);
  DeviceAtomicAdd(dst_gamma, dgam);
  return {dP, tdens * ddr_r * length_units};
}

// Atomically deposit H2+ photodissociation rate (floored at 1e-20) from a LW or IR ray segment
// ddr (code length) using sig_h2ii = sigma_H2II * length_units and f1 = 1/edti.
ENZO_MORAY_INLINE void DeviceDepositH2IIDiss(enzo::Real *dst_kdiss_h2ii, enzo::Real f_h2ii_val,
                                             enzo::Real convert_ndens, enzo::Coord ddr,
                                             enzo::Coord sig_h2ii, enzo::Real r_phot,
                                             enzo::Real sf2, enzo::Coord f1) noexcept {
  const enzo::Real d2 = f_h2ii_val * convert_ndens;
  const enzo::Real t2 = d2 * static_cast<enzo::Real>(ddr) * static_cast<enzo::Real>(sig_h2ii);
  const enzo::Real dp2 = DeviceAttenuatePhotons(r_phot, t2) * sf2;
  const enzo::Real dkd2 =
      enzo::max<enzo::Real>(dp2 * static_cast<enzo::Real>(f1), enzo::Real(1.0e-20));
  DeviceAtomicAdd(dst_kdiss_h2ii, dkd2);
}

#if !defined(ENZO_GPU_GRAPH_DEVICE)
struct DepositFUVResult {
  enzo::Real dP = enzo::Real(0);
  enzo::Real dtau = enzo::Real(0);
  enzo::Real dfuv_rate = enzo::Real(0);
};

// Single-source FUV (5.6 - 11.2 eV) dust attenuation & Lucy path-length energy-flux evaluator
// shared across CPU Grid_WalkPhotonPackage.C and GPU RunMorayWavefrontGeneralDevice.
ENZO_MORAY_INLINE DepositFUVResult DeviceEvaluateFUVCellSegment(
    const enzo::Real *dens, const enzo::Real *hi, const enzo::Real *hii, const enzo::Real *hm,
    const enzo::Real *h2i, const enzo::Real *h2ii, const enzo::Real *metal,
    const enzo::Real *sn_colour, std::int32_t cidx, int multi_species, double h_mass_frac,
    double dens_units_cgs, double len_units_cm, enzo::Coord ddr, enzo::Real volume_inv,
    enzo::Coord f1, enzo::Real r_phot, enzo::Real r_energy, double fuv_code_factor) noexcept {
  const enzo::Real rho_v = (dens != nullptr) ? dens[cidx] : enzo::Real(0.0);
  const enzo::Real hi_v = (hi != nullptr) ? hi[cidx] : enzo::Real(0.0);
  const enzo::Real hii_v = (hii != nullptr) ? hii[cidx] : enzo::Real(0.0);
  const enzo::Real hm_v = (multi_species > 1 && hm != nullptr) ? hm[cidx] : enzo::Real(0.0);
  const enzo::Real h2i_v = (multi_species > 1 && h2i != nullptr) ? h2i[cidx] : enzo::Real(0.0);
  const enzo::Real h2ii_v = (multi_species > 1 && h2ii != nullptr) ? h2ii[cidx] : enzo::Real(0.0);
  enzo::Real met_v = enzo::Real(0.0);
  if (metal != nullptr) {
    met_v += metal[cidx];
  }
  if (sn_colour != nullptr) {
    met_v += sn_colour[cidx];
  }
  const auto seg = enzo::pe::EvaluateRaySegmentFUV(
      rho_v, hi_v, hii_v, hm_v, h2i_v, h2ii_v, met_v, multi_species, h_mass_frac, dens_units_cgs,
      len_units_cm, ddr, volume_inv, static_cast<enzo::Real>(f1), r_phot, r_energy,
      fuv_code_factor);
  const enzo::Real tau_r = static_cast<enzo::Real>(seg.tau_fuv);
  return {DeviceAttenuatePhotons(r_phot, tau_r), tau_r, seg.dfuv_rate};
}
#endif  // !defined(ENZO_GPU_GRAPH_DEVICE)

// Pure-value return struct for scalar-register patch boundary routing (zero address escapes!)
struct RouteResult {
  bool alive = false;
  std::int32_t next_fid = -1;
  enzo::Coord radius = enzo::Coord(0);
  enzo::Coord sx = enzo::Coord(0);
  enzo::Coord sy = enzo::Coord(0);
  enzo::Coord sz = enzo::Coord(0);
};

// Pure-value return struct for RegridPausedPhoton (zero address escapes!)
struct RegridResult {
  bool alive = false;
  std::int32_t err = 0;
  std::int32_t dst_fid = -1;
  enzo::Coord sx = enzo::Coord(0);
  enzo::Coord sy = enzo::Coord(0);
  enzo::Coord sz = enzo::Coord(0);
  enzo::Coord radius = enzo::Coord(0);
  enzo::Coord cur_time = enzo::Coord(0);
  std::int64_t ipix = 0;
  std::int32_t level = 0;
};

ENZO_MORAY_INLINE enzo::Coord DeviceComputeH2IICrossSection(enzo::Real energy_eV,
                                                            enzo::Real length_units) noexcept {
  return static_cast<enzo::Coord>(ComputeH2IICrossSectionCGS(energy_eV) * length_units);
}

ENZO_MORAY_INLINE enzo::Real DeviceEvalH2ShieldDB36(enzo::Real col) noexcept {
  return (col < kDevThresholdDB36) ? enzo::Real(1.0)
                                   : enzo::pow(col / kDevThresholdDB36, enzo::Real(-0.75));
}

// Evaluate the Wolcott-Green, Haiman & Bryan (2011) H2 self-shielding factor for proper H2
// column density col [cm^-2] and Doppler parameter b5 [10^5 cm/s]; returns 1.0 below
// kDevThresholdDB37 (5e14 cm^-2).
ENZO_MORAY_INLINE enzo::Real DeviceEvalH2ShieldWG11(enzo::Real col, enzo::Real b5) noexcept {
  using R = enzo::Real;
  if (col < kDevThresholdDB37)
    return R(1.0);
  const R x = col / kDevThresholdDB37;
  const R sq = enzo::sqrt(R(1.0) + x);
  return R(0.965) / enzo::pow(R(1.0) + x / b5, R(1.1)) +
         (R(0.035) / sq) * enzo::exp(R(-8.5e-4) * sq);
}

// Route a ray at a patch or subgrid boundary to its next owning global grid index.
//
// Purpose & Pipeline Role:
//   Called by the wavefront transport kernels when a ray initializes outside the active self
//   region or crosses a patch/subgrid exit face during Amanatides-Woo DDA traversal.
//
// Algorithm Steps:
//   Step 1: Fast periodic-shortcut path for root-grid patches with uniform self markers: wrap
//           coordinates across periodic domain boundaries, shift voxel indices by the active
//           grid width, and resolve the wrapped target via d_subgrid_marker when present.
//   Step 2: General FindPhotonNewGrid path: advance radius by eps_probe = max(CoordEps,
//           ProbeFrac * dx[0]), wrap across periodic domain faces when exiting the ghost box,
//           and fall back to ctx.parent_fid if leaving the patch ghost zone.
//   Step 3: Resolve interior/ghost-zone transitions via DeviceSubgridMarkerAt, handling
//           non-periodic exits and returning RouteResult by value (zero address escapes).
//
// Residency & Invariants:
//   Pure-value device/host inline helper taking only scalars and const pointers (maxLOCAL = 0).
//   Source coordinates, radii, and domain bounds are all in code length units.
ENZO_MORAY_INLINE RouteResult DeviceRoutePatchVal(const RTDeviceGridCtx &ctx,
                                                  const MorayStepParams &prm, std::int32_t cur_fid,
                                                  std::int32_t g0, std::int32_t g1, std::int32_t g2,
                                                  enzo::Coord ux, enzo::Coord uy, enzo::Coord uz,
                                                  enzo::Coord sx, enzo::Coord sy, enzo::Coord sz,
                                                  enzo::Coord radius, bool allow_periodic_shortcut,
                                                  enzo::Coord periodic_probe_eps) noexcept {
  RouteResult res;
  res.next_fid = cur_fid;
  res.radius = radius;
  res.sx = sx;
  res.sy = sy;
  res.sz = sz;

  // Step 1: Fast periodic-shortcut path for rays exiting a root patch across a domain face.
  if (allow_periodic_shortcut) {
    const enzo::Coord rp = radius + periodic_probe_eps;
    enzo::Coord rx = sx + rp * ux;
    enzo::Coord ry = sy + rp * uy;
    enzo::Coord rz = sz + rp * uz;
    const bool in_dom = (rx >= prm.DomainLeftEdge[0] && rx <= prm.DomainRightEdge[0] &&
                         ry >= prm.DomainLeftEdge[1] && ry <= prm.DomainRightEdge[1] &&
                         rz >= prm.DomainLeftEdge[2] && rz <= prm.DomainRightEdge[2]);
    if (!in_dom) {
      if (!prm.RadiativeTransferPeriodicBoundary) {
        res.alive = false;
        return res;
      }
      // Shift source position and integer cell index together by one periodic domain width.
      const enzo::Coord dx0 = PeriodicDomainWrapDelta(rx, prm.DomainLeftEdge[0],
                                                      prm.DomainRightEdge[0], prm.DomainWidth[0]);
      const enzo::Coord dx1 = PeriodicDomainWrapDelta(ry, prm.DomainLeftEdge[1],
                                                      prm.DomainRightEdge[1], prm.DomainWidth[1]);
      const enzo::Coord dx2 = PeriodicDomainWrapDelta(rz, prm.DomainLeftEdge[2],
                                                      prm.DomainRightEdge[2], prm.DomainWidth[2]);
      if (dx0 != enzo::Coord(0)) {
        res.sx += dx0;
        const std::int32_t nc = ctx.GridEndIndex[0] - ctx.GridStartIndex[0] + 1;
        g0 += (dx0 > enzo::Coord(0)) ? nc : -nc;
      }
      if (dx1 != enzo::Coord(0)) {
        res.sy += dx1;
        const std::int32_t nc = ctx.GridEndIndex[1] - ctx.GridStartIndex[1] + 1;
        g1 += (dx1 > enzo::Coord(0)) ? nc : -nc;
      }
      if (dx2 != enzo::Coord(0)) {
        res.sz += dx2;
        const std::int32_t nc = ctx.GridEndIndex[2] - ctx.GridStartIndex[2] + 1;
        g2 += (dx2 > enzo::Coord(0)) ? nc : -nc;
      }
      // Resolve wrapped exit voxel via the subgrid marker slab when the patch is not all-self.
      const std::int32_t c_exit = g0 + g1 * ctx.offset[1] + g2 * ctx.offset[2];
      if (ctx.all_self_marker == kSubgridMarkerHasSlab) {
        if (ctx.d_subgrid_marker == nullptr || c_exit < 0 || c_exit >= ctx.size) {
          res.alive = false;
          return res;
        }
        const std::int32_t mf = ctx.d_subgrid_marker[c_exit];
        if (mf < 0) {
          res.alive = false;
          return res;
        }
        res.next_fid = mf;
      }
    }
    if (periodic_probe_eps > enzo::Coord(0))
      res.radius = rp;
    res.alive = true;
    return res;
  }

  // Step 2: General FindPhotonNewGrid path probing slightly past the boundary face.
  const enzo::Coord eps_probe = enzo::max(CoordEps(), ProbeFrac() * ctx.dx[0]);
  res.radius = radius + eps_probe;
  const enzo::Coord rx = sx + res.radius * ux;
  const enzo::Coord ry = sy + res.radius * uy;
  const enzo::Coord rz = sz + res.radius * uz;

  const std::int32_t nx0 =
      ctx.GridStartIndex[0] +
      static_cast<std::int32_t>(RtFloor((rx - ctx.GridLeftEdge[0]) * ctx.inv_dx[0]));
  const std::int32_t nx1 =
      ctx.GridStartIndex[1] +
      static_cast<std::int32_t>(RtFloor((ry - ctx.GridLeftEdge[1]) * ctx.inv_dx[1]));
  const std::int32_t nx2 =
      ctx.GridStartIndex[2] +
      static_cast<std::int32_t>(RtFloor((rz - ctx.GridLeftEdge[2]) * ctx.inv_dx[2]));
  const bool in_ghost = (nx0 >= 0 && nx0 < ctx.GridDimension[0] && nx1 >= 0 &&
                         nx1 < ctx.GridDimension[1] && nx2 >= 0 && nx2 < ctx.GridDimension[2]);
  const bool in_dom =
      (rx >= prm.DomainLeftEdge[0] && rx <= prm.DomainRightEdge[0] && ry >= prm.DomainLeftEdge[1] &&
       ry <= prm.DomainRightEdge[1] && rz >= prm.DomainLeftEdge[2] && rz <= prm.DomainRightEdge[2]);

  // Outside the ghost box: terminate at vacuum walls or climb to parent after periodic wrap.
  if (!in_ghost) {
    if (!in_dom) {
      if (!prm.RadiativeTransferPeriodicBoundary) {
        res.alive = false;
        return res;
      }
      res.sx += PeriodicDomainWrapDelta(rx, prm.DomainLeftEdge[0], prm.DomainRightEdge[0],
                                        prm.DomainWidth[0]);
      res.sy += PeriodicDomainWrapDelta(ry, prm.DomainLeftEdge[1], prm.DomainRightEdge[1],
                                        prm.DomainWidth[1]);
      res.sz += PeriodicDomainWrapDelta(rz, prm.DomainLeftEdge[2], prm.DomainRightEdge[2],
                                        prm.DomainWidth[2]);
    }
    if (ctx.parent_fid < 0) {
      res.alive = false;
      return res;
    }
    res.next_fid = ctx.parent_fid;
    res.alive = true;
    return res;
  }

  // Step 3: Inside the ghost box, look up owning grid via SubgridMarker and guard domain exits.
  const std::int32_t c_new = nx0 + nx1 * ctx.offset[1] + nx2 * ctx.offset[2];
  const bool ray_in_nb =
      (rx > ctx.GridLeftEdge[0] && rx < ctx.GridRightEdge[0] && ry > ctx.GridLeftEdge[1] &&
       ry < ctx.GridRightEdge[1] && rz > ctx.GridLeftEdge[2] && rz < ctx.GridRightEdge[2]);
  const std::int32_t nfid = DeviceSubgridMarkerAt(ctx, cur_fid, c_new);

  if (!ray_in_nb) {
    if (ctx.parent_fid >= 0 && nfid < 0 && !prm.RadiativeTransferPeriodicBoundary) {
      res.alive = false;
      return res;
    }
    if (!in_dom) {
      if (!prm.RadiativeTransferPeriodicBoundary) {
        res.alive = false;
        return res;
      }
      res.sx += PeriodicDomainWrapDelta(rx, prm.DomainLeftEdge[0], prm.DomainRightEdge[0],
                                        prm.DomainWidth[0]);
      res.sy += PeriodicDomainWrapDelta(ry, prm.DomainLeftEdge[1], prm.DomainRightEdge[1],
                                        prm.DomainWidth[1]);
      res.sz += PeriodicDomainWrapDelta(rz, prm.DomainLeftEdge[2], prm.DomainRightEdge[2],
                                        prm.DomainWidth[2]);
    }
  }
  if (nfid < 0) {
    res.alive = false;
    return res;
  }
  res.next_fid = nfid;
  res.alive = true;
  return res;
}

// Single-source HI-only Moray wavefront ray walk (Amanatides-Woo 3D DDA + HI
// photoionization/photoheating + 1->4 HEALPix splits + patch routing).
// Shared verbatim across OpenMP CPU/GPU (`RunMorayWavefrontHIOnlyDevice`) and
// vendor-neutral GPU Command Graph kernels (`EnzoGraphKernels_Moray_Impl.h`).
ENZO_MORAY_INLINE void MorayWalkSingleRayHIOnly(
    const MorayStepParams *d_prm, const RTDeviceGridCtx *d_grid_ctx, std::int32_t ri,
    const PhotonSoAConstView &cur_v, const PhotonSoAView &nxt_v, std::int32_t next_cap,
    const PhotonSoAView &remote_v, std::int32_t remote_cap, const PhotonSoAView &finished_v,
    std::int32_t finished_cap, std::int32_t *d_counters, std::uint8_t *d_grid_touched,
    std::uint8_t *d_need_grid, unsigned long long *d_grid_ray_segments) noexcept {
  const MorayStepParams &prm = *d_prm;
  const std::size_t ridx = static_cast<std::size_t>(ri);
  enzo::Real r_phot = cur_v.Photons[ridx];
  enzo::Coord r_ct = cur_v.CurrentTime[ridx];
  if (r_ct >= prm.TransportEndTime || r_phot <= enzo::Real(0.0)) {
    if (r_ct >= prm.TransportEndTime && r_phot > enzo::Real(0.0) &&
        !prm.RadiativeTransferAdaptiveTimestep) {
      DevicePushPhotonSlot(
          finished_v, finished_cap, d_counters, kCntFinished, 6, r_phot, cur_v.Radius[ridx],
          cur_v.SourcePositionX[ridx], cur_v.SourcePositionY[ridx], cur_v.SourcePositionZ[ridx],
          cur_v.ipix[ridx], cur_v.level[ridx], kPhotonHI, cur_v.Energy[ridx],
          cur_v.CrossSection[ridx], cur_v.ColumnDensity[ridx], cur_v.SourcePositionDiff[ridx],
          cur_v.EmissionTimeInterval[ridx], cur_v.EmissionTime[ridx], r_ct,
          cur_v.SuperSourceID[ridx], cur_v.GridFlatID[ridx]);
    }
    return;
  }

  enzo::Coord r_rad = cur_v.Radius[ridx];
  enzo::Coord s0 = cur_v.SourcePositionX[ridx];
  enzo::Coord s1 = cur_v.SourcePositionY[ridx];
  enzo::Coord s2 = cur_v.SourcePositionZ[ridx];
  const std::int64_t r_ipix = cur_v.ipix[ridx];
  const std::int32_t r_lvl = cur_v.level[ridx];
  const enzo::Real r_energy = cur_v.Energy[ridx];
  const RtF64Slot r_xsec_raw = cur_v.CrossSection[ridx];
  const RtMathT r_xsec = RtSlotToMath(r_xsec_raw);
  enzo::Real r_col = cur_v.ColumnDensity[ridx];
  const enzo::Real r_sdiff = cur_v.SourcePositionDiff[ridx];
  const enzo::Coord r_edti = cur_v.EmissionTimeInterval[ridx];
  const enzo::Coord r_et = cur_v.EmissionTime[ridx];
  const std::int32_t r_ssid = cur_v.SuperSourceID[ridx];
  std::int32_t cur_fid = cur_v.GridFlatID[ridx];

  const RayDirData rd = LookupRayDirDevice(prm.ray_table, r_lvl, r_ipix);
  const enzo::Coord ux = rd.u[0], uy = rd.u[1], uz = rd.u[2];
  const enzo::Coord iux = rd.inv_u[0], iuy = rd.inv_u[1], iuz = rd.inv_u[2];
  const enzo::Coord aux = rd.abs_inv_u[0], auy = rd.abs_inv_u[1], auz = rd.abs_inv_u[2];
  const std::int32_t dx_dir = static_cast<std::int32_t>(rd.dir[0]);
  const std::int32_t dy_dir = static_cast<std::int32_t>(rd.dir[1]);
  const std::int32_t dz_dir = static_cast<std::int32_t>(rd.dir[2]);

  const enzo::Coord sig0 = static_cast<enzo::Coord>(r_xsec) * prm.LengthUnits;
  const enzo::Real min_tau_if =
      static_cast<enzo::Real>(static_cast<RtMathT>(kMinTauIfront) / r_xsec);
  const enzo::Real tau_del =
      static_cast<enzo::Real>(static_cast<RtMathT>(kTauDeletePhoton) / r_xsec);
  const enzo::Coord f1 = enzo::Coord(1.0) / r_edti;
  const enzo::Coord ex0 = f1 * (r_energy - kEnergyThresholds[0]);
  const enzo::Real half_dt = enzo::Real(0.5) * static_cast<enzo::Real>(rd.dtheta);

  bool alive = true;
  int zero_hops = 0;

  while (alive) {
    if (cur_fid < 0 || cur_fid >= prm.total_grids)
      break;
    const RTDeviceGridCtx &ctx = d_grid_ctx[cur_fid];
    if (!ctx.is_local) {
      DevicePushPhotonSlot(remote_v, remote_cap, d_counters, kCntRemote, 2, r_phot, r_rad, s0, s1,
                           s2, r_ipix, r_lvl, kPhotonHI, r_energy, r_xsec_raw, r_col, r_sdiff,
                           r_edti, r_et, r_ct, r_ssid, cur_fid);
      break;
    }
    if (!ctx.valid)
      break;

    const DeviceDDALocResult loc =
        DeviceLocateInitialDDACellVal(ctx, s0, s1, s2, ux, uy, uz, dx_dir, dy_dir, dz_dir, r_rad);
    if (!loc.in_ghost) {
      if (ctx.parent_fid >= 0 && ++zero_hops <= 16) {
        cur_fid = ctx.parent_fid;
        continue;
      }
      break;
    }

    const std::int32_t init_cidx = loc.g0 + loc.g1 * ctx.offset[1] + loc.g2 * ctx.offset[2];
    const std::uint32_t an0 =
        static_cast<std::uint32_t>(ctx.GridEndIndex[0] - ctx.GridStartIndex[0] + 1);
    const std::uint32_t an1 =
        static_cast<std::uint32_t>(ctx.GridEndIndex[1] - ctx.GridStartIndex[1] + 1);
    const std::uint32_t an2 =
        static_cast<std::uint32_t>(ctx.GridEndIndex[2] - ctx.GridStartIndex[2] + 1);
    const bool init_out = (static_cast<std::uint32_t>(loc.g0 - ctx.GridStartIndex[0]) >= an0 ||
                           static_cast<std::uint32_t>(loc.g1 - ctx.GridStartIndex[1]) >= an1 ||
                           static_cast<std::uint32_t>(loc.g2 - ctx.GridStartIndex[2]) >= an2);
    if (ctx.all_self_marker == kSubgridMarkerUnknownLazy) {
      if (d_need_grid != nullptr) {
        d_need_grid[cur_fid] = 1;
      }
      DeviceAtomicFetchAddInt(&d_counters[kCntNeedGrid], 1);
      DevicePushPhotonSlot(nxt_v, next_cap, d_counters, kCntNext, 1, r_phot, r_rad, s0, s1, s2,
                           r_ipix, r_lvl, kPhotonHI, r_energy, r_xsec_raw, r_col, r_sdiff, r_edti,
                           r_et, r_ct, r_ssid, cur_fid);
      break;
    }

    const std::int32_t init_m = DeviceSubgridMarkerAt(ctx, cur_fid, init_cidx);
    if (init_out || init_m != cur_fid) {
      if (++zero_hops > 16)
        break;
      const RouteResult rt = DeviceRoutePatchVal(
          ctx, prm, cur_fid, loc.g0, loc.g1, loc.g2, ux, uy, uz, s0, s1, s2, r_rad,
          (ctx.periodic_allowed != 0 && init_m == cur_fid), enzo::Coord(0));
      if (!rt.alive)
        break;
      cur_fid = rt.next_fid;
      r_rad = rt.radius;
      s0 = rt.sx;
      s1 = rt.sy;
      s2 = rt.sz;
      continue;
    }

    if (ctx.d_baryon_slab == nullptr) {
      if (d_need_grid != nullptr) {
        d_need_grid[cur_fid] = 1;
      }
      DeviceAtomicFetchAddInt(&d_counters[kCntNeedGrid], 1);
      DevicePushPhotonSlot(nxt_v, next_cap, d_counters, kCntNext, 1, r_phot, r_rad, s0, s1, s2,
                           r_ipix, r_lvl, kPhotonHI, r_energy, r_xsec_raw, r_col, r_sdiff, r_edti,
                           r_et, r_ct, r_ssid, cur_fid);
      break;
    }

    if (d_grid_touched[cur_fid] == 0) {
      d_grid_touched[cur_fid] = 1;
    }

    // Scalar-register Amanatides-Woo 3D DDA state (active-relative voxel indices).
    DeviceDDAState dda = DeviceInitDDAStateVal(ctx, loc, dx_dir, dy_dir, dz_dir, iux, iuy, iuz, aux,
                                               auy, auz, s0, s1, s2, r_rad);
    dda.g0 -= ctx.GridStartIndex[0];
    dda.g1 -= ctx.GridStartIndex[1];
    dda.g2 -= ctx.GridStartIndex[2];

    const bool can_split = (r_lvl < kMaxHealpixLevel);
    const enzo::Coord s_split =
        can_split ? enzo::min(prm.SplitWithinRadius, static_cast<enzo::Coord>(ctx.dx0) *
                                                         prm.ray_table.split_unit_factor[r_lvl])
                  : HugeRayDist();
    const enzo::Real min_flux = (ctx.level >= 0 && ctx.level < MorayStepParams::kMaxMorayLevels &&
                                 prm.level_min_flux[ctx.level] > enzo::Real(0))
                                    ? prm.level_min_flux[ctx.level]
                                    : ctx.MinimumPhotonFlux;
    const enzo::Real min_flux_area_inv = static_cast<enzo::Real>(min_flux * ctx.Area_inv);

    enzo::Real *const slab = ctx.d_baryon_slab;
    const std::int64_t fs = ctx.field_stride;
    const enzo::Real *const f_hi = slab + static_cast<std::int64_t>(ctx.f_hi) * fs;
    enzo::Real *const dst_kph0 = slab + static_cast<std::int64_t>(ctx.f_kph0) * fs;
    enzo::Real *const dst_gamma = slab + static_cast<std::int64_t>(ctx.f_gamma) * fs;
    enzo::Real *const dst_rseg =
        (ctx.f_ray_seg >= 0) ? (slab + static_cast<std::int64_t>(ctx.f_ray_seg) * fs) : nullptr;
    unsigned long long steps_in_patch = 0ull;

    for (;;) {
      const bool oa =
          (static_cast<std::uint32_t>(dda.g0) >= an0 || static_cast<std::uint32_t>(dda.g1) >= an1 ||
           static_cast<std::uint32_t>(dda.g2) >= an2);
      const std::int32_t mf = oa ? -1 : DeviceSubgridMarkerAt(ctx, cur_fid, dda.cidx);
      if (oa || mf != cur_fid) {
        r_rad = dda.s_curr;
        const RouteResult rt = DeviceRoutePatchVal(
            ctx, prm, cur_fid, dda.g0 + ctx.GridStartIndex[0], dda.g1 + ctx.GridStartIndex[1],
            dda.g2 + ctx.GridStartIndex[2], ux, uy, uz, s0, s1, s2, r_rad,
            (oa && ctx.periodic_allowed != 0), CoordEps());
        if (!rt.alive) {
          alive = false;
        } else {
          cur_fid = rt.next_fid;
          r_rad = rt.radius;
          s0 = rt.sx;
          s1 = rt.sy;
          s2 = rt.sz;
        }
        break;
      }

      const enzo::Coord s_face = DeviceNextDDAFace(dda);
      if (can_split && s_face > s_split && s_face < prm.SplitWithinRadius) {
        DevicePushSplitChildren(nxt_v, next_cap, d_counters, r_phot, dda.s_curr, s0, s1, s2, r_ipix,
                                r_lvl, kPhotonHI, r_energy, r_xsec_raw, r_col, r_sdiff, r_edti,
                                r_et, r_ct, r_ssid, cur_fid);
        alive = false;
        break;
      }

      const enzo::Coord oldr = dda.s_curr;
      const enzo::Coord dr = s_face - oldr;
      if (dr > enzo::Coord(0.0)) {
        zero_hops = 0;
        const enzo::Coord ddr = enzo::min(dr, prm.LightSpeed * (prm.WalkEndTime - r_ct));
        const enzo::Coord cdt = ddr * prm.c_inv;

        const enzo::Real sf2 =
            prm.geo_correction
                ? DeviceEvalGeoCorrectionRel(ctx, dda.g0, dda.g1, dda.g2, oldr, ddr, s_face, s0, s1,
                                             s2, ux, uy, uz, half_dt, CoordEps())
                : enzo::Real(1.0);

        const DepositHIResult dep = DeviceDepositHIAndHeat(
            &dst_kph0[dda.cidx], &dst_gamma[dda.cidx], f_hi[dda.cidx],
            prm.ConvertToProperNumberDensity, ddr, sig0, r_phot, sf2, f1, ex0, prm.LengthUnits);
        const enzo::Coord dP = dep.dP;
        r_col += dep.dcol;

        if (prm.RadiativeTransferHIIRestrictedTimestep && r_col > min_tau_if &&
            ctx.d_ifront_mask != nullptr) {
          ctx.d_ifront_mask[dda.cidx] = 1;
        }
        if (dst_rseg != nullptr) {
          DeviceAtomicAdd(&dst_rseg[dda.cidx], enzo::Real(1.0));
        }
        steps_in_patch += 1ull;

        r_ct += cdt;
        r_phot -= static_cast<enzo::Real>(dP);
        dda.s_curr = oldr + ddr;

        const enzo::Real sa =
            static_cast<enzo::Real>(s_face * s_face * static_cast<enzo::Coord>(rd.omega));
        if (r_phot < min_flux_area_inv * sa || r_col > tau_del) {
          alive = false;
          break;
        }
        if (r_ct >= prm.WalkEndTime) {
          if (!prm.RadiativeTransferAdaptiveTimestep) {
            DevicePushPhotonSlot(finished_v, finished_cap, d_counters, kCntFinished, 6, r_phot,
                                 dda.s_curr, s0, s1, s2, r_ipix, r_lvl, kPhotonHI, r_energy,
                                 r_xsec_raw, r_col, r_sdiff, r_edti, r_et, r_ct, r_ssid, cur_fid);
          }
          alive = false;
          break;
        }
      }

      DeviceAdvanceDDA(dda, dx_dir, dy_dir, dz_dir, s_face);
    }
    if (steps_in_patch > 0ull && d_grid_ray_segments != nullptr) {
      DeviceAtomicAddU64(&d_grid_ray_segments[cur_fid], steps_in_patch);
    }
  }
}

struct RegridPixelEval {
  std::int32_t level = 0;
  std::int64_t ipix = 0;
  enzo::Coord px = enzo::Coord(0);
  enzo::Coord py = enzo::Coord(0);
  enzo::Coord pz = enzo::Coord(0);
};

// Map a re-centered ray displacement (length2, unit vector v) and target cell width dx_val
// (code length) to the canonical HEALPix level clamp [0, kMaxHealpixLevel] via
// 0.5 * log2((3/pi) * r^2 / dx^2), nested pixel ipix, and snapped ray endpoint (px, py, pz).
// Pure-value device/host inline helper returning RegridPixelEval by value.
ENZO_MORAY_INLINE RegridPixelEval DeviceEvalRegridPixelVal(const MorayStepParams &prm,
                                                           enzo::Coord sx, enzo::Coord sy,
                                                           enzo::Coord sz, enzo::Coord radius,
                                                           RtMathT length2, RtMathT vx, RtMathT vy,
                                                           RtMathT vz, enzo::Real dx_val) noexcept {
  RegridPixelEval ev;
  const RtMathT ln2_inv = RtMathT(1.0) / enzo::log(RtMathT(2.0));
  std::int32_t new_lvl = 0;
  if (length2 > RtMathT(0.0) && dx_val > enzo::Real(0.0)) {
    const RtMathT dx2_inv =
        RtMathT(1.0) / (static_cast<RtMathT>(dx_val) * static_cast<RtMathT>(dx_val));
    new_lvl = static_cast<std::int32_t>(
        RtMathT(0.5) * ln2_inv * enzo::log((RtMathT(3.0) / static_cast<RtMathT>(pi)) * length2 *
                                           dx2_inv));
    if (new_lvl < 0)
      new_lvl = 0;
    if (new_lvl > kMaxHealpixLevel)
      new_lvl = kMaxHealpixLevel;
  }
  ev.level = new_lvl;
  ev.ipix = Vec2PixNest64Inline(HealpixNside(new_lvl), vx, vy, vz);
  const RayDirData nrd = LookupRayDirDevice(prm.ray_table, ev.level, ev.ipix);
  ev.px = sx + nrd.u[0] * radius;
  ev.py = sy + nrd.u[1] * radius;
  ev.pz = sz + nrd.u[2] * radius;
  return ev;
}

// Re-center a paused ray onto its assigned super-source and select its destination grid.
ENZO_MORAY_INLINE RegridResult DeviceRegridPausedVal(
    const RTDeviceGridCtx &ctx, const RTDeviceGridCtx *d_all_grid_ctx, const MorayStepParams &prm,
    std::int32_t cur_fid, std::int32_t sid, enzo::Coord sx, enzo::Coord sy, enzo::Coord sz,
    enzo::Coord radius, RtMathT dvx, RtMathT dvy, RtMathT dvz) noexcept {
  RegridResult rr;
  if (sid < 0 || sid >= prm.ss_table.count || prm.ss_table.Valid == nullptr ||
      prm.ss_table.Valid[sid] == 0) {
    rr.err = 1;
    return rr;
  }

  const enzo::Real dx_inv =
      (ctx.dx0 > enzo::Real(0.0)) ? (enzo::Real(1.0) / ctx.dx0) : enzo::Real(1.0);
  const enzo::Coord ss_x = prm.ss_table.PosX[sid];
  const enzo::Coord ss_y = prm.ss_table.PosY[sid];
  const enzo::Coord ss_z = prm.ss_table.PosZ[sid];

  RtMathT vx =
      (static_cast<RtMathT>(sx) + static_cast<RtMathT>(radius) * dvx) - static_cast<RtMathT>(ss_x);
  RtMathT vy =
      (static_cast<RtMathT>(sy) + static_cast<RtMathT>(radius) * dvy) - static_cast<RtMathT>(ss_y);
  RtMathT vz =
      (static_cast<RtMathT>(sz) + static_cast<RtMathT>(radius) * dvz) - static_cast<RtMathT>(ss_z);

  rr.sx = ss_x;
  rr.sy = ss_y;
  rr.sz = ss_z;

  const RtMathT length2 = vx * vx + vy * vy + vz * vz;
  const RtMathT length_d = enzo::sqrt(length2);
  const RtMathT length_inv = (length_d > RtMathT(0.0)) ? (RtMathT(1.0) / length_d) : RtMathT(0.0);
  vx *= length_inv;
  vy *= length_inv;
  vz *= length_inv;

  rr.radius = static_cast<enzo::Coord>(length_d);
  rr.cur_time = prm.PhotonTime + rr.radius * prm.c_inv;

  const RegridPixelEval ev0 =
      DeviceEvalRegridPixelVal(prm, rr.sx, rr.sy, rr.sz, rr.radius, length2, vx, vy, vz, ctx.dx0);
  rr.level = ev0.level;
  rr.ipix = ev0.ipix;
  enzo::Coord npx = ev0.px;
  enzo::Coord npy = ev0.py;
  enzo::Coord npz = ev0.pz;

  const bool in_dom = (npx >= prm.DomainLeftEdge[0] && npx <= prm.DomainRightEdge[0] &&
                       npy >= prm.DomainLeftEdge[1] && npy <= prm.DomainRightEdge[1] &&
                       npz >= prm.DomainLeftEdge[2] && npz <= prm.DomainRightEdge[2]);
  if (!in_dom) {
    if (!prm.RadiativeTransferPeriodicBoundary) {
      return rr;
    }
    const enzo::Coord dxw = PeriodicDomainWrapDelta(npx, prm.DomainLeftEdge[0],
                                                    prm.DomainRightEdge[0], prm.DomainWidth[0]);
    const enzo::Coord dyw = PeriodicDomainWrapDelta(npy, prm.DomainLeftEdge[1],
                                                    prm.DomainRightEdge[1], prm.DomainWidth[1]);
    const enzo::Coord dzw = PeriodicDomainWrapDelta(npz, prm.DomainLeftEdge[2],
                                                    prm.DomainRightEdge[2], prm.DomainWidth[2]);
    npx += dxw;
    npy += dyw;
    npz += dzw;
    rr.sx += dxw;
    rr.sy += dyw;
    rr.sz += dzw;
  }

  const enzo::Coord idxc = static_cast<enzo::Coord>(dx_inv);
  const std::int32_t ix =
      ctx.GridStartIndex[0] +
      static_cast<std::int32_t>(RtFloor((npx - ctx.GridLeftEdge[0]) * idxc));
  const std::int32_t iy =
      ctx.GridStartIndex[1] +
      static_cast<std::int32_t>(RtFloor((npy - ctx.GridLeftEdge[1]) * idxc));
  const std::int32_t iz =
      ctx.GridStartIndex[2] +
      static_cast<std::int32_t>(RtFloor((npz - ctx.GridLeftEdge[2]) * idxc));
  const bool in_ghost = (ix >= 0 && ix < ctx.GridDimension[0] && iy >= 0 &&
                         iy < ctx.GridDimension[1] && iz >= 0 && iz < ctx.GridDimension[2]);
  const bool in_act = in_ghost && (ix >= ctx.GridStartIndex[0] && ix <= ctx.GridEndIndex[0] &&
                                   iy >= ctx.GridStartIndex[1] && iy <= ctx.GridEndIndex[1] &&
                                   iz >= ctx.GridStartIndex[2] && iz <= ctx.GridEndIndex[2]);

  std::int32_t dst_fid = -1;
  if (in_ghost) {
    const std::int32_t cidx = ix + iy * ctx.offset[1] + iz * ctx.offset[2];
    const std::int32_t mf = DeviceSubgridMarkerAt(ctx, cur_fid, cidx);
    if (in_act) {
      if (mf >= 0) {
        dst_fid = mf;
      } else if (ctx.parent_fid >= 0) {
        dst_fid = ctx.parent_fid;
      } else {
        return rr;
      }
    } else {
      if (mf >= 0 && (mf != cur_fid || ctx.parent_fid < 0)) {
        dst_fid = mf;
      } else if (ctx.parent_fid >= 0) {
        dst_fid = ctx.parent_fid;
      } else {
        return rr;
      }
    }
  } else {
    if (ctx.parent_fid >= 0) {
      dst_fid = ctx.parent_fid;
    } else if (prm.RadiativeTransferPeriodicBoundary && prm.total_grids == 1) {
      dst_fid = cur_fid;
    } else {
      return rr;
    }
  }

  if (d_all_grid_ctx != nullptr && dst_fid >= 0 && dst_fid < prm.total_grids &&
      dst_fid != cur_fid) {
    const enzo::Real dst_dx0 = d_all_grid_ctx[dst_fid].dx0;
    if (dst_dx0 > enzo::Real(0.0) && enzo::abs(dst_dx0 - ctx.dx0) > enzo::Real(1.0e-6) * ctx.dx0) {
      const RegridPixelEval ev1 = DeviceEvalRegridPixelVal(prm, rr.sx, rr.sy, rr.sz, rr.radius,
                                                           length2, vx, vy, vz, dst_dx0);
      bool revert_to_cur = false;
      if (dst_dx0 > ctx.dx0) {
        const std::int32_t cx =
            ctx.GridStartIndex[0] +
            static_cast<std::int32_t>(RtFloor((ev1.px - ctx.GridLeftEdge[0]) * idxc));
        const std::int32_t cy =
            ctx.GridStartIndex[1] +
            static_cast<std::int32_t>(RtFloor((ev1.py - ctx.GridLeftEdge[1]) * idxc));
        const std::int32_t cz =
            ctx.GridStartIndex[2] +
            static_cast<std::int32_t>(RtFloor((ev1.pz - ctx.GridLeftEdge[2]) * idxc));
        if (cx >= ctx.GridStartIndex[0] && cx <= ctx.GridEndIndex[0] &&
            cy >= ctx.GridStartIndex[1] && cy <= ctx.GridEndIndex[1] &&
            cz >= ctx.GridStartIndex[2] && cz <= ctx.GridEndIndex[2]) {
          const std::int32_t ccidx = cx + cy * ctx.offset[1] + cz * ctx.offset[2];
          if (DeviceSubgridMarkerAt(ctx, cur_fid, ccidx) == cur_fid) {
            revert_to_cur = true;
          }
        }
      }
      if (revert_to_cur) {
        dst_fid = cur_fid;
      } else {
        rr.level = ev1.level;
        rr.ipix = ev1.ipix;
      }
    }
  }

  if (dst_fid < 0) {
    return rr;
  }
  rr.dst_fid = dst_fid;
  rr.alive = true;
  return rr;
}

// Single-grid overload of DeviceRegridPausedVal without cross-grid dx0 lookup (unit tests).
ENZO_MORAY_INLINE RegridResult DeviceRegridPausedVal(const RTDeviceGridCtx &ctx,
                                                     const MorayStepParams &prm,
                                                     std::int32_t cur_fid, std::int32_t sid,
                                                     enzo::Coord sx, enzo::Coord sy, enzo::Coord sz,
                                                     enzo::Coord radius, RtMathT dvx, RtMathT dvy,
                                                     RtMathT dvz) noexcept {
  return DeviceRegridPausedVal(ctx, nullptr, prm, cur_fid, sid, sx, sy, sz, radius, dvx, dvy, dvz);
}

// Single-source multi-species ionizing (HI, HeI, HeII) Moray wavefront ray walk supporting
// source clustering (deferred SingleRankAdaptive or inline regridding), radiation pressure,
// I-front flagging, lazy grid-slab deferral, and optional ray-segment tracking.
// Shared verbatim across OpenMP CPU/GPU (`RunMorayWavefrontGeneralDeviceImpl<true, ...>`)
// and offline GPU Command Graph kernels (`EnzoGraphKernels_Moray_Impl.h`).
template <bool SingleRankAdaptive, bool TrackRaySegs, bool MultiRankAdaptive = false>
ENZO_MORAY_INLINE void MorayWalkSingleRayIonizing(
    const MorayStepParams *ENZO_MORAY_RESTRICT d_prm,
    const RTDeviceGridCtx *ENZO_MORAY_RESTRICT d_grid_ctx, std::int32_t ri,
    const PhotonSoAConstView &cur_v, const PhotonSoAView &nxt_v, std::int32_t next_cap,
    const PhotonSoAView &remote_v, std::int32_t remote_cap, const PhotonSoAView &finished_v,
    std::int32_t finished_cap, const PhotonSoAView &paused_v, std::int32_t paused_cap,
    std::int32_t *ENZO_MORAY_RESTRICT d_counters, std::uint8_t *ENZO_MORAY_RESTRICT d_grid_touched,
    std::uint8_t *ENZO_MORAY_RESTRICT d_need_grid,
    [[maybe_unused]] unsigned long long *ENZO_MORAY_RESTRICT d_grid_ray_segments,
    [[maybe_unused]] std::int32_t *ENZO_MORAY_RESTRICT d_peer_send_cnt = nullptr,
    [[maybe_unused]] std::int32_t inline_peer_count = 0) noexcept {
  const MorayStepParams &prm = *d_prm;
  const std::size_t ridx = static_cast<std::size_t>(ri);
  enzo::Real r_phot = cur_v.Photons[ridx];
  enzo::Coord r_ct = cur_v.CurrentTime[ridx];
  if (r_ct >= prm.TransportEndTime || r_phot <= enzo::Real(0.0)) {
    if constexpr (!SingleRankAdaptive && !MultiRankAdaptive) {
      if (r_ct >= prm.TransportEndTime && r_phot > enzo::Real(0.0) &&
          !prm.RadiativeTransferAdaptiveTimestep) {
        DevicePushPhotonSlot(
            finished_v, finished_cap, d_counters, kCntFinished, 6, r_phot, cur_v.Radius[ridx],
            cur_v.SourcePositionX[ridx], cur_v.SourcePositionY[ridx], cur_v.SourcePositionZ[ridx],
            cur_v.ipix[ridx], cur_v.level[ridx], cur_v.Type[ridx], cur_v.Energy[ridx],
            cur_v.CrossSection[ridx], cur_v.ColumnDensity[ridx], cur_v.SourcePositionDiff[ridx],
            cur_v.EmissionTimeInterval[ridx], cur_v.EmissionTime[ridx], r_ct,
            cur_v.SuperSourceID[ridx], cur_v.GridFlatID[ridx]);
      }
    }
    return;
  }

  enzo::Coord r_rad = cur_v.Radius[ridx];
  enzo::Coord s0 = cur_v.SourcePositionX[ridx];
  enzo::Coord s1 = cur_v.SourcePositionY[ridx];
  enzo::Coord s2 = cur_v.SourcePositionZ[ridx];
  const std::int32_t r_lvl = cur_v.level[ridx];
  const std::int32_t type = cur_v.Type[ridx];
  const enzo::Real r_energy_init = cur_v.Energy[ridx];
  const RtMathT r_xsec_init = RtSlotToMath(cur_v.CrossSection[ridx]);
  enzo::Real r_col = cur_v.ColumnDensity[ridx];
  const enzo::Coord r_edti_init = cur_v.EmissionTimeInterval[ridx];
  const std::int32_t r_ssid_init = cur_v.SuperSourceID[ridx];
  std::int32_t cur_fid = cur_v.GridFlatID[ridx];

  const RayDirData rd = LookupRayDirDevice(prm.ray_table, r_lvl, cur_v.ipix[ridx]);
  const enzo::Coord ux = rd.u[0], uy = rd.u[1], uz = rd.u[2];
  const std::uint32_t meta_pack = static_cast<std::uint32_t>(rd.dir[0] + 1) |
                                  (static_cast<std::uint32_t>(rd.dir[1] + 1) << 2) |
                                  (static_cast<std::uint32_t>(rd.dir[2] + 1) << 4) |
                                  (static_cast<std::uint32_t>(r_lvl & 31) << 6) |
                                  (static_cast<std::uint32_t>(type & 15) << 11);
  const enzo::Real r_omega = static_cast<enzo::Real>(rd.omega);

  enzo::Coord PauseRadius = HugeRayDist();
  if (prm.RadiativeTransferSourceClustering) {
    if (r_ssid_init >= 0 && r_ssid_init < prm.ss_table.count && prm.ss_table.Valid != nullptr &&
        prm.ss_table.Valid[r_ssid_init] != 0) {
      const enzo::Coord r_merge =
          prm.RadiativeTransferPhotonMergeRadius *
          static_cast<enzo::Coord>(prm.ss_table.ClusteringRadius[r_ssid_init]);
      const enzo::Coord d0 = s0 - prm.ss_table.PosX[r_ssid_init];
      const enzo::Coord d1 = s1 - prm.ss_table.PosY[r_ssid_init];
      const enzo::Coord d2 = s2 - prm.ss_table.PosZ[r_ssid_init];
      const enzo::Coord d2_ss = d0 * d0 + d1 * d1 + d2 * d2;
      const enzo::Coord u_dot_d = static_cast<enzo::Coord>(rd.dir_vec[0]) * d0 +
                                  static_cast<enzo::Coord>(rd.dir_vec[1]) * d1 +
                                  static_cast<enzo::Coord>(rd.dir_vec[2]) * d2;
      const enzo::Coord disc = u_dot_d * u_dot_d - d2_ss + r_merge * r_merge;
      if (disc >= enzo::Coord(0.0)) {
        const enzo::Coord sqrt_term = RtSqrt(disc);
        PauseRadius = (sqrt_term > u_dot_d) ? (-u_dot_d + sqrt_term) : (-u_dot_d - sqrt_term);
        if (PauseRadius < enzo::Coord(0.0))
          PauseRadius = HugeRayDist();
      }
    }
  }

  enzo::Real sig0 = enzo::Real(0), sig1 = enzo::Real(0), sig2 = enzo::Real(0);
  enzo::Real min_tau_if = enzo::Real(1.0e30), tau_del = enzo::Real(1.0e30);
  const RtMathT inv_xsec_init = RtRcp(r_xsec_init);
  if (type == kPhotonHI) {
    sig0 = static_cast<enzo::Real>(static_cast<enzo::Coord>(r_xsec_init) * prm.LengthUnits);
    min_tau_if = static_cast<enzo::Real>(static_cast<RtMathT>(kMinTauIfront) * inv_xsec_init);
    tau_del = static_cast<enzo::Real>(static_cast<RtMathT>(kTauDeletePhoton) * inv_xsec_init);
  } else if (type == kPhotonHeI) {
    sig0 = static_cast<enzo::Real>(FindCrossSectionInline(0, r_energy_init) * prm.LengthUnits);
    sig1 = static_cast<enzo::Real>(static_cast<enzo::Coord>(r_xsec_init) * prm.LengthUnits);
    tau_del = static_cast<enzo::Real>(static_cast<RtMathT>(kTauDeletePhoton) * inv_xsec_init);
  } else if (type == kPhotonHeII) {
    sig0 = static_cast<enzo::Real>(FindCrossSectionInline(0, r_energy_init) * prm.LengthUnits);
    sig1 = static_cast<enzo::Real>(FindCrossSectionInline(1, r_energy_init) * prm.LengthUnits);
    sig2 = static_cast<enzo::Real>(static_cast<enzo::Coord>(r_xsec_init) * prm.LengthUnits);
    tau_del = static_cast<enzo::Real>(static_cast<RtMathT>(kTauDeletePhoton) * inv_xsec_init);
  } else {
    DeviceAtomicWriteInt(&d_counters[kCntErr], 1);
    return;
  }

  const enzo::Coord f1_c = RtRcp(r_edti_init);
  const enzo::Real f1 = static_cast<enzo::Real>(f1_c);
  const enzo::Real ex0 = static_cast<enzo::Real>(f1_c * (r_energy_init - kEnergyThresholds[0]));

  enzo::Real flux_floor = enzo::Real(0.0);
  if (prm.RadiationFieldType > 0 && prm.RadiativeTransferSourceClustering > 0 &&
      type >= kPhotonHI && type <= kPhotonHeII) {
    enzo::Real bg = enzo::Real(0.0);
    enzo::Real sig_type = enzo::Real(0.0);
    if (type == kPhotonHI) {
      bg = prm.kphHI_bg;
      sig_type = sig0;
    } else if (type == kPhotonHeI) {
      bg = prm.kphHeI_bg;
      sig_type = sig1;
    } else if (type == kPhotonHeII) {
      bg = prm.kphHeII_bg;
      sig_type = sig2;
    }
    if (sig_type > enzo::Real(0.0) && bg > enzo::Real(0.0)) {
      flux_floor =
          static_cast<enzo::Real>(static_cast<RtMathT>(prm.dtPhoton) *
                                  static_cast<RtMathT>(prm.RadiativeTransferFluxBackgroundLimit) *
                                  RtDiv(static_cast<RtMathT>(bg), static_cast<RtMathT>(sig_type)));
    }
  }

  const enzo::Real half_dt = enzo::Real(0.5) * static_cast<enzo::Real>(rd.dtheta);
  const enzo::Real col_unit =
      prm.ConvertToProperNumberDensity * static_cast<enzo::Real>(prm.LengthUnits);
  // Pre-fold ConvertToProperNumberDensity into cross-sections in-place (after flux_floor).
  sig0 *= prm.ConvertToProperNumberDensity;
  sig1 *= enzo::Real(0.25) * prm.ConvertToProperNumberDensity;
  sig2 *= enzo::Real(0.25) * prm.ConvertToProperNumberDensity;
  bool alive = true;
  int zero_hops = 0;
  int exit_code = 0;

  while (alive) {
    if (cur_fid < 0 || cur_fid >= prm.total_grids)
      break;
    const RTDeviceGridCtx &ctx = d_grid_ctx[cur_fid];
    if (!ctx.is_local) {
      if constexpr (!SingleRankAdaptive) {
        exit_code = 4;
      }
      break;
    }
    if (!ctx.valid)
      break;

    const std::int32_t dx_dir = static_cast<std::int32_t>(meta_pack & 3u) - 1;
    const std::int32_t dy_dir = static_cast<std::int32_t>((meta_pack >> 2) & 3u) - 1;
    const std::int32_t dz_dir = static_cast<std::int32_t>((meta_pack >> 4) & 3u) - 1;
    const std::int32_t r_lvl_u = static_cast<std::int32_t>((meta_pack >> 6) & 31u);
    const std::int32_t type_u = static_cast<std::int32_t>((meta_pack >> 11) & 15u);

    const DeviceDDALocResult loc =
        DeviceLocateInitialDDACellVal(ctx, s0, s1, s2, ux, uy, uz, dx_dir, dy_dir, dz_dir, r_rad);
    if (!loc.in_ghost) {
      if (ctx.parent_fid >= 0 && ++zero_hops <= 16) {
        cur_fid = ctx.parent_fid;
        continue;
      }
      break;
    }

    const std::int32_t init_cidx = loc.g0 + loc.g1 * ctx.offset[1] + loc.g2 * ctx.offset[2];
    const std::uint32_t an0 =
        static_cast<std::uint32_t>(ctx.GridEndIndex[0] - ctx.GridStartIndex[0] + 1);
    const std::uint32_t an1 =
        static_cast<std::uint32_t>(ctx.GridEndIndex[1] - ctx.GridStartIndex[1] + 1);
    const std::uint32_t an2 =
        static_cast<std::uint32_t>(ctx.GridEndIndex[2] - ctx.GridStartIndex[2] + 1);
    const bool init_out = (static_cast<std::uint32_t>(loc.g0 - ctx.GridStartIndex[0]) >= an0 ||
                           static_cast<std::uint32_t>(loc.g1 - ctx.GridStartIndex[1]) >= an1 ||
                           static_cast<std::uint32_t>(loc.g2 - ctx.GridStartIndex[2]) >= an2);
    if (ctx.all_self_marker == kSubgridMarkerUnknownLazy) {
      if (d_need_grid != nullptr) {
        d_need_grid[cur_fid] = 1;
      }
      DeviceAtomicFetchAddInt(&d_counters[kCntNeedGrid], 1);
      exit_code = 1;
      break;
    }

    bool need_route = false;
    std::int32_t route_g0 = loc.g0, route_g1 = loc.g1, route_g2 = loc.g2;
    bool route_per_sc = false;
    enzo::Coord route_eps = enzo::Coord(0);

    const std::int32_t init_m = DeviceSubgridMarkerAt(ctx, cur_fid, init_cidx);
    if (init_out || init_m != cur_fid) {
      if (++zero_hops > 16)
        break;
      need_route = true;
      route_per_sc = (ctx.periodic_allowed != 0 && init_m == cur_fid);
      route_eps = enzo::Coord(0);
    } else {
      if (ctx.d_baryon_slab == nullptr) {
        if (d_need_grid != nullptr) {
          d_need_grid[cur_fid] = 1;
        }
        DeviceAtomicFetchAddInt(&d_counters[kCntNeedGrid], 1);
        exit_code = 1;
        break;
      }

      if (d_grid_touched[cur_fid] == 0) {
        d_grid_touched[cur_fid] = 1;
      }

      enzo::Coord p_iux, p_iuy, p_iuz;
      if (r_lvl_u >= 0 && r_lvl_u <= kMaxCachedHealpixLevel && prm.ray_table.entries != nullptr) {
        const CachedRayDir &ce =
            prm.ray_table.entries[prm.ray_table.level_offset[r_lvl_u] +
                                  static_cast<std::size_t>(cur_v.ipix[ridx])];
        p_iux = ce.inv_u[0];
        p_iuy = ce.inv_u[1];
        p_iuz = ce.inv_u[2];
      } else {
        p_iux = (dx_dir != 0) ? RtRcp(ux) : enzo::Coord(0.0);
        p_iuy = (dy_dir != 0) ? RtRcp(uy) : enzo::Coord(0.0);
        p_iuz = (dz_dir != 0) ? RtRcp(uz) : enzo::Coord(0.0);
      }
      const enzo::Coord p_aux = (dx_dir > 0) ? p_iux : -p_iux;
      const enzo::Coord p_auy = (dy_dir > 0) ? p_iuy : -p_iuy;
      const enzo::Coord p_auz = (dz_dir > 0) ? p_iuz : -p_iuz;

      // Patch-local `DdaT` (`float` when Real=32-bit, `double` when Real=64-bit) Amanatides-Woo
      // 3D DDA state shifted to patch-entry origin `r_rad`: keeps full 24-bit precision relative
      // to cell width `dx` across any AMR patch (<= 128 cells), cuts inner-loop live FP64 state
      // to ZERO, and eliminates all per-cell FP64 arithmetic & ctx.GridLeftEdge/dx/dxhalf loads!
      using DdaT = enzo::Real;
      constexpr DdaT kHugeDda = (sizeof(DdaT) == 4) ? DdaT(1.0e30) : DdaT(1.0e30);
      auto clamp_dda = [](enzo::Coord v) noexcept -> DdaT {
        return (v >= enzo::Coord(1.0e30)) ? kHugeDda : static_cast<DdaT>(v);
      };
      const enzo::Coord rx0 = s0 + r_rad * ux;
      const enzo::Coord ry0 = s1 + r_rad * uy;
      const enzo::Coord rz0 = s2 + r_rad * uz;

      std::int32_t g0 = loc.g0 - ctx.GridStartIndex[0];
      std::int32_t g1 = loc.g1 - ctx.GridStartIndex[1];
      std::int32_t g2 = loc.g2 - ctx.GridStartIndex[2];
      std::int32_t cidx = loc.g0 + loc.g1 * ctx.offset[1] + loc.g2 * ctx.offset[2];
      const std::int32_t sc1 = dy_dir * ctx.offset[1];
      const std::int32_t sc2 = dz_dir * ctx.offset[2];

      DdaT tm0 = kHugeDda, tm1 = kHugeDda, tm2 = kHugeDda;
      DdaT td0 = kHugeDda, td1 = kHugeDda, td2 = kHugeDda;
      if (dx_dir != 0) {
        const enzo::Coord tr =
            ((loc.cl0 + ((dx_dir > 0) ? ctx.dx[0] : enzo::Coord(0))) - rx0) * p_iux;
        tm0 = (tr > enzo::Coord(0)) ? static_cast<DdaT>(tr) : DdaT(0);
        td0 = static_cast<DdaT>(ctx.dx[0] * p_aux);
      }
      if (dy_dir != 0) {
        const enzo::Coord tr =
            ((loc.cl1 + ((dy_dir > 0) ? ctx.dx[1] : enzo::Coord(0))) - ry0) * p_iuy;
        tm1 = (tr > enzo::Coord(0)) ? static_cast<DdaT>(tr) : DdaT(0);
        td1 = static_cast<DdaT>(ctx.dx[1] * p_auy);
      }
      if (dz_dir != 0) {
        const enzo::Coord tr =
            ((loc.cl2 + ((dz_dir > 0) ? ctx.dx[2] : enzo::Coord(0))) - rz0) * p_iuz;
        tm2 = (tr > enzo::Coord(0)) ? static_cast<DdaT>(tr) : DdaT(0);
        td2 = static_cast<DdaT>(ctx.dx[2] * p_auz);
      }
      const enzo::Coord dxmin = enzo::min(ctx.dx[0], enzo::min(ctx.dx[1], ctx.dx[2]));
      const DdaT eps_tie = (sizeof(DdaT) == 4)
                               ? enzo::max(static_cast<DdaT>(RelTol() * dxmin),
                                           DdaT(1.0e-5) * static_cast<DdaT>(dxmin))
                               : static_cast<DdaT>(RelTol() * dxmin);

      const DdaT dx0_r = static_cast<DdaT>(ctx.dx[0]);
      const DdaT dx1_r = static_cast<DdaT>(ctx.dx[1]);
      const DdaT dx2_r = static_cast<DdaT>(ctx.dx[2]);
      DdaT c_rel0 = static_cast<DdaT>(rx0 - (ctx.GridLeftEdge[0] + ctx.dxhalf[0])) -
                    static_cast<DdaT>(g0) * dx0_r;
      DdaT c_rel1 = static_cast<DdaT>(ry0 - (ctx.GridLeftEdge[1] + ctx.dxhalf[1])) -
                    static_cast<DdaT>(g1) * dx1_r;
      DdaT c_rel2 = static_cast<DdaT>(rz0 - (ctx.GridLeftEdge[2] + ctx.dxhalf[2])) -
                    static_cast<DdaT>(g2) * dx2_r;
      const DdaT sdx0 = static_cast<DdaT>(dx_dir) * dx0_r;
      const DdaT sdx1 = static_cast<DdaT>(dy_dir) * dx1_r;
      const DdaT sdx2 = static_cast<DdaT>(dz_dir) * dx2_r;
      const DdaT ux_r = static_cast<DdaT>(ux);
      const DdaT uy_r = static_cast<DdaT>(uy);
      const DdaT uz_r = static_cast<DdaT>(uz);
      const DdaT r_rad_r = static_cast<DdaT>(r_rad);
      const enzo::Real dxhalf0_r = ctx.dxhalf0;

      const enzo::Coord s_split_raw =
          (r_lvl_u < kMaxHealpixLevel)
              ? (static_cast<enzo::Coord>(ctx.dx0) * prm.ray_table.split_unit_factor[r_lvl_u])
              : HugeRayDist();
      const enzo::Coord s_split_eff =
          (r_lvl_u < kMaxHealpixLevel && s_split_raw < prm.SplitWithinRadius) ? s_split_raw
                                                                               : HugeRayDist();
      const DdaT s_split_loc = clamp_dda(s_split_eff - r_rad);
      const DdaT s_max_split_loc = clamp_dda(prm.SplitWithinRadius - r_rad);
      const DdaT s_pause_loc = clamp_dda(PauseRadius - r_rad);
      const DdaT s_time_loc =
          clamp_dda(static_cast<enzo::Coord>(prm.LightSpeed) * (prm.WalkEndTime - r_ct));

      const enzo::Real min_flux =
          (ctx.level >= 0 && ctx.level < MorayStepParams::kMaxMorayLevels &&
           prm.level_min_flux[ctx.level] > enzo::Real(0))
              ? prm.level_min_flux[ctx.level]
              : ctx.MinimumPhotonFlux;
      const enzo::Real min_flux_area_inv = static_cast<enzo::Real>(min_flux * ctx.Area_inv);
      const enzo::Real eff_flux_omega =
          ((prm.RadiationFieldType > 0 && prm.RadiativeTransferSourceClustering > 0)
               ? enzo::max(min_flux_area_inv, flux_floor)
               : min_flux_area_inv) *
          r_omega;
      const enzo::Real rp_scale_f =
          prm.RadiationPressure
              ? static_cast<enzo::Real>(
                    static_cast<RtMathT>(erg_eV) * static_cast<RtMathT>(f1) *
                    static_cast<RtMathT>(ctx.Volume_inv) *
                    static_cast<RtMathT>(prm.RadiationPressureScale) *
                    static_cast<RtMathT>(cur_v.Energy[ridx]) *
                    RtRcp(static_cast<RtMathT>(RtSlotToMath(prm.rp_unit_denom))))
              : enzo::Real(0.0);

      enzo::Real *ENZO_MORAY_RESTRICT const slab = ctx.d_baryon_slab;
      const std::uint32_t fs32 = static_cast<std::uint32_t>(ctx.field_stride);
      const std::int32_t *ENZO_MORAY_RESTRICT const sub_mk =
          (ctx.all_self_marker == kSubgridMarkerAllSelf) ? nullptr : ctx.d_subgrid_marker;
      std::uint8_t *ENZO_MORAY_RESTRICT const ifront_p = ctx.d_ifront_mask;
      const std::uint32_t patch_flags =
          (prm.geo_correction != 0 ? 1u : 0u) |
          ((prm.RadiativeTransferHIIRestrictedTimestep != 0 && type_u == kPhotonHI &&
            ifront_p != nullptr)
               ? 2u
               : 0u) |
          ((prm.RadiationPressure != 0 && ctx.f_rpres0 >= 0) ? 4u : 0u) |
          ((ctx.f_ray_seg >= 0) ? 8u : 0u);
      const enzo::Real sdiff_r = ((patch_flags & 4u) != 0u && prm.has_source_radius != 0)
                                     ? cur_v.SourcePositionDiff[ridx]
                                     : enzo::Real(-1.0e30);
      auto field_base = [slab, fs32](std::int16_t f) noexcept -> enzo::Real * {
        return slab + static_cast<std::uint64_t>(static_cast<std::uint32_t>(f)) * fs32;
      };
      const enzo::Real *ENZO_MORAY_RESTRICT const p_hi = field_base(ctx.f_hi);
      enzo::Real *ENZO_MORAY_RESTRICT const p_kph0 = field_base(ctx.f_kph0);
      enzo::Real *ENZO_MORAY_RESTRICT const p_gamma = field_base(ctx.f_gamma);
      const enzo::Real *ENZO_MORAY_RESTRICT const p_hei =
          (type_u != kPhotonHI && ctx.f_hei >= 0) ? field_base(ctx.f_hei) : nullptr;
      enzo::Real *ENZO_MORAY_RESTRICT const p_kph1 =
          (type_u != kPhotonHI && ctx.f_kph1 >= 0) ? field_base(ctx.f_kph1) : nullptr;
      const enzo::Real *ENZO_MORAY_RESTRICT const p_heii =
          (type_u == kPhotonHeII && ctx.f_heii >= 0) ? field_base(ctx.f_heii) : nullptr;
      enzo::Real *ENZO_MORAY_RESTRICT const p_kph2 =
          (type_u == kPhotonHeII && ctx.f_kph2 >= 0) ? field_base(ctx.f_kph2) : nullptr;
      const enzo::Real *ENZO_MORAY_RESTRICT const p_dens =
          ((patch_flags & 4u) != 0u) ? field_base(ctx.f_dens) : nullptr;
      enzo::Real *ENZO_MORAY_RESTRICT const p_rp0 =
          ((patch_flags & 4u) != 0u) ? field_base(ctx.f_rpres0) : nullptr;
      enzo::Real *ENZO_MORAY_RESTRICT const p_rp1 =
          ((patch_flags & 4u) != 0u) ? field_base(ctx.f_rpres1) : nullptr;
      enzo::Real *ENZO_MORAY_RESTRICT const p_rp2 =
          ((patch_flags & 4u) != 0u) ? field_base(ctx.f_rpres2) : nullptr;
      auto field_cell = [slab, fs32](std::int16_t f, std::int32_t ci) noexcept -> enzo::Real * {
        return slab +
               (static_cast<std::uint64_t>(static_cast<std::uint32_t>(f)) * fs32 +
                static_cast<std::uint32_t>(ci));
      };

      DdaT s_loc = DdaT(0);
      [[maybe_unused]] std::uint32_t steps_in_patch = 0u;

      for (;;) {
        const bool oa = (static_cast<std::uint32_t>(g0) >= an0 ||
                         static_cast<std::uint32_t>(g1) >= an1 ||
                         static_cast<std::uint32_t>(g2) >= an2);
        if (oa) {
          r_rad += static_cast<enzo::Coord>(s_loc);
          r_ct += static_cast<enzo::Coord>(s_loc) * static_cast<enzo::Coord>(prm.c_inv);
          route_g0 = g0 + ctx.GridStartIndex[0];
          route_g1 = g1 + ctx.GridStartIndex[1];
          route_g2 = g2 + ctx.GridStartIndex[2];
          route_per_sc = (ctx.periodic_allowed != 0);
          route_eps = CoordEps();
          need_route = true;
          break;
        }
        // Issue SubgridMarker check and all read-only cell baryon loads in parallel
        // (cidx is strictly in-bounds since !oa), collapsing 5 serialized HBM3/L2
        // round-trips (sub_mk -> hi -> hei -> heii -> dens) into 1 parallel RTT!
        const std::int32_t mf = (sub_mk != nullptr) ? DeviceLoadRO(&sub_mk[cidx]) : cur_fid;
        const enzo::Real hi_v = DeviceLoadRO(&p_hi[cidx]);
        const enzo::Real hei_v = (p_hei != nullptr) ? DeviceLoadRO(&p_hei[cidx]) : enzo::Real(0);
        const enzo::Real heii_v = (p_heii != nullptr) ? DeviceLoadRO(&p_heii[cidx]) : enzo::Real(0);
        const enzo::Real dens_v = (p_dens != nullptr) ? DeviceLoadRO(&p_dens[cidx]) : enzo::Real(1);
        if (mf != cur_fid) {
          r_rad += static_cast<enzo::Coord>(s_loc);
          r_ct += static_cast<enzo::Coord>(s_loc) * static_cast<enzo::Coord>(prm.c_inv);
          route_g0 = g0 + ctx.GridStartIndex[0];
          route_g1 = g1 + ctx.GridStartIndex[1];
          route_g2 = g2 + ctx.GridStartIndex[2];
          route_per_sc = false;
          route_eps = CoordEps();
          need_route = true;
          break;
        }

        const DdaT s_face = enzo::min(tm0, enzo::min(tm1, tm2));
        if (s_face > s_split_loc && s_face < s_max_split_loc) {
          r_rad += static_cast<enzo::Coord>(s_loc);
          r_ct += static_cast<enzo::Coord>(s_loc) * static_cast<enzo::Coord>(prm.c_inv);
          exit_code = 2;
          alive = false;
          break;
        }

        const DdaT oldr = s_loc;
        const DdaT dr = s_face - oldr;
        if (dr > DdaT(0.0)) {
          zero_hops = 0;
          DdaT ddr = enzo::min(dr, s_time_loc - oldr);
          bool PauseMe = false;

          if (oldr + ddr > s_pause_loc) {
            ddr = enzo::max(s_pause_loc - oldr, ddr * static_cast<DdaT>(CoordEps()));
            PauseMe = true;
          }

          enzo::Real sf2 = enzo::Real(1.0);
          if ((patch_flags & 1u) != 0u) {
            const DdaT mid = oldr + DdaT(0.5) * ddr;
            const DdaT m0 = enzo::abs(c_rel0 + mid * ux_r);
            const DdaT m1 = enzo::abs(c_rel1 + mid * uy_r);
            const DdaT m2 = enzo::abs(c_rel2 + mid * uz_r);
            const enzo::Real em = dxhalf0_r - enzo::max(m0, enzo::max(m1, m2));
            const enzo::Real hc =
                half_dt * enzo::max(r_rad_r + s_face, static_cast<DdaT>(CoordEps()));
            if (em < hc) {
              const enzo::Real sf = enzo::Real(0.5) + enzo::Real(0.5) * FastDivReal(em, hc);
              sf2 = sf * sf;
            }
          }

          // Unified HI + optional HeI/HeII deposition (lockstep across mixed warps).
          const enzo::Real ddr_t = static_cast<enzo::Real>(ddr);
          const enzo::Real tau0 = hi_v * ddr_t * sig0;
          const enzo::Real dPi0 = DeviceAttenuatePhotons(r_phot, tau0);
          const enzo::Real dP10 = dPi0 * sf2;
          DeviceAtomicAdd(&p_kph0[cidx], dP10 * f1);
          enzo::Real dg_sum = dP10 * ex0;
          enzo::Real dP = dPi0;
          enzo::Real col_spec = hi_v;
          if (p_hei != nullptr && tau0 <= kTauThickLimit) {
            col_spec = enzo::Real(0.25) * hei_v;
            const enzo::Real tau1 = hei_v * ddr_t * sig1;
            const enzo::Real dPi1 = DeviceAttenuatePhotons(r_phot, tau1);
            const enzo::Real dP11 = dPi1 * sf2;
            if (p_kph1 != nullptr) {
              DeviceAtomicAdd(&p_kph1[cidx], dP11 * f1);
            }
            const enzo::Real ex1_v =
                ex0 - f1 * static_cast<enzo::Real>(kEnergyThresholds[1] - kEnergyThresholds[0]);
            dg_sum += dP11 * ex1_v;
            dP += dPi1;
            if (p_heii != nullptr && tau1 <= kTauThickLimit) {
              col_spec = enzo::Real(0.25) * heii_v;
              const enzo::Real tau2 = heii_v * ddr_t * sig2;
              const enzo::Real dPi2 = DeviceAttenuatePhotons(r_phot, tau2);
              const enzo::Real dP12 = dPi2 * sf2;
              if (p_kph2 != nullptr) {
                DeviceAtomicAdd(&p_kph2[cidx], dP12 * f1);
              }
              const enzo::Real ex2_v =
                  ex0 - f1 * static_cast<enzo::Real>(kEnergyThresholds[2] - kEnergyThresholds[0]);
              dg_sum += dP12 * ex2_v;
              dP += dPi2;
            }
          }
          DeviceAtomicAdd(&p_gamma[cidx], dg_sum);
          r_col += col_spec * ddr_t * col_unit;

          if ((patch_flags & 2u) != 0u && r_col > min_tau_if && ifront_p[cidx] == 0) {
            ifront_p[cidx] = 1;
          }

          if ((patch_flags & 4u) != 0u && dP > enzo::Real(0.0) && (r_rad_r + oldr) >= sdiff_r) {
            const enzo::Real rpb = FastDivReal(dP * rp_scale_f, dens_v);
            DeviceAtomicAdd(&p_rp0[cidx], rpb * ux_r);
            DeviceAtomicAdd(&p_rp1[cidx], rpb * uy_r);
            DeviceAtomicAdd(&p_rp2[cidx], rpb * uz_r);
          }

          if ((patch_flags & 8u) != 0u) {
            DeviceAtomicAdd(field_cell(DeviceLoadRO(&ctx.f_ray_seg), cidx), enzo::Real(1.0));
          }
          if constexpr (TrackRaySegs) {
            steps_in_patch += 1u;
          }

          r_phot -= dP;
          s_loc = oldr + ddr;

          if (PauseMe) {
            r_rad += static_cast<enzo::Coord>(s_loc);
            r_ct += static_cast<enzo::Coord>(s_loc) * static_cast<enzo::Coord>(prm.c_inv);
            exit_code = 3;
            alive = false;
            break;
          }

          const enzo::Real s_face_r = r_rad_r + s_face;
          if (r_phot < eff_flux_omega * (s_face_r * s_face_r) || r_col > tau_del) {
            alive = false;
            break;
          }
          if (s_loc >= s_time_loc) {
            if constexpr (!SingleRankAdaptive && !MultiRankAdaptive) {
              if (!prm.RadiativeTransferAdaptiveTimestep) {
                r_rad += static_cast<enzo::Coord>(s_loc);
                r_ct = prm.WalkEndTime;
                exit_code = 5;
              }
            }
            alive = false;
            break;
          }
        }

        // Advance patch-local DdaT Amanatides-Woo DDA state across exit face s_face.
        const DdaT s_tie = s_face + eps_tie;
        const bool h0 = (dx_dir != 0) && (tm0 <= s_tie);
        const bool h1 = (dy_dir != 0) && (tm1 <= s_tie);
        const bool h2 = (dz_dir != 0) && (tm2 <= s_tie);
        if (h0) {
          g0 += dx_dir;
          cidx += dx_dir;
          tm0 += td0;
          c_rel0 -= sdx0;
        }
        if (h1) {
          g1 += dy_dir;
          cidx += sc1;
          tm1 += td1;
          c_rel1 -= sdx1;
        }
        if (h2) {
          g2 += dz_dir;
          cidx += sc2;
          tm2 += td2;
          c_rel2 -= sdx2;
        }
        if (!h0 && !h1 && !h2) {
          if (tm0 <= tm1 && tm0 <= tm2 && dx_dir != 0) {
            g0 += dx_dir;
            cidx += dx_dir;
            tm0 += td0;
            c_rel0 -= sdx0;
          } else if (tm1 <= tm2 && dy_dir != 0) {
            g1 += dy_dir;
            cidx += sc1;
            tm1 += td1;
            c_rel1 -= sdx1;
          } else if (dz_dir != 0) {
            g2 += dz_dir;
            cidx += sc2;
            tm2 += td2;
            c_rel2 -= sdx2;
          }
        }
      }
      if constexpr (TrackRaySegs) {
        if (steps_in_patch > 0u && d_grid_ray_segments != nullptr) {
          DeviceAtomicAddU64(&d_grid_ray_segments[cur_fid],
                             static_cast<unsigned long long>(steps_in_patch));
        }
      }
    }

    if (need_route) {
      const RouteResult rt =
          DeviceRoutePatchVal(ctx, prm, cur_fid, route_g0, route_g1, route_g2, ux, uy, uz, s0, s1,
                              s2, r_rad, route_per_sc, route_eps);
      if (!rt.alive) {
        alive = false;
      } else {
        cur_fid = rt.next_fid;
        r_rad = rt.radius;
        s0 = rt.sx;
        s1 = rt.sy;
        s2 = rt.sz;
      }
    }
  }

  if (exit_code != 0) {
    const std::int32_t r_lvl_ex = static_cast<std::int32_t>((meta_pack >> 6) & 31u);
    const std::int32_t type_ex = static_cast<std::int32_t>((meta_pack >> 11) & 15u);
    const std::int64_t r_ipix_ex = cur_v.ipix[ridx];
    const enzo::Real r_energy_ex = cur_v.Energy[ridx];
    const RtF64Slot r_xsec_ex = cur_v.CrossSection[ridx];
    const enzo::Real r_sdiff_ex = cur_v.SourcePositionDiff[ridx];
    const enzo::Coord r_edti_ex = cur_v.EmissionTimeInterval[ridx];
    const enzo::Coord r_et_ex = cur_v.EmissionTime[ridx];
    const std::int32_t r_ssid_ex = cur_v.SuperSourceID[ridx];
    if (exit_code == 2) {
      DevicePushSplitChildren(nxt_v, next_cap, d_counters, r_phot, r_rad, s0, s1, s2, r_ipix_ex,
                              r_lvl_ex, type_ex, r_energy_ex, r_xsec_ex, r_col, r_sdiff_ex,
                              r_edti_ex, r_et_ex, r_ct, r_ssid_ex, cur_fid);
    } else if (exit_code == 3) {
      if constexpr (SingleRankAdaptive || MultiRankAdaptive) {
        DevicePushPhotonSlot(paused_v, paused_cap, d_counters, kCntPaused, 4, r_phot, r_rad, s0, s1,
                             s2, r_ipix_ex, r_lvl_ex, type_ex, r_energy_ex, r_xsec_ex, r_col,
                             enzo::Real(-1.0), r_edti_ex, r_et_ex, r_ct, r_ssid_ex, cur_fid);
      } else {
        const RTDeviceGridCtx &ctx_p = d_grid_ctx[cur_fid];
        const RayDirData rd_p = LookupRayDirDevice(prm.ray_table, r_lvl_ex, r_ipix_ex);
        const RegridResult rr =
            DeviceRegridPausedVal(ctx_p, d_grid_ctx, prm, cur_fid, r_ssid_ex, s0, s1, s2, r_rad,
                                  rd_p.dir_vec[0], rd_p.dir_vec[1], rd_p.dir_vec[2]);
        if (rr.alive && rr.dst_fid >= 0 && rr.dst_fid < prm.total_grids) {
          if (d_grid_ctx[rr.dst_fid].is_local && !d_grid_ctx[rr.dst_fid].is_secondary_replica) {
            DevicePushPhotonSlot(paused_v, paused_cap, d_counters, kCntPaused, 4, r_phot, rr.radius,
                                 rr.sx, rr.sy, rr.sz, rr.ipix, rr.level, type_ex, r_energy_ex,
                                 r_xsec_ex, r_col, enzo::Real(0), r_edti_ex, r_et_ex, rr.cur_time,
                                 r_ssid_ex, rr.dst_fid);
          } else {
            DevicePushPhotonSlot(remote_v, remote_cap, d_counters, kCntRemote, 2, r_phot, rr.radius,
                                 rr.sx, rr.sy, rr.sz, rr.ipix, rr.level, type_ex, r_energy_ex,
                                 r_xsec_ex, r_col, enzo::Real(0), r_edti_ex, r_et_ex, rr.cur_time,
                                 r_ssid_ex, -1 - rr.dst_fid);
          }
        } else if (rr.err != 0) {
          DeviceAtomicWriteInt(&d_counters[kCntErr], 5);
        }
      }
    } else if (exit_code == 1) {
      DevicePushPhotonSlot(nxt_v, next_cap, d_counters, kCntNext, 1, r_phot, r_rad, s0, s1, s2,
                           r_ipix_ex, r_lvl_ex, type_ex, r_energy_ex, r_xsec_ex, r_col, r_sdiff_ex,
                           r_edti_ex, r_et_ex, r_ct, r_ssid_ex, cur_fid);
    } else if constexpr (!SingleRankAdaptive) {
      if (exit_code == 4) {
        DevicePushPhotonSlot(remote_v, remote_cap, d_counters, kCntRemote, 2, r_phot, r_rad, s0, s1,
                             s2, r_ipix_ex, r_lvl_ex, type_ex, r_energy_ex, r_xsec_ex, r_col,
                             r_sdiff_ex, r_edti_ex, r_et_ex, r_ct, r_ssid_ex, cur_fid);
        if (d_peer_send_cnt != nullptr && inline_peer_count > 0) {
          const std::int32_t dst_p = d_grid_ctx[cur_fid].proc;
          if (dst_p >= 0 && dst_p < inline_peer_count) {
#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__) && defined(__CUDA_ARCH__) && \
    (__CUDA_ARCH__ >= 700)
            const unsigned int act = __activemask();
            const unsigned int pmask = __match_any_sync(act, dst_p);
            const unsigned int lane = static_cast<unsigned int>(threadIdx.x) & 31u;
            const unsigned int leader = static_cast<unsigned int>(__ffs(static_cast<int>(pmask)) - 1);
            if (lane == leader) {
              DeviceAtomicFetchAddInt(&d_peer_send_cnt[dst_p],
                                      static_cast<std::int32_t>(__popc(pmask)));
            }
#else
            DeviceAtomicFetchAddInt(&d_peer_send_cnt[dst_p], 1);
#endif
          }
        }
      } else if constexpr (!MultiRankAdaptive) {
        if (exit_code == 5) {
          DevicePushPhotonSlot(finished_v, finished_cap, d_counters, kCntFinished, 6, r_phot, r_rad,
                               s0, s1, s2, r_ipix_ex, r_lvl_ex, type_ex, r_energy_ex, r_xsec_ex,
                               r_col, r_sdiff_ex, r_edti_ex, r_et_ex, r_ct, r_ssid_ex, cur_fid);
        }
      }
    }
  }
}

#if !defined(ENZO_GPU_GRAPH_DEVICE)

// Helper for host/device unit test compatibility (wrapper around DeviceRoutePatchVal)
ENZO_MORAY_INLINE bool DeviceRoutePhotonAtPatchBoundary(
    const RTDeviceGridCtx &ctx, const MorayStepParams &prm, std::int32_t /*cindex*/,
    const int g_in[3], const RayDirData &rd, bool allow_periodic_shortcut,
    enzo::Coord periodic_probe_eps, enzo::Coord s0[3], PhotonRaySlot &cur_ray,
    std::int32_t &cur_fid) noexcept {
  const RouteResult r = DeviceRoutePatchVal(
      ctx, prm, cur_fid, static_cast<std::int32_t>(g_in[0]), static_cast<std::int32_t>(g_in[1]),
      static_cast<std::int32_t>(g_in[2]), rd.u[0], rd.u[1], rd.u[2], s0[0], s0[1], s0[2],
      cur_ray.Radius, allow_periodic_shortcut, periodic_probe_eps);
  if (!r.alive) {
    if (!prm.RadiativeTransferPeriodicBoundary && allow_periodic_shortcut)
      cur_ray.Photons = enzo::Real(-1.0);
    return false;
  }
  cur_ray.Radius = r.radius;
  cur_ray.SourcePositionX = r.sx;
  cur_ray.SourcePositionY = r.sy;
  cur_ray.SourcePositionZ = r.sz;
  s0[0] = r.sx;
  s0[1] = r.sy;
  s0[2] = r.sz;
  cur_fid = r.next_fid;
  return true;
}

ENZO_END_DECLARE_TARGET

// Contiguous single-slab pooled device PhotonPackageSoA queue (128B aligned per field).
struct DevicePhotonQueue {
  void *d_slab = nullptr;
  std::size_t slab_bytes = 0;
  std::size_t capacity = 0;
  std::size_t size = 0;
  bool host_backed_slab = false;
  void *h_stage_pinned = nullptr;
  std::size_t h_stage_bytes = 0;
  std::uint64_t h_stage_busy_epoch = 0;
  PhotonSoAView d_view;

  struct FieldLayout {
#define ENZO_MORAY_LAYOUT_FIELD(Type, Name) std::size_t off_##Name = 0;
    ENZO_MORAY_SOA_FIELDS(ENZO_MORAY_LAYOUT_FIELD)
#undef ENZO_MORAY_LAYOUT_FIELD
    std::size_t total_bytes = 0;
  };
  FieldLayout layout;

  // Compute 128-byte aligned SoA byte offsets and total slab size for cap photon slots.
  static FieldLayout ComputeLayout(std::size_t cap) noexcept {
    FieldLayout l;
    std::size_t cur = 0;
    auto add = [&](std::size_t elem_sz) {
      const std::size_t o = cur;
      cur = enzo::staging::align128(cur + cap * elem_sz);
      return o;
    };
#define ENZO_MORAY_COMPUTE_OFF(Type, Name) l.off_##Name = add(sizeof(Type));
    ENZO_MORAY_SOA_FIELDS(ENZO_MORAY_COMPUTE_OFF)
#undef ENZO_MORAY_COMPUTE_OFF
    l.total_bytes = cur;
    return l;
  }

  // Map typed SoA field pointers onto base using precomputed 128-byte aligned offsets.
  static PhotonSoAView BindView(void *base, const FieldLayout &l) noexcept {
    char *p = static_cast<char *>(base);
    PhotonSoAView v;
#define ENZO_MORAY_BIND_FIELD(Type, Name) v.Name = reinterpret_cast<Type *>(p + l.off_##Name);
    ENZO_MORAY_SOA_FIELDS(ENZO_MORAY_BIND_FIELD)
#undef ENZO_MORAY_BIND_FIELD
    return v;
  }

  static void copy_soa_to_view(const PhotonSoAView &dst, const PhotonPackageSoA &src,
                               std::size_t offset, std::size_t count) noexcept {
#if defined(_OPENMP) && !defined(ENZO_GPU_GRAPH_DEVICE)
    if (count >= 16384u) {
      struct SoaSpan {
        void *dst;
        const void *src;
        std::size_t bytes;
      };
      const SoaSpan spans[] = {
#define ENZO_MORAY_COPY_SPAN(Type, Name) \
  {static_cast<void *>(dst.Name), static_cast<const void *>(src.Name + offset), \
   count * sizeof(Type)},
          ENZO_MORAY_SOA_FIELDS(ENZO_MORAY_COPY_SPAN)
#undef ENZO_MORAY_COPY_SPAN
      };
      constexpr int kNumSpans = static_cast<int>(sizeof(spans) / sizeof(spans[0]));
#pragma omp parallel for schedule(static)
      for (int i = 0; i < kNumSpans; ++i) {
        std::memcpy(spans[i].dst, spans[i].src, spans[i].bytes);
      }
      return;
    }
#endif
#define ENZO_MORAY_COPY_H2S(Type, Name) \
  std::memcpy(dst.Name, src.Name + offset, count * sizeof(Type));
    ENZO_MORAY_SOA_FIELDS(ENZO_MORAY_COPY_H2S)
#undef ENZO_MORAY_COPY_H2S
  }

  static void copy_view_to_soa(PhotonPackageSoA &dst, const PhotonSoAView &src,
                               std::size_t count) noexcept {
#define ENZO_MORAY_COPY_S2H(Type, Name) std::memcpy(dst.Name, src.Name, count * sizeof(Type));
    ENZO_MORAY_SOA_FIELDS(ENZO_MORAY_COPY_S2H)
#undef ENZO_MORAY_COPY_S2H
  }

  // Grow-only persistent pinned host staging buffer (zero unused device slab
  // allocation and zero per-step cuMemHostRegister/Unregister overhead).
  void *ensure_pinned_host_stage(std::size_t need_bytes) {
#if !defined(ENZO_GPU_GRAPH_DEVICE) && defined(ENZO_GPU_GRAPHS)
    if (h_stage_busy_epoch != 0u && h_stage_busy_epoch == enzo::graph::current_sync_epoch()) {
      enzo::graph::sync_active_backend_if_dirty();
      h_stage_busy_epoch = 0u;
    }
#endif
    if (need_bytes <= h_stage_bytes && h_stage_pinned != nullptr) {
      return h_stage_pinned;
    }
    if (h_stage_pinned != nullptr) {
      enzo::device_pool::free_host_slab(h_stage_pinned, h_stage_bytes);
      h_stage_pinned = nullptr;
      h_stage_bytes = 0;
    }
    const std::size_t alloc_b =
        std::max<std::size_t>(enzo::staging::align128(need_bytes), h_stage_bytes * 2u);
    h_stage_pinned = enzo::device_pool::alloc_host_slab(alloc_b);
    if (h_stage_pinned != nullptr) {
      h_stage_bytes = alloc_b;
      enzo::device_pool::pin_host_slab(h_stage_pinned);
    }
    return h_stage_pinned;
  }

  void release_device_slab() noexcept {
    if (d_slab != nullptr) {
      if (host_backed_slab) {
        enzo::device_pool::free_host_slab(d_slab, slab_bytes);
      } else {
        enzo::device_pool::free_device_slab(d_slab, slab_bytes);
      }
      d_slab = nullptr;
      slab_bytes = 0;
      capacity = 0;
      size = 0;
      host_backed_slab = false;
      d_view = PhotonSoAView{};
    }
  }

  // Ensure a pooled slab of >= max(min_cap, 1024) slots (host-backed when GPU is inactive).
  // Reallocates and releases the prior slab when min_cap exceeds current capacity.
  void ensure_capacity(std::size_t min_cap) {
    if (min_cap <= capacity && d_slab != nullptr)
      return;
    release_device_slab();
    const std::size_t alloc_cap = std::max<std::size_t>(min_cap, 1024);
    layout = ComputeLayout(alloc_cap);
    host_backed_slab = !enzo::target::gpu_active();
    d_slab = host_backed_slab ? enzo::device_pool::alloc_host_slab(layout.total_bytes)
                              : enzo::device_pool::alloc_device_slab(layout.total_bytes);
    slab_bytes = layout.total_bytes;
    capacity = alloc_cap;
    d_view = BindView(d_slab, layout);
  }

  // Return the owned host/device slabs to enzo::device_pool and reset queue metadata/views.
  void release() noexcept {
#if !defined(ENZO_GPU_GRAPH_DEVICE) && defined(ENZO_GPU_GRAPHS)
    if (h_stage_busy_epoch != 0u && h_stage_busy_epoch == enzo::graph::current_sync_epoch()) {
      enzo::graph::sync_active_backend_if_dirty();
      h_stage_busy_epoch = 0u;
    }
#endif
    release_device_slab();
    if (h_stage_pinned != nullptr) {
      enzo::device_pool::free_host_slab(h_stage_pinned, h_stage_bytes);
      h_stage_pinned = nullptr;
      h_stage_bytes = 0;
    }
  }

  // Stage and upload count photon slots from src[offset..] into a compact 128B-aligned layout.
  // Rebinds d_view to ComputeLayout(count) so only live packed bytes cross PCIe.
  void upload_from_host(const PhotonPackageSoA &src, std::size_t offset, std::size_t count) {
    size = count;
    if (count == 0)
      return;
    ensure_capacity(count);
    const FieldLayout pack_l = ComputeLayout(count);
    void *h_buf = ensure_pinned_host_stage(pack_l.total_bytes);
    PhotonSoAView hv = BindView(h_buf, pack_l);
    copy_soa_to_view(hv, src, offset, count);

    layout = pack_l;
    d_view = BindView(d_slab, layout);
    if (host_backed_slab) {
      std::memcpy(d_slab, h_buf, pack_l.total_bytes);
    } else {
      enzo::device_pool::memcpy_h2d(d_slab, h_buf, pack_l.total_bytes, 0,
                                    enzo::target::FieldGroupIndex::kRtFields);
    }
  }

  // Stage and upload count photon slots directly into full-capacity SoA column strides
  // (`capacity >= max(count, min_cap)`), avoiding subsequent `grow_and_repack_full_capacity`
  // VRAM reallocation and OpenMP repack kernel launches on GPU-graph Moray steps.
  void upload_from_host_full_capacity(const PhotonPackageSoA &src, std::size_t offset,
                                      std::size_t count, std::size_t min_cap) {
    size = count;
    ensure_capacity(std::max<std::size_t>(count, min_cap));
    rebind_full_capacity();
    if (count == 0) {
      return;
    }
    if (host_backed_slab) {
      copy_soa_to_view(d_view, src, offset, count);
      return;
    }
    const FieldLayout pack_l = ComputeLayout(count);
    void *h_buf = ensure_pinned_host_stage(pack_l.total_bytes);
    PhotonSoAView hv = BindView(h_buf, pack_l);
    copy_soa_to_view(hv, src, offset, count);
#if !defined(ENZO_GPU_GRAPH_DEVICE) && defined(ENZO_GPU_GRAPHS)
    if (enzo::graph::graphs_enabled()) {
      bool all_async = true;
#define ENZO_MORAY_ASYNC_H2D_FIELD(Type, Name)                                                    \
  if (all_async) {                                                                                \
    all_async =                                                                                   \
        enzo::sbc::runtime::try_upload_staging_async(d_view.Name, hv.Name, count * sizeof(Type)); \
  }
      ENZO_MORAY_SOA_FIELDS(ENZO_MORAY_ASYNC_H2D_FIELD)
#undef ENZO_MORAY_ASYNC_H2D_FIELD
      if (all_async) {
        enzo::device_pool::record_external_h2d(pack_l.total_bytes,
                                               enzo::target::FieldGroupIndex::kRtFields);
        h_stage_busy_epoch = enzo::graph::current_sync_epoch();
        return;
      }
      enzo::sbc::runtime::sync_direct_stream();
    }
#endif
    enzo::device_pool::ScopedBatchH2D batch_h2d;
#define ENZO_MORAY_H2D_FIELD(Type, Name)                                                 \
  enzo::device_pool::memcpy_h2d(d_view.Name, hv.Name, count * sizeof(Type), 0,           \
                                enzo::target::FieldGroupIndex::kRtFields);
    ENZO_MORAY_SOA_FIELDS(ENZO_MORAY_H2D_FIELD)
#undef ENZO_MORAY_H2D_FIELD
  }

  void rebind_full_capacity() noexcept {
    if (capacity > 0 && d_slab != nullptr) {
      layout = ComputeLayout(capacity);
      d_view = BindView(d_slab, layout);
    }
  }

  bool is_full_capacity_layout() const noexcept {
    return (capacity > 0 && d_slab != nullptr &&
            layout.total_bytes == ComputeLayout(capacity).total_bytes);
  }

  // Ensures the queue has at least `min_cap` capacity AND full-capacity SoA column strides
  // while preserving existing `[0, live_count)` photon slots via device-to-device copy.
  void grow_and_repack_full_capacity(std::size_t min_cap, std::size_t live_count) {
    if (live_count == 0) {
      ensure_capacity(min_cap);
      rebind_full_capacity();
      return;
    }
    if (capacity >= min_cap && is_full_capacity_layout()) {
      return;
    }
#if !defined(ENZO_GPU_GRAPH_DEVICE) && defined(ENZO_GPU_GRAPHS)
    if (!host_backed_slab) {
      enzo::graph::sync_active_backend_if_dirty();
    }
#endif
    const std::size_t target_cap =
        (capacity < min_cap) ? std::max<std::size_t>(min_cap, capacity * 2) : capacity;
    DevicePhotonQueue grown;
    grown.ensure_capacity(target_cap);
    grown.rebind_full_capacity();
    const PhotonSoAConstView old_cv = make_const_view(d_view);
    const PhotonSoAView new_v = grown.d_view;
    const std::uint32_t live = static_cast<std::uint32_t>(live_count);
    if (host_backed_slab) {
      for (std::uint32_t i = 0; i < live; ++i) {
        copy_photon_slot(new_v, static_cast<std::size_t>(i), old_cv, static_cast<std::size_t>(i));
      }
    } else {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) firstprivate(old_cv, new_v, live)
#endif
      for (std::uint32_t i = 0; i < live; ++i) {
        copy_photon_slot(new_v, static_cast<std::size_t>(i), old_cv, static_cast<std::size_t>(i));
      }
    }
    grown.size = live_count;
    swap_with(grown);
    grown.release();
  }

  // Append count host photon slots starting at src[src_off..] into queue slots [dst_off..).
  // Ensures full-capacity 128B-aligned layout before copying (growing 2x and migrating existing
  // live slots [0..dst_off) on device if needed), then stages and scatters via a device kernel.
  // Updates size to dst_off + count; host-invoked wrapper over kRtFields staging pool.
  void append_from_host(const PhotonPackageSoA &src, std::size_t src_off, std::size_t count,
                        std::size_t dst_off) {
    if (count == 0)
      return;
    // Grow or expand compact upload layout to full capacity so later appends stay in place.
    if (dst_off == 0) {
      ensure_capacity(count);
      rebind_full_capacity();
    } else if (capacity < dst_off + count || !is_full_capacity_layout()) {
#if !defined(ENZO_GPU_GRAPH_DEVICE) && defined(ENZO_GPU_GRAPHS)
      enzo::graph::sync_active_backend_if_dirty();
#endif
      DevicePhotonQueue grown;
      const std::size_t target_cap = (capacity < dst_off + count)
                                         ? std::max<std::size_t>(dst_off + count, capacity * 2)
                                         : capacity;
      grown.ensure_capacity(target_cap);
      grown.rebind_full_capacity();
      const PhotonSoAConstView old_cv = make_const_view(d_view);
      const PhotonSoAView new_v = grown.d_view;
      const std::uint32_t live = static_cast<std::uint32_t>(dst_off);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) firstprivate(old_cv, new_v, live)
#endif
      for (std::uint32_t i = 0; i < live; ++i) {
        copy_photon_slot(new_v, static_cast<std::size_t>(i), old_cv, static_cast<std::size_t>(i));
      }
      swap_with(grown);
      grown.release();
    }
    // Stage incoming slice in a packed H2D buffer and scatter into dst_v[dst_off..] on device.
    const FieldLayout pack_l = ComputeLayout(count);
    if (host_backed_slab) {
      PhotonSoAView dst_v = d_view;
      for (std::size_t i = 0; i < count; ++i) {
        src.load_slot(src_off + i).store(dst_v, dst_off + i);
      }
      size = dst_off + count;
      return;
    }
#if !defined(ENZO_GPU_GRAPH_DEVICE) && defined(ENZO_GPU_GRAPHS)
    if (enzo::graph::graphs_enabled() && !enzo::target::unified_memory_compiled()) {
      void *h_buf = ensure_pinned_host_stage(pack_l.total_bytes);
      PhotonSoAView hv = BindView(h_buf, pack_l);
      copy_soa_to_view(hv, src, src_off, count);
      bool all_async = true;
#define ENZO_MORAY_ASYNC_APPEND_FIELD(Type, Name)                                                 \
  if (all_async) {                                                                                \
    all_async = enzo::sbc::runtime::try_upload_staging_async(d_view.Name + dst_off, hv.Name,      \
                                                             count * sizeof(Type));               \
  }
      ENZO_MORAY_SOA_FIELDS(ENZO_MORAY_ASYNC_APPEND_FIELD)
#undef ENZO_MORAY_ASYNC_APPEND_FIELD
      if (all_async) {
        enzo::device_pool::record_external_h2d(pack_l.total_bytes,
                                               enzo::target::FieldGroupIndex::kRtFields);
        h_stage_busy_epoch = enzo::graph::current_sync_epoch();
        size = dst_off + count;
        return;
      }
      enzo::sbc::runtime::sync_direct_stream();
    }
#endif
    enzo::device_pool::ScopedStagingBuffer stage(pack_l.total_bytes);
    PhotonSoAView hv = BindView(stage.host(), pack_l);
    copy_soa_to_view(hv, src, src_off, count);
    stage.upload(pack_l.total_bytes, 0, enzo::target::FieldGroupIndex::kRtFields);
    const PhotonSoAConstView stg_cv = make_const_view(BindView(stage.device(), pack_l));
    const PhotonSoAView dst_v = d_view;
    const std::uint32_t cnt = static_cast<std::uint32_t>(count);
    const std::size_t base_off = dst_off;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    firstprivate(stg_cv, dst_v, cnt, base_off)
#endif
    for (std::uint32_t i = 0; i < cnt; ++i) {
      copy_photon_slot(dst_v, base_off + static_cast<std::size_t>(i), stg_cv,
                       static_cast<std::size_t>(i));
    }
    size = dst_off + count;
  }

  // Download the first count photon slots from the device queue into host container dst.
  // Copies layout.total_bytes directly when count == capacity or unified memory is compiled;
  // otherwise compact-packs [0, count) on GPU into ComputeLayout(count) so D2H transfers only
  // live slots over PCIe. Host-invoked wrapper over the kRtFields staging pool.
  void download_to_host(std::size_t count, PhotonPackageSoA &dst) const {
    dst.clear();
    if (count == 0 || d_slab == nullptr)
      return;
    dst.resize_uninit(count);
    // Always compact-pack count < capacity slots on GPU so D2H transfers strictly
    // pack_l.total_bytes instead of the full preallocated queue capacity.
    if (count == capacity || enzo::target::unified_memory_compiled()) {
      enzo::device_pool::ScopedStagingBuffer stage(layout.total_bytes);
      if (host_backed_slab) {
        std::memcpy(stage.host(), d_slab, layout.total_bytes);
      } else {
        enzo::device_pool::memcpy_d2h(stage.host(), d_slab, layout.total_bytes, 0,
                                      enzo::target::FieldGroupIndex::kRtFields);
      }
      const PhotonSoAView hv = BindView(stage.host(), layout);
      copy_view_to_soa(dst, hv, count);
      return;
    }
    const FieldLayout pack_l = ComputeLayout(count);
#if !defined(ENZO_GPU_GRAPH_DEVICE) && defined(ENZO_GPU_GRAPHS)
    if (enzo::graph::graphs_enabled() && !host_backed_slab &&
        !enzo::target::unified_memory_compiled()) {
      auto *be = enzo::graph::active_backend();
      if (be != nullptr && be->is_available()) {
        void *h_buf = const_cast<DevicePhotonQueue *>(this)->ensure_pinned_host_stage(
            pack_l.total_bytes);
        const PhotonSoAView hv = BindView(h_buf, pack_l);
        bool all_ok = true;
#define ENZO_MORAY_ASYNC_D2H_FIELD(Type, Name)                                                    \
  if (all_ok) {                                                                                   \
    all_ok = be->memcpy_d2h_async(hv.Name, d_view.Name, count * sizeof(Type));                    \
  }
        ENZO_MORAY_SOA_FIELDS(ENZO_MORAY_ASYNC_D2H_FIELD)
#undef ENZO_MORAY_ASYNC_D2H_FIELD
        if (all_ok && be->sync()) {
          enzo::device_pool::record_external_d2h(pack_l.total_bytes,
                                                 enzo::target::FieldGroupIndex::kRtFields);
          copy_view_to_soa(dst, hv, count);
          return;
        }
        be->sync();
      }
    }
#endif
    enzo::device_pool::ScopedStagingBuffer stage(pack_l.total_bytes);
    const PhotonSoAView dv_src = d_view;
    const PhotonSoAView dv_dst = BindView(stage.device(), pack_l);
    const std::uint32_t cnt = static_cast<std::uint32_t>(count);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) firstprivate(dv_src, dv_dst, cnt)
#endif
    for (std::uint32_t i = 0; i < cnt; ++i) {
      copy_photon_slot(dv_dst, static_cast<std::size_t>(i), dv_src, static_cast<std::size_t>(i));
    }
    stage.download(pack_l.total_bytes, 0, enzo::target::FieldGroupIndex::kRtFields);
    const PhotonSoAView hv = BindView(stage.host(), pack_l);
    copy_view_to_soa(dst, hv, count);
  }

  // Exchange slab ownership, capacities, layout offsets, and typed views with other in O(1).
  void swap_with(DevicePhotonQueue &other) noexcept {
    std::swap(d_slab, other.d_slab);
    std::swap(slab_bytes, other.slab_bytes);
    std::swap(capacity, other.capacity);
    std::swap(size, other.size);
    std::swap(host_backed_slab, other.host_backed_slab);
    std::swap(d_view, other.d_view);
    std::swap(layout, other.layout);
  }
};

// Persistent GPU cache for HealpixRayTable (levels 0..6 entries + per-level tables).
class HealpixRayTableDeviceCache {
 public:
  static HealpixRayTableDeviceCache &Instance() {
    static HealpixRayTableDeviceCache cache;
    return cache;
  }

  // Upload HealpixRayTable arrays into a persistent single-slab device buffer for the active
  // target device (0 B/step H2D once resident). When only rays_per_cell changes on the same
  // device, refreshes split_unit_factor in place via a targeted H2D copy. Returns device view.
  HealpixRayTableDeviceView EnsureOnDevice(const HealpixRayTable &host_tbl,
                                           enzo::Real rays_per_cell) {
    const int dev = enzo::target::target_device();
    if (slab_.empty() || dev_id_ != dev) {
      Release();
      enzo::staging::StagingPack pack;
      const auto sl_entries = pack.reserve(host_tbl.entries_);
      const auto sl_lo = pack.reserve<std::size_t>(kMaxCachedHealpixLevel + 1);
      const auto sl_om = pack.reserve<double>(kMaxHealpixLevel + 1);
      const auto sl_dt = pack.reserve<double>(kMaxHealpixLevel + 1);
      const auto sl_sf = pack.reserve<enzo::Coord>(kMaxHealpixLevel + 1);
      pack.allocate();
      pack.copy_in(sl_entries, host_tbl.entries_);
      pack.copy_in(sl_lo, host_tbl.level_offset, kMaxCachedHealpixLevel + 1);
      pack.copy_in(sl_om, host_tbl.omega, kMaxHealpixLevel + 1);
      pack.copy_in(sl_dt, host_tbl.dtheta, kMaxHealpixLevel + 1);
      pack.copy_in(sl_sf, host_tbl.split_unit_factor, kMaxHealpixLevel + 1);

      slab_.upload(pack.host_base(), pack.total_bytes(), 0,
                   enzo::target::FieldGroupIndex::kRtFields);
      dev_id_ = dev;

      char *base = slab_.as<char>();
      view_.entries = reinterpret_cast<const CachedRayDir *>(base + sl_entries.offset);
      view_.level_offset = reinterpret_cast<const std::size_t *>(base + sl_lo.offset);
      view_.omega = reinterpret_cast<const double *>(base + sl_om.offset);
      view_.dtheta = reinterpret_cast<const double *>(base + sl_dt.offset);
      view_.split_unit_factor = reinterpret_cast<const enzo::Coord *>(base + sl_sf.offset);
      off_sf_ = sl_sf.offset;
      cached_rpc_ = rays_per_cell;
    } else if (rays_per_cell != cached_rpc_) {
      enzo::device_pool::memcpy_h2d(slab_.as<char>() + off_sf_, host_tbl.split_unit_factor,
                                    (kMaxHealpixLevel + 1) * sizeof(enzo::Coord), 0,
                                    enzo::target::FieldGroupIndex::kRtFields);
      cached_rpc_ = rays_per_cell;
    }
    return view_;
  }

  // Free the persistent HEALPix device slab and invalidate cached device ID and rays_per_cell.
  void Release() noexcept {
    if (!slab_.empty()) {
      slab_.release();
      off_sf_ = 0;
      dev_id_ = -1;
      cached_rpc_ = enzo::Real(-1.0);
      view_ = HealpixRayTableDeviceView{};
    }
  }

  ~HealpixRayTableDeviceCache() = default;

 private:
  enzo::staging::PersistentDeviceBuffer slab_;
  std::size_t off_sf_ = 0;
  int dev_id_ = -1;
  enzo::Real cached_rpc_ = enzo::Real(-1.0);
  HealpixRayTableDeviceView view_;
};

ENZO_BEGIN_DECLARE_TARGET
struct MorayWavefrontViews {
  PhotonSoAConstView cur_v;
  PhotonSoAView nxt_v;
  PhotonSoAView remote_v;
  PhotonSoAView finished_v;
  PhotonSoAView paused_v;
};
ENZO_END_DECLARE_TARGET

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
// Persistent 4-slot device cache for MorayWavefrontViews (ping-pong cur/nxt + aux queues).
// Eliminates per-hop 5x136-byte implicit map(tofrom) syncs AND avoids firstprivate(5 structs)
// NVPTX register blowup (keeps RunMorayWavefrontGeneralDeviceImpl at <=162 regs / 3 blk/SM).
inline const MorayWavefrontViews *StageMorayWavefrontViewsDevice(
    const MorayWavefrontViews &h_views) {
  constexpr int kSlots = 4;
  struct WavefrontViewsCache {
    MorayWavefrontViews h_slots[kSlots] = {};
    bool valid[kSlots] = {};
    int next_slot = 0;
    int dev_id = -1;
    MorayWavefrontViews *d_slots = nullptr;
    ~WavefrontViewsCache() = default;
  };
  static WavefrontViewsCache cache;
  const int dev = enzo::target::target_device();
  if (cache.d_slots == nullptr || cache.dev_id != dev) {
    if (cache.d_slots != nullptr) {
      enzo::device_pool::free_device_slab(cache.d_slots, kSlots * sizeof(MorayWavefrontViews));
      cache.d_slots = nullptr;
    }
    cache.d_slots = static_cast<MorayWavefrontViews *>(
        enzo::device_pool::alloc_device_slab(kSlots * sizeof(MorayWavefrontViews)));
    cache.dev_id = dev;
    cache.next_slot = 0;
    for (int s = 0; s < kSlots; ++s) {
      cache.valid[s] = false;
    }
  }
  for (int s = 0; s < kSlots; ++s) {
    if (cache.valid[s] &&
        std::memcmp(&cache.h_slots[s], &h_views, sizeof(MorayWavefrontViews)) == 0) {
      return &cache.d_slots[s];
    }
  }
  const int s = cache.next_slot;
  cache.next_slot = (cache.next_slot + 1) % kSlots;
  cache.h_slots[s] = h_views;
  cache.valid[s] = true;
  if (enzo::target::unified_memory_compiled()) {
    std::memcpy(&cache.d_slots[s], &cache.h_slots[s], sizeof(MorayWavefrontViews));
  } else {
    enzo::device_pool::memcpy_h2d(&cache.d_slots[s], &cache.h_slots[s], sizeof(MorayWavefrontViews),
                                  0, enzo::target::FieldGroupIndex::kRtFields);
  }
  return &cache.d_slots[s];
}
#endif

// Pure-SPMD specialized HI-only Moray wavefront transport kernel.
//
// Purpose & Pipeline Role:
//   Fast low-register OpenMP target kernel (thread_limit 64, zero address escapes, STACK: 0)
//   selected by RunMorayWavefrontStepDevice when all active rays are HI-only without source
//   clustering or radiation pressure.
//
// Governing Physics & Discretization:
//   Traces each ray by Amanatides-Woo 3D DDA with optional Wise & Abel (2011) geometric beam
//   smoothing sf2, attenuating photons as dP = P * (1 - exp(-n_HI * ddr * sig0)) and depositing
//   photoionization (kph0) and excess-energy photoheating (gamma) rates in code units.
//
// Algorithm Steps:
//   Step 1: Unpack active ray attributes, handle TransportEndTime completion, and fetch HEALPix
//           direction cosines and HI cross-section constants.
//   Step 2: Outer patch-hopping loop: route non-local rays to remote_v, request lazy missing
//           baryon/subgrid slabs via d_need_grid, localize voxel, and handle boundary hops.
//   Step 3: Inner DDA loop: check patch/subgrid exits and 1->4 HEALPix splits, advance across
//           each segment with HI absorption/column/I-front updates, cull low flux or high tau,
//           and emit finished rays at WalkEndTime.
//
// Residency & Invariants:
//   All pointer arguments carry is_device_ptr under ENZO_OMP_OFFLOAD; deposits use atomic adds.
inline void RunMorayWavefrontHIOnlyDevice(
    const MorayStepParams *d_prm, const RTDeviceGridCtx *d_grid_ctx, std::int32_t n_active,
    PhotonSoAConstView cur_v_arg, PhotonSoAView nxt_v_arg, std::int32_t next_cap,
    PhotonSoAView remote_v_arg, std::int32_t remote_cap, PhotonSoAView finished_v_arg,
    std::int32_t finished_cap, std::int32_t *d_counters, std::uint8_t *d_grid_touched,
    std::uint8_t *d_need_grid = nullptr, unsigned long long *d_grid_ray_segments = nullptr) {
  if (n_active <= 0)
    return;

  const MorayWavefrontViews h_views{cur_v_arg, nxt_v_arg, remote_v_arg, finished_v_arg,
                                    PhotonSoAView{}};
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  const MorayWavefrontViews *const d_views = StageMorayWavefrontViewsDevice(h_views);
#pragma omp target teams distribute parallel for thread_limit(64) is_device_ptr(                  \
        d_prm, d_grid_ctx, d_views, d_counters, d_grid_touched, d_need_grid, d_grid_ray_segments) \
    firstprivate(n_active, next_cap, remote_cap, finished_cap)
#elif defined(_OPENMP)
  const MorayWavefrontViews *const d_views = &h_views;
#pragma omp parallel for schedule(dynamic, 4)
#else
  const MorayWavefrontViews *const d_views = &h_views;
#endif
  for (std::int32_t ri = 0; ri < n_active; ri++) {
    MorayWalkSingleRayHIOnly(d_prm, d_grid_ctx, ri, d_views->cur_v, d_views->nxt_v, next_cap,
                             d_views->remote_v, remote_cap, d_views->finished_v, finished_cap,
                             d_counters, d_grid_touched, d_need_grid, d_grid_ray_segments);
  }
}

// Pure-SPMD single-source multi-frequency Moray wavefront transport kernel.
//
// Purpose & Pipeline Role:
//   Handles HI, HeI, HeII, and (when IonizingOnly == false) LW, IR, X-ray, and FUV rays with
//   optional source clustering, radiation pressure, H2 self-shielding, H2+ dissociation, X-ray
//   secondary ionization, and Compton heating. Specializing `IonizingOnly = true` strips all
//   LW/IR/FUV/X-ray/Compton/WG11 dead branches at compile time to slash NVPTX register count
//   and increase SM occupancy on ionizing-only cosmological steps.
//
// Governing Physics & Literature:
//   Uses Amanatides-Woo 3D DDA with optional Wise & Abel (2011) geometric smoothing sf2,
//   Shull & van Steenberg (1985) secondary ionization fits, low-energy Klein-Nishina Compton
//   cross-section (xE = E / 511 keV), Draine & Bertoldi (1996) or Wolcott-Green et al. (2011)
//   H2 self-shielding, and dust-attenuated FUV Lucy path-length flux increments.
//
// Algorithm Steps:
//   Step 1: Unpack ray packet, compute clustering merge-sphere PauseRadius, and initialize
//           per-type cross-sections, excess energies, and optional UV background flux floor.
//   Step 2: Outer patch-hopping loop: route non-local rays, defer lazy missing slabs via
//           d_need_grid, localize entry cell, handle boundary hops, and initialize DDA state.
//   Step 3: Inner DDA loop: check exits, 1->4 splits, and PauseRadius clamping; execute
//           species-specific attenuation/deposition, optional I-front and radiation-pressure
//           deposits, clustering regrid/pause handoff, and flux/tau/WalkEndTime termination.
//
// Deferred in-place regridding of raw paused rays emitted by the SingleRankAdaptive Moray
// wavefront kernel. Keeping DeviceRegridPausedVal (HEALPix vec2pix_nest + atan2/sqrt/log) in a
// tiny standalone pass eliminates 40+ ABI device calls and register spills from the hot DDA loop.
// Raw paused rays carry the sentinel SourcePositionDiff < 0; already-regridded rays (>= 0) are
// skipped cleanly. Dead regridded rays (!rr.alive) are zeroed (Photons=0, SuperSourceID=-1) so
// SuperSource histograms and PausedRayMerger skip them.
inline void RegridPausedRaysInPlaceDevice(const MorayStepParams *d_prm,
                                          const RTDeviceGridCtx *d_grid_ctx, PhotonSoAView paused_v,
                                          std::int32_t n_begin, std::int32_t n_end,
                                          std::int32_t *d_counters) {
  const std::int32_t count = n_end - n_begin;
  if (count <= 0) {
    return;
  }
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_prm, d_grid_ctx, d_counters) firstprivate(paused_v, n_begin, count)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
  for (std::int32_t k = 0; k < count; ++k) {
    const std::size_t ri = static_cast<std::size_t>(n_begin + k);
    if (paused_v.SourcePositionDiff[ri] >= enzo::Real(0.0)) {
      continue;
    }
    const MorayStepParams &prm = *d_prm;
    const std::int32_t cur_fid = paused_v.GridFlatID[ri];
    if (cur_fid < 0 || cur_fid >= prm.total_grids) {
      paused_v.Photons[ri] = enzo::Real(0.0);
      paused_v.SourcePositionDiff[ri] = enzo::Real(0.0);
      paused_v.GridFlatID[ri] = -1;
      paused_v.SuperSourceID[ri] = -1;
      continue;
    }
    const RayDirData rd = LookupRayDirDevice(prm.ray_table, paused_v.level[ri], paused_v.ipix[ri]);
    const RegridResult rr = DeviceRegridPausedVal(
        d_grid_ctx[cur_fid], d_grid_ctx, prm, cur_fid, paused_v.SuperSourceID[ri],
        paused_v.SourcePositionX[ri], paused_v.SourcePositionY[ri], paused_v.SourcePositionZ[ri],
        paused_v.Radius[ri], rd.dir_vec[0], rd.dir_vec[1], rd.dir_vec[2]);
    if (rr.alive && rr.dst_fid >= 0 && rr.dst_fid < prm.total_grids) {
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
#ifdef _OPENMP
#pragma omp atomic write
#endif
        d_counters[kCntErr] = 5;
      }
    }
  }
}

// Residency & Invariants:
//   All pointer arguments carry is_device_ptr under ENZO_OMP_OFFLOAD. Rates deposit atomically;
//   remote clustering handoffs encode destination grid as -1 - rr.dst_fid.
template <bool IonizingOnly, bool SingleRankAdaptive = false, bool TrackRaySegs = true>
inline void RunMorayWavefrontGeneralDeviceImpl(
    const MorayStepParams *d_prm, const RTDeviceGridCtx *d_grid_ctx, std::int32_t n_active,
    PhotonSoAConstView cur_v_arg, PhotonSoAView nxt_v_arg, std::int32_t next_cap,
    PhotonSoAView remote_v_arg, std::int32_t remote_cap, PhotonSoAView finished_v_arg,
    std::int32_t finished_cap, PhotonSoAView paused_v_arg, std::int32_t paused_cap,
    std::int32_t *d_counters, std::uint8_t *d_grid_touched,
    [[maybe_unused]] std::uint8_t *d_kdiss_touched, std::uint8_t *d_need_grid = nullptr,
    [[maybe_unused]] unsigned long long *d_grid_ray_segments = nullptr) {
  if (n_active <= 0)
    return;

  const MorayWavefrontViews h_views{cur_v_arg, nxt_v_arg, remote_v_arg, finished_v_arg,
                                    paused_v_arg};
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  const MorayWavefrontViews *const d_views = StageMorayWavefrontViewsDevice(h_views);
  constexpr std::int32_t kWfRegCapTL =
      (IonizingOnly && SingleRankAdaptive && !TrackRaySegs) ? 512 : 128;
  const std::int32_t wf_nteams = (n_active + 127) / 128;
  volatile std::int32_t wf_nth_v = 128;
  const std::int32_t wf_nth = wf_nth_v;
#pragma omp target teams distribute parallel for num_teams(wf_nteams) num_threads(wf_nth)  \
    thread_limit(kWfRegCapTL) dist_schedule(static, 128)                                   \
    is_device_ptr(d_prm, d_grid_ctx, d_views, d_counters, d_grid_touched, d_kdiss_touched, \
                      d_need_grid, d_grid_ray_segments)                                    \
    firstprivate(n_active, next_cap, remote_cap, finished_cap, paused_cap)
#elif defined(_OPENMP)
  const MorayWavefrontViews *const d_views = &h_views;
#pragma omp parallel for schedule(dynamic, 4)
#else
  const MorayWavefrontViews *const d_views = &h_views;
#endif
  for (std::int32_t ri = 0; ri < n_active; ri++) {
    if constexpr (IonizingOnly) {
      MorayWalkSingleRayIonizing<SingleRankAdaptive, TrackRaySegs>(
          d_prm, d_grid_ctx, ri, d_views->cur_v, d_views->nxt_v, next_cap, d_views->remote_v,
          remote_cap, d_views->finished_v, finished_cap, d_views->paused_v, paused_cap, d_counters,
          d_grid_touched, d_need_grid, d_grid_ray_segments);
      continue;
    }
    const PhotonSoAConstView &cur_v = d_views->cur_v;
    const PhotonSoAView &nxt_v = d_views->nxt_v;
    const PhotonSoAView &remote_v = d_views->remote_v;
    const PhotonSoAView &finished_v = d_views->finished_v;
    const PhotonSoAView &paused_v = d_views->paused_v;
    // Step 1: Load ray packet and retire rays already at TransportEndTime or zero photons.
    const MorayStepParams &prm = *d_prm;
    const std::size_t ridx = static_cast<std::size_t>(ri);
    enzo::Real r_phot = cur_v.Photons[ridx];
    enzo::Coord r_ct = cur_v.CurrentTime[ridx];
    if (r_ct >= prm.TransportEndTime || r_phot <= enzo::Real(0.0)) {
      if constexpr (!SingleRankAdaptive) {
        if (r_ct >= prm.TransportEndTime && r_phot > enzo::Real(0.0) &&
            !prm.RadiativeTransferAdaptiveTimestep) {
          DevicePushPhotonSlot(
              finished_v, finished_cap, d_counters, kCntFinished, 6, r_phot, cur_v.Radius[ridx],
              cur_v.SourcePositionX[ridx], cur_v.SourcePositionY[ridx], cur_v.SourcePositionZ[ridx],
              cur_v.ipix[ridx], cur_v.level[ridx], cur_v.Type[ridx], cur_v.Energy[ridx],
              cur_v.CrossSection[ridx], cur_v.ColumnDensity[ridx], cur_v.SourcePositionDiff[ridx],
              cur_v.EmissionTimeInterval[ridx], cur_v.EmissionTime[ridx], r_ct,
              cur_v.SuperSourceID[ridx], cur_v.GridFlatID[ridx]);
        }
      }
      continue;
    }

    // Extract ray kinematics into scalar locals for register-resident NVPTX execution.
    enzo::Coord r_rad = cur_v.Radius[ridx];
    enzo::Coord s0 = cur_v.SourcePositionX[ridx];
    enzo::Coord s1 = cur_v.SourcePositionY[ridx];
    enzo::Coord s2 = cur_v.SourcePositionZ[ridx];
    const std::int32_t r_lvl = cur_v.level[ridx];
    const std::int32_t type = cur_v.Type[ridx];
    const enzo::Real r_energy_init = cur_v.Energy[ridx];
    const double r_xsec_init = cur_v.CrossSection[ridx];
    enzo::Real r_col = cur_v.ColumnDensity[ridx];
    const enzo::Coord r_edti_init = cur_v.EmissionTimeInterval[ridx];
    const std::int32_t r_ssid_init = cur_v.SuperSourceID[ridx];
    std::int32_t cur_fid = cur_v.GridFlatID[ridx];

    const RayDirData rd = LookupRayDirDevice(prm.ray_table, r_lvl, cur_v.ipix[ridx]);
    const enzo::Coord ux = rd.u[0], uy = rd.u[1], uz = rd.u[2];
    // Pack tiny signed direction signs {-1,0,+1}, r_lvl [0..15], type [0..15] into 1 uint32
    // to free 4 live integer registers across the inner DDA loop with zero memory loads.
    const std::uint32_t meta_pack = static_cast<std::uint32_t>(rd.dir[0] + 1) |
                                    (static_cast<std::uint32_t>(rd.dir[1] + 1) << 2) |
                                    (static_cast<std::uint32_t>(rd.dir[2] + 1) << 4) |
                                    (static_cast<std::uint32_t>(r_lvl & 31) << 6) |
                                    (static_cast<std::uint32_t>(type & 15) << 11);
    const enzo::Real r_omega = static_cast<enzo::Real>(rd.omega);

    // Intersect ray with super-source clustering sphere to find the PauseRadius regrid point.
    enzo::Coord PauseRadius = HugeRayDist();
    if (prm.RadiativeTransferSourceClustering) {
      if (r_ssid_init >= 0 && r_ssid_init < prm.ss_table.count && prm.ss_table.Valid != nullptr &&
          prm.ss_table.Valid[r_ssid_init] != 0) {
        const enzo::Coord r_merge =
            prm.RadiativeTransferPhotonMergeRadius *
            static_cast<enzo::Coord>(prm.ss_table.ClusteringRadius[r_ssid_init]);
        const enzo::Coord d0 = s0 - prm.ss_table.PosX[r_ssid_init];
        const enzo::Coord d1 = s1 - prm.ss_table.PosY[r_ssid_init];
        const enzo::Coord d2 = s2 - prm.ss_table.PosZ[r_ssid_init];
        const enzo::Coord d2_ss = d0 * d0 + d1 * d1 + d2 * d2;
        const enzo::Coord u_dot_d = static_cast<enzo::Coord>(rd.dir_vec[0]) * d0 +
                                    static_cast<enzo::Coord>(rd.dir_vec[1]) * d1 +
                                    static_cast<enzo::Coord>(rd.dir_vec[2]) * d2;
        const enzo::Coord disc = u_dot_d * u_dot_d - d2_ss + r_merge * r_merge;
        if (disc >= enzo::Coord(0.0)) {
          const enzo::Coord sqrt_term = enzo::sqrt(disc);
          PauseRadius = (sqrt_term > u_dot_d) ? (-u_dot_d + sqrt_term) : (-u_dot_d - sqrt_term);
          if (PauseRadius < enzo::Coord(0.0))
            PauseRadius = HugeRayDist();
        }
      }
    }

    // Resolve code-unit cross-sections (sigma[cm^2] * LengthUnits) and column cutoffs by type.
    // For IonizingOnly, store rate multipliers in enzo::Real (FP32) to cut live register count
    // inside the DDA loop without altering DeviceDepositHIAndHeat / HeI / HeII FP32 deposition.
    using RateT = std::conditional_t<IonizingOnly, enzo::Real, enzo::Coord>;
    RateT sig0 = RateT(0), sig1 = RateT(0), sig2 = RateT(0);
    [[maybe_unused]] enzo::Coord sig_lw = enzo::Coord(0), sig_ir = enzo::Coord(0),
                                 sig_h2ii = enzo::Coord(0);
    [[maybe_unused]] enzo::Real nSecHII = enzo::Real(1.0), nSecHeII = enzo::Real(1.0);
    enzo::Real min_tau_if = enzo::Real(1.0e30), tau_del = enzo::Real(1.0e30);

    if (type == kPhotonHI) {
      sig0 = static_cast<RateT>(static_cast<enzo::Coord>(r_xsec_init) * prm.LengthUnits);
      min_tau_if = static_cast<enzo::Real>(kMinTauIfront / r_xsec_init);
      tau_del = static_cast<enzo::Real>(kTauDeletePhoton / r_xsec_init);
    } else if (type == kPhotonHeI) {
      sig0 = static_cast<RateT>(FindCrossSectionInline(0, r_energy_init) * prm.LengthUnits);
      sig1 = static_cast<RateT>(static_cast<enzo::Coord>(r_xsec_init) * prm.LengthUnits);
      tau_del = static_cast<enzo::Real>(kTauDeletePhoton / r_xsec_init);
    } else if (type == kPhotonHeII) {
      sig0 = static_cast<RateT>(FindCrossSectionInline(0, r_energy_init) * prm.LengthUnits);
      sig1 = static_cast<RateT>(FindCrossSectionInline(1, r_energy_init) * prm.LengthUnits);
      sig2 = static_cast<RateT>(static_cast<enzo::Coord>(r_xsec_init) * prm.LengthUnits);
      tau_del = static_cast<enzo::Real>(kTauDeletePhoton / r_xsec_init);
    } else if constexpr (!IonizingOnly) {
      if (type == kPhotonLW) {
        sig_lw = static_cast<enzo::Coord>(static_cast<enzo::Real>(sigmaH2I_LW) * prm.LengthUnits);
        sig_h2ii = DeviceComputeH2IICrossSection(r_energy_init, prm.LengthUnits);
      } else if (type == kPhotonIR) {
        sig_ir =
            static_cast<enzo::Coord>(ComputeIRCrossSectionCGS(r_energy_init) * prm.LengthUnits);
        sig_h2ii = DeviceComputeH2IICrossSection(r_energy_init, prm.LengthUnits);
      } else if (type == kPhotonXRay) {
        // X-ray rays track primary ionization plus secondary-ion ratios nSecHII / nSecHeII.
        sig0 = FindCrossSectionInline(0, r_energy_init) * prm.LengthUnits;
        sig1 = FindCrossSectionInline(1, r_energy_init) * prm.LengthUnits;
        sig2 = FindCrossSectionInline(2, r_energy_init) * prm.LengthUnits;
        nSecHII = r_energy_init / kEnergyThresholds[kPhotonHI];
        nSecHeII = r_energy_init / kEnergyThresholds[kPhotonHeI];
        const double ms_cm2 =
            static_cast<double>(enzo::min(sig0, enzo::min(sig1, sig2))) / prm.LengthUnits;
        if (ms_cm2 > 0.0) {
          min_tau_if = static_cast<enzo::Real>(kMinTauIfront / ms_cm2);
          tau_del = static_cast<enzo::Real>(kTauDeletePhoton / ms_cm2);
        }
      } else if (type == kPhotonFUV) {
        tau_del = enzo::Real(2.0) * kTauDeletePhoton;
      } else {
#ifdef _OPENMP
#pragma omp atomic write
#endif
        d_counters[kCntErr] = 1;
        continue;
      }
    } else {
#ifdef _OPENMP
#pragma omp atomic write
#endif
      d_counters[kCntErr] = 1;
      continue;
    }

    // Precompute excess heating energies [eV / code time]; X-ray secondary mode passes full E.
    // For IonizingOnly, derive ex1/ex2 in-branch via 1 FMA from ex0 and f1 to free 2 live regs.
    const enzo::Coord f1_c = enzo::Coord(1.0) / r_edti_init;
    const bool xray_sec =
        (!IonizingOnly && type == kPhotonXRay && prm.RadiationXRaySecondaryIon != 0);
    const RateT f1 = static_cast<RateT>(f1_c);
    const RateT ex0 = static_cast<RateT>(
        xray_sec ? (f1_c * r_energy_init) : (f1_c * (r_energy_init - kEnergyThresholds[0])));
    [[maybe_unused]] const RateT ex1_gen =
        IonizingOnly
            ? RateT(0)
            : static_cast<RateT>(xray_sec ? (f1_c * r_energy_init)
                                          : (f1_c * (r_energy_init - kEnergyThresholds[1])));
    [[maybe_unused]] const RateT ex2_gen =
        IonizingOnly
            ? RateT(0)
            : static_cast<RateT>(xray_sec ? (f1_c * r_energy_init)
                                          : (f1_c * (r_energy_init - kEnergyThresholds[2])));
    [[maybe_unused]] const enzo::Coord ex_ir =
        IonizingOnly ? enzo::Coord(0) : (f1_c * (r_energy_init - kEnergyThresholds[4]));

    // Optional background-radiation flux floor for clustering rays (ionizing bands HI..HeII).
    enzo::Real flux_floor = enzo::Real(0.0);
    if (prm.RadiationFieldType > 0 && prm.RadiativeTransferSourceClustering > 0 &&
        type >= kPhotonHI && type <= kPhotonHeII) {
      enzo::Real bg = enzo::Real(0.0);
      RateT sig_type = RateT(0.0);
      if (type == kPhotonHI) {
        bg = prm.kphHI_bg;
        sig_type = sig0;
      } else if (type == kPhotonHeI) {
        bg = prm.kphHeI_bg;
        sig_type = sig1;
      } else if (type == kPhotonHeII) {
        bg = prm.kphHeII_bg;
        sig_type = sig2;
      }
      if (sig_type > RateT(0.0) && bg > enzo::Real(0.0)) {
        flux_floor =
            static_cast<enzo::Real>(static_cast<double>(prm.dtPhoton) *
                                    static_cast<double>(prm.RadiativeTransferFluxBackgroundLimit) *
                                    static_cast<double>(bg) / static_cast<double>(sig_type));
      }
    }

    const enzo::Real half_dt = enzo::Real(0.5) * static_cast<enzo::Real>(rd.dtheta);
    [[maybe_unused]] const enzo::Real r_energy = r_energy_init;
    bool alive = true;
    int zero_hops = 0;
    // Deferred terminal exit reason (0=dead, 1=need_grid, 2=split, 3=pause, 4=remote, 5=finished)
    // keeps DevicePushSplitChildren / DeviceRegridPausedVal / DevicePushPhotonSlot live ranges
    // strictly outside the hot inner DDA loop to slash GPU register pressure.
    int exit_code = 0;

    // Step 2: Patch-hopping loop; defer all terminal queue pushes until after loop exit.
    // Unify initial-boundary and DDA-exit routing into a single DeviceRoutePatchVal site
    // so NVPTX emits only one copy of the routing logic inside the loop.
    while (alive) {
      if (cur_fid < 0 || cur_fid >= prm.total_grids)
        break;
      const RTDeviceGridCtx &ctx = d_grid_ctx[cur_fid];
      if (!ctx.is_local) {
        if constexpr (!SingleRankAdaptive) {
          exit_code = 4;
        }
        break;
      }
      if (!ctx.valid)
        break;

      const std::int32_t dx_dir = static_cast<std::int32_t>(meta_pack & 3u) - 1;
      const std::int32_t dy_dir = static_cast<std::int32_t>((meta_pack >> 2) & 3u) - 1;
      const std::int32_t dz_dir = static_cast<std::int32_t>((meta_pack >> 4) & 3u) - 1;
      const std::int32_t r_lvl_u = static_cast<std::int32_t>((meta_pack >> 6) & 31u);
      const std::int32_t type_u = static_cast<std::int32_t>((meta_pack >> 11) & 15u);

      const DeviceDDALocResult loc =
          DeviceLocateInitialDDACellVal(ctx, s0, s1, s2, ux, uy, uz, dx_dir, dy_dir, dz_dir, r_rad);
      if (!loc.in_ghost) {
        if (ctx.parent_fid >= 0 && ++zero_hops <= 16) {
          cur_fid = ctx.parent_fid;
          continue;
        }
        break;
      }

      const std::int32_t init_cidx = loc.g0 + loc.g1 * ctx.offset[1] + loc.g2 * ctx.offset[2];
      const std::uint32_t an0 =
          static_cast<std::uint32_t>(ctx.GridEndIndex[0] - ctx.GridStartIndex[0] + 1);
      const std::uint32_t an1 =
          static_cast<std::uint32_t>(ctx.GridEndIndex[1] - ctx.GridStartIndex[1] + 1);
      const std::uint32_t an2 =
          static_cast<std::uint32_t>(ctx.GridEndIndex[2] - ctx.GridStartIndex[2] + 1);
      const bool init_out = (static_cast<std::uint32_t>(loc.g0 - ctx.GridStartIndex[0]) >= an0 ||
                             static_cast<std::uint32_t>(loc.g1 - ctx.GridStartIndex[1]) >= an1 ||
                             static_cast<std::uint32_t>(loc.g2 - ctx.GridStartIndex[2]) >= an2);
      // Defer ray if the patch's lazy subgrid marker slab has not yet been uploaded.
      if (ctx.all_self_marker == kSubgridMarkerUnknownLazy) {
        if (d_need_grid != nullptr) {
          d_need_grid[cur_fid] = 1;
        }
#ifdef _OPENMP
#pragma omp atomic update
#endif
        d_counters[kCntNeedGrid] += 1;
        exit_code = 1;
        break;
      }

      bool need_route = false;
      std::int32_t route_g0 = loc.g0, route_g1 = loc.g1, route_g2 = loc.g2;
      bool route_per_sc = false;
      enzo::Coord route_eps = enzo::Coord(0);

      const std::int32_t init_m = DeviceSubgridMarkerAt(ctx, cur_fid, init_cidx);
      if (init_out || init_m != cur_fid) {
        if (++zero_hops > 16)
          break;
        need_route = true;
        route_per_sc = (ctx.periodic_allowed != 0 && init_m == cur_fid);
        route_eps = enzo::Coord(0);
      } else {
        // Request lazy baryon slab upload and requeue ray when the patch slab is absent.
        if (ctx.d_baryon_slab == nullptr) {
          if (d_need_grid != nullptr) {
            d_need_grid[cur_fid] = 1;
          }
#ifdef _OPENMP
#pragma omp atomic update
#endif
          d_counters[kCntNeedGrid] += 1;
          exit_code = 1;
          break;
        }

        if (d_grid_touched[cur_fid] == 0) {
          d_grid_touched[cur_fid] = 1;
        }
        [[maybe_unused]] bool kdiss_marked = false;

        // Initialize register-resident DDA state, adaptive split radius, and rad-pressure factor.
        // Recompute inverse direction cosines once per patch entry to keep 12 double regs out of
        // the inner DDA loop's live set.
        const enzo::Coord p_iux = (dx_dir != 0) ? (enzo::Coord(1.0) / ux) : enzo::Coord(0.0);
        const enzo::Coord p_iuy = (dy_dir != 0) ? (enzo::Coord(1.0) / uy) : enzo::Coord(0.0);
        const enzo::Coord p_iuz = (dz_dir != 0) ? (enzo::Coord(1.0) / uz) : enzo::Coord(0.0);
        const enzo::Coord p_aux = (dx_dir > 0) ? p_iux : -p_iux;
        const enzo::Coord p_auy = (dy_dir > 0) ? p_iuy : -p_iuy;
        const enzo::Coord p_auz = (dz_dir > 0) ? p_iuz : -p_iuz;
        DeviceDDAState dda = DeviceInitDDAStateVal(ctx, loc, dx_dir, dy_dir, dz_dir, p_iux, p_iuy,
                                                   p_iuz, p_aux, p_auy, p_auz, s0, s1, s2, r_rad);
        // Track active-relative voxel indices inside the DDA loop (cuts 6 bounds regs -> 3 + 0
        // GridStartIndex subtractions inside DeviceEvalGeoCorrectionRel).
        dda.g0 -= ctx.GridStartIndex[0];
        dda.g1 -= ctx.GridStartIndex[1];
        dda.g2 -= ctx.GridStartIndex[2];

        const enzo::Coord s_split =
            (r_lvl_u < kMaxHealpixLevel)
                ? enzo::min(prm.SplitWithinRadius, static_cast<enzo::Coord>(ctx.dx0) *
                                                       prm.ray_table.split_unit_factor[r_lvl_u])
                : HugeRayDist();
        const enzo::Real min_flux =
            (ctx.level >= 0 && ctx.level < MorayStepParams::kMaxMorayLevels &&
             prm.level_min_flux[ctx.level] > enzo::Real(0))
                ? prm.level_min_flux[ctx.level]
                : ctx.MinimumPhotonFlux;
        const enzo::Real min_flux_area_inv = static_cast<enzo::Real>(min_flux * ctx.Area_inv);
        const enzo::Real eff_flux_omega =
            ((prm.RadiationFieldType > 0 && prm.RadiativeTransferSourceClustering > 0)
                 ? enzo::max(min_flux_area_inv, flux_floor)
                 : min_flux_area_inv) *
            r_omega;
        const enzo::Real rp_scale_f =
            prm.RadiationPressure
                ? static_cast<enzo::Real>(
                      erg_eV * static_cast<double>(f1) * static_cast<double>(ctx.Volume_inv) *
                      static_cast<double>(prm.RadiationPressureScale) *
                      static_cast<double>(cur_v.Energy[ridx]) / prm.rp_unit_denom)
                : enzo::Real(0.0);

        enzo::Real *const slab = ctx.d_baryon_slab;
        const std::int64_t fs = ctx.field_stride;
        [[maybe_unused]] std::uint32_t steps_in_patch = 0u;

        // Step 3: Inner DDA loop stepping voxel-by-voxel across the current patch.
        for (;;) {
          const bool oa = (static_cast<std::uint32_t>(dda.g0) >= an0 ||
                           static_cast<std::uint32_t>(dda.g1) >= an1 ||
                           static_cast<std::uint32_t>(dda.g2) >= an2);
          const std::int32_t mf = oa ? -1 : DeviceSubgridMarkerAt(ctx, cur_fid, dda.cidx);
          if (oa || mf != cur_fid) {
            r_rad = dda.s_curr;
            route_g0 = dda.g0 + ctx.GridStartIndex[0];
            route_g1 = dda.g1 + ctx.GridStartIndex[1];
            route_g2 = dda.g2 + ctx.GridStartIndex[2];
            route_per_sc = (oa && ctx.periodic_allowed != 0);
            route_eps = CoordEps();
            need_route = true;
            break;
          }

          // Split 1->4 once the ray crosses s_split inside SplitWithinRadius.
          const enzo::Coord s_face = DeviceNextDDAFace(dda);
          if (s_face > s_split && s_face < prm.SplitWithinRadius) {
            r_rad = dda.s_curr;
            exit_code = 2;
            alive = false;
            break;
          }

          const enzo::Coord oldr = dda.s_curr;
          const enzo::Coord dr = s_face - oldr;
          if (dr > enzo::Coord(0.0)) {
            // Clamp segment length by WalkEndTime and clustering PauseRadius sphere intersection.
            zero_hops = 0;
            enzo::Coord ddr = enzo::min(dr, prm.LightSpeed * (prm.WalkEndTime - r_ct));
            enzo::Coord cdt = ddr * prm.c_inv;
            bool PauseMe = false;

            if (oldr + ddr > PauseRadius) {
              enzo::Real frac = static_cast<enzo::Real>((PauseRadius - oldr) / ddr);
              frac = enzo::max(frac, static_cast<enzo::Real>(CoordEps()));
              ddr *= frac;
              cdt *= frac;
              PauseMe = true;
            }

            const enzo::Real sf2 =
                prm.geo_correction
                    ? DeviceEvalGeoCorrectionRel(ctx, dda.g0, dda.g1, dda.g2, oldr, ddr, s_face, s0,
                                                 s1, s2, ux, uy, uz, half_dt, CoordEps())
                    : enzo::Real(1.0);

            // Species-specific optical depth attenuation and atomic rate deposition.
            const std::int32_t cidx = dda.cidx;
            RateT dP = RateT(0.0);
            if (type_u == kPhotonHI) {
              const DepositHIResult dep = DeviceDepositHIAndHeat(
                  &slab[static_cast<std::int64_t>(ctx.f_kph0) * fs + cidx],
                  &slab[static_cast<std::int64_t>(ctx.f_gamma) * fs + cidx],
                  slab[static_cast<std::int64_t>(ctx.f_hi) * fs + cidx],
                  prm.ConvertToProperNumberDensity, ddr, static_cast<enzo::Coord>(sig0), r_phot,
                  sf2, static_cast<enzo::Coord>(f1), static_cast<enzo::Coord>(ex0),
                  prm.LengthUnits);
              dP = static_cast<RateT>(dep.dP);
              r_col += dep.dcol;
            } else if (type_u == kPhotonHeI || type_u == kPhotonHeII) {
              // Cascading HI -> HeI -> HeII absorption (0.25 converts He mass density to n_He).
              const RateT ddr_t = static_cast<RateT>(ddr);
              RateT ld = static_cast<RateT>(slab[static_cast<std::int64_t>(ctx.f_hi) * fs + cidx] *
                                            prm.ConvertToProperNumberDensity);
              const enzo::Real tau0 = static_cast<enzo::Real>(ld * ddr_t * sig0);
              const RateT dPi0 = static_cast<RateT>(DeviceAttenuatePhotons(r_phot, tau0));
              const RateT dP10 = dPi0 * static_cast<RateT>(sf2);
              DeviceAtomicAdd(&slab[static_cast<std::int64_t>(ctx.f_kph0) * fs + cidx],
                              static_cast<enzo::Real>(dP10 * f1));
              enzo::Real dg_sum = static_cast<enzo::Real>(dP10 * ex0);
              dP += dPi0;
              if (tau0 <= kTauThickLimit && ctx.f_hei >= 0) {
                ld = static_cast<RateT>(enzo::Real(0.25) *
                                        slab[static_cast<std::int64_t>(ctx.f_hei) * fs + cidx] *
                                        prm.ConvertToProperNumberDensity);
                const enzo::Real tau1 = static_cast<enzo::Real>(ld * ddr_t * sig1);
                const RateT dPi1 = static_cast<RateT>(DeviceAttenuatePhotons(r_phot, tau1));
                const RateT dP11 = dPi1 * static_cast<RateT>(sf2);
                if (ctx.f_kph1 >= 0) {
                  DeviceAtomicAdd(&slab[static_cast<std::int64_t>(ctx.f_kph1) * fs + cidx],
                                  static_cast<enzo::Real>(dP11 * f1));
                }
                const RateT ex1_v = IonizingOnly
                                        ? (ex0 - f1 * static_cast<RateT>(kEnergyThresholds[1] -
                                                                         kEnergyThresholds[0]))
                                        : ex1_gen;
                dg_sum += static_cast<enzo::Real>(dP11 * ex1_v);
                dP += dPi1;
                if (type_u == kPhotonHeII && tau1 <= kTauThickLimit && ctx.f_heii >= 0) {
                  ld = static_cast<RateT>(enzo::Real(0.25) *
                                          slab[static_cast<std::int64_t>(ctx.f_heii) * fs + cidx] *
                                          prm.ConvertToProperNumberDensity);
                  const enzo::Real tau2 = static_cast<enzo::Real>(ld * ddr_t * sig2);
                  const RateT dPi2 = static_cast<RateT>(DeviceAttenuatePhotons(r_phot, tau2));
                  const RateT dP12 = dPi2 * static_cast<RateT>(sf2);
                  if (ctx.f_kph2 >= 0) {
                    DeviceAtomicAdd(&slab[static_cast<std::int64_t>(ctx.f_kph2) * fs + cidx],
                                    static_cast<enzo::Real>(dP12 * f1));
                  }
                  const RateT ex2_v = IonizingOnly
                                          ? (ex0 - f1 * static_cast<RateT>(kEnergyThresholds[2] -
                                                                           kEnergyThresholds[0]))
                                          : ex2_gen;
                  dg_sum += static_cast<enzo::Real>(dP12 * ex2_v);
                  dP += dPi2;
                }
              }
              DeviceAtomicAdd(&slab[static_cast<std::int64_t>(ctx.f_gamma) * fs + cidx], dg_sum);
              r_col += static_cast<enzo::Real>(ld * ddr_t * static_cast<RateT>(prm.LengthUnits));
            } else if constexpr (!IonizingOnly) {
              if (type_u == kPhotonLW) {
                // Lyman-Werner H2 dissociation (DB96 / WG11 self-shielding or optically thin mode).
                enzo::Coord dP_raw = enzo::Coord(0.0);
                if (prm.MultiSpecies >= 2 && ctx.f_h2i >= 0 && ctx.f_kdissH2I >= 0) {
                  const enzo::Coord td = slab[static_cast<std::int64_t>(ctx.f_h2i) * fs + cidx] *
                                         prm.ConvertToProperNumberDensity;
                  if (prm.RadiativeTransferUseH2Shielding) {
                    const enzo::Coord drate = f1 * sig_lw * (ddr * ctx.Volume_inv);
                    enzo::Real sh1 = enzo::Real(1.0), sh2 = enzo::Real(1.0);
                    bool thin = false;
                    if (prm.RadiativeTransferH2ShieldType == 0) {
                      sh1 = DeviceEvalH2ShieldDB36(r_col);
                      r_col += static_cast<enzo::Real>(td * ddr * prm.LengthUnits);
                      sh2 = DeviceEvalH2ShieldDB36(r_col);
                      thin = (r_col < kDevThresholdDB36);
                    } else if (prm.RadiativeTransferH2ShieldType == 1 &&
                               ctx.d_temp_h2_shield != nullptr) {
                      // Doppler parameter b5 [km/s] = sqrt(k_B T / m_H) / 1e5 for WG11 shielding.
                      const enzo::Real b5 =
                          enzo::sqrt(enzo::Real(2.0 * kboltz) * ctx.d_temp_h2_shield[cidx] /
                                     enzo::Real(2.0 * mh)) /
                          enzo::Real(1.0e5);
                      sh1 = DeviceEvalH2ShieldWG11(r_col, b5);
                      r_col += static_cast<enzo::Real>(td * ddr * prm.LengthUnits);
                      sh2 = DeviceEvalH2ShieldWG11(r_col, b5);
                      thin = (r_col < kDevThresholdDB37);
                    }
                    dP_raw = thin ? enzo::Coord(0.0) : (r_phot * (enzo::Real(1.0) - sh2 / sh1));
                    dP = dP_raw;
                    const enzo::Real dkd = enzo::max<enzo::Real>(
                        static_cast<enzo::Real>(sf2 * r_phot * drate), enzo::Real(1.0e-20));
                    DeviceAtomicAdd(&slab[static_cast<std::int64_t>(ctx.f_kdissH2I) * fs + cidx],
                                    dkd);
                  } else {
                    const double dN = static_cast<double>(td * ddr);
                    const enzo::Real tlw =
                        static_cast<enzo::Real>(dN * static_cast<double>(sig_lw));
                    dP_raw = DeviceAttenuatePhotons(r_phot, tlw);
                    dP = dP_raw * sf2;
                    DeviceAtomicAdd(&slab[static_cast<std::int64_t>(ctx.f_kdissH2I) * fs + cidx],
                                    static_cast<enzo::Real>(dP * f1));
                    r_col += static_cast<enzo::Real>(dN * static_cast<double>(prm.LengthUnits));
                  }
                  if (!kdiss_marked) {
                    d_kdiss_touched[cur_fid] = 1;
                    kdiss_marked = true;
                  }
                  if (prm.RadiativeTransferH2IIDiss && ctx.f_h2ii >= 0 && ctx.f_kdissH2II >= 0) {
                    DeviceDepositH2IIDiss(
                        &slab[static_cast<std::int64_t>(ctx.f_kdissH2II) * fs + cidx],
                        slab[static_cast<std::int64_t>(ctx.f_h2ii) * fs + cidx],
                        prm.ConvertToProperNumberDensity, ddr, sig_h2ii, r_phot, sf2, f1);
                  }
                }
                if (ctx.f_fuv_rate >= 0) {
                  const enzo::Real dfuv = enzo::pe::EvaluateUnabsorbedLWFUVIncrement(
                      r_phot, static_cast<enzo::Real>(dP_raw), ddr, ctx.Volume_inv,
                      static_cast<enzo::Real>(f1), r_energy, prm.fuv_code_factor);
                  if (dfuv > enzo::Real(0.0)) {
                    DeviceAtomicAdd(&slab[static_cast<std::int64_t>(ctx.f_fuv_rate) * fs + cidx],
                                    dfuv);
                  }
                }
              } else if (type_u == kPhotonFUV) {
                auto field_ptr = [&](std::int16_t slot) noexcept -> const enzo::Real * {
                  return (slot >= 0) ? &slab[static_cast<std::int64_t>(slot) * fs] : nullptr;
                };
                const DepositFUVResult fuv_dep = DeviceEvaluateFUVCellSegment(
                    field_ptr(ctx.f_dens), field_ptr(ctx.f_hi), field_ptr(ctx.f_hii),
                    field_ptr(ctx.f_hm), field_ptr(ctx.f_h2i), field_ptr(ctx.f_h2ii),
                    field_ptr(ctx.f_metal), field_ptr(ctx.f_sn_colour), cidx,
                    static_cast<int>(prm.MultiSpecies), static_cast<double>(prm.h_mass_frac),
                    static_cast<double>(prm.DensityUnits), static_cast<double>(prm.LengthUnits),
                    ddr, ctx.Volume_inv, f1, r_phot, r_energy, prm.fuv_code_factor);
                dP = fuv_dep.dP;
                if (ctx.f_fuv_rate >= 0) {
                  DeviceAtomicAdd(&slab[static_cast<std::int64_t>(ctx.f_fuv_rate) * fs + cidx],
                                  fuv_dep.dfuv_rate);
                }
                r_col += fuv_dep.dtau;
              } else if (type_u == kPhotonIR) {
                if (prm.MultiSpecies >= 2 && ctx.f_hm >= 0 && ctx.f_kphHM >= 0) {
                  const enzo::Coord td = slab[static_cast<std::int64_t>(ctx.f_hm) * fs + cidx] *
                                         prm.ConvertToProperNumberDensity;
                  const enzo::Real tir = static_cast<enzo::Real>(td * ddr * sig_ir);
                  dP = DeviceAttenuatePhotons(r_phot, tir) * sf2;
                  DeviceAtomicAdd(&slab[static_cast<std::int64_t>(ctx.f_kphHM) * fs + cidx],
                                  static_cast<enzo::Real>(dP * f1));
                  DeviceAtomicAdd(&slab[static_cast<std::int64_t>(ctx.f_gamma) * fs + cidx],
                                  static_cast<enzo::Real>(dP * ex_ir));
                  if (prm.RadiativeTransferH2IIDiss && ctx.f_h2ii >= 0 && ctx.f_kdissH2II >= 0) {
                    DeviceDepositH2IIDiss(
                        &slab[static_cast<std::int64_t>(ctx.f_kdissH2II) * fs + cidx],
                        slab[static_cast<std::int64_t>(ctx.f_h2ii) * fs + cidx],
                        prm.ConvertToProperNumberDensity, ddr, sig_h2ii, r_phot, sf2, f1);
                  }
                }
              } else if (type_u == kPhotonXRay) {
                enzo::Real hf = enzo::Real(1.0), i20 = enzo::Real(1.0), i21 = enzo::Real(1.0);
                if (prm.RadiationXRaySecondaryIon && ctx.f_hii >= 0) {
                  const enzo::Real hiv = slab[static_cast<std::int64_t>(ctx.f_hi) * fs + cidx];
                  const enzo::Real hiiv = slab[static_cast<std::int64_t>(ctx.f_hii) * fs + cidx];
                  const enzo::Real htot = hiv + hiiv;
                  const enzo::Real xx = (htot > enzo::Real(0))
                                            ? enzo::max(hiiv / htot, enzo::Real(1.0e-4))
                                            : enzo::Real(1.0e-4);
                  hf = enzo::Real(0.9971) *
                       (enzo::Real(1.0) -
                        enzo::pow(enzo::Real(1.0) - enzo::pow(xx, enzo::Real(0.2663)),
                                  enzo::Real(1.3163)));
                  i20 = enzo::Real(0.3908) * nSecHII *
                        enzo::pow(enzo::Real(1.0) - enzo::pow(xx, enzo::Real(0.4092)),
                                  enzo::Real(1.7592));
                  i21 = enzo::Real(0.0554) * nSecHeII *
                        enzo::pow(enzo::Real(1.0) - enzo::pow(xx, enzo::Real(0.4614)),
                                  enzo::Real(1.6660));
                }
                enzo::Real dgx = enzo::Real(0.0);
                double ldN = 0.0;
                {
                  const enzo::Coord td = slab[static_cast<std::int64_t>(ctx.f_hi) * fs + cidx] *
                                         prm.ConvertToProperNumberDensity;
                  ldN = static_cast<double>(td * ddr);
                  const enzo::Real tx = static_cast<enzo::Real>(ldN * static_cast<double>(sig0));
                  const enzo::Coord dpx = DeviceAttenuatePhotonsXRay(r_phot, tx);
                  const enzo::Real dp1 = static_cast<enzo::Real>(dpx * sf2);
                  DeviceAtomicAdd(&slab[static_cast<std::int64_t>(ctx.f_kph0) * fs + cidx],
                                  static_cast<enzo::Real>(dp1 * f1 * i20));
                  dgx += static_cast<enzo::Real>(dp1 * ex0 * hf);
                  dP += dp1;
                }
                if (ctx.f_hei >= 0) {
                  const enzo::Coord td = enzo::Real(0.25) *
                                         slab[static_cast<std::int64_t>(ctx.f_hei) * fs + cidx] *
                                         prm.ConvertToProperNumberDensity;
                  ldN = static_cast<double>(td * ddr);
                  const enzo::Real tx = static_cast<enzo::Real>(ldN * static_cast<double>(sig1));
                  const enzo::Coord dpx = DeviceAttenuatePhotonsXRay(r_phot, tx);
                  const enzo::Real dp1 = static_cast<enzo::Real>(dpx * sf2);
                  if (ctx.f_kph1 >= 0) {
                    DeviceAtomicAdd(&slab[static_cast<std::int64_t>(ctx.f_kph1) * fs + cidx],
                                    static_cast<enzo::Real>(dp1 * f1 * i21));
                  }
                  dgx += static_cast<enzo::Real>(dp1 * ex1_gen * hf);
                  dP += dp1;
                }
                if (ctx.f_heii >= 0) {
                  const enzo::Coord td = enzo::Real(0.25) *
                                         slab[static_cast<std::int64_t>(ctx.f_heii) * fs + cidx] *
                                         prm.ConvertToProperNumberDensity;
                  ldN = static_cast<double>(td * ddr);
                  const enzo::Real tx = static_cast<enzo::Real>(ldN * static_cast<double>(sig2));
                  const enzo::Coord dpx = DeviceAttenuatePhotonsXRay(r_phot, tx);
                  const enzo::Real dp1 = static_cast<enzo::Real>(dpx * sf2);
                  if (ctx.f_kph2 >= 0) {
                    DeviceAtomicAdd(&slab[static_cast<std::int64_t>(ctx.f_kph2) * fs + cidx],
                                    static_cast<enzo::Real>(dp1 * f1));
                  }
                  dgx += static_cast<enzo::Real>(dp1 * ex2_gen * hf);
                  dP += dp1;
                }
                r_col += static_cast<enzo::Real>(ldN * static_cast<double>(prm.LengthUnits));
                if (prm.RadiationXRayComptonHeating && ctx.f_de >= 0 &&
                    ctx.d_temp_compton != nullptr) {
                  const enzo::Coord ded = slab[static_cast<std::int64_t>(ctx.f_de) * fs + cidx] *
                                          prm.ConvertToProperNumberDensity;
                  const double dNe = static_cast<double>(ded * ddr);
                  const enzo::Coord xE = r_energy / enzo::Coord(5.11e5);
                  const enzo::Coord xsig = enzo::Coord(sigma_thompson) *
                                           (enzo::Coord(1.0) - enzo::Coord(2.0) * xE +
                                            enzo::Coord(26.0 / 5.0) * xE * xE) *
                                           prm.LengthUnits;
                  const enzo::Coord tc = ctx.d_temp_compton[cidx];
                  const enzo::Coord eh = f1 * enzo::Coord(4.0 * kboltz) * tc * xE;
                  const enzo::Coord rE = enzo::Coord(4.0 * kboltz) * tc * xE / r_energy;
                  const enzo::Real tauc = static_cast<enzo::Real>(dNe * static_cast<double>(xsig));
                  const enzo::Coord dPc = DeviceAttenuatePhotonsXRay(r_phot, tauc);
                  const enzo::Coord dP1c = dPc * sf2;
                  dgx += static_cast<enzo::Real>(dP1c * eh);
                  dP += dP1c * rE;
                }
                DeviceAtomicAdd(&slab[static_cast<std::int64_t>(ctx.f_gamma) * fs + cidx], dgx);
              }
            }

            // Mark I-front cells, deposit radiation pressure, and update ray-segment counts.
            if (prm.RadiativeTransferHIIRestrictedTimestep &&
                (type_u == kPhotonHI || (!IonizingOnly && type_u == kPhotonXRay)) &&
                r_col > min_tau_if && ctx.d_ifront_mask != nullptr) {
              ctx.d_ifront_mask[cidx] = 1;
            }

            if (prm.RadiationPressure && dP > RateT(0.0) &&
                oldr >= cur_v.SourcePositionDiff[ridx] && ctx.f_rpres0 >= 0) {
              const enzo::Real rpb =
                  FastDivReal(static_cast<enzo::Real>(dP) * rp_scale_f,
                              slab[static_cast<std::int64_t>(ctx.f_dens) * fs + cidx]);
              DeviceAtomicAdd(&slab[static_cast<std::int64_t>(ctx.f_rpres0) * fs + cidx],
                              rpb * static_cast<enzo::Real>(ux));
              DeviceAtomicAdd(&slab[static_cast<std::int64_t>(ctx.f_rpres1) * fs + cidx],
                              rpb * static_cast<enzo::Real>(uy));
              DeviceAtomicAdd(&slab[static_cast<std::int64_t>(ctx.f_rpres2) * fs + cidx],
                              rpb * static_cast<enzo::Real>(uz));
            }

            if (ctx.f_ray_seg >= 0) {
              DeviceAtomicAdd(&slab[static_cast<std::int64_t>(ctx.f_ray_seg) * fs + cidx],
                              enzo::Real(1.0));
            }
            if constexpr (TrackRaySegs) {
              steps_in_patch += 1u;
            }

            r_ct += cdt;
            r_phot -= static_cast<enzo::Real>(dP);
            dda.s_curr = oldr + ddr;

            // Regrid ray onto super-source past merge sphere after exiting the inner DDA loop.
            if (PauseMe) {
              r_rad = dda.s_curr;
              exit_code = 3;
              alive = false;
              break;
            }

            // Retire ray on flux floor, optical depth, UV background, or WalkEndTime cutoff.
            const enzo::Real s_face_r = static_cast<enzo::Real>(s_face);
            if (r_phot < eff_flux_omega * (s_face_r * s_face_r) || r_col > tau_del) {
              alive = false;
              break;
            }
            if (r_ct >= prm.WalkEndTime) {
              if constexpr (!SingleRankAdaptive) {
                if (!prm.RadiativeTransferAdaptiveTimestep) {
                  r_rad = dda.s_curr;
                  exit_code = 5;
                }
              }
              alive = false;
              break;
            }
          }

          DeviceAdvanceDDA(dda, dx_dir, dy_dir, dz_dir, s_face);
        }
        // Flush accumulated ray segment count atomically once per patch traversal exit.
        if constexpr (TrackRaySegs) {
          if (steps_in_patch > 0u && d_grid_ray_segments != nullptr) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
            d_grid_ray_segments[cur_fid] += static_cast<unsigned long long>(steps_in_patch);
          }
        }
      }

      if (need_route) {
        const RouteResult rt =
            DeviceRoutePatchVal(ctx, prm, cur_fid, route_g0, route_g1, route_g2, ux, uy, uz, s0, s1,
                                s2, r_rad, route_per_sc, route_eps);
        if (!rt.alive) {
          alive = false;
        } else {
          cur_fid = rt.next_fid;
          r_rad = rt.radius;
          s0 = rt.sx;
          s1 = rt.sy;
          s2 = rt.sz;
        }
      }
    }

    // Step 4: Execute deferred terminal queue push outside the DDA loop's register frame.
    if (exit_code != 0) {
      const std::int32_t r_lvl_ex = static_cast<std::int32_t>((meta_pack >> 6) & 31u);
      const std::int32_t type_ex = static_cast<std::int32_t>((meta_pack >> 11) & 15u);
      const std::int64_t r_ipix_ex = cur_v.ipix[ridx];
      const enzo::Real r_energy_ex = cur_v.Energy[ridx];
      const double r_xsec_ex = cur_v.CrossSection[ridx];
      const enzo::Real r_sdiff_ex = cur_v.SourcePositionDiff[ridx];
      const enzo::Coord r_edti_ex = cur_v.EmissionTimeInterval[ridx];
      const enzo::Coord r_et_ex = cur_v.EmissionTime[ridx];
      const std::int32_t r_ssid_ex = cur_v.SuperSourceID[ridx];
      if (exit_code == 2) {
        DevicePushSplitChildren(nxt_v, next_cap, d_counters, r_phot, r_rad, s0, s1, s2, r_ipix_ex,
                                r_lvl_ex, type_ex, r_energy_ex, r_xsec_ex, r_col, r_sdiff_ex,
                                r_edti_ex, r_et_ex, r_ct, r_ssid_ex, cur_fid);
      } else if (exit_code == 3) {
        if constexpr (SingleRankAdaptive) {
          // Defer HEALPix vec2pix_nest regridding to RegridPausedRaysInPlaceDevice before merge.
          // Negative SourcePositionDiff (-1.0) flags raw paused rays awaiting regridding.
          DevicePushPhotonSlot(paused_v, paused_cap, d_counters, kCntPaused, 4, r_phot, r_rad, s0,
                               s1, s2, r_ipix_ex, r_lvl_ex, type_ex, r_energy_ex, r_xsec_ex, r_col,
                               enzo::Real(-1.0), r_edti_ex, r_et_ex, r_ct, r_ssid_ex, cur_fid);
        } else {
          const RTDeviceGridCtx &ctx_p = d_grid_ctx[cur_fid];
          const RayDirData rd_p = LookupRayDirDevice(prm.ray_table, r_lvl_ex, r_ipix_ex);
          const RegridResult rr =
              DeviceRegridPausedVal(ctx_p, d_grid_ctx, prm, cur_fid, r_ssid_ex, s0, s1, s2, r_rad,
                                    rd_p.dir_vec[0], rd_p.dir_vec[1], rd_p.dir_vec[2]);
          if (rr.alive && rr.dst_fid >= 0 && rr.dst_fid < prm.total_grids) {
            if (d_grid_ctx[rr.dst_fid].is_local && !d_grid_ctx[rr.dst_fid].is_secondary_replica) {
              DevicePushPhotonSlot(paused_v, paused_cap, d_counters, kCntPaused, 4, r_phot,
                                   rr.radius, rr.sx, rr.sy, rr.sz, rr.ipix, rr.level, type_ex,
                                   r_energy_ex, r_xsec_ex, r_col, enzo::Real(0), r_edti_ex, r_et_ex,
                                   rr.cur_time, r_ssid_ex, rr.dst_fid);
            } else {
              DevicePushPhotonSlot(remote_v, remote_cap, d_counters, kCntRemote, 2, r_phot,
                                   rr.radius, rr.sx, rr.sy, rr.sz, rr.ipix, rr.level, type_ex,
                                   r_energy_ex, r_xsec_ex, r_col, enzo::Real(0), r_edti_ex, r_et_ex,
                                   rr.cur_time, r_ssid_ex, -1 - rr.dst_fid);
            }
          } else if (rr.err != 0) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            d_counters[kCntErr] = 5;
          }
        }
      } else if (exit_code == 1) {
        DevicePushPhotonSlot(nxt_v, next_cap, d_counters, kCntNext, 1, r_phot, r_rad, s0, s1, s2,
                             r_ipix_ex, r_lvl_ex, type_ex, r_energy_ex, r_xsec_ex, r_col,
                             r_sdiff_ex, r_edti_ex, r_et_ex, r_ct, r_ssid_ex, cur_fid);
      } else if constexpr (!SingleRankAdaptive) {
        if (exit_code == 4) {
          DevicePushPhotonSlot(remote_v, remote_cap, d_counters, kCntRemote, 2, r_phot, r_rad, s0,
                               s1, s2, r_ipix_ex, r_lvl_ex, type_ex, r_energy_ex, r_xsec_ex, r_col,
                               r_sdiff_ex, r_edti_ex, r_et_ex, r_ct, r_ssid_ex, cur_fid);
        } else if (exit_code == 5) {
          DevicePushPhotonSlot(finished_v, finished_cap, d_counters, kCntFinished, 6, r_phot, r_rad,
                               s0, s1, s2, r_ipix_ex, r_lvl_ex, type_ex, r_energy_ex, r_xsec_ex,
                               r_col, r_sdiff_ex, r_edti_ex, r_et_ex, r_ct, r_ssid_ex, cur_fid);
        }
      }
    }
  }
}

inline void RunMorayWavefrontGeneralDevice(
    const MorayStepParams *d_prm, const RTDeviceGridCtx *d_grid_ctx, std::int32_t n_active,
    PhotonSoAConstView cur_v, PhotonSoAView nxt_v, std::int32_t next_cap, PhotonSoAView remote_v,
    std::int32_t remote_cap, PhotonSoAView finished_v, std::int32_t finished_cap,
    PhotonSoAView paused_v, std::int32_t paused_cap, std::int32_t *d_counters,
    std::uint8_t *d_grid_touched, std::uint8_t *d_kdiss_touched,
    std::uint8_t *d_need_grid = nullptr, unsigned long long *d_grid_ray_segments = nullptr) {
  RunMorayWavefrontGeneralDeviceImpl<false>(d_prm, d_grid_ctx, n_active, cur_v, nxt_v, next_cap,
                                            remote_v, remote_cap, finished_v, finished_cap,
                                            paused_v, paused_cap, d_counters, d_grid_touched,
                                            d_kdiss_touched, d_need_grid, d_grid_ray_segments);
}

// Unified dispatcher choosing the low-register HI-only, ionizing-only (HI/HeI/HeII), or
// general multi-frequency kernel.
inline void RunMorayWavefrontStepDevice(
    const MorayStepParams &prm_host, const MorayStepParams *d_prm,
    const RTDeviceGridCtx *d_grid_ctx, std::int32_t n_active, PhotonSoAConstView cur_v,
    PhotonSoAView nxt_v, std::int32_t next_cap, PhotonSoAView remote_v, std::int32_t remote_cap,
    PhotonSoAView finished_v, std::int32_t finished_cap, PhotonSoAView paused_v,
    std::int32_t paused_cap, std::int32_t *d_counters, std::uint8_t *d_grid_touched,
    std::uint8_t *d_kdiss_touched, bool hi_only_rays, std::uint8_t *d_need_grid = nullptr,
    unsigned long long *d_grid_ray_segments = nullptr, bool ionizing_only_rays = false) {
  if (n_active <= 0)
    return;
  const bool fast_hi = hi_only_rays && prm_host.RadiativeTransferHydrogenOnly &&
                       !prm_host.RadiativeTransferSourceClustering && !prm_host.RadiationPressure;
  const bool single_rank_adaptive =
      (prm_host.RadiativeTransferAdaptiveTimestep != 0 && remote_cap == 0 && finished_cap == 0);
  if (fast_hi) {
    RunMorayWavefrontHIOnlyDevice(d_prm, d_grid_ctx, n_active, cur_v, nxt_v, next_cap, remote_v,
                                  remote_cap, finished_v, finished_cap, d_counters, d_grid_touched,
                                  d_need_grid, d_grid_ray_segments);
  } else if (ionizing_only_rays && single_rank_adaptive && d_grid_ray_segments == nullptr) {
    RunMorayWavefrontGeneralDeviceImpl<true, true, false>(
        d_prm, d_grid_ctx, n_active, cur_v, nxt_v, next_cap, remote_v, remote_cap, finished_v,
        finished_cap, paused_v, paused_cap, d_counters, d_grid_touched, d_kdiss_touched,
        d_need_grid, d_grid_ray_segments);
  } else if (ionizing_only_rays && single_rank_adaptive) {
    RunMorayWavefrontGeneralDeviceImpl<true, true, true>(
        d_prm, d_grid_ctx, n_active, cur_v, nxt_v, next_cap, remote_v, remote_cap, finished_v,
        finished_cap, paused_v, paused_cap, d_counters, d_grid_touched, d_kdiss_touched,
        d_need_grid, d_grid_ray_segments);
  } else if (ionizing_only_rays) {
    RunMorayWavefrontGeneralDeviceImpl<true, false>(
        d_prm, d_grid_ctx, n_active, cur_v, nxt_v, next_cap, remote_v, remote_cap, finished_v,
        finished_cap, paused_v, paused_cap, d_counters, d_grid_touched, d_kdiss_touched,
        d_need_grid, d_grid_ray_segments);
  } else {
    RunMorayWavefrontGeneralDeviceImpl<false, false>(
        d_prm, d_grid_ctx, n_active, cur_v, nxt_v, next_cap, remote_v, remote_cap, finished_v,
        finished_cap, paused_v, paused_cap, d_counters, d_grid_touched, d_kdiss_touched,
        d_need_grid, d_grid_ray_segments);
  }
}

// Pure-SPMD SuperSourceID presence flag over a device photon queue (zero global atomics!).
// Callers (`ComputeEagerReadySuperSources`, `ComputeFrontierReadySuperSources`, and MPI
// `MPI_Allreduce(MPI_SUM)`) only test presence (`> 0` vs `== 0`), so a read-first idempotent
// store `if (d_hist[sid] == 0) d_hist[sid] = 1` eliminates massive L2 atomic contention across
// hundreds of thousands of rays colliding on ~100 SuperSource bins.
inline void AccumulateSuperSourceHistDevice(PhotonSoAConstView q_v, std::int32_t n_rays,
                                            std::int32_t n_ss, std::int32_t *d_hist) {
  if (n_rays <= 0 || n_ss <= 0 || d_hist == nullptr)
    return;
  const std::int32_t *d_ssid = q_v.SuperSourceID;
  const enzo::Real *d_phot = q_v.Photons;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_ssid, d_phot, d_hist)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
  for (std::int32_t i = 0; i < n_rays; ++i) {
    if (d_phot != nullptr && d_phot[i] <= enzo::Real(0.0)) {
      continue;
    }
    const std::int32_t sid = d_ssid[i];
    if (sid >= 0 && sid < n_ss && d_hist[sid] == 0) {
      d_hist[sid] = 1;
    }
  }
}

// Fused 2-queue SuperSourceID presence kernel (active into d_hist[0..n_ss-1], paused into
// d_hist[n_ss..2*n_ss-1]) in a single GPU launch with zero global atomics.
inline void AccumulateSuperSourceHistPairDevice(PhotonSoAConstView act_v, std::int32_t n_act,
                                                PhotonSoAConstView pau_v, std::int32_t n_pau,
                                                std::int32_t n_ss, std::int32_t *d_hist) {
  const std::int32_t total = n_act + n_pau;
  if (total <= 0 || n_ss <= 0 || d_hist == nullptr)
    return;
  const std::int32_t *d_act_sid = act_v.SuperSourceID;
  const std::int32_t *d_pau_sid = pau_v.SuperSourceID;
  const enzo::Real *d_pau_phot = pau_v.Photons;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_act_sid, d_pau_sid, d_pau_phot, d_hist) firstprivate(n_act, n_ss, total)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
  for (std::int32_t i = 0; i < total; ++i) {
    if (i < n_act) {
      const std::int32_t sid = d_act_sid[i];
      if (sid >= 0 && sid < n_ss && d_hist[sid] == 0) {
        d_hist[sid] = 1;
      }
    } else {
      const std::int32_t pi = i - n_act;
      if (d_pau_phot != nullptr && d_pau_phot[pi] <= enzo::Real(0.0)) {
        continue;
      }
      const std::int32_t sid = d_pau_sid[pi];
      if (sid >= 0 && sid < n_ss && d_hist[n_ss + sid] == 0) {
        d_hist[n_ss + sid] = 1;
      }
    }
  }
}

// Pure-SPMD batched end-of-transport I-front max-kph reduction (zero Generic mode, zero CAS).
struct IfrontReduceSlot {
  const enzo::Real *d_kph0 = nullptr;
  std::uint8_t *d_mask = nullptr;
  std::int32_t size = 0;
  std::int32_t fid = 0;
};

struct IfrontLaneRes {
  enzo::Real val = enzo::Real(0.0);
  std::int32_t idx = -1;
};

// Compute per-grid maximum kph0 over masked I-front cells (d_mask[c] != 0) across nslots grids.
// Reduces 256 strided threads per grid into 1 team-shared deterministic winner on device (cutting
// D2H readback and host reduction by 256x) and optionally clears touched d_mask bytes in-place so
// persistent d_ifront_slab avoids per-step full-hierarchy zeroing.
inline void ReduceMorayIfrontMaxDevice(const IfrontReduceSlot *d_slots, std::int32_t nslots,
                                       std::vector<enzo::Real> &h_out_max,
                                       std::vector<std::int32_t> &h_out_idx,
                                       bool clear_mask = false) {
  h_out_max.assign(static_cast<std::size_t>(nslots), enzo::Real(0));
  h_out_idx.assign(static_cast<std::size_t>(nslots), -1);
  if (nslots <= 0)
    return;

  enzo::staging::StagingPack res_pack;
  const auto sl_res = res_pack.reserve<IfrontLaneRes>(static_cast<std::size_t>(nslots));
  res_pack.allocate();
  IfrontLaneRes *d_res = res_pack.device_ptr(sl_res);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  constexpr int kRedTPB = 256;
#pragma omp target teams num_teams(nslots) thread_limit(kRedTPB) is_device_ptr(d_slots, d_res) \
    firstprivate(clear_mask)
  {
    enzo::Real sh_v[kRedTPB];
    std::int32_t sh_i[kRedTPB];
#pragma omp parallel num_threads(kRedTPB)
    {
      const std::int32_t s_id = static_cast<std::int32_t>(omp_get_team_num());
      const int lane = omp_get_thread_num();
      const int nth = omp_get_num_threads();
      const IfrontReduceSlot s = d_slots[s_id];
      enzo::Real best_v = enzo::Real(0.0);
      std::int32_t best_i = -1;
      for (std::int32_t c = lane; c < s.size; c += nth) {
        if (s.d_mask[c] != 0) {
          if (clear_mask) {
            s.d_mask[c] = 0;
          }
          const enzo::Real v = s.d_kph0[c];
          if (best_i < 0 || v > best_v) {
            best_v = v;
            best_i = c;
          }
        }
      }
      sh_v[lane] = best_v;
      sh_i[lane] = best_i;
#pragma omp barrier
      for (int off = kRedTPB / 2; off > 0; off >>= 1) {
        if (lane < off && lane + off < nth) {
          const enzo::Real ov = sh_v[lane + off];
          const std::int32_t oi = sh_i[lane + off];
          const enzo::Real bv = sh_v[lane];
          const std::int32_t bi = sh_i[lane];
          if (oi >= 0 && (bi < 0 || ov > bv || (ov == bv && oi < bi))) {
            sh_v[lane] = ov;
            sh_i[lane] = oi;
          }
        }
#pragma omp barrier
      }
      if (lane == 0) {
        d_res[s_id].val = sh_v[0];
        d_res[s_id].idx = sh_i[0];
      }
    }
  }
#else
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (std::int32_t s_id = 0; s_id < nslots; s_id++) {
    const IfrontReduceSlot s = d_slots[s_id];
    enzo::Real best_v = enzo::Real(0.0);
    std::int32_t best_i = -1;
    for (std::int32_t c = 0; c < s.size; c++) {
      if (s.d_mask[c] != 0) {
        if (clear_mask) {
          s.d_mask[c] = 0;
        }
        const enzo::Real v = s.d_kph0[c];
        if (best_i < 0 || v > best_v) {
          best_v = v;
          best_i = c;
        }
      }
    }
    d_res[s_id].val = best_v;
    d_res[s_id].idx = best_i;
  }
#endif

  res_pack.download_slice(sl_res, 0, enzo::target::FieldGroupIndex::kCount);
  const IfrontLaneRes *h_res = res_pack.host_ptr(sl_res);
  for (std::int32_t s = 0; s < nslots; s++) {
    h_out_max[s] = h_res[s].val;
    h_out_idx[s] = h_res[s].idx;
  }
}
#endif  // !defined(ENZO_GPU_GRAPH_DEVICE)

}  // namespace enzo_rt

#undef ENZO_MORAY_SOA_FIELDS
#undef ENZO_MORAY_INLINE

#endif  // ENZO_RT_MORAY_DEVICE_KERNELS_H_
