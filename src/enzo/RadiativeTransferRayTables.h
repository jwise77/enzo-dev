/***********************************************************************
/
/  RADIATIVE TRANSFER RAY TABLES & AMANATIDES-WOO DDA HELPERS
/
/  PURPOSE:
/    1. Precomputed multi-level HEALPix NESTED direction / inverse-direction
/       lookup table (levels 0..6 cached in L3, seamless pix2vec_nest64
/       fallback for levels 7..29) plus analytical per-level split factors.
/    2. Pointer-free flat SuperSourceTable indexed by LeafID for O(1)
/       source-clustering lookups without host pointers in ray SoA buffers.
/    3. Single-source Moray physics constants, voxel localization, periodic
/       domain-boundary wrap helpers, numerically stable optical-depth
/       attenuation, and Amanatides & Woo (1987) 3D DDA stepping helpers
/       shared by the transport kernel and unit tests.
/
************************************************************************/
#ifndef __RADIATIVE_TRANSFER_RAY_TABLES_H
#define __RADIATIVE_TRANSFER_RAY_TABLES_H

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>
#endif

#include "EnzoDeviceIntrinsics.h"
#include "EnzoGraphDeviceStd.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"
#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include "RadiativeTransferHealpixRoutines64.h"
#include "phys_constants.h"
#else
#include "EnzoPhysConstants.h"
#endif

#if defined(ENZO_GPU_GRAPH_DEVICE)
#if defined(__clang__) || defined(__GNUC__)
#define ENZO_RT_INLINE [[gnu::always_inline]] ENZO_HD inline
#else
#define ENZO_RT_INLINE ENZO_HD inline
#endif
#elif defined(__GNUC__) || defined(__clang__)
#define ENZO_RT_INLINE __attribute__((always_inline)) inline
#else
#define ENZO_RT_INLINE inline
#endif

struct SuperSourceEntry;

namespace enzo_rt {

// OpenMP target-declared constants, cross-sections, HEALPix, and DDA helpers.
ENZO_BEGIN_DECLARE_TARGET

inline constexpr std::int32_t kMaxHealpixLevel = 29;
inline constexpr std::int32_t kMaxCachedHealpixLevel = 6;
inline constexpr std::size_t kCachedHealpixEntries = 65532;  // sum_{l=0}^6 12*4^l

// Single-source Moray radiative transfer physics constants
inline constexpr enzo::Real kMinTauIfront = enzo::Real(0.1);
inline constexpr enzo::Real kTauDeletePhoton = enzo::Real(10.0);
inline constexpr enzo::Real kTauThickLimit = enzo::Real(20.0);
// Minimum H2 self-shielding transmission factor f_sh(N_H2, b5) below which a shielded
// Lyman-Werner ray is retired (WG11: N_H2 ~ 4.4e21 cm^-2; DB96: N_H2 = 1e22 cm^-2).
inline constexpr enzo::Real kMinH2ShieldDelete = enzo::Real(1.0e-6);
// Indexed by Moray photon type: {iHI, iHeI, iHeII, LW, IR, XRAYS} [eV]
inline constexpr enzo::Real kEnergyThresholds[6] = {enzo::Real(13.6),  enzo::Real(24.6),
                                                    enzo::Real(54.4),  enzo::Real(11.2),
                                                    enzo::Real(0.755), enzo::Real(100.0)};

// Convert RadiativeTransferRayMaximumLength (in domain-width box units) to code length.
// Scaling by max_d (DomainRightEdge[d] - DomainLeftEdge[d]) preserves exact 1:1 behavior
// for [0, 1]^3 domains while avoiding premature truncation in non-unit boxes.
template <typename WidthT>
ENZO_RT_INLINE enzo::Coord ComputeMaxRayLengthCode(enzo::Real ray_max_length_box_units,
                                                   const WidthT domain_width[3]) noexcept {
  const enzo::Coord w0 = static_cast<enzo::Coord>(domain_width[0]);
  const enzo::Coord w1 = static_cast<enzo::Coord>(domain_width[1]);
  const enzo::Coord w2 = static_cast<enzo::Coord>(domain_width[2]);
  const enzo::Coord max_w = enzo::max(w0, enzo::max(w1, w2));
  const enzo::Coord scale = (max_w > enzo::Coord(0.0)) ? max_w : enzo::Coord(1.0);
  return static_cast<enzo::Coord>(ray_max_length_box_units) * scale;
}

// Return whether photon_type is subject to the recombination-calibrated MinimumPhotonFlux
// deletion floor. Non-ionizing LW (3) and IR (4) bands are exempt so weak SMS/Pop III LW
// and IR rays are not truncated by the dx^-2 HII-recombination floor in deep AMR patches.
ENZO_RT_INLINE bool UsesMinimumPhotonFluxFloor(std::int32_t photon_type) noexcept {
  return (photon_type != 3) && (photon_type != 4);
}

// Compute the column-density (cm^-2) or optical-depth retirement ceiling for a Moray ray
// by photon_type. Continuum bands (HI/HeI/HeII/IR/XRAYS, and unshielded LW) retire at
// tau = kTauDeletePhoton (e^-10 ~ 4.5e-5); dust FUV retires at 2 * kTauDeletePhoton;
// shielded LW delegates retirement to f_sh < kMinH2ShieldDelete (returning 1e30 here).
ENZO_RT_INLINE enzo::Real ComputeTauDeleteColumn(std::int32_t photon_type, double sigma_cm2,
                                                 bool use_h2_shielding) noexcept {
  if (photon_type == 8) {  // FUVPEHEATING (ColumnDensity tracks dust optical depth tau_FUV)
    return enzo::Real(2.0) * kTauDeletePhoton;
  }
  if (photon_type == 3 && use_h2_shielding) {  // Shielded LW retires on f_sh < kMinH2ShieldDelete
    return enzo::Real(1.0e30);
  }
  if ((photon_type >= 0 && photon_type <= 5) && sigma_cm2 > 0.0) {
    return static_cast<enzo::Real>(static_cast<double>(kTauDeletePhoton) / sigma_cm2);
  }
  return enzo::Real(1.0e30);
}

ENZO_RT_INLINE constexpr std::int64_t HealpixNside(std::int32_t lvl) noexcept {
  return std::int64_t(1) << lvl;
}

ENZO_RT_INLINE constexpr std::int64_t HealpixNpix(std::int32_t lvl) noexcept {
  return std::int64_t(12) << (2 * lvl);
}

#if defined(ENZO_GRAPH_F64_AS_U64)
using RtF64Slot = std::uint64_t;
using RtMathT = float;
ENZO_RT_INLINE float RtSlotToMath(RtF64Slot s) noexcept {
  return enzo::graph_f64::to_float(s);
}
ENZO_RT_INLINE enzo::Real RtSlotToReal(RtF64Slot s) noexcept {
  return static_cast<enzo::Real>(enzo::graph_f64::to_float(s));
}
ENZO_RT_INLINE enzo::Coord RtSlotToCoord(RtF64Slot s) noexcept {
  return static_cast<enzo::Coord>(enzo::graph_f64::to_float(s));
}
#else
using RtF64Slot = double;
using RtMathT = double;
ENZO_RT_INLINE double RtSlotToMath(RtF64Slot s) noexcept {
  return s;
}
ENZO_RT_INLINE enzo::Real RtSlotToReal(RtF64Slot s) noexcept {
  return static_cast<enzo::Real>(s);
}
ENZO_RT_INLINE enzo::Coord RtSlotToCoord(RtF64Slot s) noexcept {
  return static_cast<enzo::Coord>(s);
}
#endif

template <typename T>
ENZO_RT_INLINE T RtFloor(T x) noexcept {
#if defined(ENZO_GRAPH_OPENCL_CPP)
  return floor(x);
#else
  return std::floor(x);
#endif
}

template <typename T>
ENZO_RT_INLINE T RtCos(T x) noexcept {
#if defined(ENZO_GRAPH_OPENCL_CPP)
  return cos(x);
#else
  return std::cos(x);
#endif
}

template <typename T>
ENZO_RT_INLINE T RtSin(T x) noexcept {
#if defined(ENZO_GRAPH_OPENCL_CPP)
  return sin(x);
#else
  return std::sin(x);
#endif
}

// Inline Newton-Raphson FP64 reciprocal/division/sqrt routed through EnzoDeviceIntrinsics.h
// (eliminates libdevice ABI stack frames on CUDA while preserving full 53-bit IEEE double
// accuracy and exact host/OpenMP/128-bit fallback behavior).
template <typename T>
ENZO_RT_INLINE T RtRcp(T a) noexcept {
  if constexpr (sizeof(T) == 8) {
    return static_cast<T>(enzo::device::fast_rcp_f64(static_cast<double>(a)));
  }
  return static_cast<T>(1.0) / a;
}

template <typename T>
ENZO_RT_INLINE T RtDiv(T num, T den) noexcept {
  if constexpr (sizeof(T) == 8) {
    return static_cast<T>(
        enzo::device::fast_div_f64(static_cast<double>(num), static_cast<double>(den)));
  }
  return num / den;
}

template <typename T>
ENZO_RT_INLINE T RtSqrt(T x) noexcept {
  if constexpr (sizeof(T) == 8) {
    return static_cast<T>(enzo::device::fast_sqrt_f64(static_cast<double>(x)));
  }
  return enzo::sqrt(x);
}

ENZO_RT_INLINE RtMathT HealpixOmega(std::int32_t lvl) noexcept {
  return RtDiv(static_cast<RtMathT>(4.0 * enzo::phys::pi), static_cast<RtMathT>(HealpixNpix(lvl)));
}

ENZO_RT_INLINE constexpr enzo::Coord DirZeroTol() noexcept {
  return (sizeof(enzo::Coord) == 4) ? enzo::Coord(1.0e-6) : enzo::Coord(1.0e-14);
}

ENZO_RT_INLINE constexpr enzo::Coord RelTol() noexcept {
  return (sizeof(enzo::Coord) == 4) ? enzo::Coord(1.0e-5) : enzo::Coord(1.0e-12);
}

ENZO_RT_INLINE constexpr enzo::Coord ProbeFrac() noexcept {
  return (sizeof(enzo::Coord) == 4) ? enzo::Coord(1.0e-4) : enzo::Coord(1.0e-6);
}

ENZO_RT_INLINE constexpr enzo::Coord HugeRayDist() noexcept {
  return enzo::Coord(1.0e30);
}

ENZO_RT_INLINE constexpr enzo::Coord CoordEps() noexcept {
  return (sizeof(enzo::Coord) == 4) ? enzo::Coord(1.0e-6) : enzo::Coord(1.0e-12);
}

ENZO_RT_INLINE constexpr enzo::Real RealEps() noexcept {
  return (sizeof(enzo::Real) == 4) ? enzo::Real(1.0e-6) : enzo::Real(1.0e-12);
}

// Fast 1-NR FP32 reciprocal on NVPTX (< 1 ULP IEEE FP32, zero div slowpath calls).
ENZO_RT_INLINE enzo::Real FastRecipReal(enzo::Real x) noexcept {
  if constexpr (sizeof(enzo::Real) == 4) {
    return static_cast<enzo::Real>(enzo::device::fast_rcp_f32(static_cast<float>(x)));
  }
  return enzo::Real(1.0) / x;
}

// Fast 1-NR FP32 division on NVPTX; exact IEEE division on CPU and FP64 targets
// so host and double-precision solvers keep bitwise parity with gold-standard answers.
ENZO_RT_INLINE enzo::Real FastDivReal(enzo::Real num, enzo::Real den) noexcept {
#if defined(__NVPTX__)
  if constexpr (sizeof(enzo::Real) == 4) {
    return num * FastRecipReal(den);
  }
#endif
  return num / den;
}

// Inline FP32 a^b for strictly positive normal a (0 libm CALLs, ~2 ULP FP32 accuracy).
ENZO_RT_INLINE float FastPowPosF32(float a, float b) noexcept {
  if (!(a > 0.0f)) {
    return 0.0f;
  }
  std::uint32_t bits = 0u;
  std::memcpy(&bits, &a, sizeof(float));
  int e = static_cast<int>((bits >> 23) & 0xFFu) - 127;
  const std::uint32_t m_bits = (bits & 0x007FFFFFu) | (127u << 23);
  float m = 1.0f;
  std::memcpy(&m, &m_bits, sizeof(float));
  if (m > 1.4142135623730951f) {
    m *= 0.5f;
    e += 1;
  }
  const float u = (m - 1.0f) * static_cast<float>(FastRecipReal(static_cast<enzo::Real>(m + 1.0f)));
  const float u2 = u * u;
  const float ln_m =
      2.0f * u *
      (1.0f + u2 * (0.333333343f + u2 * (0.2f + u2 * (0.142857149f + u2 * 0.111111112f))));
  const float y = b * (static_cast<float>(e) + ln_m * 1.4426950408889634f);
  if (y <= -126.0f) {
    return 0.0f;
  }
  if (y >= 127.0f) {
    return 3.402823466e+38f;
  }
  const int k = static_cast<int>(RtFloor(y + 0.5f));
  const float r = (y - static_cast<float>(k)) * 0.6931471805599453f;
  const float p =
      1.0f +
      r * (1.0f + r * (0.5f + r * (0.16666667f +
                                   r * (0.041666668f + r * (0.008333334f + r * 0.0013888889f)))));
  const std::uint32_t sc_bits = static_cast<std::uint32_t>(127 + k) << 23;
  float sc = 1.0f;
  std::memcpy(&sc, &sc_bits, sizeof(float));
  return p * sc;
}

// Single-source Verner et al. (1996) photo-ionization cross-section [cm^2],
// callable on both CPU and GPU OpenMP target devices.
ENZO_RT_INLINE enzo::Coord FindCrossSectionInline(int type, enzo::Real energy) noexcept {
  using R = enzo::Real;
  R e0 = R(0.0), sigma0 = R(0.0), ya = R(0.0), P = R(0.0), yw = R(0.0), y0 = R(0.0), y1 = R(0.0);
  switch (type) {
    case 0:  // HI
      e0 = R(4.298e-1);
      sigma0 = R(5.475e4);
      ya = R(32.88);
      P = R(2.963);
      break;
    case 1:  // HeI
      e0 = R(13.61);
      sigma0 = R(9.492e2);
      ya = R(1.469);
      P = R(3.188);
      yw = R(2.039);
      y0 = R(0.4434);
      y1 = R(2.136);
      break;
    case 2:  // HeII
      e0 = R(1.720);
      sigma0 = R(1.369e4);
      ya = R(32.88);
      P = R(2.963);
      break;
    case 3:  // Lyman-Werner
      return static_cast<enzo::Coord>(enzo::phys::sigmaH2I_LW);
    default:
      return static_cast<enzo::Coord>(R(1.0e-20));
  }
  R fy = R(1.0);
  if (type != 3) {
    const R x = FastDivReal(energy, e0) - y0;
    const R y = enzo::sqrt(x * x + y1 * y1);
#if defined(__NVPTX__)
    if constexpr (sizeof(R) == 4) {
      fy = ((x - R(1.0)) * (x - R(1.0)) + yw * yw) * FastPowPosF32(y, R(0.5) * P - R(5.5)) *
           FastPowPosF32(R(1.0) + enzo::sqrt(y * FastRecipReal(ya)), -P);
    } else
#endif
    {
      fy = ((x - R(1.0)) * (x - R(1.0)) + yw * yw) * enzo::pow(y, R(0.5) * P - R(5.5)) *
           enzo::pow(R(1.0) + enzo::sqrt(y / ya), -P);
    }
  }
  return static_cast<enzo::Coord>(sigma0 * fy * R(1.0e-18));
}

// Stancil et al. (1994) H2^+ photodissociation cross-section [cm^2].
ENZO_RT_INLINE enzo::Coord ComputeH2IICrossSectionCGS(enzo::Real energy_eV) noexcept {
  using R = enzo::Real;
  const R a = R(3.35485518), b = R(0.93891875), c = R(-0.01176537);
  const R X = enzo::log(energy_eV / R(8.0));
  return static_cast<enzo::Coord>(a * enzo::pow(R(10.0), -b * X * X) * enzo::exp(-c * X) *
                                  R(1e-18));
}

// Tegmark et al. (1997) H^- photodetachment cross-section [cm^2].
ENZO_RT_INLINE enzo::Coord ComputeIRCrossSectionCGS(enzo::Real energy_eV) noexcept {
  using R = enzo::Real;
  const R X = energy_eV / R(0.74);
  return static_cast<enzo::Coord>(
      (X > R(1.0)) ? (R(3.486e-16) * enzo::pow(X - R(1.0), R(1.5)) / enzo::pow(X, R(3.11)))
                   : R(0.0));
}

// Table-free, device-callable HEALPix NESTED bit-interleaving/deinterleaving (exact match to
// chealpix ctab/utab for Nside up to 2^29).
struct Vec3d {
  RtMathT x;
  RtMathT y;
  RtMathT z;
};

// Extract even-indexed bits (bits 0, 2, 4, ...) of 64-bit Morton-interleaved
// integer v into a compact 32-bit face coordinate without lookup tables.
ENZO_RT_INLINE int HealpixCompressBits64(std::int64_t v) noexcept {
  std::uint64_t x = static_cast<std::uint64_t>(v) & 0x5555555555555555ull;
  x = (x | (x >> 1)) & 0x3333333333333333ull;
  x = (x | (x >> 2)) & 0x0F0F0F0F0F0F0F0Full;
  x = (x | (x >> 4)) & 0x00FF00FF00FF00FFull;
  x = (x | (x >> 8)) & 0x0000FFFF0000FFFFull;
  x = (x | (x >> 16)) & 0x00000000FFFFFFFFull;
  return static_cast<int>(x);
}

// Spread the low 32 bits of v into even bit positions of a 64-bit integer
// for table-free HEALPix NESTED Morton interleaving on CPU or GPU.
ENZO_RT_INLINE std::int64_t HealpixSpreadBits64(int v) noexcept {
  std::uint64_t x = static_cast<std::uint64_t>(static_cast<std::uint32_t>(v));
  x = (x | (x << 16)) & 0x0000FFFF0000FFFFull;
  x = (x | (x << 8)) & 0x00FF00FF00FF00FFull;
  x = (x | (x << 4)) & 0x0F0F0F0F0F0F0F0Full;
  x = (x | (x << 2)) & 0x3333333333333333ull;
  x = (x | (x << 1)) & 0x5555555555555555ull;
  return static_cast<std::int64_t>(x);
}

// Map 64-bit HEALPix NESTED pixel index pix at power-of-two resolution nside
// to its unit direction vector without host lookup tables (matches
// pix2vec_nest64 on both CPU and OpenMP target devices; pure scalar SROA).
ENZO_RT_INLINE Vec3d Pix2VecNest64Inline(std::int64_t nside, std::int64_t pix) noexcept {
  const std::int64_t npface = nside * nside;
#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__) && defined(__CUDA_ARCH__)
  const int shift_npf = enzo::device::ctz_u64(static_cast<std::uint64_t>(npface));
  const int face_num = static_cast<int>(static_cast<std::uint64_t>(pix) >> shift_npf);
#else
  const int face_num = static_cast<int>(pix / npface);
#endif
  const std::int64_t rem = pix & (npface - 1);
  const int ix = HealpixCompressBits64(rem);
  const int iy = HealpixCompressBits64(rem >> 1);

  const std::int64_t nl4 = nside * 4;
  const std::int64_t npix = 12 * npface;
  const RtMathT fact2 = RtDiv(static_cast<RtMathT>(4.0), static_cast<RtMathT>(npix));
  const int jrll_f = 2 + (face_num >> 2);
  const int jpll_f = ((face_num & 3) << 1) + ((face_num >= 4 && face_num < 8) ? 0 : 1);
  const std::int64_t jr = static_cast<std::int64_t>(jrll_f) * nside - ix - iy - 1;

  // Compute cos(theta) z and polar sin(theta) s (sentinel -5 outside |z| > 0.99)
  // to avoid pole cancellation across north cap, south cap, and equatorial belt.
  std::int64_t nr = nside;
  std::int64_t kshift = 0;
  RtMathT z = static_cast<RtMathT>(0.0);
  RtMathT s = static_cast<RtMathT>(-5.0);
  if (jr < nside) {
    nr = jr;
    const RtMathT tmp = static_cast<RtMathT>(nr * nr) * fact2;
    z = static_cast<RtMathT>(1.0) - tmp;
    if (z > static_cast<RtMathT>(0.99))
      s = RtSqrt(tmp * (static_cast<RtMathT>(2.0) - tmp));
  } else if (jr > 3 * nside) {
    nr = nl4 - jr;
    const RtMathT tmp = static_cast<RtMathT>(nr * nr) * fact2;
    z = tmp - static_cast<RtMathT>(1.0);
    if (z < static_cast<RtMathT>(-0.99))
      s = RtSqrt(tmp * (static_cast<RtMathT>(2.0) - tmp));
  } else {
    const RtMathT fact1 = static_cast<RtMathT>(nside << 1) * fact2;
    z = static_cast<RtMathT>(2 * nside - jr) * fact1;
    kshift = (jr - nside) & 1;
  }

  // Convert face-local (ix, iy) into wrapped azimuthal ring index jp and angle phi.
  std::int64_t jp = (static_cast<std::int64_t>(jpll_f) * nr + ix - iy + 1 + kshift) / 2;
  if (jp > nl4)
    jp -= nl4;
  if (jp < 1)
    jp += nl4;

  const RtMathT halfpi = static_cast<RtMathT>(1.570796326794896619231321691639751442099);
  const RtMathT stheta =
      (s < static_cast<RtMathT>(-2.0))
          ? RtSqrt((static_cast<RtMathT>(1.0) - z) * (static_cast<RtMathT>(1.0) + z))
          : s;
#if defined(__NVPTX__) && !defined(ENZO_GRAPH_F64_AS_U64)
  // Exact octant-reduced inline double sincos for q_raw in [0, 4) (phi = q_raw * pi/2):
  // eliminates libdevice __internal_trig_reduction_slowpathd (40-byte stack frame + 46 regs)
  // while preserving < 3 ULP (~7e-16) IEEE-754 double accuracy across all HEALPix pixels.
  const double q_raw = RtDiv(static_cast<double>(jp) - static_cast<double>(kshift + 1) * 0.5,
                             static_cast<double>(nr));
  const int octant = static_cast<int>(q_raw * 2.0 + 0.5);
  const double r = (q_raw - 0.5 * static_cast<double>(octant)) * halfpi;
  const double r2 = r * r;
  const double sr =
      r * (1.0 +
           r2 * (-1.0 / 6.0 +
                 r2 * (1.0 / 120.0 +
                       r2 * (-1.0 / 5040.0 +
                             r2 * (1.0 / 362880.0 + r2 * (-1.0 / 39916800.0 +
                                                          r2 * (1.0 / 6227020800.0 -
                                                                r2 * (1.0 / 1307674368000.0))))))));
  const double cr =
      1.0 +
      r2 * (-0.5 + r2 * (1.0 / 24.0 +
                         r2 * (-1.0 / 720.0 +
                               r2 * (1.0 / 40320.0 + r2 * (-1.0 / 3628800.0 +
                                                           r2 * (1.0 / 479001600.0 -
                                                                 r2 * (1.0 / 87178291200.0)))))));
  constexpr double kInvSqrt2 = 0.707106781186547524400844362104849039;
  double sphi = 0.0, cphi = 1.0;
  switch (octant & 7) {
    case 0:
      sphi = sr;
      cphi = cr;
      break;
    case 1:
      sphi = (cr + sr) * kInvSqrt2;
      cphi = (cr - sr) * kInvSqrt2;
      break;
    case 2:
      sphi = cr;
      cphi = -sr;
      break;
    case 3:
      sphi = (cr - sr) * kInvSqrt2;
      cphi = -(cr + sr) * kInvSqrt2;
      break;
    case 4:
      sphi = -sr;
      cphi = -cr;
      break;
    case 5:
      sphi = -(cr + sr) * kInvSqrt2;
      cphi = (sr - cr) * kInvSqrt2;
      break;
    case 6:
      sphi = -cr;
      cphi = sr;
      break;
    default:
      sphi = (sr - cr) * kInvSqrt2;
      cphi = (cr + sr) * kInvSqrt2;
      break;
  }
  return {stheta * cphi, stheta * sphi, z};
#else
  const RtMathT phi =
      (static_cast<RtMathT>(jp) - static_cast<RtMathT>(kshift + 1) * static_cast<RtMathT>(0.5)) *
      (halfpi / static_cast<RtMathT>(nr));
  return {stheta * RtCos(phi), stheta * RtSin(phi), z};
#endif
}

#if !defined(ENZO_GRAPH_F64_AS_U64)
// Map arbitrary 3D direction vector (vx, vy, vz) to its 64-bit HEALPix NESTED
// pixel index at power-of-two resolution nside without lookup tables.
// Device-callable pure scalar routine matching ang2pix_nest_z_phi64 precision.
ENZO_RT_INLINE std::int64_t Vec2PixNest64Inline(std::int64_t nside, double vx, double vy,
                                                double vz) noexcept {
  const double twothird = 2.0 / 3.0;
  const double twopi = 6.283185307179586476925286766559005768394;
  const double inv_halfpi = 0.6366197723675813430755350534900574;

  const double vlen = std::sqrt(vx * vx + vy * vy + vz * vz);
  const double z = vz / vlen;
  const double za = std::fabs(z);
  const double s = (za > 0.99) ? (std::sqrt(vx * vx + vy * vy) / vlen) : -5.0;
  const double phi = std::atan2(vy, vx);
  double phi_mod = (phi >= 0.0) ? ((phi < twopi) ? phi : std::fmod(phi, twopi))
                                : (std::fmod(phi, twopi) + twopi);
  if (phi_mod == twopi)
    phi_mod = 0.0;
  const double tt = phi_mod * inv_halfpi;

  // Branch between equatorial belt (|z| <= 2/3) and polar caps using quarter-turn
  // azimuth parameter tt in [0, 4).
  int face_num = 0;
  int ix = 0;
  int iy = 0;
  if (za <= twothird) {
    const double temp1 = static_cast<double>(nside) * (0.5 + tt);
    const double temp2 = static_cast<double>(nside) * (z * 0.75);
    const std::int64_t jp = static_cast<std::int64_t>(temp1 - temp2);
    const std::int64_t jm = static_cast<std::int64_t>(temp1 + temp2);
    const std::int64_t ifp = jp / nside;
    const std::int64_t ifm = jm / nside;
    if (ifp == ifm)
      face_num = static_cast<int>((ifp == 4) ? 4 : ifp + 4);
    else if (ifp < ifm)
      face_num = static_cast<int>(ifp);
    else
      face_num = static_cast<int>(ifm + 8);
    ix = static_cast<int>(jm & (nside - 1));
    iy = static_cast<int>(nside - (jp & (nside - 1)) - 1);
  } else {
    // Polar caps reuse precomputed s = sin(theta) when |z| > 0.99 to keep edge
    // indices accurate near the poles.
    int ntt = static_cast<int>(tt);
    if (ntt >= 4)
      ntt = 3;
    const double tp = tt - static_cast<double>(ntt);
    const double tmp = (s > -2.0) ? (static_cast<double>(nside) * s / std::sqrt((1.0 + za) / 3.0))
                                  : (static_cast<double>(nside) * std::sqrt(3.0 * (1.0 - za)));
    std::int64_t jp = static_cast<std::int64_t>(tp * tmp);
    std::int64_t jm = static_cast<std::int64_t>((1.0 - tp) * tmp);
    if (jp >= nside)
      jp = nside - 1;
    if (jm >= nside)
      jm = nside - 1;
    if (z >= 0.0) {
      face_num = ntt;
      ix = static_cast<int>(nside - jm - 1);
      iy = static_cast<int>(nside - jp - 1);
    } else {
      face_num = ntt + 8;
      ix = static_cast<int>(jp);
      iy = static_cast<int>(jm);
    }
  }
  // Interleave face-local (ix, iy) into the 64-bit NESTED pixel index.
  return static_cast<std::int64_t>(face_num) * nside * nside + HealpixSpreadBits64(ix) +
         (HealpixSpreadBits64(iy) << 1);
}
#endif  // !defined(ENZO_GRAPH_F64_AS_U64)

// Classify unit direction component ud against DirZeroTol() into sign dir in
// {-1, 0, +1} and safe reciprocal inv_u (0 for near-parallel axes).
ENZO_RT_INLINE void ClassifyRayAxis(enzo::Coord ud, enzo::Coord &inv_u, std::int8_t &dir) noexcept {
  const enzo::Coord dtol = DirZeroTol();
  if (ud > dtol) {
    dir = 1;
    inv_u = RtRcp(ud);
  } else if (ud < -dtol) {
    dir = -1;
    inv_u = RtRcp(ud);
  } else {
    dir = 0;
    inv_u = enzo::Coord(0.0);
  }
}

// Fast, cancellation-free attenuation fraction (1 - exp(-tau)).
// Uses a 6th/7th-order Horner polynomial for tau <= 0.25 (cancellation-free down to tau -> 0),
// and for 32-bit Real evaluates 1 - exp(-tau) inline via Cody-Waite range reduction +
// 6th-order minimax polynomial + IEEE-754 exponent scaling (< 4.2e-7 max rel err, ~1 ULP,
// zero libm function calls / register spills on both CPU and OpenMP target devices).
ENZO_RT_INLINE enzo::Real FastOneMinusExpNeg(enzo::Real tau) noexcept {
  if (tau <= enzo::Real(0.0))
    return enzo::Real(0.0);
  if (tau <= enzo::Real(0.25)) {
    using R = enzo::Real;
    return tau * (R(1.0) -
                  tau * (R(0.5) -
                         tau * (R(1.0 / 6.0) -
                                tau * (R(1.0 / 24.0) -
                                       tau * (R(1.0 / 120.0) -
                                              tau * (R(1.0 / 720.0) - tau * R(1.0 / 5040.0)))))));
  }
  if (tau >= kTauThickLimit)
    return enzo::Real(1.0);
  if constexpr (sizeof(enzo::Real) == 4) {
#if defined(__CUDACC__) && defined(__CUDA_ARCH__)
    // Single hardware SFU ex2 instruction on CUDA (tau in (0.25, 20) -> 1-exp(-tau) in [0.22, 1],
    // zero Cody-Waite / polynomial register pressure inside hot Moray DDA loop).
    return static_cast<enzo::Real>(1.0f - enzo::device::fast_exp_f32(-static_cast<float>(tau)));
#else
    const float z = -static_cast<float>(tau);
    // z in (-20.0, -0.25) -> k in [-29, 0], |r| <= 0.5*ln(2), 127 + k in [98, 127] (normal).
    const int k = static_cast<int>(z * 1.4426950408889634f - 0.5f);
    const float kf = static_cast<float>(k);
    constexpr float kLn2Hi = 0.693145751953125f;
    constexpr float kLn2Lo = 1.428606765330187045e-6f;
    const float r = (z - kf * kLn2Hi) - kf * kLn2Lo;
    const float p =
        1.0f +
        r * (1.0f + r * (0.5f + r * (0.16666667f +
                                     r * (0.041666668f + r * (0.008333334f + r * 0.0013888889f)))));
    const std::uint32_t scale_bits = static_cast<std::uint32_t>(127 + k) << 23;
#if defined(ENZO_GRAPH_F64_AS_U64)
    const float scale = enzo::graph_f64::bit_cast_u32_to_float(scale_bits);
#else
    float scale = 0.0f;
    std::memcpy(&scale, &scale_bits, sizeof(float));
#endif
    return static_cast<enzo::Real>(1.0f - p * scale);
#endif
  } else {
    return enzo::Real(1.0) - enzo::exp(-tau);
  }
}

struct RayDirData {
  RtMathT dir_vec[3];
  enzo::Coord u[3];
  enzo::Coord inv_u[3];
  enzo::Coord abs_inv_u[3];
  int dir[3];
  RtMathT omega;
  RtMathT dtheta;
};

struct AmanatidesWooState {
  int gidx[3];
  int cindex;
  enzo::Coord s_curr;
  enzo::Coord cell_center[3];
  enzo::Coord t_max[3];
  enzo::Coord t_delta[3];
  enzo::Coord step_dx[3];
  int step_cindex[3];
  enzo::Coord eps_tie;
};

// Map a 3D world position into grid cell indices (including ghost zones).
// Returns true iff all 3 indices lie within [0, grid_dim[d]).
ENZO_RT_INLINE bool LocateGridCell(const enzo::Coord pos[3], const enzo::Coord left_edge[3],
                                   const enzo::Coord inv_dx[3], const int start_idx[3],
                                   const int grid_dim[3], int gidx_out[3]) noexcept {
  bool in_bounds = true;
  for (int d = 0; d < 3; d++) {
    gidx_out[d] = start_idx[d] + static_cast<int>(RtFloor((pos[d] - left_edge[d]) * inv_dx[d]));
    if (gidx_out[d] < 0 || gidx_out[d] >= grid_dim[d])
      in_bounds = false;
  }
  return in_bounds;
}

// Compute initial ray position, cell index, and cell left edge for Amanatides-Woo DDA,
// handling exact negative-direction cell-face ties consistently across transport and tests.
// Returns true iff all 3 indices lie within [0, grid_dim[d]).
ENZO_RT_INLINE bool LocateInitialDDACell(const enzo::Coord s0[3], const RayDirData &rd,
                                         enzo::Coord radius, const enzo::Coord left_edge[3],
                                         const enzo::Coord dx[3], const enzo::Coord inv_dx[3],
                                         const int start_idx[3], const int grid_dim[3],
                                         enzo::Coord r_out[3], int gidx_out[3],
                                         enzo::Coord cell_left_out[3]) noexcept {
  for (int d = 0; d < 3; d++) {
    r_out[d] = s0[d] + radius * rd.u[d];
    gidx_out[d] = start_idx[d] + static_cast<int>(RtFloor((r_out[d] - left_edge[d]) * inv_dx[d]));
    if (gidx_out[d] < 0 || gidx_out[d] >= grid_dim[d])
      return false;
    cell_left_out[d] = left_edge[d] + static_cast<enzo::Coord>(gidx_out[d] - start_idx[d]) * dx[d];
    if (r_out[d] == cell_left_out[d] && rd.dir[d] < 0) {
      gidx_out[d] -= 1;
      cell_left_out[d] -= dx[d];
      if (gidx_out[d] < 0)
        return false;
    }
  }
  return true;
}

ENZO_RT_INLINE bool PointInsideDomain(const enzo::Coord r[3], const enzo::Coord dom_left[3],
                                      const enzo::Coord dom_right[3]) noexcept {
  return (r[0] >= dom_left[0] && r[0] <= dom_right[0] && r[1] >= dom_left[1] &&
          r[1] <= dom_right[1] && r[2] >= dom_left[2] && r[2] <= dom_right[2]);
}

// Return +/-dom_width (code length) to wrap coord across periodic domain
// bounds [dom_left, dom_right], or 0 when coord is already inside.
ENZO_RT_INLINE enzo::Coord PeriodicDomainWrapDelta(enzo::Coord coord, enzo::Coord dom_left,
                                                   enzo::Coord dom_right,
                                                   enzo::Real dom_width) noexcept {
  if (coord < dom_left)
    return static_cast<enzo::Coord>(dom_width);
  if (coord > dom_right)
    return -static_cast<enzo::Coord>(dom_width);
  return enzo::Coord(0);
}

// Initialize Amanatides & Woo (1987) 3D DDA traversal state st for ray origin
// s0, direction rd, entry parameter s_entry, cell spacing dx/dxhalf (code
// length), linear strides offset, initial cell gidx_init, and cell_left_init.
// Device-callable pure scalar initializer with tie tolerance RelTol() * dx_min.
ENZO_RT_INLINE void InitAmanatidesWooState(const enzo::Coord s0[3], const RayDirData &rd,
                                           const enzo::Coord s_entry, const enzo::Coord dx[3],
                                           const enzo::Coord dxhalf[3], const int offset[3],
                                           const int gidx_init[3],
                                           const enzo::Coord cell_left_init[3],
                                           AmanatidesWooState &st) noexcept {
  st.s_curr = s_entry;
  st.cindex = gidx_init[0] + gidx_init[1] * offset[1] + gidx_init[2] * offset[2];
  for (int d = 0; d < 3; d++) {
    st.gidx[d] = gidx_init[d];
    st.cell_center[d] = cell_left_init[d] + dxhalf[d];
    st.step_dx[d] = static_cast<enzo::Coord>(rd.dir[d]) * dx[d];
    st.step_cindex[d] = rd.dir[d] * offset[d];
    if (rd.dir[d] != 0) {
      const enzo::Coord next_face =
          cell_left_init[d] + ((rd.dir[d] > 0) ? dx[d] : enzo::Coord(0.0));
      const enzo::Coord t_raw = (next_face - s0[d]) * rd.inv_u[d];
      st.t_max[d] = (t_raw > s_entry) ? t_raw : s_entry;
      st.t_delta[d] = dx[d] * rd.abs_inv_u[d];
    } else {
      st.t_max[d] = HugeRayDist();
      st.t_delta[d] = HugeRayDist();
    }
  }
  const enzo::Coord dx_min =
      (dx[0] < dx[1]) ? ((dx[0] < dx[2]) ? dx[0] : dx[2]) : ((dx[1] < dx[2]) ? dx[1] : dx[2]);
  st.eps_tie = RelTol() * dx_min;
}

ENZO_RT_INLINE enzo::Coord NextAmanatidesWooFace(const AmanatidesWooState &st) noexcept {
  const enzo::Coord m01 = (st.t_max[0] < st.t_max[1]) ? st.t_max[0] : st.t_max[1];
  return (m01 < st.t_max[2]) ? m01 : st.t_max[2];
}

// Advance Amanatides-Woo state st across the face at s_face (code length),
// stepping all axes within st.eps_tie simultaneously for exact edge/corner
// crossings and falling back to the smallest t_max axis if rounding misses all.
// Device-callable pure scalar update; maintains gidx, cindex, and cell_center.
ENZO_RT_INLINE void AdvanceAmanatidesWooCell(AmanatidesWooState &st, const RayDirData &rd,
                                             const enzo::Coord s_face) noexcept {
  const enzo::Coord s_tie = s_face + st.eps_tie;
  const bool hit0 = (rd.dir[0] != 0) && (st.t_max[0] <= s_tie);
  const bool hit1 = (rd.dir[1] != 0) && (st.t_max[1] <= s_tie);
  const bool hit2 = (rd.dir[2] != 0) && (st.t_max[2] <= s_tie);
  if (hit0) {
    st.gidx[0] += rd.dir[0];
    st.cindex += st.step_cindex[0];
    st.cell_center[0] += st.step_dx[0];
    st.t_max[0] += st.t_delta[0];
  }
  if (hit1) {
    st.gidx[1] += rd.dir[1];
    st.cindex += st.step_cindex[1];
    st.cell_center[1] += st.step_dx[1];
    st.t_max[1] += st.t_delta[1];
  }
  if (hit2) {
    st.gidx[2] += rd.dir[2];
    st.cindex += st.step_cindex[2];
    st.cell_center[2] += st.step_dx[2];
    st.t_max[2] += st.t_delta[2];
  }
  if (!hit0 && !hit1 && !hit2) {
    int best_d = (st.t_max[1] < st.t_max[0]) ? 1 : 0;
    if (st.t_max[2] < st.t_max[best_d])
      best_d = 2;
    if (rd.dir[best_d] != 0) {
      st.gidx[best_d] += rd.dir[best_d];
      st.cindex += st.step_cindex[best_d];
      st.cell_center[best_d] += st.step_dx[best_d];
      st.t_max[best_d] += st.t_delta[best_d];
    }
  }
}

struct ENZO_CACHELINE_ALIGNED CachedRayDir {
  RtF64Slot dir_vec[3];
  enzo::Coord inv_u[3];
  std::int8_t dir[4];  // dir[0..2] in {-1, 0, +1}, dir[3] pad
};

struct HealpixRayTableDeviceView {
  enzo::RestrictPtr<const CachedRayDir> entries = nullptr;
  enzo::RestrictPtr<const std::size_t> level_offset = nullptr;
  enzo::RestrictPtr<const RtF64Slot> omega = nullptr;
  enzo::RestrictPtr<const RtF64Slot> dtheta = nullptr;
  enzo::RestrictPtr<const enzo::Coord> split_unit_factor = nullptr;
};

struct SuperSourceDeviceView {
  enzo::RestrictPtr<const enzo::Coord> PosX = nullptr;
  enzo::RestrictPtr<const enzo::Coord> PosY = nullptr;
  enzo::RestrictPtr<const enzo::Coord> PosZ = nullptr;
  enzo::RestrictPtr<const enzo::Real> ClusteringRadius = nullptr;
  enzo::RestrictPtr<const std::int32_t> ParentID = nullptr;
  enzo::RestrictPtr<const std::uint8_t> Valid = nullptr;
  enzo::RestrictPtr<const std::uint8_t> IsRankLocal = nullptr;
  std::int32_t count = 0;
};

// Populate a RayDirData bundle (direction, reciprocal, abs reciprocal, and
// axis signs) from unit vector dir_vec[3], solid angle omega_in, and width
// dtheta_in. Device-callable pure scalar helper.
ENZO_RT_INLINE RayDirData ComputeRayDirFromVecVal(const RtMathT dir_vec[3], RtMathT omega_in,
                                                  RtMathT dtheta_in) noexcept {
  RayDirData out;
  const enzo::Coord huge = HugeRayDist();
  out.omega = omega_in;
  out.dtheta = dtheta_in;
  for (int d = 0; d < 3; d++) {
    out.dir_vec[d] = dir_vec[d];
    const enzo::Coord ud = static_cast<enzo::Coord>(dir_vec[d]);
    out.u[d] = ud;
    std::int8_t dir_s = 0;
    ClassifyRayAxis(ud, out.inv_u[d], dir_s);
    out.dir[d] = static_cast<int>(dir_s);
    out.abs_inv_u[d] = (dir_s > 0) ? out.inv_u[d] : ((dir_s < 0) ? -out.inv_u[d] : huge);
  }
  return out;
}

// Fetch RayDirData for HEALPix NESTED level lvl and pixel ipix from device
// view tbl when cached (lvl <= kMaxCachedHealpixLevel), or compute on the fly
// via table-free Pix2VecNest64Inline for higher levels. Pure device-callable
// scalar lookup returning by value to stay register-friendly.
ENZO_RT_INLINE RayDirData LookupRayDirDevice(const HealpixRayTableDeviceView &tbl, std::int32_t lvl,
                                             std::int64_t ipix) noexcept {
  if (lvl >= 0 && lvl <= kMaxCachedHealpixLevel && tbl.entries != nullptr) {
    RayDirData out;
    out.omega = RtSlotToMath(tbl.omega[lvl]);
    out.dtheta = RtSlotToMath(tbl.dtheta[lvl]);
    const CachedRayDir &e = tbl.entries[tbl.level_offset[lvl] + static_cast<std::size_t>(ipix)];
    const enzo::Coord huge = HugeRayDist();
    for (int d = 0; d < 3; d++) {
      const RtMathT dv = RtSlotToMath(e.dir_vec[d]);
      out.dir_vec[d] = dv;
      out.u[d] = static_cast<enzo::Coord>(dv);
      out.inv_u[d] = e.inv_u[d];
      out.dir[d] = static_cast<int>(e.dir[d]);
      out.abs_inv_u[d] = (e.dir[d] > 0) ? e.inv_u[d] : ((e.dir[d] < 0) ? -e.inv_u[d] : huge);
    }
    return out;
  }
  const Vec3d v = Pix2VecNest64Inline(HealpixNside(lvl), ipix);
  const RtMathT vec[3] = {v.x, v.y, v.z};
  const RtMathT om = HealpixOmega(lvl);
  return ComputeRayDirFromVecVal(vec, om, RtSqrt(om));
}

// End of OpenMP target-declared radiative transfer device helper region.
ENZO_END_DECLARE_TARGET

#if !defined(ENZO_GPU_GRAPH_DEVICE)
class HealpixRayTable {
 public:
  static HealpixRayTable &Instance();

  void EnsureBuilt(enzo::Real rays_per_cell);

  using CachedRayDir = enzo_rt::CachedRayDir;

  // Fill out with cached HEALPix NESTED direction and DDA reciprocals for
  // levels 0..kMaxCachedHealpixLevel, or fall back to pix2vec_nest64. Host
  // read-only lookup; requires EnsureBuilt() prior to concurrent OpenMP calls.
  inline void GetRayDir(std::int32_t lvl, std::int64_t ipix, RayDirData &out) const noexcept {
    out.omega = omega[lvl];
    out.dtheta = dtheta[lvl];
    if (lvl >= 0 && lvl <= kMaxCachedHealpixLevel) {
      const CachedRayDir &e = entries_[level_offset[lvl] + static_cast<std::size_t>(ipix)];
      const enzo::Coord huge = HugeRayDist();
      for (int d = 0; d < 3; d++) {
        out.dir_vec[d] = e.dir_vec[d];
        out.u[d] = static_cast<enzo::Coord>(e.dir_vec[d]);
        out.inv_u[d] = e.inv_u[d];
        out.dir[d] = static_cast<int>(e.dir[d]);
        out.abs_inv_u[d] = (e.dir[d] > 0) ? e.inv_u[d] : ((e.dir[d] < 0) ? -e.inv_u[d] : huge);
      }
      return;
    }
    ComputeRayDirUncached(lvl, ipix, out);
  }

  // Populate out (unit vector, reciprocals, axis signs, omega, dtheta) from
  // caller-supplied unit vector dir_vec[3]. Host-only stateless helper.
  static inline void ComputeRayDirFromVec(const double dir_vec[3], double omega_in,
                                          double dtheta_in, RayDirData &out) noexcept {
    const enzo::Coord huge = HugeRayDist();
    out.omega = omega_in;
    out.dtheta = dtheta_in;
    for (int d = 0; d < 3; d++) {
      out.dir_vec[d] = dir_vec[d];
      const enzo::Coord ud = static_cast<enzo::Coord>(dir_vec[d]);
      out.u[d] = ud;
      std::int8_t dir_s = 0;
      ClassifyRayAxis(ud, out.inv_u[d], dir_s);
      out.dir[d] = static_cast<int>(dir_s);
      out.abs_inv_u[d] = (dir_s > 0) ? out.inv_u[d] : ((dir_s < 0) ? -out.inv_u[d] : huge);
    }
  }

  static inline void ComputeRayDirUncached(std::int32_t lvl, std::int64_t ipix,
                                           RayDirData &out) noexcept {
    double vec[3];
    pix2vec_nest64(static_cast<int64_t>(HealpixNside(lvl)), static_cast<int64_t>(ipix), vec);
    const double om = HealpixOmega(lvl);
    ComputeRayDirFromVec(vec, om, std::sqrt(om), out);
  }

  std::size_t level_offset[kMaxCachedHealpixLevel + 1] = {0};
  double omega[kMaxHealpixLevel + 1] = {0.0};
  double dtheta[kMaxHealpixLevel + 1] = {0.0};
  enzo::Coord split_unit_factor[kMaxHealpixLevel + 1] = {enzo::Coord(0.0)};

  std::vector<CachedRayDir> entries_;

 private:
  HealpixRayTable() = default;
  bool built_ = false;
  enzo::Real cached_rays_per_cell_ = enzo::Real(-1.0);
};

class SuperSourceTable {
 public:
  // Release all flat SuperSourceTable host vectors without deallocating the
  // underlying SuperSourceEntry tree nodes owned elsewhere.
  void Clear() noexcept {
    PosX.clear();
    PosY.clear();
    PosZ.clear();
    ClusteringRadius.clear();
    ParentID.clear();
    FirstChild.clear();
    NextSibling.clear();
    LWLuminosity.clear();
    ValidFlag.clear();
    IsRankLocal.clear();
    LeafPtr.clear();
  }

  void Build(SuperSourceEntry *root);

  inline std::int32_t Count() const noexcept { return static_cast<std::int32_t>(PosX.size()); }

  inline bool Empty() const noexcept { return PosX.empty(); }

  inline bool Valid(std::int32_t id) const noexcept {
    if (id < 0 || id >= static_cast<std::int32_t>(PosX.size()))
      return false;
    if (!ValidFlag.empty())
      return ValidFlag[static_cast<std::size_t>(id)] != 0;
    return id < static_cast<std::int32_t>(LeafPtr.size()) && LeafPtr[id] != nullptr;
  }

  std::vector<enzo::Coord> PosX;
  std::vector<enzo::Coord> PosY;
  std::vector<enzo::Coord> PosZ;
  std::vector<enzo::Real> ClusteringRadius;
  std::vector<std::int32_t> ParentID;
  std::vector<std::int32_t> FirstChild;
  std::vector<std::int32_t> NextSibling;
  std::vector<enzo::Real> LWLuminosity;
  std::vector<std::uint8_t> ValidFlag;
  std::vector<std::uint8_t> IsRankLocal;
  std::vector<SuperSourceEntry *> LeafPtr;
};

// SubgridMarker invalidation epochs: bumped per-level whenever SetSubgridMarker
// or RT load balancing modifies any grid's SubgridMarker array on levels >= min_level.
inline std::atomic<std::uint64_t> &SubgridMarkerEpochCounter() noexcept {
  static std::atomic<std::uint64_t> epoch{1};
  return epoch;
}

inline std::atomic<std::uint64_t> &SubgridMarkerLevelEpoch(int level) noexcept {
  constexpr int kMaxLevels = 64;
  static std::atomic<std::uint64_t> epochs[kMaxLevels] = {};
  const int idx = (level >= 0 && level < kMaxLevels) ? level : 0;
  return epochs[idx];
}

// Bump the global and per-level SubgridMarker cache epochs for all levels
// >= min_level (clamped to [0, 63]) using relaxed atomics so device caches
// rebuild after AMR regridding or RT load balancing.
inline void InvalidateSubgridMarkerDeviceCacheFromLevel(int min_level) noexcept {
  constexpr int kMaxLevels = 64;
  SubgridMarkerEpochCounter().fetch_add(1, std::memory_order_relaxed);
  const int start = (min_level > 0) ? min_level : 0;
  for (int l = start; l < kMaxLevels; ++l) {
    SubgridMarkerLevelEpoch(l).fetch_add(1, std::memory_order_relaxed);
  }
}

inline void InvalidateSubgridMarkerDeviceCache() noexcept {
  InvalidateSubgridMarkerDeviceCacheFromLevel(0);
}
#endif  // !defined(ENZO_GPU_GRAPH_DEVICE)

}  // namespace enzo_rt

#undef ENZO_RT_INLINE

#endif /* __RADIATIVE_TRANSFER_RAY_TABLES_H */
