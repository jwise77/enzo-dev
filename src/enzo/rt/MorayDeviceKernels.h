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

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"
#include "PhotonPackage.h"
#include "RadiativeTransferRayTables.h"
#include "phys_constants.h"

#if defined(__GNUC__) || defined(__clang__)
#define ENZO_MORAY_INLINE __attribute__((always_inline)) inline
#else
#define ENZO_MORAY_INLINE inline
#endif

namespace enzo_rt {

inline constexpr std::size_t AlignUp128(std::size_t bytes) noexcept {
  return (bytes + 127u) & ~std::size_t(127u);
}

ENZO_BEGIN_DECLARE_TARGET

inline constexpr enzo::Real kDevThresholdDB36 = enzo::Real(1.0e14);
inline constexpr enzo::Real kDevThresholdDB37 = enzo::Real(5.0e14);

inline constexpr std::int32_t kPhotonHI = 0;
inline constexpr std::int32_t kPhotonHeI = 1;
inline constexpr std::int32_t kPhotonHeII = 2;
inline constexpr std::int32_t kPhotonLW = 3;
inline constexpr std::int32_t kPhotonIR = 4;
inline constexpr std::int32_t kPhotonXRay = 5;
inline constexpr std::int32_t kPhotonH2II = 6;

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
  const std::int32_t *d_subgrid_marker = nullptr;  // nullptr if all_self_marker == 1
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

  std::uint8_t is_local = 0;
  std::uint8_t valid = 0;
  std::uint8_t periodic_allowed = 0;
  std::uint8_t all_self_marker = 0;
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
  enzo::Real PhotonEscapeRadius[3] = {0, 0, 0};
  enzo::Coord DomainLeftEdge[3] = {0, 0, 0};
  enzo::Coord DomainRightEdge[3] = {1, 1, 1};
  enzo::Real DomainWidth[3] = {1, 1, 1};
  double rp_unit_denom = 1.0;
  enzo::Real RadiationPressureScale = enzo::Real(1);
  enzo::Real RadiativeTransferPhotonEscapeRadius = enzo::Real(0);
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

  HealpixRayTableDeviceView ray_table;
  SuperSourceDeviceView ss_table;
};

// Counters array indices: [0]=next, [1]=remote, [2]=finished, [3]=paused, [4]=err
inline constexpr int kCntNext = 0;
inline constexpr int kCntRemote = 1;
inline constexpr int kCntFinished = 2;
inline constexpr int kCntPaused = 3;
inline constexpr int kCntErr = 4;
inline constexpr int kNumCounters = 5;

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
  using R = enzo::Real;
  const R a = R(3.35485518), b = R(0.93891875), c = R(-0.01176537);
  const R X = std::log(energy_eV / R(8.0));
  return static_cast<enzo::Coord>(a * enzo::pow(R(10.0), -b * X * X) * std::exp(-c * X) * R(1e-18) *
                                  length_units);
}

ENZO_MORAY_INLINE enzo::Real DeviceEvalH2ShieldDB36(enzo::Real col) noexcept {
  return (col < kDevThresholdDB36) ? enzo::Real(1.0)
                                   : std::pow(col / kDevThresholdDB36, enzo::Real(-0.75));
}

ENZO_MORAY_INLINE enzo::Real DeviceEvalH2ShieldWG11(enzo::Real col, enzo::Real b5) noexcept {
  using R = enzo::Real;
  if (col < kDevThresholdDB37)
    return R(1.0);
  const R x = col / kDevThresholdDB37;
  const R sq = std::sqrt(R(1.0) + x);
  return R(0.965) / std::pow(R(1.0) + x / b5, R(1.1)) + (R(0.035) / sq) * std::exp(R(-8.5e-4) * sq);
}

// Pure-value patch boundary router: takes only scalars/const-ptrs and returns RouteResult by value!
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
      const std::int32_t c_exit = g0 + g1 * ctx.offset[1] + g2 * ctx.offset[2];
      if (!ctx.all_self_marker) {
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

  // General FindPhotonNewGrid path
  const enzo::Coord eps_probe = enzo::max(CoordEps(), ProbeFrac() * ctx.dx[0]);
  res.radius = radius + eps_probe;
  const enzo::Coord rx = sx + res.radius * ux;
  const enzo::Coord ry = sy + res.radius * uy;
  const enzo::Coord rz = sz + res.radius * uz;

  const std::int32_t nx0 =
      ctx.GridStartIndex[0] +
      static_cast<std::int32_t>(std::floor((rx - ctx.GridLeftEdge[0]) * ctx.inv_dx[0]));
  const std::int32_t nx1 =
      ctx.GridStartIndex[1] +
      static_cast<std::int32_t>(std::floor((ry - ctx.GridLeftEdge[1]) * ctx.inv_dx[1]));
  const std::int32_t nx2 =
      ctx.GridStartIndex[2] +
      static_cast<std::int32_t>(std::floor((rz - ctx.GridLeftEdge[2]) * ctx.inv_dx[2]));
  const bool in_ghost = (nx0 >= 0 && nx0 < ctx.GridDimension[0] && nx1 >= 0 &&
                         nx1 < ctx.GridDimension[1] && nx2 >= 0 && nx2 < ctx.GridDimension[2]);
  const bool in_dom =
      (rx >= prm.DomainLeftEdge[0] && rx <= prm.DomainRightEdge[0] && ry >= prm.DomainLeftEdge[1] &&
       ry <= prm.DomainRightEdge[1] && rz >= prm.DomainLeftEdge[2] && rz <= prm.DomainRightEdge[2]);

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

  const std::int32_t c_new = nx0 + nx1 * ctx.offset[1] + nx2 * ctx.offset[2];
  const bool ray_in_nb =
      (rx > ctx.GridLeftEdge[0] && rx < ctx.GridRightEdge[0] && ry > ctx.GridLeftEdge[1] &&
       ry < ctx.GridRightEdge[1] && rz > ctx.GridLeftEdge[2] && rz < ctx.GridRightEdge[2]);
  const std::int32_t nfid =
      ctx.all_self_marker ? cur_fid
                          : ((ctx.d_subgrid_marker != nullptr) ? ctx.d_subgrid_marker[c_new] : -1);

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

// Pure-value RegridPausedPhoton for source clustering (zero address escapes!)
ENZO_MORAY_INLINE RegridResult DeviceRegridPausedVal(const RTDeviceGridCtx &ctx,
                                                     const MorayStepParams &prm,
                                                     std::int32_t cur_fid, std::int32_t sid,
                                                     enzo::Coord sx, enzo::Coord sy, enzo::Coord sz,
                                                     enzo::Coord radius, double dvx, double dvy,
                                                     double dvz) noexcept {
  RegridResult rr;
  if (sid < 0 || sid >= prm.ss_table.count || prm.ss_table.Valid == nullptr ||
      prm.ss_table.Valid[sid] == 0) {
    rr.err = 1;
    return rr;
  }

  const enzo::Real dx_inv = enzo::Real(1.0) / ctx.dx0;
  const enzo::Real dx2_inv = dx_inv * dx_inv;
  const double ln2_inv = 1.0 / std::log(2.0);

  const enzo::Coord ss_x = prm.ss_table.PosX[sid];
  const enzo::Coord ss_y = prm.ss_table.PosY[sid];
  const enzo::Coord ss_z = prm.ss_table.PosZ[sid];

  double vx =
      (static_cast<double>(sx) + static_cast<double>(radius) * dvx) - static_cast<double>(ss_x);
  double vy =
      (static_cast<double>(sy) + static_cast<double>(radius) * dvy) - static_cast<double>(ss_y);
  double vz =
      (static_cast<double>(sz) + static_cast<double>(radius) * dvz) - static_cast<double>(ss_z);

  rr.sx = ss_x;
  rr.sy = ss_y;
  rr.sz = ss_z;

  const double length2 = vx * vx + vy * vy + vz * vz;
  const double length_d = std::sqrt(length2);
  const double length_inv = (length_d > 0.0) ? (1.0 / length_d) : 0.0;
  vx *= length_inv;
  vy *= length_inv;
  vz *= length_inv;

  rr.radius = static_cast<enzo::Coord>(length_d);
  std::int32_t new_lvl = static_cast<std::int32_t>(
      0.5 * ln2_inv * std::log((3.0 / pi) * length2 * static_cast<double>(dx2_inv)));
  if (new_lvl < 0)
    new_lvl = 0;
  if (new_lvl > kMaxHealpixLevel)
    new_lvl = kMaxHealpixLevel;
  rr.level = new_lvl;
  rr.cur_time = prm.PhotonTime + rr.radius * prm.c_inv;
  rr.ipix = Vec2PixNest64Inline(HealpixNside(new_lvl), vx, vy, vz);

  const RayDirData nrd = LookupRayDirDevice(prm.ray_table, rr.level, rr.ipix);
  const enzo::Coord npx = rr.sx + nrd.u[0] * rr.radius;
  const enzo::Coord npy = rr.sy + nrd.u[1] * rr.radius;
  const enzo::Coord npz = rr.sz + nrd.u[2] * rr.radius;
  const enzo::Coord idxc = static_cast<enzo::Coord>(dx_inv);
  const std::int32_t ix = ctx.GridStartIndex[0] +
                          static_cast<std::int32_t>(std::floor((npx - ctx.GridLeftEdge[0]) * idxc));
  const std::int32_t iy = ctx.GridStartIndex[1] +
                          static_cast<std::int32_t>(std::floor((npy - ctx.GridLeftEdge[1]) * idxc));
  const std::int32_t iz = ctx.GridStartIndex[2] +
                          static_cast<std::int32_t>(std::floor((npz - ctx.GridLeftEdge[2]) * idxc));
  if (ix < 0 || ix >= ctx.GridDimension[0] || iy < 0 || iy >= ctx.GridDimension[1] || iz < 0 ||
      iz >= ctx.GridDimension[2]) {
    if (ctx.parent_fid < 0)
      return rr;
    rr.dst_fid = ctx.parent_fid;
    rr.alive = true;
    return rr;
  }

  const std::int32_t cidx = ix + iy * ctx.offset[1] + iz * ctx.offset[2];
  const std::int32_t mf =
      ctx.all_self_marker ? cur_fid
                          : ((ctx.d_subgrid_marker != nullptr) ? ctx.d_subgrid_marker[cidx] : -1);
  if (mf != cur_fid) {
    const RouteResult rt =
        DeviceRoutePatchVal(ctx, prm, cur_fid, ix, iy, iz, nrd.u[0], nrd.u[1], nrd.u[2], rr.sx,
                            rr.sy, rr.sz, rr.radius, false, enzo::Coord(0));
    if (!rt.alive)
      return rr;
    rr.sx = rt.sx;
    rr.sy = rt.sy;
    rr.sz = rt.sz;
    rr.radius = rt.radius;
    rr.dst_fid = rt.next_fid;
    rr.alive = true;
    return rr;
  }
  rr.dst_fid = cur_fid;
  rr.alive = true;
  return rr;
}

// Helper for host/device unit test compatibility (wrapper around DeviceRoutePatchVal)
ENZO_MORAY_INLINE bool DeviceRoutePhotonAtPatchBoundary(
    const RTDeviceGridCtx &ctx, const MorayStepParams &prm, std::int32_t /*cindex*/,
    const enzo::Int g_in[3], const RayDirData &rd, bool allow_periodic_shortcut,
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
  PhotonSoAView d_view;

  struct FieldLayout {
    std::size_t off_Photons = 0;
    std::size_t off_Radius = 0;
    std::size_t off_SourcePositionX = 0;
    std::size_t off_SourcePositionY = 0;
    std::size_t off_SourcePositionZ = 0;
    std::size_t off_ipix = 0;
    std::size_t off_level = 0;
    std::size_t off_Type = 0;
    std::size_t off_Energy = 0;
    std::size_t off_CrossSection = 0;
    std::size_t off_ColumnDensity = 0;
    std::size_t off_SourcePositionDiff = 0;
    std::size_t off_EmissionTimeInterval = 0;
    std::size_t off_EmissionTime = 0;
    std::size_t off_CurrentTime = 0;
    std::size_t off_SuperSourceID = 0;
    std::size_t off_GridFlatID = 0;
    std::size_t total_bytes = 0;
  };
  FieldLayout layout;

  static FieldLayout ComputeLayout(std::size_t cap) noexcept {
    FieldLayout l;
    std::size_t cur = 0;
    auto add = [&](std::size_t elem_sz) {
      const std::size_t o = cur;
      cur = AlignUp128(cur + cap * elem_sz);
      return o;
    };
    l.off_Photons = add(sizeof(enzo::Real));
    l.off_Radius = add(sizeof(enzo::Coord));
    l.off_SourcePositionX = add(sizeof(enzo::Coord));
    l.off_SourcePositionY = add(sizeof(enzo::Coord));
    l.off_SourcePositionZ = add(sizeof(enzo::Coord));
    l.off_ipix = add(sizeof(std::int64_t));
    l.off_level = add(sizeof(std::int32_t));
    l.off_Type = add(sizeof(std::int32_t));
    l.off_Energy = add(sizeof(enzo::Real));
    l.off_CrossSection = add(sizeof(double));
    l.off_ColumnDensity = add(sizeof(enzo::Real));
    l.off_SourcePositionDiff = add(sizeof(enzo::Real));
    l.off_EmissionTimeInterval = add(sizeof(enzo::Coord));
    l.off_EmissionTime = add(sizeof(enzo::Coord));
    l.off_CurrentTime = add(sizeof(enzo::Coord));
    l.off_SuperSourceID = add(sizeof(std::int32_t));
    l.off_GridFlatID = add(sizeof(std::int32_t));
    l.total_bytes = cur;
    return l;
  }

  static PhotonSoAView BindView(void *base, const FieldLayout &l) noexcept {
    char *p = static_cast<char *>(base);
    PhotonSoAView v;
    v.Photons = reinterpret_cast<enzo::Real *>(p + l.off_Photons);
    v.Radius = reinterpret_cast<enzo::Coord *>(p + l.off_Radius);
    v.SourcePositionX = reinterpret_cast<enzo::Coord *>(p + l.off_SourcePositionX);
    v.SourcePositionY = reinterpret_cast<enzo::Coord *>(p + l.off_SourcePositionY);
    v.SourcePositionZ = reinterpret_cast<enzo::Coord *>(p + l.off_SourcePositionZ);
    v.ipix = reinterpret_cast<std::int64_t *>(p + l.off_ipix);
    v.level = reinterpret_cast<std::int32_t *>(p + l.off_level);
    v.Type = reinterpret_cast<std::int32_t *>(p + l.off_Type);
    v.Energy = reinterpret_cast<enzo::Real *>(p + l.off_Energy);
    v.CrossSection = reinterpret_cast<double *>(p + l.off_CrossSection);
    v.ColumnDensity = reinterpret_cast<enzo::Real *>(p + l.off_ColumnDensity);
    v.SourcePositionDiff = reinterpret_cast<enzo::Real *>(p + l.off_SourcePositionDiff);
    v.EmissionTimeInterval = reinterpret_cast<enzo::Coord *>(p + l.off_EmissionTimeInterval);
    v.EmissionTime = reinterpret_cast<enzo::Coord *>(p + l.off_EmissionTime);
    v.CurrentTime = reinterpret_cast<enzo::Coord *>(p + l.off_CurrentTime);
    v.SuperSourceID = reinterpret_cast<std::int32_t *>(p + l.off_SuperSourceID);
    v.GridFlatID = reinterpret_cast<std::int32_t *>(p + l.off_GridFlatID);
    return v;
  }

  void ensure_capacity(std::size_t min_cap) {
    if (min_cap <= capacity && d_slab != nullptr)
      return;
    release();
    const std::size_t alloc_cap = std::max<std::size_t>(min_cap, 1024);
    layout = ComputeLayout(alloc_cap);
    d_slab = enzo::device_pool::alloc_device_slab(layout.total_bytes);
    slab_bytes = layout.total_bytes;
    capacity = alloc_cap;
    d_view = BindView(d_slab, layout);
  }

  void release() noexcept {
    if (d_slab != nullptr) {
      enzo::device_pool::free_device_slab(d_slab, slab_bytes);
      d_slab = nullptr;
      slab_bytes = 0;
      capacity = 0;
      size = 0;
      d_view = PhotonSoAView{};
    }
  }

  void upload_from_host(const PhotonPackageSoA &src, std::size_t offset, std::size_t count) {
    size = count;
    if (count == 0)
      return;
    ensure_capacity(count);
    const FieldLayout pack_l = ComputeLayout(count);
    enzo::device_pool::ScopedStagingBuffer stage(pack_l.total_bytes);
    PhotonSoAView hv = BindView(stage.host(), pack_l);
    std::memcpy(hv.Photons, src.Photons + offset, count * sizeof(enzo::Real));
    std::memcpy(hv.Radius, src.Radius + offset, count * sizeof(enzo::Coord));
    std::memcpy(hv.SourcePositionX, src.SourcePositionX + offset, count * sizeof(enzo::Coord));
    std::memcpy(hv.SourcePositionY, src.SourcePositionY + offset, count * sizeof(enzo::Coord));
    std::memcpy(hv.SourcePositionZ, src.SourcePositionZ + offset, count * sizeof(enzo::Coord));
    std::memcpy(hv.ipix, src.ipix + offset, count * sizeof(std::int64_t));
    std::memcpy(hv.level, src.level + offset, count * sizeof(std::int32_t));
    std::memcpy(hv.Type, src.Type + offset, count * sizeof(std::int32_t));
    std::memcpy(hv.Energy, src.Energy + offset, count * sizeof(enzo::Real));
    std::memcpy(hv.CrossSection, src.CrossSection + offset, count * sizeof(double));
    std::memcpy(hv.ColumnDensity, src.ColumnDensity + offset, count * sizeof(enzo::Real));
    std::memcpy(hv.SourcePositionDiff, src.SourcePositionDiff + offset, count * sizeof(enzo::Real));
    std::memcpy(hv.EmissionTimeInterval, src.EmissionTimeInterval + offset,
                count * sizeof(enzo::Coord));
    std::memcpy(hv.EmissionTime, src.EmissionTime + offset, count * sizeof(enzo::Coord));
    std::memcpy(hv.CurrentTime, src.CurrentTime + offset, count * sizeof(enzo::Coord));
    std::memcpy(hv.SuperSourceID, src.SuperSourceID + offset, count * sizeof(std::int32_t));
    std::memcpy(hv.GridFlatID, src.GridFlatID + offset, count * sizeof(std::int32_t));

    layout = pack_l;
    d_view = BindView(d_slab, layout);
    enzo::device_pool::memcpy_h2d(d_slab, stage.host(), pack_l.total_bytes, 0,
                                  enzo::target::FieldGroupIndex::kRtFields);
  }

  void rebind_full_capacity() noexcept {
    if (capacity > 0 && d_slab != nullptr) {
      layout = ComputeLayout(capacity);
      d_view = BindView(d_slab, layout);
    }
  }

  void download_to_host(std::size_t count, PhotonPackageSoA &dst) const {
    dst.clear();
    if (count == 0 || d_slab == nullptr)
      return;
    dst.resize_uninit(count);
    // Coalesce all 17 SoA fields into 1 pinned D2H transfer when layout is compact
    // (or pack on GPU via 1 launch + 1 pinned D2H when count << capacity).
    if (count * 2 >= capacity || layout.total_bytes <= std::size_t(256 * 1024)) {
      enzo::device_pool::ScopedStagingBuffer stage(layout.total_bytes);
      enzo::device_pool::memcpy_d2h(stage.host(), d_slab, layout.total_bytes, 0,
                                    enzo::target::FieldGroupIndex::kRtFields);
      const PhotonSoAView hv = BindView(stage.host(), layout);
      std::memcpy(dst.Photons, hv.Photons, count * sizeof(enzo::Real));
      std::memcpy(dst.Radius, hv.Radius, count * sizeof(enzo::Coord));
      std::memcpy(dst.SourcePositionX, hv.SourcePositionX, count * sizeof(enzo::Coord));
      std::memcpy(dst.SourcePositionY, hv.SourcePositionY, count * sizeof(enzo::Coord));
      std::memcpy(dst.SourcePositionZ, hv.SourcePositionZ, count * sizeof(enzo::Coord));
      std::memcpy(dst.ipix, hv.ipix, count * sizeof(std::int64_t));
      std::memcpy(dst.level, hv.level, count * sizeof(std::int32_t));
      std::memcpy(dst.Type, hv.Type, count * sizeof(std::int32_t));
      std::memcpy(dst.Energy, hv.Energy, count * sizeof(enzo::Real));
      std::memcpy(dst.CrossSection, hv.CrossSection, count * sizeof(double));
      std::memcpy(dst.ColumnDensity, hv.ColumnDensity, count * sizeof(enzo::Real));
      std::memcpy(dst.SourcePositionDiff, hv.SourcePositionDiff, count * sizeof(enzo::Real));
      std::memcpy(dst.EmissionTimeInterval, hv.EmissionTimeInterval, count * sizeof(enzo::Coord));
      std::memcpy(dst.EmissionTime, hv.EmissionTime, count * sizeof(enzo::Coord));
      std::memcpy(dst.CurrentTime, hv.CurrentTime, count * sizeof(enzo::Coord));
      std::memcpy(dst.SuperSourceID, hv.SuperSourceID, count * sizeof(std::int32_t));
      std::memcpy(dst.GridFlatID, hv.GridFlatID, count * sizeof(std::int32_t));
      return;
    }
    const FieldLayout pack_l = ComputeLayout(count);
    enzo::device_pool::ScopedStagingBuffer stage(pack_l.total_bytes);
    const PhotonSoAView dv_src = d_view;
    const PhotonSoAView dv_dst = BindView(stage.device(), pack_l);
    const auto *s_Photons = dv_src.Photons;
    const auto *s_Radius = dv_src.Radius;
    const auto *s_SPX = dv_src.SourcePositionX;
    const auto *s_SPY = dv_src.SourcePositionY;
    const auto *s_SPZ = dv_src.SourcePositionZ;
    const auto *s_ipix = dv_src.ipix;
    const auto *s_level = dv_src.level;
    const auto *s_Type = dv_src.Type;
    const auto *s_Energy = dv_src.Energy;
    const auto *s_CS = dv_src.CrossSection;
    const auto *s_CD = dv_src.ColumnDensity;
    const auto *s_SPD = dv_src.SourcePositionDiff;
    const auto *s_ETI = dv_src.EmissionTimeInterval;
    const auto *s_ET = dv_src.EmissionTime;
    const auto *s_CT = dv_src.CurrentTime;
    const auto *s_SSID = dv_src.SuperSourceID;
    const auto *s_GFID = dv_src.GridFlatID;
    auto *d_Photons = dv_dst.Photons;
    auto *d_Radius = dv_dst.Radius;
    auto *d_SPX = dv_dst.SourcePositionX;
    auto *d_SPY = dv_dst.SourcePositionY;
    auto *d_SPZ = dv_dst.SourcePositionZ;
    auto *d_ipix = dv_dst.ipix;
    auto *d_level = dv_dst.level;
    auto *d_Type = dv_dst.Type;
    auto *d_Energy = dv_dst.Energy;
    auto *d_CS = dv_dst.CrossSection;
    auto *d_CD = dv_dst.ColumnDensity;
    auto *d_SPD = dv_dst.SourcePositionDiff;
    auto *d_ETI = dv_dst.EmissionTimeInterval;
    auto *d_ET = dv_dst.EmissionTime;
    auto *d_CT = dv_dst.CurrentTime;
    auto *d_SSID = dv_dst.SuperSourceID;
    auto *d_GFID = dv_dst.GridFlatID;
    const std::uint32_t cnt = static_cast<std::uint32_t>(count);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256)                            \
    is_device_ptr(s_Photons, s_Radius, s_SPX, s_SPY, s_SPZ, s_ipix, s_level, s_Type,          \
                  s_Energy, s_CS, s_CD, s_SPD, s_ETI, s_ET, s_CT, s_SSID, s_GFID, d_Photons,  \
                  d_Radius, d_SPX, d_SPY, d_SPZ, d_ipix, d_level, d_Type, d_Energy, d_CS,     \
                  d_CD, d_SPD, d_ETI, d_ET, d_CT, d_SSID, d_GFID)
#endif
    for (std::uint32_t i = 0; i < cnt; ++i) {
      d_Photons[i] = s_Photons[i];
      d_Radius[i] = s_Radius[i];
      d_SPX[i] = s_SPX[i];
      d_SPY[i] = s_SPY[i];
      d_SPZ[i] = s_SPZ[i];
      d_ipix[i] = s_ipix[i];
      d_level[i] = s_level[i];
      d_Type[i] = s_Type[i];
      d_Energy[i] = s_Energy[i];
      d_CS[i] = s_CS[i];
      d_CD[i] = s_CD[i];
      d_SPD[i] = s_SPD[i];
      d_ETI[i] = s_ETI[i];
      d_ET[i] = s_ET[i];
      d_CT[i] = s_CT[i];
      d_SSID[i] = s_SSID[i];
      d_GFID[i] = s_GFID[i];
    }
    stage.download(pack_l.total_bytes, 0, enzo::target::FieldGroupIndex::kRtFields);
    const PhotonSoAView hv = BindView(stage.host(), pack_l);
    std::memcpy(dst.Photons, hv.Photons, count * sizeof(enzo::Real));
    std::memcpy(dst.Radius, hv.Radius, count * sizeof(enzo::Coord));
    std::memcpy(dst.SourcePositionX, hv.SourcePositionX, count * sizeof(enzo::Coord));
    std::memcpy(dst.SourcePositionY, hv.SourcePositionY, count * sizeof(enzo::Coord));
    std::memcpy(dst.SourcePositionZ, hv.SourcePositionZ, count * sizeof(enzo::Coord));
    std::memcpy(dst.ipix, hv.ipix, count * sizeof(std::int64_t));
    std::memcpy(dst.level, hv.level, count * sizeof(std::int32_t));
    std::memcpy(dst.Type, hv.Type, count * sizeof(std::int32_t));
    std::memcpy(dst.Energy, hv.Energy, count * sizeof(enzo::Real));
    std::memcpy(dst.CrossSection, hv.CrossSection, count * sizeof(double));
    std::memcpy(dst.ColumnDensity, hv.ColumnDensity, count * sizeof(enzo::Real));
    std::memcpy(dst.SourcePositionDiff, hv.SourcePositionDiff, count * sizeof(enzo::Real));
    std::memcpy(dst.EmissionTimeInterval, hv.EmissionTimeInterval, count * sizeof(enzo::Coord));
    std::memcpy(dst.EmissionTime, hv.EmissionTime, count * sizeof(enzo::Coord));
    std::memcpy(dst.CurrentTime, hv.CurrentTime, count * sizeof(enzo::Coord));
    std::memcpy(dst.SuperSourceID, hv.SuperSourceID, count * sizeof(std::int32_t));
    std::memcpy(dst.GridFlatID, hv.GridFlatID, count * sizeof(std::int32_t));
  }

  void swap_with(DevicePhotonQueue &other) noexcept {
    std::swap(d_slab, other.d_slab);
    std::swap(slab_bytes, other.slab_bytes);
    std::swap(capacity, other.capacity);
    std::swap(size, other.size);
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

  HealpixRayTableDeviceView EnsureOnDevice(const HealpixRayTable &host_tbl,
                                           enzo::Real rays_per_cell) {
    const int dev = enzo::target::target_device();
    if (d_slab_ == nullptr || dev_id_ != dev) {
      Release();
      const std::size_t off_entries = 0;
      const std::size_t off_lo = AlignUp128(host_tbl.entries_.size() * sizeof(CachedRayDir));
      const std::size_t off_om =
          AlignUp128(off_lo + (kMaxCachedHealpixLevel + 1) * sizeof(std::size_t));
      const std::size_t off_dt = AlignUp128(off_om + (kMaxHealpixLevel + 1) * sizeof(double));
      const std::size_t off_sf = AlignUp128(off_dt + (kMaxHealpixLevel + 1) * sizeof(double));
      const std::size_t total = AlignUp128(off_sf + (kMaxHealpixLevel + 1) * sizeof(enzo::Coord));

      d_slab_ = enzo::device_pool::alloc_device_slab(total);
      slab_bytes_ = total;
      dev_id_ = dev;

      char *base = static_cast<char *>(d_slab_);
      view_.entries = reinterpret_cast<const CachedRayDir *>(base + off_entries);
      view_.level_offset = reinterpret_cast<const std::size_t *>(base + off_lo);
      view_.omega = reinterpret_cast<const double *>(base + off_om);
      view_.dtheta = reinterpret_cast<const double *>(base + off_dt);
      view_.split_unit_factor = reinterpret_cast<const enzo::Coord *>(base + off_sf);
      off_sf_ = off_sf;

      void *h_stage = enzo::device_pool::alloc_host_slab(total);
      char *hb = static_cast<char *>(h_stage);
      std::memcpy(hb + off_entries, host_tbl.entries_.data(),
                  host_tbl.entries_.size() * sizeof(CachedRayDir));
      std::memcpy(hb + off_lo, host_tbl.level_offset,
                  (kMaxCachedHealpixLevel + 1) * sizeof(std::size_t));
      std::memcpy(hb + off_om, host_tbl.omega, (kMaxHealpixLevel + 1) * sizeof(double));
      std::memcpy(hb + off_dt, host_tbl.dtheta, (kMaxHealpixLevel + 1) * sizeof(double));
      std::memcpy(hb + off_sf, host_tbl.split_unit_factor,
                  (kMaxHealpixLevel + 1) * sizeof(enzo::Coord));
      enzo::device_pool::memcpy_h2d(d_slab_, h_stage, total, 0,
                                    enzo::target::FieldGroupIndex::kRtFields);
      enzo::device_pool::free_host_slab(h_stage, total);
      cached_rpc_ = rays_per_cell;
    } else if (rays_per_cell != cached_rpc_) {
      enzo::device_pool::memcpy_h2d(static_cast<char *>(d_slab_) + off_sf_,
                                    host_tbl.split_unit_factor,
                                    (kMaxHealpixLevel + 1) * sizeof(enzo::Coord), 0,
                                    enzo::target::FieldGroupIndex::kRtFields);
      cached_rpc_ = rays_per_cell;
    }
    return view_;
  }

  void Release() noexcept {
    if (d_slab_ != nullptr) {
      enzo::device_pool::free_device_slab(d_slab_, slab_bytes_);
      d_slab_ = nullptr;
      slab_bytes_ = 0;
      dev_id_ = -1;
      cached_rpc_ = enzo::Real(-1.0);
      view_ = HealpixRayTableDeviceView{};
    }
  }

  ~HealpixRayTableDeviceCache() = default;

 private:
  void *d_slab_ = nullptr;
  std::size_t slab_bytes_ = 0;
  std::size_t off_sf_ = 0;
  int dev_id_ = -1;
  enzo::Real cached_rpc_ = enzo::Real(-1.0);
  HealpixRayTableDeviceView view_;
};

// Pure-SPMD specialized HI-only kernel (zero address escapes, low register count, STACK: 0).
inline void RunMorayWavefrontHIOnlyDevice(const MorayStepParams *d_prm,
                                          const RTDeviceGridCtx *d_grid_ctx, std::int32_t n_active,
                                          PhotonSoAConstView cur_v, PhotonSoAView nxt_v,
                                          std::int32_t next_cap, PhotonSoAView remote_v,
                                          std::int32_t remote_cap, PhotonSoAView finished_v,
                                          std::int32_t finished_cap, std::int32_t *d_counters,
                                          std::uint8_t *d_grid_touched) {
  if (n_active <= 0)
    return;

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_prm, d_grid_ctx, d_counters, d_grid_touched)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(dynamic, 4)
#endif
  for (std::int32_t ri = 0; ri < n_active; ri++) {
    const MorayStepParams &prm = *d_prm;
    const std::size_t ridx = static_cast<std::size_t>(ri);
    enzo::Real r_phot = cur_v.Photons[ridx];
    enzo::Coord r_ct = cur_v.CurrentTime[ridx];
    if (r_ct >= prm.TransportEndTime || r_phot <= enzo::Real(0.0))
      continue;

    enzo::Coord r_rad = cur_v.Radius[ridx];
    enzo::Coord s0 = cur_v.SourcePositionX[ridx];
    enzo::Coord s1 = cur_v.SourcePositionY[ridx];
    enzo::Coord s2 = cur_v.SourcePositionZ[ridx];
    const std::int64_t r_ipix = cur_v.ipix[ridx];
    const std::int32_t r_lvl = cur_v.level[ridx];
    const enzo::Real r_energy = cur_v.Energy[ridx];
    const double r_xsec = cur_v.CrossSection[ridx];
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
    const enzo::Real min_tau_if = static_cast<enzo::Real>(kMinTauIfront / r_xsec);
    const enzo::Real tau_del = static_cast<enzo::Real>(kTauDeletePhoton / r_xsec);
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
        std::int32_t pos = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
        {
          pos = d_counters[kCntRemote];
          d_counters[kCntRemote] += 1;
        }
        if (pos < remote_cap && remote_v.Photons != nullptr) {
          const std::size_t dst = static_cast<std::size_t>(pos);
          remote_v.Photons[dst] = r_phot;
          remote_v.Radius[dst] = r_rad;
          remote_v.SourcePositionX[dst] = s0;
          remote_v.SourcePositionY[dst] = s1;
          remote_v.SourcePositionZ[dst] = s2;
          remote_v.ipix[dst] = r_ipix;
          remote_v.level[dst] = r_lvl;
          remote_v.Type[dst] = kPhotonHI;
          remote_v.Energy[dst] = r_energy;
          remote_v.CrossSection[dst] = r_xsec;
          remote_v.ColumnDensity[dst] = r_col;
          remote_v.SourcePositionDiff[dst] = r_sdiff;
          remote_v.EmissionTimeInterval[dst] = r_edti;
          remote_v.EmissionTime[dst] = r_et;
          remote_v.CurrentTime[dst] = r_ct;
          remote_v.SuperSourceID[dst] = r_ssid;
          remote_v.GridFlatID[dst] = cur_fid;
        } else {
#ifdef _OPENMP
#pragma omp atomic write
#endif
          d_counters[kCntErr] = 2;
        }
        break;
      }
      if (!ctx.valid)
        break;

      // Scalar-register initial DDA voxel localization
      const enzo::Coord rx = s0 + r_rad * ux;
      const enzo::Coord ry = s1 + r_rad * uy;
      const enzo::Coord rz = s2 + r_rad * uz;
      std::int32_t g0 =
          ctx.GridStartIndex[0] +
          static_cast<std::int32_t>(std::floor((rx - ctx.GridLeftEdge[0]) * ctx.inv_dx[0]));
      std::int32_t g1 =
          ctx.GridStartIndex[1] +
          static_cast<std::int32_t>(std::floor((ry - ctx.GridLeftEdge[1]) * ctx.inv_dx[1]));
      std::int32_t g2 =
          ctx.GridStartIndex[2] +
          static_cast<std::int32_t>(std::floor((rz - ctx.GridLeftEdge[2]) * ctx.inv_dx[2]));
      bool in_ghost = (g0 >= 0 && g0 < ctx.GridDimension[0] && g1 >= 0 &&
                       g1 < ctx.GridDimension[1] && g2 >= 0 && g2 < ctx.GridDimension[2]);
      enzo::Coord cl0 = enzo::Coord(0), cl1 = enzo::Coord(0), cl2 = enzo::Coord(0);
      if (in_ghost) {
        cl0 =
            ctx.GridLeftEdge[0] + static_cast<enzo::Coord>(g0 - ctx.GridStartIndex[0]) * ctx.dx[0];
        if (rx == cl0 && dx_dir < 0) {
          g0 -= 1;
          cl0 -= ctx.dx[0];
          if (g0 < 0)
            in_ghost = false;
        }
        cl1 =
            ctx.GridLeftEdge[1] + static_cast<enzo::Coord>(g1 - ctx.GridStartIndex[1]) * ctx.dx[1];
        if (ry == cl1 && dy_dir < 0) {
          g1 -= 1;
          cl1 -= ctx.dx[1];
          if (g1 < 0)
            in_ghost = false;
        }
        cl2 =
            ctx.GridLeftEdge[2] + static_cast<enzo::Coord>(g2 - ctx.GridStartIndex[2]) * ctx.dx[2];
        if (rz == cl2 && dz_dir < 0) {
          g2 -= 1;
          cl2 -= ctx.dx[2];
          if (g2 < 0)
            in_ghost = false;
        }
      }
      if (!in_ghost) {
        if (ctx.parent_fid >= 0 && ++zero_hops <= 16) {
          cur_fid = ctx.parent_fid;
          continue;
        }
        break;
      }

      std::int32_t cidx = g0 + g1 * ctx.offset[1] + g2 * ctx.offset[2];
      const std::int32_t gs0 = ctx.GridStartIndex[0], ge0 = ctx.GridEndIndex[0];
      const std::int32_t gs1 = ctx.GridStartIndex[1], ge1 = ctx.GridEndIndex[1];
      const std::int32_t gs2 = ctx.GridStartIndex[2], ge2 = ctx.GridEndIndex[2];
      const bool init_out = (g0 < gs0 || g0 > ge0 || g1 < gs1 || g1 > ge1 || g2 < gs2 || g2 > ge2);
      const std::int32_t init_m =
          ctx.all_self_marker
              ? cur_fid
              : ((ctx.d_subgrid_marker != nullptr) ? ctx.d_subgrid_marker[cidx] : -1);
      if (init_out || init_m != cur_fid) {
        if (++zero_hops > 16)
          break;
        const RouteResult rt =
            DeviceRoutePatchVal(ctx, prm, cur_fid, g0, g1, g2, ux, uy, uz, s0, s1, s2, r_rad,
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

      d_grid_touched[cur_fid] = 1;

      // Scalar-register Amanatides-Woo 3D DDA state
      enzo::Coord s_curr = r_rad;
      enzo::Coord cc0 = cl0 + ctx.dxhalf[0];
      enzo::Coord cc1 = cl1 + ctx.dxhalf[1];
      enzo::Coord cc2 = cl2 + ctx.dxhalf[2];
      const enzo::Coord sdx0 = static_cast<enzo::Coord>(dx_dir) * ctx.dx[0];
      const enzo::Coord sdx1 = static_cast<enzo::Coord>(dy_dir) * ctx.dx[1];
      const enzo::Coord sdx2 = static_cast<enzo::Coord>(dz_dir) * ctx.dx[2];
      const std::int32_t sc0 = dx_dir * ctx.offset[0];
      const std::int32_t sc1 = dy_dir * ctx.offset[1];
      const std::int32_t sc2 = dz_dir * ctx.offset[2];
      enzo::Coord tm0 = HugeRayDist(), td0 = HugeRayDist();
      enzo::Coord tm1 = HugeRayDist(), td1 = HugeRayDist();
      enzo::Coord tm2 = HugeRayDist(), td2 = HugeRayDist();
      if (dx_dir != 0) {
        const enzo::Coord tr = ((cl0 + ((dx_dir > 0) ? ctx.dx[0] : enzo::Coord(0))) - s0) * iux;
        tm0 = (tr > s_curr) ? tr : s_curr;
        td0 = ctx.dx[0] * aux;
      }
      if (dy_dir != 0) {
        const enzo::Coord tr = ((cl1 + ((dy_dir > 0) ? ctx.dx[1] : enzo::Coord(0))) - s1) * iuy;
        tm1 = (tr > s_curr) ? tr : s_curr;
        td1 = ctx.dx[1] * auy;
      }
      if (dz_dir != 0) {
        const enzo::Coord tr = ((cl2 + ((dz_dir > 0) ? ctx.dx[2] : enzo::Coord(0))) - s2) * iuz;
        tm2 = (tr > s_curr) ? tr : s_curr;
        td2 = ctx.dx[2] * auz;
      }
      const enzo::Coord dxmin = enzo::min(ctx.dx[0], enzo::min(ctx.dx[1], ctx.dx[2]));
      const enzo::Coord eps_tie = RelTol() * dxmin;

      const bool can_split = (r_lvl < kMaxHealpixLevel);
      const enzo::Coord s_split =
          can_split ? enzo::min(prm.SplitWithinRadius, static_cast<enzo::Coord>(ctx.dx0) *
                                                           prm.ray_table.split_unit_factor[r_lvl])
                    : HugeRayDist();

      enzo::Real *const slab = ctx.d_baryon_slab;
      const std::int64_t fs = ctx.field_stride;
      const enzo::Real *const f_hi = slab + static_cast<std::int64_t>(ctx.f_hi) * fs;
      enzo::Real *const dst_kph0 = slab + static_cast<std::int64_t>(ctx.f_kph0) * fs;
      enzo::Real *const dst_gamma = slab + static_cast<std::int64_t>(ctx.f_gamma) * fs;
      enzo::Real *const dst_rseg =
          (ctx.f_ray_seg >= 0) ? (slab + static_cast<std::int64_t>(ctx.f_ray_seg) * fs) : nullptr;

      for (;;) {
        const bool oa = (g0 < gs0 || g0 > ge0 || g1 < gs1 || g1 > ge1 || g2 < gs2 || g2 > ge2);
        const std::int32_t mf =
            oa ? -1
               : (ctx.all_self_marker
                      ? cur_fid
                      : ((ctx.d_subgrid_marker != nullptr) ? ctx.d_subgrid_marker[cidx] : -1));
        if (oa || mf != cur_fid) {
          r_rad = s_curr;
          const RouteResult rt =
              DeviceRoutePatchVal(ctx, prm, cur_fid, g0, g1, g2, ux, uy, uz, s0, s1, s2, r_rad,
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

        const enzo::Coord s_face = enzo::min(tm0, enzo::min(tm1, tm2));
        if (can_split && s_face > s_split && s_face < prm.SplitWithinRadius) {
          std::int32_t pos = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
          {
            pos = d_counters[kCntNext];
            d_counters[kCntNext] += 4;
          }
          if (pos + 4 <= next_cap) {
            const std::int64_t nip = r_ipix * 4;
            const enzo::Real cp = enzo::Real(0.25) * r_phot;
            const std::int32_t clvl = r_lvl + 1;
            for (std::int32_t cr = 0; cr < 4; cr++) {
              const std::size_t dst = static_cast<std::size_t>(pos + cr);
              nxt_v.Photons[dst] = cp;
              nxt_v.Radius[dst] = s_curr;
              nxt_v.SourcePositionX[dst] = s0;
              nxt_v.SourcePositionY[dst] = s1;
              nxt_v.SourcePositionZ[dst] = s2;
              nxt_v.ipix[dst] = nip + cr;
              nxt_v.level[dst] = clvl;
              nxt_v.Type[dst] = kPhotonHI;
              nxt_v.Energy[dst] = r_energy;
              nxt_v.CrossSection[dst] = r_xsec;
              nxt_v.ColumnDensity[dst] = r_col;
              nxt_v.SourcePositionDiff[dst] = r_sdiff;
              nxt_v.EmissionTimeInterval[dst] = r_edti;
              nxt_v.EmissionTime[dst] = r_et;
              nxt_v.CurrentTime[dst] = r_ct;
              nxt_v.SuperSourceID[dst] = r_ssid;
              nxt_v.GridFlatID[dst] = cur_fid;
            }
          } else {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            d_counters[kCntErr] = 3;
          }
          alive = false;
          break;
        }

        const enzo::Coord oldr = s_curr;
        const enzo::Coord dr = s_face - oldr;
        if (dr > enzo::Coord(0.0)) {
          zero_hops = 0;
          const enzo::Coord ddr = enzo::min(dr, prm.LightSpeed * (prm.WalkEndTime - r_ct));
          const enzo::Coord cdt = ddr * prm.c_inv;

          enzo::Real sf2 = enzo::Real(1.0);
          if (prm.geo_correction) {
            const enzo::Coord mid = oldr + enzo::Coord(0.5) * ddr;
            const enzo::Real m0 = static_cast<enzo::Real>(std::fabs(s0 + mid * ux - cc0));
            const enzo::Real m1 = static_cast<enzo::Real>(std::fabs(s1 + mid * uy - cc1));
            const enzo::Real m2 = static_cast<enzo::Real>(std::fabs(s2 + mid * uz - cc2));
            const enzo::Real em = ctx.dxhalf0 - enzo::max(m0, enzo::max(m1, m2));
            const enzo::Real hc = half_dt * static_cast<enzo::Real>(enzo::max(s_face, CoordEps()));
            if (em < hc) {
              const enzo::Real sf = enzo::Real(0.5) + enzo::Real(0.5) * (em / hc);
              sf2 = sf * sf;
            }
          }

          const enzo::Coord tdens = f_hi[cidx] * prm.ConvertToProperNumberDensity;
          const enzo::Real taua = static_cast<enzo::Real>(tdens * ddr * sig0);
          const enzo::Coord dP = r_phot * FastOneMinusExpNeg(taua);
          const enzo::Coord dP1 = dP * sf2;
          const enzo::Real dkph = static_cast<enzo::Real>(dP1 * f1);
          const enzo::Real dgam = static_cast<enzo::Real>(dP1 * ex0);
#ifdef _OPENMP
#pragma omp atomic update
#endif
          dst_kph0[cidx] += dkph;
#ifdef _OPENMP
#pragma omp atomic update
#endif
          dst_gamma[cidx] += dgam;
          r_col += static_cast<enzo::Real>(tdens * ddr * prm.LengthUnits);

          if (prm.RadiativeTransferHIIRestrictedTimestep && r_col > min_tau_if &&
              ctx.d_ifront_mask != nullptr) {
            ctx.d_ifront_mask[cidx] = 1;
          }
          if (dst_rseg != nullptr) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
            dst_rseg[cidx] += enzo::Real(1.0);
          }

          r_ct += cdt;
          r_phot -= static_cast<enzo::Real>(dP);
          s_curr = oldr + ddr;

          const enzo::Real sa = static_cast<enzo::Real>(s_face * s_face * rd.omega);
          if (r_phot < ctx.MinimumPhotonFlux * (sa * ctx.Area_inv) || r_col > tau_del) {
            alive = false;
            break;
          }
          if (r_ct >= prm.WalkEndTime) {
            if (!prm.RadiativeTransferAdaptiveTimestep) {
              std::int32_t pos = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
              {
                pos = d_counters[kCntFinished];
                d_counters[kCntFinished] += 1;
              }
              if (pos < finished_cap && finished_v.Photons != nullptr) {
                const std::size_t dst = static_cast<std::size_t>(pos);
                finished_v.Photons[dst] = r_phot;
                finished_v.Radius[dst] = s_curr;
                finished_v.SourcePositionX[dst] = s0;
                finished_v.SourcePositionY[dst] = s1;
                finished_v.SourcePositionZ[dst] = s2;
                finished_v.ipix[dst] = r_ipix;
                finished_v.level[dst] = r_lvl;
                finished_v.Type[dst] = kPhotonHI;
                finished_v.Energy[dst] = r_energy;
                finished_v.CrossSection[dst] = r_xsec;
                finished_v.ColumnDensity[dst] = r_col;
                finished_v.SourcePositionDiff[dst] = r_sdiff;
                finished_v.EmissionTimeInterval[dst] = r_edti;
                finished_v.EmissionTime[dst] = r_et;
                finished_v.CurrentTime[dst] = r_ct;
                finished_v.SuperSourceID[dst] = r_ssid;
                finished_v.GridFlatID[dst] = cur_fid;
              } else {
#ifdef _OPENMP
#pragma omp atomic write
#endif
                d_counters[kCntErr] = 6;
              }
            }
            alive = false;
            break;
          }
        }

        // Advance scalar DDA state
        const enzo::Coord s_tie = s_face + eps_tie;
        const bool h0 = (dx_dir != 0) && (tm0 <= s_tie);
        const bool h1 = (dy_dir != 0) && (tm1 <= s_tie);
        const bool h2 = (dz_dir != 0) && (tm2 <= s_tie);
        if (h0) {
          g0 += dx_dir;
          cidx += sc0;
          cc0 += sdx0;
          tm0 += td0;
        }
        if (h1) {
          g1 += dy_dir;
          cidx += sc1;
          cc1 += sdx1;
          tm1 += td1;
        }
        if (h2) {
          g2 += dz_dir;
          cidx += sc2;
          cc2 += sdx2;
          tm2 += td2;
        }
        if (!h0 && !h1 && !h2) {
          if (tm0 <= tm1 && tm0 <= tm2 && dx_dir != 0) {
            g0 += dx_dir;
            cidx += sc0;
            cc0 += sdx0;
            tm0 += td0;
          } else if (tm1 <= tm2 && dy_dir != 0) {
            g1 += dy_dir;
            cidx += sc1;
            cc1 += sdx1;
            tm1 += td1;
          } else if (dz_dir != 0) {
            g2 += dz_dir;
            cidx += sc2;
            cc2 += sdx2;
            tm2 += td2;
          }
        }
      }
    }
  }
}

// Pure-SPMD general multi-frequency / X-ray / LW / IR / clustering / RadPressure kernel
// (zero address escapes, zero device malloc/free).
inline void RunMorayWavefrontGeneralDevice(
    const MorayStepParams *d_prm, const RTDeviceGridCtx *d_grid_ctx, std::int32_t n_active,
    PhotonSoAConstView cur_v, PhotonSoAView nxt_v, std::int32_t next_cap, PhotonSoAView remote_v,
    std::int32_t remote_cap, PhotonSoAView finished_v, std::int32_t finished_cap,
    PhotonSoAView paused_v, std::int32_t paused_cap, std::int32_t *d_counters,
    std::uint8_t *d_grid_touched, std::uint8_t *d_kdiss_touched, double *d_escaped) {
  if (n_active <= 0)
    return;

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_prm, d_grid_ctx, d_counters, d_grid_touched, d_kdiss_touched, d_escaped)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(dynamic, 4)
#endif
  for (std::int32_t ri = 0; ri < n_active; ri++) {
    const MorayStepParams &prm = *d_prm;
    const std::size_t ridx = static_cast<std::size_t>(ri);
    enzo::Real r_phot = cur_v.Photons[ridx];
    enzo::Coord r_ct = cur_v.CurrentTime[ridx];
    if (r_ct >= prm.TransportEndTime || r_phot <= enzo::Real(0.0))
      continue;

    enzo::Coord r_rad = cur_v.Radius[ridx];
    enzo::Coord s0 = cur_v.SourcePositionX[ridx];
    enzo::Coord s1 = cur_v.SourcePositionY[ridx];
    enzo::Coord s2 = cur_v.SourcePositionZ[ridx];
    const std::int64_t r_ipix = cur_v.ipix[ridx];
    const std::int32_t r_lvl = cur_v.level[ridx];
    const std::int32_t type = cur_v.Type[ridx];
    const enzo::Real r_energy = cur_v.Energy[ridx];
    const double r_xsec = cur_v.CrossSection[ridx];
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

    enzo::Coord PauseRadius = HugeRayDist();
    if (prm.RadiativeTransferSourceClustering) {
      if (r_ssid >= 0 && r_ssid < prm.ss_table.count && prm.ss_table.Valid != nullptr &&
          prm.ss_table.Valid[r_ssid] != 0) {
        const std::int32_t pid = prm.ss_table.ParentID[r_ssid];
        if (pid >= 0 && pid < prm.ss_table.count && prm.ss_table.Valid[pid] != 0) {
          PauseRadius = static_cast<enzo::Coord>(prm.ss_table.ClusteringRadius[r_ssid]);
        }
      }
    }

    enzo::Coord sig0 = enzo::Coord(0), sig1 = enzo::Coord(0), sig2 = enzo::Coord(0);
    enzo::Coord sig_lw = enzo::Coord(0), sig_ir = enzo::Coord(0), sig_h2ii = enzo::Coord(0);
    enzo::Real nSecHII = enzo::Real(1.0), nSecHeII = enzo::Real(1.0);
    enzo::Real min_tau_if = enzo::Real(1.0e30), tau_del = enzo::Real(1.0e30);

    if (type == kPhotonHI) {
      sig0 = static_cast<enzo::Coord>(r_xsec) * prm.LengthUnits;
      min_tau_if = static_cast<enzo::Real>(kMinTauIfront / r_xsec);
      tau_del = static_cast<enzo::Real>(kTauDeletePhoton / r_xsec);
    } else if (type == kPhotonHeI) {
      sig0 = FindCrossSectionInline(0, r_energy) * prm.LengthUnits;
      sig1 = static_cast<enzo::Coord>(r_xsec) * prm.LengthUnits;
      tau_del = static_cast<enzo::Real>(kTauDeletePhoton / r_xsec);
    } else if (type == kPhotonHeII) {
      sig0 = FindCrossSectionInline(0, r_energy) * prm.LengthUnits;
      sig1 = FindCrossSectionInline(1, r_energy) * prm.LengthUnits;
      sig2 = static_cast<enzo::Coord>(r_xsec) * prm.LengthUnits;
      tau_del = static_cast<enzo::Real>(kTauDeletePhoton / r_xsec);
    } else if (type == kPhotonLW) {
      sig_lw = static_cast<enzo::Coord>(kSigmaLW_cm2 * prm.LengthUnits);
      sig_h2ii = DeviceComputeH2IICrossSection(r_energy, prm.LengthUnits);
    } else if (type == kPhotonIR) {
      const enzo::Real X1 = r_energy / enzo::Real(0.74);
      sig_ir = static_cast<enzo::Coord>(
          (enzo::Real(3.486e-16) * enzo::pow(X1 - enzo::Real(1.0), enzo::Real(1.5)) /
           enzo::pow(X1, enzo::Real(3.11))) *
          prm.LengthUnits);
      sig_h2ii = DeviceComputeH2IICrossSection(r_energy, prm.LengthUnits);
    } else if (type == kPhotonXRay) {
      sig0 = FindCrossSectionInline(0, r_energy) * prm.LengthUnits;
      sig1 = FindCrossSectionInline(1, r_energy) * prm.LengthUnits;
      sig2 = FindCrossSectionInline(2, r_energy) * prm.LengthUnits;
      nSecHII = r_energy / kEnergyThresholds[kPhotonHI];
      nSecHeII = r_energy / kEnergyThresholds[kPhotonHeI];
      const double ms_cm2 =
          static_cast<double>(enzo::min(sig0, enzo::min(sig1, sig2))) / prm.LengthUnits;
      if (ms_cm2 > 0.0) {
        min_tau_if = static_cast<enzo::Real>(kMinTauIfront / ms_cm2);
        tau_del = static_cast<enzo::Real>(kTauDeletePhoton / ms_cm2);
      }
    } else {
#ifdef _OPENMP
#pragma omp atomic write
#endif
      d_counters[kCntErr] = 1;
      continue;
    }

    const enzo::Coord f1 = enzo::Coord(1.0) / r_edti;
    const enzo::Coord ex0 = f1 * (r_energy - kEnergyThresholds[0]);
    const enzo::Coord ex1 = f1 * (r_energy - kEnergyThresholds[1]);
    const enzo::Coord ex2 = f1 * (r_energy - kEnergyThresholds[2]);
    const enzo::Coord ex_ir = f1 * (r_energy - kEnergyThresholds[4]);

    enzo::Real flux_floor = enzo::Real(0.0);
    if (prm.RadiationFieldType > 0 && prm.RadiativeTransferSourceClustering > 0) {
      enzo::Real bg = enzo::Real(0.0);
      double sig_cm2 = 0.0;
      if (type == kPhotonHI) {
        bg = prm.kphHI_bg;
        sig_cm2 = static_cast<double>(sig0) / prm.LengthUnits;
      } else if (type == kPhotonHeI) {
        bg = prm.kphHeI_bg;
        sig_cm2 = static_cast<double>(sig1) / prm.LengthUnits;
      } else if (type == kPhotonHeII) {
        bg = prm.kphHeII_bg;
        sig_cm2 = static_cast<double>(sig2) / prm.LengthUnits;
      } else if (type == kPhotonLW) {
        bg = prm.kdissH2I_bg;
        sig_cm2 = static_cast<double>(sig_lw) / prm.LengthUnits;
      } else if (type == kPhotonIR) {
        bg = prm.kphHM_bg;
        sig_cm2 = static_cast<double>(sig_ir) / prm.LengthUnits;
      }
      if (sig_cm2 > 0.0 && bg > enzo::Real(0.0)) {
        flux_floor = static_cast<enzo::Real>(
            static_cast<double>(prm.RadiativeTransferFluxBackgroundLimit) *
            static_cast<double>(bg) * static_cast<double>(r_edti) *
            static_cast<double>(prm.LengthUnits) * static_cast<double>(prm.LengthUnits) / sig_cm2);
      }
    }

    const enzo::Real half_dt = enzo::Real(0.5) * static_cast<enzo::Real>(rd.dtheta);
    bool alive = true;
    int zero_hops = 0;

    while (alive) {
      if (cur_fid < 0 || cur_fid >= prm.total_grids)
        break;
      const RTDeviceGridCtx &ctx = d_grid_ctx[cur_fid];
      if (!ctx.is_local) {
        std::int32_t pos = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
        {
          pos = d_counters[kCntRemote];
          d_counters[kCntRemote] += 1;
        }
        if (pos < remote_cap && remote_v.Photons != nullptr) {
          const std::size_t dst = static_cast<std::size_t>(pos);
          remote_v.Photons[dst] = r_phot;
          remote_v.Radius[dst] = r_rad;
          remote_v.SourcePositionX[dst] = s0;
          remote_v.SourcePositionY[dst] = s1;
          remote_v.SourcePositionZ[dst] = s2;
          remote_v.ipix[dst] = r_ipix;
          remote_v.level[dst] = r_lvl;
          remote_v.Type[dst] = type;
          remote_v.Energy[dst] = r_energy;
          remote_v.CrossSection[dst] = r_xsec;
          remote_v.ColumnDensity[dst] = r_col;
          remote_v.SourcePositionDiff[dst] = r_sdiff;
          remote_v.EmissionTimeInterval[dst] = r_edti;
          remote_v.EmissionTime[dst] = r_et;
          remote_v.CurrentTime[dst] = r_ct;
          remote_v.SuperSourceID[dst] = r_ssid;
          remote_v.GridFlatID[dst] = cur_fid;
        } else {
#ifdef _OPENMP
#pragma omp atomic write
#endif
          d_counters[kCntErr] = 2;
        }
        break;
      }
      if (!ctx.valid)
        break;

      const enzo::Coord rx = s0 + r_rad * ux;
      const enzo::Coord ry = s1 + r_rad * uy;
      const enzo::Coord rz = s2 + r_rad * uz;
      std::int32_t g0 =
          ctx.GridStartIndex[0] +
          static_cast<std::int32_t>(std::floor((rx - ctx.GridLeftEdge[0]) * ctx.inv_dx[0]));
      std::int32_t g1 =
          ctx.GridStartIndex[1] +
          static_cast<std::int32_t>(std::floor((ry - ctx.GridLeftEdge[1]) * ctx.inv_dx[1]));
      std::int32_t g2 =
          ctx.GridStartIndex[2] +
          static_cast<std::int32_t>(std::floor((rz - ctx.GridLeftEdge[2]) * ctx.inv_dx[2]));
      bool in_ghost = (g0 >= 0 && g0 < ctx.GridDimension[0] && g1 >= 0 &&
                       g1 < ctx.GridDimension[1] && g2 >= 0 && g2 < ctx.GridDimension[2]);
      enzo::Coord cl0 = enzo::Coord(0), cl1 = enzo::Coord(0), cl2 = enzo::Coord(0);
      if (in_ghost) {
        cl0 =
            ctx.GridLeftEdge[0] + static_cast<enzo::Coord>(g0 - ctx.GridStartIndex[0]) * ctx.dx[0];
        if (rx == cl0 && dx_dir < 0) {
          g0 -= 1;
          cl0 -= ctx.dx[0];
          if (g0 < 0)
            in_ghost = false;
        }
        cl1 =
            ctx.GridLeftEdge[1] + static_cast<enzo::Coord>(g1 - ctx.GridStartIndex[1]) * ctx.dx[1];
        if (ry == cl1 && dy_dir < 0) {
          g1 -= 1;
          cl1 -= ctx.dx[1];
          if (g1 < 0)
            in_ghost = false;
        }
        cl2 =
            ctx.GridLeftEdge[2] + static_cast<enzo::Coord>(g2 - ctx.GridStartIndex[2]) * ctx.dx[2];
        if (rz == cl2 && dz_dir < 0) {
          g2 -= 1;
          cl2 -= ctx.dx[2];
          if (g2 < 0)
            in_ghost = false;
        }
      }
      if (!in_ghost) {
        if (ctx.parent_fid >= 0 && ++zero_hops <= 16) {
          cur_fid = ctx.parent_fid;
          continue;
        }
        break;
      }

      std::int32_t cidx = g0 + g1 * ctx.offset[1] + g2 * ctx.offset[2];
      const std::int32_t gs0 = ctx.GridStartIndex[0], ge0 = ctx.GridEndIndex[0];
      const std::int32_t gs1 = ctx.GridStartIndex[1], ge1 = ctx.GridEndIndex[1];
      const std::int32_t gs2 = ctx.GridStartIndex[2], ge2 = ctx.GridEndIndex[2];
      const bool init_out = (g0 < gs0 || g0 > ge0 || g1 < gs1 || g1 > ge1 || g2 < gs2 || g2 > ge2);
      const std::int32_t init_m =
          ctx.all_self_marker
              ? cur_fid
              : ((ctx.d_subgrid_marker != nullptr) ? ctx.d_subgrid_marker[cidx] : -1);
      if (init_out || init_m != cur_fid) {
        if (++zero_hops > 16)
          break;
        const RouteResult rt =
            DeviceRoutePatchVal(ctx, prm, cur_fid, g0, g1, g2, ux, uy, uz, s0, s1, s2, r_rad,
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

      d_grid_touched[cur_fid] = 1;

      enzo::Coord s_curr = r_rad;
      enzo::Coord cc0 = cl0 + ctx.dxhalf[0], cc1 = cl1 + ctx.dxhalf[1], cc2 = cl2 + ctx.dxhalf[2];
      const enzo::Coord sdx0 = static_cast<enzo::Coord>(dx_dir) * ctx.dx[0];
      const enzo::Coord sdx1 = static_cast<enzo::Coord>(dy_dir) * ctx.dx[1];
      const enzo::Coord sdx2 = static_cast<enzo::Coord>(dz_dir) * ctx.dx[2];
      const std::int32_t sc0 = dx_dir * ctx.offset[0];
      const std::int32_t sc1 = dy_dir * ctx.offset[1];
      const std::int32_t sc2 = dz_dir * ctx.offset[2];
      enzo::Coord tm0 = HugeRayDist(), td0 = HugeRayDist();
      enzo::Coord tm1 = HugeRayDist(), td1 = HugeRayDist();
      enzo::Coord tm2 = HugeRayDist(), td2 = HugeRayDist();
      if (dx_dir != 0) {
        const enzo::Coord tr = ((cl0 + ((dx_dir > 0) ? ctx.dx[0] : enzo::Coord(0))) - s0) * iux;
        tm0 = (tr > s_curr) ? tr : s_curr;
        td0 = ctx.dx[0] * aux;
      }
      if (dy_dir != 0) {
        const enzo::Coord tr = ((cl1 + ((dy_dir > 0) ? ctx.dx[1] : enzo::Coord(0))) - s1) * iuy;
        tm1 = (tr > s_curr) ? tr : s_curr;
        td1 = ctx.dx[1] * auy;
      }
      if (dz_dir != 0) {
        const enzo::Coord tr = ((cl2 + ((dz_dir > 0) ? ctx.dx[2] : enzo::Coord(0))) - s2) * iuz;
        tm2 = (tr > s_curr) ? tr : s_curr;
        td2 = ctx.dx[2] * auz;
      }
      const enzo::Coord eps_tie = RelTol() * enzo::min(ctx.dx[0], enzo::min(ctx.dx[1], ctx.dx[2]));

      const bool can_split = (r_lvl < kMaxHealpixLevel);
      const enzo::Coord s_split =
          can_split ? enzo::min(prm.SplitWithinRadius, static_cast<enzo::Coord>(ctx.dx0) *
                                                           prm.ray_table.split_unit_factor[r_lvl])
                    : HugeRayDist();
      const double rp_scale =
          prm.RadiationPressure
              ? (erg_eV * static_cast<double>(f1) * static_cast<double>(ctx.Volume_inv) *
                 static_cast<double>(prm.RadiationPressureScale) * static_cast<double>(r_energy) /
                 prm.rp_unit_denom)
              : 0.0;

      enzo::Real *const slab = ctx.d_baryon_slab;
      const std::int64_t fs = ctx.field_stride;

      for (;;) {
        const bool oa = (g0 < gs0 || g0 > ge0 || g1 < gs1 || g1 > ge1 || g2 < gs2 || g2 > ge2);
        const std::int32_t mf =
            oa ? -1
               : (ctx.all_self_marker
                      ? cur_fid
                      : ((ctx.d_subgrid_marker != nullptr) ? ctx.d_subgrid_marker[cidx] : -1));
        if (oa || mf != cur_fid) {
          r_rad = s_curr;
          const RouteResult rt =
              DeviceRoutePatchVal(ctx, prm, cur_fid, g0, g1, g2, ux, uy, uz, s0, s1, s2, r_rad,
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

        const enzo::Coord s_face = enzo::min(tm0, enzo::min(tm1, tm2));
        if (can_split && s_face > s_split && s_face < prm.SplitWithinRadius) {
          std::int32_t pos = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
          {
            pos = d_counters[kCntNext];
            d_counters[kCntNext] += 4;
          }
          if (pos + 4 <= next_cap) {
            const std::int64_t nip = r_ipix * 4;
            const enzo::Real cp = enzo::Real(0.25) * r_phot;
            const std::int32_t clvl = r_lvl + 1;
            for (std::int32_t cr = 0; cr < 4; cr++) {
              const std::size_t dst = static_cast<std::size_t>(pos + cr);
              nxt_v.Photons[dst] = cp;
              nxt_v.Radius[dst] = s_curr;
              nxt_v.SourcePositionX[dst] = s0;
              nxt_v.SourcePositionY[dst] = s1;
              nxt_v.SourcePositionZ[dst] = s2;
              nxt_v.ipix[dst] = nip + cr;
              nxt_v.level[dst] = clvl;
              nxt_v.Type[dst] = type;
              nxt_v.Energy[dst] = r_energy;
              nxt_v.CrossSection[dst] = r_xsec;
              nxt_v.ColumnDensity[dst] = r_col;
              nxt_v.SourcePositionDiff[dst] = r_sdiff;
              nxt_v.EmissionTimeInterval[dst] = r_edti;
              nxt_v.EmissionTime[dst] = r_et;
              nxt_v.CurrentTime[dst] = r_ct;
              nxt_v.SuperSourceID[dst] = r_ssid;
              nxt_v.GridFlatID[dst] = cur_fid;
            }
          } else {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            d_counters[kCntErr] = 3;
          }
          alive = false;
          break;
        }

        const enzo::Coord oldr = s_curr;
        const enzo::Coord dr = s_face - oldr;
        if (dr > enzo::Coord(0.0)) {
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

          if (prm.RadiativeTransferPhotonEscapeRadius > enzo::Real(0) && type == kPhotonHI) {
            if (s_face > prm.PhotonEscapeRadius[0] && oldr < prm.PhotonEscapeRadius[0]) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
              d_escaped[1] += static_cast<double>(r_phot);
            }
            if (s_face > prm.PhotonEscapeRadius[1] && oldr < prm.PhotonEscapeRadius[1]) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
              d_escaped[2] += static_cast<double>(r_phot);
            }
            if (s_face > prm.PhotonEscapeRadius[2] && oldr < prm.PhotonEscapeRadius[2]) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
              d_escaped[3] += static_cast<double>(r_phot);
            }
          }

          enzo::Real sf2 = enzo::Real(1.0);
          if (prm.geo_correction) {
            const enzo::Coord mid = oldr + enzo::Coord(0.5) * ddr;
            const enzo::Real m0 = static_cast<enzo::Real>(std::fabs(s0 + mid * ux - cc0));
            const enzo::Real m1 = static_cast<enzo::Real>(std::fabs(s1 + mid * uy - cc1));
            const enzo::Real m2 = static_cast<enzo::Real>(std::fabs(s2 + mid * uz - cc2));
            const enzo::Real em = ctx.dxhalf0 - enzo::max(m0, enzo::max(m1, m2));
            const enzo::Real hc = half_dt * static_cast<enzo::Real>(enzo::max(s_face, CoordEps()));
            if (em < hc) {
              const enzo::Real sf = enzo::Real(0.5) + enzo::Real(0.5) * (em / hc);
              sf2 = sf * sf;
            }
          }

          enzo::Coord dP = enzo::Coord(0.0);
          if (type == kPhotonHI) {
            const enzo::Coord td = slab[static_cast<std::int64_t>(ctx.f_hi) * fs + cidx] *
                                   prm.ConvertToProperNumberDensity;
            const enzo::Real taua = static_cast<enzo::Real>(td * ddr * sig0);
            const enzo::Coord dPi = r_phot * FastOneMinusExpNeg(taua);
            const enzo::Coord dP1 = dPi * sf2;
            const enzo::Real dk = static_cast<enzo::Real>(dP1 * f1);
            const enzo::Real dg = static_cast<enzo::Real>(dP1 * ex0);
#ifdef _OPENMP
#pragma omp atomic update
#endif
            slab[static_cast<std::int64_t>(ctx.f_kph0) * fs + cidx] += dk;
#ifdef _OPENMP
#pragma omp atomic update
#endif
            slab[static_cast<std::int64_t>(ctx.f_gamma) * fs + cidx] += dg;
            dP = dPi;
            r_col += static_cast<enzo::Real>(td * ddr * prm.LengthUnits);
          } else if (type == kPhotonHeI || type == kPhotonHeII) {
            enzo::Coord ld = slab[static_cast<std::int64_t>(ctx.f_hi) * fs + cidx] *
                             prm.ConvertToProperNumberDensity;
            const enzo::Real tau0 = static_cast<enzo::Real>(ld * ddr * sig0);
            const enzo::Coord dPi0 = r_phot * FastOneMinusExpNeg(tau0);
            const enzo::Coord dP10 = dPi0 * sf2;
            const enzo::Real dk0 = static_cast<enzo::Real>(dP10 * f1);
#ifdef _OPENMP
#pragma omp atomic update
#endif
            slab[static_cast<std::int64_t>(ctx.f_kph0) * fs + cidx] += dk0;
            enzo::Real dg_sum = static_cast<enzo::Real>(dP10 * ex0);
            dP += dPi0;
            if (tau0 <= kTauThickLimit && ctx.f_hei >= 0) {
              ld = enzo::Real(0.25) * slab[static_cast<std::int64_t>(ctx.f_hei) * fs + cidx] *
                   prm.ConvertToProperNumberDensity;
              const enzo::Real tau1 = static_cast<enzo::Real>(ld * ddr * sig1);
              const enzo::Coord dPi1 = r_phot * FastOneMinusExpNeg(tau1);
              const enzo::Coord dP11 = dPi1 * sf2;
              if (ctx.f_kph1 >= 0) {
                const enzo::Real dk1 = static_cast<enzo::Real>(dP11 * f1);
#ifdef _OPENMP
#pragma omp atomic update
#endif
                slab[static_cast<std::int64_t>(ctx.f_kph1) * fs + cidx] += dk1;
              }
              dg_sum += static_cast<enzo::Real>(dP11 * ex1);
              dP += dPi1;
              if (type == kPhotonHeII && tau1 <= kTauThickLimit && ctx.f_heii >= 0) {
                ld = enzo::Real(0.25) * slab[static_cast<std::int64_t>(ctx.f_heii) * fs + cidx] *
                     prm.ConvertToProperNumberDensity;
                const enzo::Real tau2 = static_cast<enzo::Real>(ld * ddr * sig2);
                const enzo::Coord dPi2 = r_phot * FastOneMinusExpNeg(tau2);
                const enzo::Coord dP12 = dPi2 * sf2;
                if (ctx.f_kph2 >= 0) {
                  const enzo::Real dk2 = static_cast<enzo::Real>(dP12 * f1);
#ifdef _OPENMP
#pragma omp atomic update
#endif
                  slab[static_cast<std::int64_t>(ctx.f_kph2) * fs + cidx] += dk2;
                }
                dg_sum += static_cast<enzo::Real>(dP12 * ex2);
                dP += dPi2;
              }
            }
#ifdef _OPENMP
#pragma omp atomic update
#endif
            slab[static_cast<std::int64_t>(ctx.f_gamma) * fs + cidx] += dg_sum;
            r_col += static_cast<enzo::Real>(ld * ddr * prm.LengthUnits);
          } else if (type == kPhotonLW) {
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
                  const enzo::Real b5 =
                      std::sqrt(enzo::Real(2.0 * kboltz) * ctx.d_temp_h2_shield[cidx] /
                                enzo::Real(2.0 * mh)) /
                      enzo::Real(1.0e5);
                  sh1 = DeviceEvalH2ShieldWG11(r_col, b5);
                  r_col += static_cast<enzo::Real>(td * ddr * prm.LengthUnits);
                  sh2 = DeviceEvalH2ShieldWG11(r_col, b5);
                  thin = (r_col < kDevThresholdDB37);
                }
                dP = thin ? enzo::Coord(0.0) : (r_phot * (enzo::Real(1.0) - sh2 / sh1));
                const enzo::Real dkd = enzo::max<enzo::Real>(
                    static_cast<enzo::Real>(sf2 * r_phot * drate), enzo::Real(1.0e-20));
#ifdef _OPENMP
#pragma omp atomic update
#endif
                slab[static_cast<std::int64_t>(ctx.f_kdissH2I) * fs + cidx] += dkd;
              } else {
                const double dN = static_cast<double>(td * ddr);
                const enzo::Real tlw = static_cast<enzo::Real>(dN * static_cast<double>(sig_lw));
                dP = r_phot * FastOneMinusExpNeg(tlw) * sf2;
                const enzo::Real dkd = static_cast<enzo::Real>(dP * f1);
#ifdef _OPENMP
#pragma omp atomic update
#endif
                slab[static_cast<std::int64_t>(ctx.f_kdissH2I) * fs + cidx] += dkd;
                r_col += static_cast<enzo::Real>(dN * static_cast<double>(prm.LengthUnits));
              }
              d_kdiss_touched[cur_fid] = 1;
              if (prm.RadiativeTransferH2IIDiss && ctx.f_h2ii >= 0 && ctx.f_kdissH2II >= 0) {
                const enzo::Coord d2 = slab[static_cast<std::int64_t>(ctx.f_h2ii) * fs + cidx] *
                                       prm.ConvertToProperNumberDensity;
                const enzo::Real t2 = static_cast<enzo::Real>(d2 * ddr * sig_h2ii);
                const enzo::Coord dp2 = r_phot * FastOneMinusExpNeg(t2) * sf2;
                const enzo::Real dkd2 =
                    enzo::max<enzo::Real>(static_cast<enzo::Real>(dp2 * f1), enzo::Real(1.0e-20));
#ifdef _OPENMP
#pragma omp atomic update
#endif
                slab[static_cast<std::int64_t>(ctx.f_kdissH2II) * fs + cidx] += dkd2;
              }
            }
          } else if (type == kPhotonIR) {
            if (prm.MultiSpecies >= 2 && ctx.f_hm >= 0 && ctx.f_kphHM >= 0) {
              const enzo::Coord td = slab[static_cast<std::int64_t>(ctx.f_hm) * fs + cidx] *
                                     prm.ConvertToProperNumberDensity;
              const enzo::Real tir = static_cast<enzo::Real>(td * ddr * sig_ir);
              dP = r_phot * FastOneMinusExpNeg(tir) * sf2;
              const enzo::Real dkhm = static_cast<enzo::Real>(dP * f1);
              const enzo::Real dgir = static_cast<enzo::Real>(dP * ex_ir);
#ifdef _OPENMP
#pragma omp atomic update
#endif
              slab[static_cast<std::int64_t>(ctx.f_kphHM) * fs + cidx] += dkhm;
#ifdef _OPENMP
#pragma omp atomic update
#endif
              slab[static_cast<std::int64_t>(ctx.f_gamma) * fs + cidx] += dgir;
              if (prm.RadiativeTransferH2IIDiss && ctx.f_h2ii >= 0 && ctx.f_kdissH2II >= 0) {
                const enzo::Coord d2 = slab[static_cast<std::int64_t>(ctx.f_h2ii) * fs + cidx] *
                                       prm.ConvertToProperNumberDensity;
                const enzo::Real t2 = static_cast<enzo::Real>(d2 * ddr * sig_h2ii);
                const enzo::Coord dp2 = r_phot * FastOneMinusExpNeg(t2) * sf2;
                const enzo::Real dkd2 =
                    enzo::max<enzo::Real>(static_cast<enzo::Real>(dp2 * f1), enzo::Real(1.0e-20));
#ifdef _OPENMP
#pragma omp atomic update
#endif
                slab[static_cast<std::int64_t>(ctx.f_kdissH2II) * fs + cidx] += dkd2;
              }
            }
          } else if (type == kPhotonXRay) {
            enzo::Real hf = enzo::Real(1.0), i20 = enzo::Real(1.0), i21 = enzo::Real(1.0);
            if (prm.RadiationXRaySecondaryIon && ctx.f_hii >= 0) {
              const enzo::Real hiv = slab[static_cast<std::int64_t>(ctx.f_hi) * fs + cidx];
              const enzo::Real hiiv = slab[static_cast<std::int64_t>(ctx.f_hii) * fs + cidx];
              const enzo::Real htot = hiv + hiiv;
              const enzo::Real xx = (htot > enzo::Real(0))
                                        ? enzo::max(hiiv / htot, enzo::Real(1.0e-4))
                                        : enzo::Real(1.0e-4);
              hf = enzo::Real(0.9971) *
                   (enzo::Real(1.0) - std::pow(enzo::Real(1.0) - std::pow(xx, enzo::Real(0.2663)),
                                               enzo::Real(1.3163)));
              i20 =
                  enzo::Real(0.3908) * nSecHII *
                  std::pow(enzo::Real(1.0) - std::pow(xx, enzo::Real(0.4092)), enzo::Real(1.7592));
              i21 =
                  enzo::Real(0.0554) * nSecHeII *
                  std::pow(enzo::Real(1.0) - std::pow(xx, enzo::Real(0.4614)), enzo::Real(1.6660));
            }
            enzo::Real dgx = enzo::Real(0.0);
            double ldN = 0.0;
            {
              const enzo::Coord td = slab[static_cast<std::int64_t>(ctx.f_hi) * fs + cidx] *
                                     prm.ConvertToProperNumberDensity;
              ldN = static_cast<double>(td * ddr);
              const enzo::Real tx = static_cast<enzo::Real>(ldN * static_cast<double>(sig0));
              const enzo::Coord dpx = (tx > kTauThickLimit)
                                          ? ((enzo::Real(1.0) + RealEps()) * r_phot)
                                          : (r_phot * FastOneMinusExpNeg(tx));
              const enzo::Real dp1 = static_cast<enzo::Real>(dpx * sf2);
              const enzo::Real dk0 = static_cast<enzo::Real>(dp1 * f1 * i20);
#ifdef _OPENMP
#pragma omp atomic update
#endif
              slab[static_cast<std::int64_t>(ctx.f_kph0) * fs + cidx] += dk0;
              dgx += static_cast<enzo::Real>(dp1 * ex0 * hf);
              dP += dp1;
            }
            if (ctx.f_hei >= 0) {
              const enzo::Coord td = enzo::Real(0.25) *
                                     slab[static_cast<std::int64_t>(ctx.f_hei) * fs + cidx] *
                                     prm.ConvertToProperNumberDensity;
              ldN = static_cast<double>(td * ddr);
              const enzo::Real tx = static_cast<enzo::Real>(ldN * static_cast<double>(sig1));
              const enzo::Coord dpx = (tx > kTauThickLimit)
                                          ? ((enzo::Real(1.0) + RealEps()) * r_phot)
                                          : (r_phot * FastOneMinusExpNeg(tx));
              const enzo::Real dp1 = static_cast<enzo::Real>(dpx * sf2);
              if (ctx.f_kph1 >= 0) {
                const enzo::Real dk1 = static_cast<enzo::Real>(dp1 * f1 * i21);
#ifdef _OPENMP
#pragma omp atomic update
#endif
                slab[static_cast<std::int64_t>(ctx.f_kph1) * fs + cidx] += dk1;
              }
              dgx += static_cast<enzo::Real>(dp1 * ex1 * hf);
              dP += dp1;
            }
            if (ctx.f_heii >= 0) {
              const enzo::Coord td = enzo::Real(0.25) *
                                     slab[static_cast<std::int64_t>(ctx.f_heii) * fs + cidx] *
                                     prm.ConvertToProperNumberDensity;
              ldN = static_cast<double>(td * ddr);
              const enzo::Real tx = static_cast<enzo::Real>(ldN * static_cast<double>(sig2));
              const enzo::Coord dpx = (tx > kTauThickLimit)
                                          ? ((enzo::Real(1.0) + RealEps()) * r_phot)
                                          : (r_phot * FastOneMinusExpNeg(tx));
              const enzo::Real dp1 = static_cast<enzo::Real>(dpx * sf2);
              if (ctx.f_kph2 >= 0) {
                const enzo::Real dk2 = static_cast<enzo::Real>(dp1 * f1);
#ifdef _OPENMP
#pragma omp atomic update
#endif
                slab[static_cast<std::int64_t>(ctx.f_kph2) * fs + cidx] += dk2;
              }
              dgx += static_cast<enzo::Real>(dp1 * ex2 * hf);
              dP += dp1;
            }
            r_col += static_cast<enzo::Real>(ldN * static_cast<double>(prm.LengthUnits));
            if (prm.RadiationXRayComptonHeating && ctx.f_de >= 0 && ctx.d_temp_compton != nullptr) {
              const enzo::Coord ded = slab[static_cast<std::int64_t>(ctx.f_de) * fs + cidx] *
                                      prm.ConvertToProperNumberDensity;
              const double dNe = static_cast<double>(ded * ddr);
              const enzo::Coord xE = r_energy / enzo::Coord(5.11e5);
              const enzo::Coord xsig =
                  enzo::Coord(sigma_thompson) *
                  (enzo::Coord(1.0) - enzo::Coord(2.0) * xE + enzo::Coord(26.0 / 5.0) * xE * xE) *
                  prm.LengthUnits;
              const enzo::Coord tc = ctx.d_temp_compton[cidx];
              const enzo::Coord eh = f1 * enzo::Coord(4.0 * kboltz) * tc * xE;
              const enzo::Coord rE = enzo::Coord(4.0 * kboltz) * tc * xE / r_energy;
              const enzo::Real tauc = static_cast<enzo::Real>(dNe * static_cast<double>(xsig));
              const enzo::Coord dPc = (tauc > kTauThickLimit)
                                          ? ((enzo::Real(1.0) + RealEps()) * r_phot)
                                          : (r_phot * FastOneMinusExpNeg(tauc));
              const enzo::Coord dP1c = dPc * sf2;
              dgx += static_cast<enzo::Real>(dP1c * eh);
              dP += dP1c * rE;
            }
#ifdef _OPENMP
#pragma omp atomic update
#endif
            slab[static_cast<std::int64_t>(ctx.f_gamma) * fs + cidx] += dgx;
          }

          if (prm.RadiativeTransferHIIRestrictedTimestep &&
              (type == kPhotonHI || type == kPhotonXRay) && r_col > min_tau_if &&
              ctx.d_ifront_mask != nullptr) {
            ctx.d_ifront_mask[cidx] = 1;
          }

          if (prm.RadiationPressure && dP > enzo::Coord(0.0) && oldr >= r_sdiff &&
              ctx.f_rpres0 >= 0) {
            const double rpb =
                (rp_scale * static_cast<double>(dP)) /
                static_cast<double>(slab[static_cast<std::int64_t>(ctx.f_dens) * fs + cidx]);
            const enzo::Real drp0 = static_cast<enzo::Real>(rpb * rd.dir_vec[0]);
            const enzo::Real drp1 = static_cast<enzo::Real>(rpb * rd.dir_vec[1]);
            const enzo::Real drp2 = static_cast<enzo::Real>(rpb * rd.dir_vec[2]);
#ifdef _OPENMP
#pragma omp atomic update
#endif
            slab[static_cast<std::int64_t>(ctx.f_rpres0) * fs + cidx] += drp0;
#ifdef _OPENMP
#pragma omp atomic update
#endif
            slab[static_cast<std::int64_t>(ctx.f_rpres1) * fs + cidx] += drp1;
#ifdef _OPENMP
#pragma omp atomic update
#endif
            slab[static_cast<std::int64_t>(ctx.f_rpres2) * fs + cidx] += drp2;
          }

          if (ctx.f_ray_seg >= 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
            slab[static_cast<std::int64_t>(ctx.f_ray_seg) * fs + cidx] += enzo::Real(1.0);
          }

          r_ct += cdt;
          r_phot -= static_cast<enzo::Real>(dP);
          s_curr = oldr + ddr;

          if (PauseMe) {
            const RegridResult rr =
                DeviceRegridPausedVal(ctx, prm, cur_fid, r_ssid, s0, s1, s2, s_curr, rd.dir_vec[0],
                                      rd.dir_vec[1], rd.dir_vec[2]);
            if (rr.alive && rr.dst_fid >= 0 && rr.dst_fid < prm.total_grids) {
              if (d_grid_ctx[rr.dst_fid].is_local) {
                std::int32_t pos = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
                {
                  pos = d_counters[kCntPaused];
                  d_counters[kCntPaused] += 1;
                }
                if (pos < paused_cap && paused_v.Photons != nullptr) {
                  const std::size_t dst = static_cast<std::size_t>(pos);
                  paused_v.Photons[dst] = r_phot;
                  paused_v.Radius[dst] = rr.radius;
                  paused_v.SourcePositionX[dst] = rr.sx;
                  paused_v.SourcePositionY[dst] = rr.sy;
                  paused_v.SourcePositionZ[dst] = rr.sz;
                  paused_v.ipix[dst] = rr.ipix;
                  paused_v.level[dst] = rr.level;
                  paused_v.Type[dst] = type;
                  paused_v.Energy[dst] = r_energy;
                  paused_v.CrossSection[dst] = r_xsec;
                  paused_v.ColumnDensity[dst] = r_col;
                  paused_v.SourcePositionDiff[dst] = enzo::Real(0);
                  paused_v.EmissionTimeInterval[dst] = r_edti;
                  paused_v.EmissionTime[dst] = r_et;
                  paused_v.CurrentTime[dst] = rr.cur_time;
                  paused_v.SuperSourceID[dst] = r_ssid;
                  paused_v.GridFlatID[dst] = rr.dst_fid;
                } else {
#ifdef _OPENMP
#pragma omp atomic write
#endif
                  d_counters[kCntErr] = 4;
                }
              } else {
                std::int32_t pos = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
                {
                  pos = d_counters[kCntRemote];
                  d_counters[kCntRemote] += 1;
                }
                if (pos < remote_cap && remote_v.Photons != nullptr) {
                  const std::size_t dst = static_cast<std::size_t>(pos);
                  remote_v.Photons[dst] = r_phot;
                  remote_v.Radius[dst] = rr.radius;
                  remote_v.SourcePositionX[dst] = rr.sx;
                  remote_v.SourcePositionY[dst] = rr.sy;
                  remote_v.SourcePositionZ[dst] = rr.sz;
                  remote_v.ipix[dst] = rr.ipix;
                  remote_v.level[dst] = rr.level;
                  remote_v.Type[dst] = type;
                  remote_v.Energy[dst] = r_energy;
                  remote_v.CrossSection[dst] = r_xsec;
                  remote_v.ColumnDensity[dst] = r_col;
                  remote_v.SourcePositionDiff[dst] = enzo::Real(0);
                  remote_v.EmissionTimeInterval[dst] = r_edti;
                  remote_v.EmissionTime[dst] = r_et;
                  remote_v.CurrentTime[dst] = rr.cur_time;
                  remote_v.SuperSourceID[dst] = r_ssid;
                  remote_v.GridFlatID[dst] = -1 - rr.dst_fid;
                } else {
#ifdef _OPENMP
#pragma omp atomic write
#endif
                  d_counters[kCntErr] = 2;
                }
              }
            } else if (rr.err != 0) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
              d_counters[kCntErr] = 5;
            }
            alive = false;
            break;
          }

          const enzo::Real sa = static_cast<enzo::Real>(s_face * s_face * rd.omega);
          if (r_phot < ctx.MinimumPhotonFlux * (sa * ctx.Area_inv) || r_col > tau_del) {
            alive = false;
            break;
          }
          if (prm.RadiationFieldType > 0 && prm.RadiativeTransferSourceClustering > 0 &&
              r_phot < flux_floor * sa) {
            alive = false;
            break;
          }
          if (r_ct >= prm.WalkEndTime) {
            if (!prm.RadiativeTransferAdaptiveTimestep) {
              std::int32_t pos = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
              {
                pos = d_counters[kCntFinished];
                d_counters[kCntFinished] += 1;
              }
              if (pos < finished_cap && finished_v.Photons != nullptr) {
                const std::size_t dst = static_cast<std::size_t>(pos);
                finished_v.Photons[dst] = r_phot;
                finished_v.Radius[dst] = s_curr;
                finished_v.SourcePositionX[dst] = s0;
                finished_v.SourcePositionY[dst] = s1;
                finished_v.SourcePositionZ[dst] = s2;
                finished_v.ipix[dst] = r_ipix;
                finished_v.level[dst] = r_lvl;
                finished_v.Type[dst] = type;
                finished_v.Energy[dst] = r_energy;
                finished_v.CrossSection[dst] = r_xsec;
                finished_v.ColumnDensity[dst] = r_col;
                finished_v.SourcePositionDiff[dst] = r_sdiff;
                finished_v.EmissionTimeInterval[dst] = r_edti;
                finished_v.EmissionTime[dst] = r_et;
                finished_v.CurrentTime[dst] = r_ct;
                finished_v.SuperSourceID[dst] = r_ssid;
                finished_v.GridFlatID[dst] = cur_fid;
              } else {
#ifdef _OPENMP
#pragma omp atomic write
#endif
                d_counters[kCntErr] = 6;
              }
            }
            alive = false;
            break;
          }
        }

        const enzo::Coord s_tie = s_face + eps_tie;
        const bool h0 = (dx_dir != 0) && (tm0 <= s_tie);
        const bool h1 = (dy_dir != 0) && (tm1 <= s_tie);
        const bool h2 = (dz_dir != 0) && (tm2 <= s_tie);
        if (h0) {
          g0 += dx_dir;
          cidx += sc0;
          cc0 += sdx0;
          tm0 += td0;
        }
        if (h1) {
          g1 += dy_dir;
          cidx += sc1;
          cc1 += sdx1;
          tm1 += td1;
        }
        if (h2) {
          g2 += dz_dir;
          cidx += sc2;
          cc2 += sdx2;
          tm2 += td2;
        }
        if (!h0 && !h1 && !h2) {
          if (tm0 <= tm1 && tm0 <= tm2 && dx_dir != 0) {
            g0 += dx_dir;
            cidx += sc0;
            cc0 += sdx0;
            tm0 += td0;
          } else if (tm1 <= tm2 && dy_dir != 0) {
            g1 += dy_dir;
            cidx += sc1;
            cc1 += sdx1;
            tm1 += td1;
          } else if (dz_dir != 0) {
            g2 += dz_dir;
            cidx += sc2;
            cc2 += sdx2;
            tm2 += td2;
          }
        }
      }
    }
  }
}

// Unified dispatcher choosing the low-register HI-only kernel vs general multi-frequency kernel.
inline void RunMorayWavefrontStepDevice(
    const MorayStepParams &prm_host, const MorayStepParams *d_prm,
    const RTDeviceGridCtx *d_grid_ctx, std::int32_t n_active, PhotonSoAConstView cur_v,
    PhotonSoAView nxt_v, std::int32_t next_cap, PhotonSoAView remote_v, std::int32_t remote_cap,
    PhotonSoAView finished_v, std::int32_t finished_cap, PhotonSoAView paused_v,
    std::int32_t paused_cap, std::int32_t *d_counters, std::uint8_t *d_grid_touched,
    std::uint8_t *d_kdiss_touched, double *d_escaped, bool hi_only_rays) {
  if (n_active <= 0)
    return;
  const bool fast_hi = hi_only_rays && prm_host.RadiativeTransferHydrogenOnly &&
                       !prm_host.RadiativeTransferSourceClustering && !prm_host.RadiationPressure &&
                       (prm_host.RadiativeTransferPhotonEscapeRadius <= enzo::Real(0));
  if (fast_hi) {
    RunMorayWavefrontHIOnlyDevice(d_prm, d_grid_ctx, n_active, cur_v, nxt_v, next_cap, remote_v,
                                  remote_cap, finished_v, finished_cap, d_counters, d_grid_touched);
  } else {
    RunMorayWavefrontGeneralDevice(d_prm, d_grid_ctx, n_active, cur_v, nxt_v, next_cap, remote_v,
                                   remote_cap, finished_v, finished_cap, paused_v, paused_cap,
                                   d_counters, d_grid_touched, d_kdiss_touched, d_escaped);
  }
}

// Pure-SPMD batched end-of-transport I-front max-kph reduction (zero Generic mode, zero CAS).
struct IfrontReduceSlot {
  const enzo::Real *d_kph0 = nullptr;
  const std::uint8_t *d_mask = nullptr;
  std::int32_t size = 0;
  std::int32_t fid = 0;
};

struct IfrontLaneRes {
  enzo::Real val = enzo::Real(0.0);
  std::int32_t idx = -1;
};

inline void ReduceMorayIfrontMaxDevice(const IfrontReduceSlot *d_slots, std::int32_t nslots,
                                       std::vector<enzo::Real> &h_out_max,
                                       std::vector<std::int32_t> &h_out_idx) {
  h_out_max.assign(static_cast<std::size_t>(nslots), enzo::Real(0));
  h_out_idx.assign(static_cast<std::size_t>(nslots), -1);
  if (nslots <= 0)
    return;

  constexpr std::int32_t kLanesPerGrid = 256;
  const std::int32_t total_lanes = nslots * kLanesPerGrid;
  const std::size_t res_bytes = static_cast<std::size_t>(total_lanes) * sizeof(IfrontLaneRes);
  enzo::device_pool::ScopedStagingBuffer res_stage(res_bytes);
  auto *d_res = reinterpret_cast<IfrontLaneRes *>(res_stage.device());

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_slots, d_res)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
  for (std::int32_t w = 0; w < total_lanes; w++) {
    const std::int32_t s_id = w / kLanesPerGrid;
    const std::int32_t lane = w - s_id * kLanesPerGrid;
    const IfrontReduceSlot s = d_slots[s_id];
    enzo::Real best_v = enzo::Real(0.0);
    std::int32_t best_i = -1;
    for (std::int32_t c = lane; c < s.size; c += kLanesPerGrid) {
      if (s.d_mask[c] != 0) {
        const enzo::Real v = s.d_kph0[c];
        if (v > best_v) {
          best_v = v;
          best_i = c;
        }
      }
    }
    d_res[w].val = best_v;
    d_res[w].idx = best_i;
  }

  res_stage.download(res_bytes, 0, enzo::target::FieldGroupIndex::kCount);
  const auto *h_res = reinterpret_cast<const IfrontLaneRes *>(res_stage.host());

  for (std::int32_t s = 0; s < nslots; s++) {
    enzo::Real bv = enzo::Real(0.0);
    std::int32_t bi = -1;
    const std::int32_t base = s * kLanesPerGrid;
    for (std::int32_t l = 0; l < kLanesPerGrid; l++) {
      const std::int32_t oi = h_res[base + l].idx;
      const enzo::Real ov = h_res[base + l].val;
      if (oi >= 0 && (bi < 0 || ov > bv || (ov == bv && oi < bi))) {
        bv = ov;
        bi = oi;
      }
    }
    h_out_max[s] = bv;
    h_out_idx[s] = bi;
  }
}

}  // namespace enzo_rt

#undef ENZO_MORAY_INLINE

#endif  // ENZO_RT_MORAY_DEVICE_KERNELS_H_
