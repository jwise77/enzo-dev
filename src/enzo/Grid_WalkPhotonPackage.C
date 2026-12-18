#define DEBUG 0
/***********************************************************************
/
/  GRID CLASS (SOA + AMANATIDES-WOO 3D DDA ADAPTIVE RAY TRACING)
/
/  written by: Tom Abel & John Wise (original Moray)
/  modified1:  December, 2026 (Pointer-free PhotonPackageSoA, Pasta-style
/              Amanatides & Woo 3D DDA, HEALPix lookup/split tables,
/              unified single-rank & MPI+OpenMP hybrid wavefront engine)
/
/  PURPOSE:
/    Walks photon packages in Structure-of-Arrays layout across all local
/    AMR patches using register-resident Amanatides & Woo (1987) 3D DDA,
/    handles adaptive 1->4 HEALPix splitting via hybrid OpenMP bulk +
/    tail-spill / GPU ping-pong wavefront queues, exchanges off-rank
/    boundary crossings via contiguous MPI SoA hops, supports source
/    clustering merges, and performs a single lock-free parallel SIMD
/    reduction of per-thread sparse tile buffers into BaryonField.
/
************************************************************************/
#ifdef _OPENMP
#include <omp.h>
#endif
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "ExternalBoundary.h"
#include "Fluxes.h"
#include "GridList.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "PhotonPackage.h"
#include "GroupPhotonList.h"
#include "RadiativeTransferRayTables.h"
#include "rt/MorayDeviceKernels.h"
#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"
#include "CommunicationUtilities.h"

#define GEO_CORRECTION
#define HIField 0
#define HeIField 1
#define HeIIField 2
#define H2IField 3
#define HIIField 4
#define HMField 5
#define H2IIField 6

FLOAT FindCrossSection(Eint type, Real energy);
Real ReturnValuesFromSpectrumTable(Real ColumnDensity, Real dColumnDensity, Eint mode);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);
Eint CommunicationTransferPhotonsSoA(HierarchyEntry **Grids[], const Eint *nGrids,
                                     const std::vector<RemotePhotonPacket> &outgoing,
                                     PhotonPackageSoA &recv_active_out,
                                     std::vector<Eint> &grids_with_paused_out,
                                     Eint &global_moved_out);

namespace {

constexpr std::size_t kRTNoSlot = static_cast<std::size_t>(-1);
constexpr Real kThresholdDensityDB36 = Real(1.0e14);
constexpr Real kThresholdDensityDB37 = Real(5.0e14);

struct RTGridCtx {
  grid *g = nullptr;
  grid *parent = nullptr;
  Eint level = 0;
  Eint grid_num = 0;
  Eint proc = 0;
  bool is_local = false;
  bool valid = false;

  Eint GridDimension[3] = {0, 0, 0};
  Eint GridStartIndex[3] = {0, 0, 0};
  Eint GridEndIndex[3] = {0, 0, 0};
  FLOAT GridLeftEdge[3] = {0, 0, 0};
  FLOAT GridRightEdge[3] = {0, 0, 0};
  Eint size = 0;
  Eint offset[3] = {1, 1, 1};

  FLOAT dx[3] = {0, 0, 0};
  FLOAT inv_dx[3] = {0, 0, 0};
  FLOAT dxhalf[3] = {0, 0, 0};
  Real dx0 = Real(0);
  Real dx2 = Real(0);
  Real dxhalf0 = Real(0);
  FLOAT CellVolume = FLOAT(1);
  FLOAT Volume_inv = FLOAT(1);
  FLOAT Area_inv = FLOAT(1);
  Real MinimumPhotonFlux = Real(0);

  const Real *density = nullptr;
  const Real *fields[7] = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};
  const Real *de_field = nullptr;
  const Real *temp_h2_shield = nullptr;
  const Real *temp_compton = nullptr;
#if USE_H2II_LOOKUP
  const Real *temp_h2ii = nullptr;
#endif

  Real *kph[3] = {nullptr, nullptr, nullptr};
  Real *gamma = nullptr;
  Real *kdissH2I = nullptr;
  Real *kphHM = nullptr;
  Real *kdissH2II = nullptr;
  Real *rpres[3] = {nullptr, nullptr, nullptr};
  Real *ray_segments = nullptr;
  grid *const *subgrid_marker = nullptr;
  bool use_thr_buf = false;
};

struct ThrRTState {
  std::vector<std::size_t> buf_off;
  std::vector<std::size_t> ifront_off;
  std::vector<Eint> touched_fids;
  std::vector<Eint> direct_touched_fids;
  std::vector<uint8_t> direct_touched_flag;
  std::vector<Eint> kdiss_touched_fids;
  std::vector<uint8_t> kdiss_touched_flag;
  std::vector<Real> arena;
  std::vector<uint8_t> ifront_arena;
  std::size_t arena_used = 0;
  std::size_t ifront_used = 0;

  std::vector<PhotonRaySlot> micro_stack;
  std::vector<PhotonRaySlot> spill_overflow;
  std::vector<std::pair<PhotonRaySlot, Eint>> paused_out;
  std::vector<std::pair<PhotonRaySlot, Eint>> finished_out;
  std::vector<RemotePhotonPacket> remote_out;
  double escaped[4] = {0.0, 0.0, 0.0, 0.0};
  Eint err_flag = 0;

  void prepare_step(Eint ngrids) {
    if (static_cast<Eint>(buf_off.size()) < ngrids) {
      buf_off.assign(static_cast<std::size_t>(ngrids), kRTNoSlot);
      ifront_off.assign(static_cast<std::size_t>(ngrids), kRTNoSlot);
      direct_touched_flag.assign(static_cast<std::size_t>(ngrids), 0);
      kdiss_touched_flag.assign(static_cast<std::size_t>(ngrids), 0);
    }
    touched_fids.clear();
    direct_touched_fids.clear();
    kdiss_touched_fids.clear();
    arena_used = 0;
    ifront_used = 0;
    micro_stack.clear();
    spill_overflow.clear();
    paused_out.clear();
    finished_out.clear();
    remote_out.clear();
    escaped[0] = escaped[1] = escaped[2] = escaped[3] = 0.0;
    err_flag = 0;
  }

  void prepare_hop() {
    micro_stack.clear();
    spill_overflow.clear();
    remote_out.clear();
  }

  void reset_slots() {
    for (Eint fid : touched_fids) {
      buf_off[fid] = kRTNoSlot;
      ifront_off[fid] = kRTNoSlot;
    }
    for (Eint fid : direct_touched_fids) {
      direct_touched_flag[fid] = 0;
    }
    for (Eint fid : kdiss_touched_fids) {
      kdiss_touched_flag[fid] = 0;
    }
    touched_fids.clear();
    direct_touched_fids.clear();
    kdiss_touched_fids.clear();
    arena_used = 0;
    ifront_used = 0;
  }

  std::size_t ensure_buf(Eint fid, Eint sz, int n_acc, bool need_ifront) {
    std::size_t off = buf_off[fid];
    if (off != kRTNoSlot)
      return off;
    off = arena_used;
    const std::size_t need = static_cast<std::size_t>(n_acc) * static_cast<std::size_t>(sz);
    if (off + need > arena.size()) {
      arena.resize(std::max(off + need, arena.size() * 2 + need));
    }
    std::memset(arena.data() + off, 0, need * sizeof(Real));
    arena_used = off + need;
    buf_off[fid] = off;
    if (need_ifront) {
      const std::size_t ioff = ifront_used;
      const std::size_t isz = static_cast<std::size_t>(sz);
      if (ioff + isz > ifront_arena.size()) {
        ifront_arena.resize(std::max(ioff + isz, ifront_arena.size() * 2 + isz));
      }
      std::memset(ifront_arena.data() + ioff, 0, isz);
      ifront_used = ioff + isz;
      ifront_off[fid] = ioff;
    }
    touched_fids.push_back(fid);
    return off;
  }

  void mark_direct_touch(Eint fid) {
    if (direct_touched_flag[fid] == 0) {
      direct_touched_flag[fid] = 1;
      direct_touched_fids.push_back(fid);
    }
  }

  void mark_kdiss_touch(Eint fid) {
    if (kdiss_touched_flag[fid] == 0) {
      kdiss_touched_flag[fid] = 1;
      kdiss_touched_fids.push_back(fid);
    }
  }
};

struct ReduceChunk {
  Eint fid;
  Eint c0;
  Eint c1;
  Eint contrib_begin;
  Eint contrib_count;
  Real max_kph;
  Eint max_idx;
};

struct RayPhysicsCache {
  std::int32_t type = -999;
  Real energy = Real(-1.0);
  double xsec = -1.0;
  FLOAT dt_emit = FLOAT(-1.0);
  FLOAT sigma[H2II + 1] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  Real nSecondaryHII = Real(1.0);
  Real nSecondaryHeII = Real(1.0);
  Real MinTauIfront = Real(1.0e30);
  Real tau_delete = Real(1.0e30);
  FLOAT emission_dt_inv = FLOAT(0.0);
  FLOAT factor1 = FLOAT(0.0);
  FLOAT ExcessEnergyfactor[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
  Real flux_floor = Real(0.0);
};

inline FLOAT ComputeH2IICrossSection(Real energy_eV, Real length_units) {
  const Real a = Real(3.35485518), b = Real(0.93891875), c = Real(-0.01176537);
  const Real X = std::log(energy_eV / Real(8.0));
  return a * enzo::pow(Real(10.0), -b * X * X) * std::exp(-c * X) * Real(1e-18) * length_units;
}

inline Real EvalH2ShieldDB36(Real col) {
  return (col < kThresholdDensityDB36) ? Real(1.0)
                                       : std::pow(col / kThresholdDensityDB36, Real(-0.75));
}

inline Real EvalH2ShieldWG11(Real col, Real b5) {
  if (col < kThresholdDensityDB37)
    return Real(1.0);
  const Real x = col / kThresholdDensityDB37;
  const Real sq = std::sqrt(Real(1.0) + x);
  return Real(0.965) / std::pow(Real(1.0) + x / b5, Real(1.1)) +
         (Real(0.035) / sq) * std::exp(Real(-8.5e-4) * sq);
}

inline void CalculateCrossSectionSoA(const PhotonRaySlot &ray, FLOAT *sigma, Real LengthUnits,
                                     Real &nSecondaryHII, Real &nSecondaryHeII) {
  const Real A = Real(3.486e-16);
  for (int i = 0; i <= H2II; i++)
    sigma[i] = FLOAT(0.0);

  if (ray.Type == iHI || ray.Type == iHeI || ray.Type == iHeII) {
    for (Eint i = 0; i <= ray.Type; i++) {
      if (i == ray.Type)
        sigma[i] = ray.CrossSection * LengthUnits;
      else
        sigma[i] = FindCrossSection(i, ray.Energy) * LengthUnits;
    }
  } else if (ray.Type == LW) {
    sigma[LW] = enzo_rt::kSigmaLW_cm2 * LengthUnits;
    sigma[H2II] = ComputeH2IICrossSection(ray.Energy, LengthUnits);
  } else if (ray.Type == XRAYS) {
    for (Eint i = 0; i < 3; i++)
      sigma[i] = FindCrossSection(i, ray.Energy) * LengthUnits;
    nSecondaryHII = ray.Energy / enzo_rt::kEnergyThresholds[iHI];
    nSecondaryHeII = ray.Energy / enzo_rt::kEnergyThresholds[iHeI];
  } else if (ray.Type == IR) {
    const Real X1 = ray.Energy / Real(0.74);
    sigma[IR] =
        (A * enzo::pow(X1 - Real(1.0), Real(1.5)) / enzo::pow(X1, Real(3.11))) * LengthUnits;
    sigma[H2II] = ComputeH2IICrossSection(ray.Energy, LengthUnits);
  }
}

inline void EmitRemotePacket(ThrRTState &thr, const PhotonRaySlot &ray, const RTGridCtx &dst_ctx,
                             char paused_flag) {
  RemotePhotonPacket rp;
  rp.ToProcessor = dst_ctx.proc;
  rp.pkt.PausedPhoton = paused_flag;
  rp.pkt.ToLevel = dst_ctx.level;
  rp.pkt.ToGrid = dst_ctx.grid_num;
  rp.pkt.buffer.pack_from(ray);
  thr.remote_out.push_back(rp);
}

inline void PushSlotsToNextQueue(const PhotonRaySlot *slots, std::size_t count,
                                 std::atomic<std::size_t> &next_count, std::size_t next_cap,
                                 const PhotonSoAView &next_view, ThrRTState &thr) {
  if (count == 0)
    return;
  const std::size_t pos = next_count.fetch_add(count, std::memory_order_relaxed);
  if (pos + count <= next_cap) {
    for (std::size_t i = 0; i < count; i++)
      slots[i].store(next_view, pos + i);
  } else if (pos < next_cap) {
    const std::size_t fit = next_cap - pos;
    for (std::size_t i = 0; i < fit; i++)
      slots[i].store(next_view, pos + i);
    for (std::size_t i = fit; i < count; i++)
      thr.spill_overflow.push_back(slots[i]);
  } else {
    for (std::size_t i = 0; i < count; i++)
      thr.spill_overflow.push_back(slots[i]);
  }
}

inline void AddScalarField(Real *dst, Eint index, Real val, bool no_atomic) {
  if (no_atomic) {
    dst[index] += val;
  } else {
#ifdef _OPENMP
#pragma omp atomic
#endif
    dst[index] += val;
  }
}

inline void AccumulateH2IIDissociation(const RTGridCtx &ctx, const PhotonRaySlot &cur_ray,
                                       Eint index, FLOAT ddr, Real convert_num_dens,
                                       FLOAT sigma_h2ii, [[maybe_unused]] Real length_units,
                                       Real slice_factor2, FLOAT factor1, bool no_atomic_h2ii) {
  if (RadiativeTransferH2IIDiss != TRUE || ctx.fields[H2IIField] == NULL || ctx.kdissH2II == NULL) {
    return;
  }
  const FLOAT dens2 = ctx.fields[H2IIField][index] * convert_num_dens;
  FLOAT sig_h2ii = sigma_h2ii;
#if USE_H2II_LOOKUP
  if (ctx.temp_h2ii != NULL) {
    sig_h2ii = ctx.g->LookUpCrossSectionH2II(cur_ray.Energy, ctx.temp_h2ii[index]) * length_units;
  }
#endif
  const Real tau2 = static_cast<Real>(dens2 * ddr * sig_h2ii);
  const FLOAT dPH2II = cur_ray.Photons * enzo_rt::FastOneMinusExpNeg(tau2) * slice_factor2;
  const Real dkdiss2 = enzo::max<Real>(static_cast<Real>(dPH2II * factor1), tiny_number);
  AddScalarField(ctx.kdissH2II, index, dkdiss2, no_atomic_h2ii);
}

inline bool RoutePhotonAtPatchBoundary(const RTGridCtx &ctx, Eint cindex, const Eint g_in[3],
                                       const enzo_rt::RayDirData &rd, const Real *DomainWidth,
                                       bool allow_periodic_shortcut, FLOAT periodic_probe_eps,
                                       FLOAT s0[3], PhotonRaySlot &cur_ray, Eint &cur_fid) {
  grid *cur_grid = ctx.g;
  Eint g_exit[3] = {g_in[0], g_in[1], g_in[2]};
  grid *MoveToGrid = NULL;
  Eint DeleteMe = FALSE;

  if (allow_periodic_shortcut) {
    const FLOAT r_probe_s = cur_ray.Radius + periodic_probe_eps;
    FLOAT r_exit[3] = {s0[0] + r_probe_s * rd.u[0], s0[1] + r_probe_s * rd.u[1],
                       s0[2] + r_probe_s * rd.u[2]};
    Eint c_exit = cindex;
    if (cur_grid->PhotonPeriodicBoundary(c_exit, r_exit, g_exit, s0, cur_ray, MoveToGrid,
                                         DomainWidth, DeleteMe) == FALSE) {
      return false;
    }
    if (periodic_probe_eps > FLOAT(0.0))
      cur_ray.Radius = r_probe_s;
    if (MoveToGrid != NULL)
      cur_fid = MoveToGrid->GetRTGridFlatID();
    return true;
  }

  FLOAT r_exit[3] = {s0[0] + cur_ray.Radius * rd.u[0], s0[1] + cur_ray.Radius * rd.u[1],
                     s0[2] + cur_ray.Radius * rd.u[2]};
  Eint DeltaLevel = 0;
  cur_grid->FindPhotonNewGrid(cindex, r_exit, rd.u, g_exit, cur_ray, MoveToGrid, DeltaLevel,
                              DomainWidth, DeleteMe, ctx.parent);
  if (DeleteMe == TRUE || MoveToGrid == NULL)
    return false;
  s0[0] = cur_ray.SourcePositionX;
  s0[1] = cur_ray.SourcePositionY;
  s0[2] = cur_ray.SourcePositionZ;
  cur_fid = MoveToGrid->GetRTGridFlatID();
  return true;
}

// Persistent per-level epoch-keyed device cache for packed SubgridMarkerFlatID arrays.
// Only levels >= StartLevel (or whose neighborhood grid pointers/flat IDs changed)
// are repacked and uploaded when SetSubgridMarker runs after fine-level RebuildHierarchy.
struct SubgridMarkerDeviceCache {
  struct LevelCache {
    std::uint64_t cached_epoch = 0;
    std::uint64_t cached_sig = 0;
    int cached_dev = -1;
    void *d_slab = nullptr;
    std::size_t slab_bytes = 0;
    std::vector<std::uint8_t> all_self;
    std::vector<const std::int32_t *> d_ptr;

    void Release() noexcept {
      if (d_slab != nullptr) {
        enzo::device_pool::free_device_slab(d_slab, slab_bytes);
        d_slab = nullptr;
        slab_bytes = 0;
      }
      cached_epoch = 0;
      cached_sig = 0;
      cached_dev = -1;
      all_self.clear();
      d_ptr.clear();
    }
  };

  LevelCache levels[MAX_DEPTH_OF_HIERARCHY];
  std::vector<std::uint8_t> all_self;
  std::vector<const std::int32_t *> d_ptr;

  void Release() noexcept {
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l)
      levels[l].Release();
  }

  // Intentionally no static-destructor device_pool().release() to avoid
  // racing with libomptarget / CUDA runtime teardown at process exit.
  ~SubgridMarkerDeviceCache() = default;

  static inline std::uint64_t mix_u64(std::uint64_t h, std::uint64_t v) noexcept {
    h ^= v + 0x9e3779b97f4a7c15ull + (h << 6) + (h >> 2);
    return h;
  }

  void EnsureUpToDate(const std::vector<RTGridCtx> &grid_ctx, Eint total_grids,
                      const Eint *nGrids) {
    const int dev = enzo::target::target_device();
    all_self.assign(static_cast<std::size_t>(total_grids), 1);
    d_ptr.assign(static_cast<std::size_t>(total_grids), nullptr);

    Eint fid_start[MAX_DEPTH_OF_HIERARCHY];
    std::uint64_t lvl_hash[MAX_DEPTH_OF_HIERARCHY];
    Eint cursor = 0;
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      fid_start[l] = cursor;
      const Eint ng = nGrids[l];
      std::uint64_t h = mix_u64(0xcbf29ce484222325ull, static_cast<std::uint64_t>(ng));
      h = mix_u64(h, static_cast<std::uint64_t>(cursor));
      for (Eint k = 0; k < ng; ++k) {
        const RTGridCtx &ctx = grid_ctx[cursor + k];
        h = mix_u64(h, reinterpret_cast<std::uintptr_t>(ctx.g));
        h = mix_u64(h, reinterpret_cast<std::uintptr_t>(ctx.subgrid_marker));
        h = mix_u64(h, static_cast<std::uint64_t>(ctx.size));
        h = mix_u64(h, static_cast<std::uint64_t>((ctx.is_local ? 1u : 0u) |
                                                  (ctx.valid ? 2u : 0u)));
      }
      lvl_hash[l] = h;
      cursor += ng;
    }

    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      const Eint ng = nGrids[l];
      LevelCache &lc = levels[l];
      if (ng <= 0) {
        if (lc.d_slab != nullptr)
          lc.Release();
        continue;
      }

      const std::uint64_t ep =
          enzo_rt::SubgridMarkerLevelEpoch(l).load(std::memory_order_relaxed) + 1ull;
      // Combine level hashes for l-1, l, l+1 (all levels a grid on level l can reference).
      std::uint64_t sig = lvl_hash[l];
      if (l > 0)
        sig = mix_u64(sig, lvl_hash[l - 1]);
      if (l + 1 < MAX_DEPTH_OF_HIERARCHY)
        sig = mix_u64(sig, lvl_hash[l + 1]);
      if (total_grids <= 1)
        sig = mix_u64(sig, 1ull);

      const Eint f0 = fid_start[l];
      if (lc.cached_epoch == ep && lc.cached_sig == sig && lc.cached_dev == dev &&
          static_cast<Eint>(lc.all_self.size()) == ng) {
        for (Eint k = 0; k < ng; ++k) {
          all_self[f0 + k] = lc.all_self[k];
          d_ptr[f0 + k] = lc.d_ptr[k];
        }
        continue;
      }

      lc.Release();
      lc.all_self.assign(static_cast<std::size_t>(ng), 1);
      lc.d_ptr.assign(static_cast<std::size_t>(ng), nullptr);
      std::vector<std::size_t> local_off(static_cast<std::size_t>(ng), 0);

      std::size_t lvl_bytes = 0;
      if (total_grids > 1) {
#ifdef _OPENMP
#pragma omp parallel for if (ng >= 4) schedule(dynamic, 1)
#endif
        for (Eint k = 0; k < ng; ++k) {
          const RTGridCtx &ctx = grid_ctx[f0 + k];
          if (!ctx.is_local || !ctx.valid || ctx.subgrid_marker == nullptr)
            continue;
          grid *const g = ctx.g;
          grid *const *const sm = ctx.subgrid_marker;
          bool self_only = true;
          for (Eint c = 0; c < ctx.size; c++) {
            if (sm[c] != g) {
              self_only = false;
              break;
            }
          }
          lc.all_self[k] = self_only ? 1 : 0;
        }
        for (Eint k = 0; k < ng; ++k) {
          const RTGridCtx &ctx = grid_ctx[f0 + k];
          if (ctx.is_local && ctx.valid && lc.all_self[k] == 0) {
            local_off[k] = lvl_bytes;
            lvl_bytes = enzo_rt::AlignUp128(lvl_bytes + static_cast<std::size_t>(ctx.size) *
                                                            sizeof(std::int32_t));
          }
        }
      }

      if (lvl_bytes > 0) {
        lc.d_slab = enzo::device_pool::alloc_device_slab(lvl_bytes);
        lc.slab_bytes = lvl_bytes;
        enzo::device_pool::ScopedStagingBuffer stage(lvl_bytes);
        void *h_stage = stage.host();
#ifdef _OPENMP
#pragma omp parallel for if (ng >= 4) schedule(dynamic, 1)
#endif
        for (Eint k = 0; k < ng; ++k) {
          const RTGridCtx &ctx = grid_ctx[f0 + k];
          if (!ctx.is_local || !ctx.valid || lc.all_self[k] != 0)
            continue;
          auto *dst = reinterpret_cast<std::int32_t *>(static_cast<char *>(h_stage) + local_off[k]);
          grid *const *const sm = ctx.subgrid_marker;
          for (Eint c = 0; c < ctx.size; c++) {
            dst[c] = (sm[c] != nullptr) ? static_cast<std::int32_t>(sm[c]->GetRTGridFlatID()) : -1;
          }
          lc.d_ptr[k] = reinterpret_cast<const std::int32_t *>(
              static_cast<char *>(lc.d_slab) + local_off[k]);
        }
        enzo::device_pool::memcpy_h2d(lc.d_slab, h_stage, lvl_bytes, 0,
                                      enzo::target::FieldGroupIndex::kRtFields);
      }

      lc.cached_epoch = ep;
      lc.cached_sig = sig;
      lc.cached_dev = dev;
      for (Eint k = 0; k < ng; ++k) {
        all_self[f0 + k] = lc.all_self[k];
        d_ptr[f0 + k] = lc.d_ptr[k];
      }
    }
  }
};

}  // namespace

Eint grid::EvolvePhotonsSoADDA(HierarchyEntry **Grids[], const Eint *nGrids,
                               int local_stack_limit) {
  const Eint nGrids0 = nGrids[0];
  /* Step-invariant physical units and transport limits */
  Real LengthUnits, TimeUnits, TemperatureUnits, VelocityUnits, DensityUnits;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               PhotonTime) == FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }
  const double MassUnits = static_cast<double>(DensityUnits) * enzo::pow(LengthUnits, 3.0);
  const double RT_Units = static_cast<double>(TimeUnits) * enzo::pow(LengthUnits, -3.0);
  const Real LightSpeed = RadiativeTransferPropagationSpeedFraction * (clight / VelocityUnits);
  const Real c_inv = Real(1.0) / LightSpeed;
  const Real LightCrossingTime = RadiativeTransferRayMaximumLength * (VelocityUnits) /
                                 (clight * RadiativeTransferPropagationSpeedFraction);
  const FLOAT TransportEndTime = RadiativeTransferAdaptiveTimestep
                                     ? (PhotonTime + LightCrossingTime)
                                     : (PhotonTime + dtPhoton - enzo::coord_epsilon);
  const FLOAT WalkEndTime = RadiativeTransferAdaptiveTimestep ? (PhotonTime + LightCrossingTime)
                                                              : (PhotonTime + dtPhoton);
  const Real RaysPerCell = RadiativeTransferRaysPerCell;
  const Real ConvertToProperNumberDensity = DensityUnits / mh;
  const FLOAT SplitWithinRadius = (RadiativeTransferSplitPhotonRadius > 0)
                                      ? RadiativeTransferSplitPhotonRadius * (kpc_cm / LengthUnits)
                                      : FLOAT(2.0);
  const Real EscapeRadiusFractions[3] = {0.5, 1.0, 2.0};
  Real PhotonEscapeRadius[3];
  for (Eint i = 0; i < 3; i++)
    PhotonEscapeRadius[i] =
        EscapeRadiusFractions[i] * RadiativeTransferPhotonEscapeRadius * (kpc_cm / LengthUnits);
  Real DomainWidth[MAX_DIMENSION];
  for (Eint dim = 0; dim < MAX_DIMENSION; dim++)
    DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];

  /* Ensure precomputed HEALPix NESTED lookup & analytical split tables are ready */
  enzo_rt::HealpixRayTable &ray_table = enzo_rt::HealpixRayTable::Instance();
  ray_table.EnsureBuilt(RaysPerCell);

  /* Flatten SourceClusteringTree once per photon step for pointer-free O(1) lookup */
  enzo_rt::SuperSourceTable ss_table;
  if (RadiativeTransferSourceClustering) {
    ss_table.Build(SourceClusteringTree);
  }

  /* Resolve local micro-stack limit (0 = pure GPU ping-pong wavefront mode) */
  int eff_stack_limit = local_stack_limit;
  if (eff_stack_limit < 0) {
    const char *wf_env = std::getenv("ENZO_RT_WAVEFRONT");
    eff_stack_limit = (wf_env != nullptr && wf_env[0] == '1') ? 0 : 64;
  }

  /* Precompute MinimumPhotonFlux per AMR level */
  const double alphaB = 2.6e-13;
  Eint gmethod = INT_UNDEFINED;
  for (Eint i = 0; i < MAX_FLAGGING_METHODS; i++)
    if (CellFlaggingMethod[i] == 2)
      gmethod = i;
  Real flux_scale;
  if (ComovingCoordinates) {
    flux_scale = static_cast<Real>((RT_Units / TimeUnits) * (MassUnits / mh) * dtPhoton /
                                   (PhotonTime * RadiativeTransferHubbleTimeFraction));
  } else {
    const Real RecombinationTime = 1.0 / (alphaB * DensityUnits / mh) / TimeUnits;
    flux_scale = static_cast<Real>((RT_Units / TimeUnits) * (MassUnits / mh) * dtPhoton /
                                   (10.0 * RecombinationTime));
  }
  Real level_min_flux[MAX_DEPTH_OF_HIERARCHY];
  for (Eint lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++) {
    Real mf = (gmethod == INT_UNDEFINED)
                  ? enzo::pow(TopGridDx[0], 3) * enzo::pow(RefineBy, lvl)
                  : MinimumMassForRefinement[gmethod] *
                        enzo::pow(RefineBy, lvl * MinimumMassForRefinementLevelExponent[gmethod]);
    level_min_flux[lvl] = mf * flux_scale;
  }

  /* Flatten all global grids (local + remote) and precompute RTGridCtx once */
  Eint total_grids = 0;
  for (Eint lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++)
    total_grids += nGrids[lvl];
  if (total_grids == 0)
    return SUCCESS;

  const int rt_max_t = enzo_omp::max_threads();
  const bool track_ifront = (RadiativeTransferHIIRestrictedTimestep != FALSE);
  const bool buf_kdiss = (MultiSpecies > 1 && RadiativeTransferOpticallyThinH2 == FALSE);
  int n_acc = 4;
  const int rpres_slot = RadiationPressure ? n_acc : -1;
  if (RadiationPressure)
    n_acc += 3;
  const int kdiss_slot = buf_kdiss ? n_acc : -1;
  if (buf_kdiss)
    n_acc += 1;

  std::vector<RTGridCtx> grid_ctx(static_cast<std::size_t>(total_grids));
  {
    Eint fid = 0;
    for (Eint lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++) {
      for (Eint gi = 0; gi < nGrids[lvl]; gi++, fid++) {
        HierarchyEntry *he = Grids[lvl][gi];
        grid *g = he->GridData;
        g->RTGridFlatID = fid;
        RTGridCtx &ctx = grid_ctx[fid];
        ctx.g = g;
        ctx.parent = (he->ParentGrid != NULL) ? he->ParentGrid->GridData : NULL;
        ctx.level = lvl;
        ctx.grid_num = gi;
        ctx.proc = g->ProcessorNumber;
        ctx.is_local = (g->ProcessorNumber == MyProcessorNumber);
        ctx.valid = false;
      }
    }

    std::atomic<int> ctx_err(0);
#ifdef _OPENMP
#pragma omp parallel for if (rt_max_t > 1 && total_grids >= 32) schedule(static)
#endif
    for (Eint fid = 0; fid < total_grids; fid++) {
      RTGridCtx &ctx = grid_ctx[fid];
      grid *g = ctx.g;
      if (!ctx.is_local || g->NumberOfBaryonFields == 0 || MultiSpecies < 1 || g->GridRank != 3) {
        continue;
      }
      for (int d = 0; d < 3; d++) {
        ctx.GridDimension[d] = g->GridDimension[d];
        ctx.GridStartIndex[d] = g->GridStartIndex[d];
        ctx.GridEndIndex[d] = g->GridEndIndex[d];
        ctx.GridLeftEdge[d] = g->GridLeftEdge[d];
        ctx.GridRightEdge[d] = g->GridRightEdge[d];
        ctx.dx[d] = g->CellWidth[d][0];
        ctx.inv_dx[d] = FLOAT(1.0) / ctx.dx[d];
        ctx.dxhalf[d] = FLOAT(0.5) * ctx.dx[d];
      }
      ctx.size = ctx.GridDimension[0] * ctx.GridDimension[1] * ctx.GridDimension[2];
      ctx.offset[0] = 1;
      ctx.offset[1] = ctx.GridDimension[0];
      ctx.offset[2] = ctx.GridDimension[0] * ctx.GridDimension[1];
      ctx.dx0 = static_cast<Real>(ctx.dx[0]);
      ctx.dx2 = ctx.dx0 * ctx.dx0;
      ctx.dxhalf0 = Real(0.5) * ctx.dx0;
      ctx.CellVolume = ctx.dx[0] * ctx.dx[1] * ctx.dx[2];
      ctx.Volume_inv = FLOAT(1.0) / ctx.CellVolume;
      ctx.Area_inv = FLOAT(1.0) / static_cast<FLOAT>(ctx.dx2);
      ctx.MinimumPhotonFlux = level_min_flux[ctx.level];
      ctx.use_thr_buf = (rt_max_t > 1 && ctx.size <= 524288);

      Eint DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
      if (g->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
        ctx_err.store(1, std::memory_order_relaxed);
        continue;
      }
      Eint DeNum = 0, HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0, HMNum = 0,
           H2INum = 0, H2IINum = 0, DINum = 0, DIINum = 0, HDINum = 0;
      g->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                               H2IINum, DINum, DIINum, HDINum);
      Eint kphHINum = 0, gammaNum = 0, kphHeINum = 0, kphHeIINum = 0, kdissH2INum = 0, kphHMNum = 0,
           kdissH2IINum = 0;
      g->IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                         kphHMNum, kdissH2IINum);

      ctx.density = g->BaryonField[DensNum];
      ctx.fields[HIField] = g->BaryonField[HINum];
      ctx.fields[HeIField] = g->BaryonField[HeINum];
      ctx.fields[HeIIField] = g->BaryonField[HeIINum];
      ctx.fields[H2IField] = (MultiSpecies > 1) ? g->BaryonField[H2INum] : NULL;
      ctx.fields[HIIField] = g->BaryonField[HIINum];
      ctx.fields[HMField] = (MultiSpecies > 1) ? g->BaryonField[HMNum] : NULL;
      ctx.fields[H2IIField] = (MultiSpecies > 1) ? g->BaryonField[H2IINum] : NULL;
      ctx.de_field = g->BaryonField[DeNum];

      ctx.kph[0] = g->BaryonField[kphHINum];
      ctx.kph[1] = (RadiativeTransferHydrogenOnly == FALSE) ? g->BaryonField[kphHeINum] : NULL;
      ctx.kph[2] = (RadiativeTransferHydrogenOnly == FALSE) ? g->BaryonField[kphHeIINum] : NULL;
      ctx.gamma = g->BaryonField[gammaNum];
      ctx.kdissH2I = (MultiSpecies > 1 && kdissH2INum >= 0) ? g->BaryonField[kdissH2INum] : NULL;
      ctx.kphHM = (MultiSpecies > 1 && kphHMNum >= 0) ? g->BaryonField[kphHMNum] : NULL;
      ctx.kdissH2II = (MultiSpecies > 1 && kdissH2IINum >= 0) ? g->BaryonField[kdissH2IINum] : NULL;

      if (RadiationPressure) {
        Eint RPresNum1 = 0, RPresNum2 = 0, RPresNum3 = 0;
        g->IdentifyRadiationPressureFields(RPresNum1, RPresNum2, RPresNum3);
        ctx.rpres[0] = g->BaryonField[RPresNum1];
        ctx.rpres[1] = g->BaryonField[RPresNum2];
        ctx.rpres[2] = g->BaryonField[RPresNum3];
      }
      if (RadiativeTransferLoadBalance) {
        const Eint rs_num = FindField(RaySegments, g->FieldType, g->NumberOfBaryonFields);
        ctx.ray_segments = (rs_num >= 0) ? g->BaryonField[rs_num] : NULL;
      }
      if (RadiativeTransferH2ShieldType == 1) {
        const Eint tf = g->GetTemperatureFieldNumberForH2Shield();
        ctx.temp_h2_shield = (tf >= 0) ? g->BaryonField[tf] : NULL;
      }
      if (RadiationXRayComptonHeating) {
        const Eint tf = g->GetTemperatureFieldNumberForComptonHeating();
        ctx.temp_compton = (tf >= 0) ? g->BaryonField[tf] : NULL;
      }
#if USE_H2II_LOOKUP
      if (RadiativeTransferH2IIDiss == TRUE) {
        const Eint tf = g->GetTemperatureFieldNumberForH2IICrossSection();
        ctx.temp_h2ii = (tf >= 0) ? g->BaryonField[tf] : NULL;
      }
#endif
      ctx.subgrid_marker = g->SubgridMarker;
      ctx.valid = true;
    }
    if (ctx_err.load(std::memory_order_relaxed) != 0) {
      ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
    }
  }

  /* Persistent SoA wavefront queues and per-thread states reused across steps */
  static PhotonPackageSoA g_queue_a;
  static PhotonPackageSoA g_queue_b;
  static std::vector<ThrRTState> g_thr_states;
  if (static_cast<int>(g_thr_states.size()) < rt_max_t) {
    g_thr_states.resize(static_cast<std::size_t>(rt_max_t));
  }

  for (int t = 0; t < rt_max_t; t++) {
    g_thr_states[t].prepare_step(total_grids);
  }

  const Real PopulationFractions[7] = {1.0, 0.25, 0.25, 1.0, 1.0, 1.0, 1.0};
  const double rp_unit_denom =
      static_cast<double>(DensityUnits) * static_cast<double>(VelocityUnits) * clight;

  std::vector<Eint> grids_with_paused;
  std::vector<uint8_t> paused_grid_seen(static_cast<std::size_t>(total_grids), 0);
  std::vector<RemotePhotonPacket> outgoing_remote;
  Eint any_err = 0;

  auto gather_local_rays = [&](PhotonPackageSoA &dst_q) {
    dst_q.clear();
    std::vector<std::pair<Eint, std::size_t>> src_grids;
    std::size_t tot = 0;
    for (Eint fid = 0; fid < total_grids; fid++) {
      if (!grid_ctx[fid].is_local)
        continue;
      const std::size_t n = grid_ctx[fid].g->PhotonPackages.size();
      if (n > 0) {
        src_grids.emplace_back(fid, tot);
        tot += n;
      }
    }
    if (tot == 0)
      return;
    dst_q.resize_uninit(tot);
    const PhotonSoAView dst_v = dst_q.view();
    const std::size_t n_src = src_grids.size();
#ifdef _OPENMP
#pragma omp parallel for if (rt_max_t > 1 && n_src > 1 && tot >= 4096) schedule(dynamic, 1)
#endif
    for (std::size_t si = 0; si < n_src; si++) {
      const Eint fid = src_grids[si].first;
      const std::size_t off = src_grids[si].second;
      grid *g = grid_ctx[fid].g;
      g->PhotonPackages.copy_into_at(dst_v, off, static_cast<std::int32_t>(fid));
      g->PhotonPackages.clear();
      g->NumberOfPhotonPackages = static_cast<Eint>(g->FinishedPhotonPackages.size());
    }
  };

  /* Gather initial rays from all local grids into g_queue_a */
  gather_local_rays(g_queue_a);

  /* Check whether GPU Moray wavefront offload is eligible for this step */
  bool use_gpu_moray = enzo::target::gpu_active();
#if USE_H2II_LOOKUP
  if (RadiativeTransferH2IIDiss == TRUE)
    use_gpu_moray = false;
#endif
  if (use_gpu_moray) {
    const std::size_t n0 = g_queue_a.size();
    for (std::size_t i = 0; i < n0; i++) {
      if (g_queue_a.Type[i] == TRACINGSPECTRUM) {
        use_gpu_moray = false;
        break;
      }
    }
  }

  if (use_gpu_moray) {
    // 1. Ensure all local valid grids have kBaryons resident on device (0 B H2D if already valid).
    for (Eint fid = 0; fid < total_grids; fid++) {
      if (grid_ctx[fid].is_local && grid_ctx[fid].valid) {
        grid_ctx[fid].g->RequireOnDevice(enzo::target::kBaryons,
                                         enzo::target::AccessMode::kReadWrite);
      }
    }

    // 2. Persistent HealpixRayTable & per-level epoch-cached SubgridMarkerFlatID on device.
    static SubgridMarkerDeviceCache g_sm_cache;
    g_sm_cache.EnsureUpToDate(grid_ctx, total_grids, nGrids);

    enzo_rt::MorayStepParams prm;
    prm.LengthUnits = LengthUnits;
    prm.DensityUnits = DensityUnits;
    prm.VelocityUnits = VelocityUnits;
    prm.LightSpeed = LightSpeed;
    prm.c_inv = c_inv;
    prm.ConvertToProperNumberDensity = ConvertToProperNumberDensity;
    prm.PhotonTime = PhotonTime;
    prm.dtPhoton = dtPhoton;
    prm.TransportEndTime = TransportEndTime;
    prm.WalkEndTime = WalkEndTime;
    prm.SplitWithinRadius = SplitWithinRadius;
    for (int d = 0; d < 3; d++) {
      prm.PhotonEscapeRadius[d] = PhotonEscapeRadius[d];
      prm.DomainLeftEdge[d] = DomainLeftEdge[d];
      prm.DomainRightEdge[d] = DomainRightEdge[d];
      prm.DomainWidth[d] = DomainWidth[d];
    }
    prm.rp_unit_denom = rp_unit_denom;
    prm.RadiationPressureScale = RadiationPressureScale;
    prm.RadiativeTransferPhotonEscapeRadius = RadiativeTransferPhotonEscapeRadius;
    prm.RadiativeTransferFluxBackgroundLimit = RadiativeTransferFluxBackgroundLimit;
    prm.kphHI_bg = CoolData.piHI;
    prm.kphHeI_bg = CoolData.piHeI;
    prm.kphHeII_bg = CoolData.piHeII;
    prm.kdissH2I_bg = RateData.k31;
    prm.kphHM_bg = RateData.k27;
    prm.total_grids = static_cast<std::int32_t>(total_grids);
    prm.MultiSpecies = static_cast<std::int32_t>(MultiSpecies);
    prm.RadiativeTransferPeriodicBoundary =
        static_cast<std::int32_t>(RadiativeTransferPeriodicBoundary);
    prm.RadiativeTransferAdaptiveTimestep =
        static_cast<std::int32_t>(RadiativeTransferAdaptiveTimestep);
    prm.RadiativeTransferHydrogenOnly = static_cast<std::int32_t>(RadiativeTransferHydrogenOnly);
    prm.RadiativeTransferUseH2Shielding =
        static_cast<std::int32_t>(RadiativeTransferUseH2Shielding);
    prm.RadiativeTransferH2ShieldType = static_cast<std::int32_t>(RadiativeTransferH2ShieldType);
    prm.RadiativeTransferH2IIDiss = static_cast<std::int32_t>(RadiativeTransferH2IIDiss);
    prm.RadiativeTransferSourceClustering =
        static_cast<std::int32_t>(RadiativeTransferSourceClustering);
    prm.RadiativeTransferHIIRestrictedTimestep =
        static_cast<std::int32_t>(RadiativeTransferHIIRestrictedTimestep);
    prm.RadiationPressure = static_cast<std::int32_t>(RadiationPressure);
    prm.RadiationXRaySecondaryIon = static_cast<std::int32_t>(RadiationXRaySecondaryIon);
    prm.RadiationXRayComptonHeating = static_cast<std::int32_t>(RadiationXRayComptonHeating);
    prm.RadiationFieldType = static_cast<std::int32_t>(RadiationFieldType);
#ifdef GEO_CORRECTION
    prm.geo_correction = 1;
#else
    prm.geo_correction = 0;
#endif
    prm.ray_table =
        enzo_rt::HealpixRayTableDeviceCache::Instance().EnsureOnDevice(ray_table, RaysPerCell);

    // 3. Optional SuperSourceTable device upload
    void *d_ss_slab = nullptr;
    std::size_t ss_slab_bytes = 0;
    if (RadiativeTransferSourceClustering && !ss_table.Empty()) {
      const std::size_t ns = ss_table.LeafPtr.size();
      const std::size_t o_px = 0;
      const std::size_t o_py = enzo_rt::AlignUp128(o_px + ns * sizeof(FLOAT));
      const std::size_t o_pz = enzo_rt::AlignUp128(o_py + ns * sizeof(FLOAT));
      const std::size_t o_cr = enzo_rt::AlignUp128(o_pz + ns * sizeof(FLOAT));
      const std::size_t o_pi = enzo_rt::AlignUp128(o_cr + ns * sizeof(Real));
      const std::size_t o_va = enzo_rt::AlignUp128(o_pi + ns * sizeof(std::int32_t));
      ss_slab_bytes = enzo_rt::AlignUp128(o_va + ns * sizeof(std::uint8_t));
      d_ss_slab = enzo::device_pool::alloc_device_slab(ss_slab_bytes);
      void *h_ss = enzo::device_pool::alloc_host_slab(ss_slab_bytes);
      char *hb = static_cast<char *>(h_ss);
      std::memcpy(hb + o_px, ss_table.PosX.data(), ns * sizeof(FLOAT));
      std::memcpy(hb + o_py, ss_table.PosY.data(), ns * sizeof(FLOAT));
      std::memcpy(hb + o_pz, ss_table.PosZ.data(), ns * sizeof(FLOAT));
      std::memcpy(hb + o_cr, ss_table.ClusteringRadius.data(), ns * sizeof(Real));
      std::memcpy(hb + o_pi, ss_table.ParentID.data(), ns * sizeof(std::int32_t));
      auto *hval = reinterpret_cast<std::uint8_t *>(hb + o_va);
      for (std::size_t s = 0; s < ns; s++)
        hval[s] = (ss_table.LeafPtr[s] != nullptr) ? 1 : 0;
      enzo::device_pool::memcpy_h2d(d_ss_slab, h_ss, ss_slab_bytes, 0,
                                    enzo::target::FieldGroupIndex::kRtFields);
      enzo::device_pool::free_host_slab(h_ss, ss_slab_bytes);

      char *db = static_cast<char *>(d_ss_slab);
      prm.ss_table.PosX = reinterpret_cast<const FLOAT *>(db + o_px);
      prm.ss_table.PosY = reinterpret_cast<const FLOAT *>(db + o_py);
      prm.ss_table.PosZ = reinterpret_cast<const FLOAT *>(db + o_pz);
      prm.ss_table.ClusteringRadius = reinterpret_cast<const Real *>(db + o_cr);
      prm.ss_table.ParentID = reinterpret_cast<const std::int32_t *>(db + o_pi);
      prm.ss_table.Valid = reinterpret_cast<const std::uint8_t *>(db + o_va);
      prm.ss_table.count = static_cast<std::int32_t>(ns);
    }

    // 4. Optional I-front mask slab & optional out-of-slab temp fields
    std::size_t ifront_total_bytes = 0;
    std::size_t aux_temp_bytes = 0;
    std::vector<std::size_t> ifront_off(static_cast<std::size_t>(total_grids), 0);
    std::vector<std::size_t> h2sh_off(static_cast<std::size_t>(total_grids), kRTNoSlot);
    std::vector<std::size_t> comp_off(static_cast<std::size_t>(total_grids), kRTNoSlot);

    for (Eint fid = 0; fid < total_grids; fid++) {
      const RTGridCtx &ctx = grid_ctx[fid];
      if (!ctx.is_local || !ctx.valid)
        continue;
      if (track_ifront) {
        ifront_off[fid] = ifront_total_bytes;
        ifront_total_bytes =
            enzo_rt::AlignUp128(ifront_total_bytes + static_cast<std::size_t>(ctx.size));
      }
      if (ctx.temp_h2_shield != nullptr) {
        h2sh_off[fid] = aux_temp_bytes;
        aux_temp_bytes =
            enzo_rt::AlignUp128(aux_temp_bytes + static_cast<std::size_t>(ctx.size) * sizeof(Real));
      }
      if (ctx.temp_compton != nullptr) {
        comp_off[fid] = aux_temp_bytes;
        aux_temp_bytes =
            enzo_rt::AlignUp128(aux_temp_bytes + static_cast<std::size_t>(ctx.size) * sizeof(Real));
      }
    }

    void *d_ifront_slab = nullptr;
    if (ifront_total_bytes > 0) {
      d_ifront_slab = enzo::device_pool::alloc_device_slab(ifront_total_bytes);
      enzo::device_pool::zero_device_slab(d_ifront_slab, ifront_total_bytes);
    }

    void *d_aux_temp_slab = nullptr;
    if (aux_temp_bytes > 0) {
      d_aux_temp_slab = enzo::device_pool::alloc_device_slab(aux_temp_bytes);
      void *h_aux = enzo::device_pool::alloc_host_slab(aux_temp_bytes);
      for (Eint fid = 0; fid < total_grids; fid++) {
        const RTGridCtx &ctx = grid_ctx[fid];
        if (!ctx.is_local || !ctx.valid)
          continue;
        if (h2sh_off[fid] != kRTNoSlot) {
          std::memcpy(static_cast<char *>(h_aux) + h2sh_off[fid], ctx.temp_h2_shield,
                      static_cast<std::size_t>(ctx.size) * sizeof(Real));
        }
        if (comp_off[fid] != kRTNoSlot) {
          std::memcpy(static_cast<char *>(h_aux) + comp_off[fid], ctx.temp_compton,
                      static_cast<std::size_t>(ctx.size) * sizeof(Real));
        }
      }
      enzo::device_pool::memcpy_h2d(d_aux_temp_slab, h_aux, aux_temp_bytes, 0,
                                    enzo::target::FieldGroupIndex::kRtFields);
      enzo::device_pool::free_host_slab(h_aux, aux_temp_bytes);
    }

    // 5. Build and upload compact RTDeviceGridCtx descriptors
    std::vector<enzo_rt::RTDeviceGridCtx> h_dctx(static_cast<std::size_t>(total_grids));
    for (Eint fid = 0; fid < total_grids; fid++) {
      const RTGridCtx &ctx = grid_ctx[fid];
      enzo_rt::RTDeviceGridCtx &dc = h_dctx[fid];
      dc.level = static_cast<std::int32_t>(ctx.level);
      dc.grid_num = static_cast<std::int32_t>(ctx.grid_num);
      dc.proc = static_cast<std::int32_t>(ctx.proc);
      dc.parent_fid =
          (ctx.parent != nullptr) ? static_cast<std::int32_t>(ctx.parent->RTGridFlatID) : -1;
      dc.is_local = ctx.is_local ? 1 : 0;
      dc.valid = ctx.valid ? 1 : 0;
      if (!ctx.is_local || !ctx.valid)
        continue;

      grid *g = ctx.g;
      dc.size = static_cast<std::int32_t>(ctx.size);
      for (int d = 0; d < 3; d++) {
        dc.GridDimension[d] = static_cast<std::int32_t>(ctx.GridDimension[d]);
        dc.GridStartIndex[d] = static_cast<std::int32_t>(ctx.GridStartIndex[d]);
        dc.GridEndIndex[d] = static_cast<std::int32_t>(ctx.GridEndIndex[d]);
        dc.offset[d] = static_cast<std::int32_t>(ctx.offset[d]);
        dc.GridLeftEdge[d] = ctx.GridLeftEdge[d];
        dc.GridRightEdge[d] = ctx.GridRightEdge[d];
        dc.dx[d] = ctx.dx[d];
        dc.inv_dx[d] = ctx.inv_dx[d];
        dc.dxhalf[d] = ctx.dxhalf[d];
      }
      dc.dx0 = ctx.dx0;
      dc.dxhalf0 = ctx.dxhalf0;
      dc.Volume_inv = ctx.Volume_inv;
      dc.Area_inv = ctx.Area_inv;
      dc.MinimumPhotonFlux = ctx.MinimumPhotonFlux;
      dc.field_stride = static_cast<std::int64_t>(g->GetBaryonFieldStride());
      dc.d_baryon_slab = g->GetDeviceBaryonSlab();
      dc.all_self_marker = g_sm_cache.all_self[fid];
      if (!dc.all_self_marker) {
        dc.d_subgrid_marker = g_sm_cache.d_ptr[fid];
      }
      if (track_ifront && d_ifront_slab != nullptr) {
        dc.d_ifront_mask = static_cast<std::uint8_t *>(d_ifront_slab) + ifront_off[fid];
      }
      if (h2sh_off[fid] != kRTNoSlot && d_aux_temp_slab != nullptr) {
        dc.d_temp_h2_shield =
            reinterpret_cast<const Real *>(static_cast<char *>(d_aux_temp_slab) + h2sh_off[fid]);
      }
      if (comp_off[fid] != kRTNoSlot && d_aux_temp_slab != nullptr) {
        dc.d_temp_compton =
            reinterpret_cast<const Real *>(static_cast<char *>(d_aux_temp_slab) + comp_off[fid]);
      }
      dc.periodic_allowed = (g->GravityBoundaryType != SubGridIsolated && nGrids0 == 1) ? 1 : 0;

      Eint DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
      g->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum);
      Eint DeNum = 0, HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0, HMNum = 0,
           H2INum = 0, H2IINum = 0, DINum = 0, DIINum = 0, HDINum = 0;
      g->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                               H2IINum, DINum, DIINum, HDINum);
      Eint kphHINum = 0, gammaNum = 0, kphHeINum = 0, kphHeIINum = 0, kdissH2INum = 0, kphHMNum = 0,
           kdissH2IINum = 0;
      g->IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                         kphHMNum, kdissH2IINum);

      dc.f_dens = static_cast<std::int16_t>(DensNum);
      dc.f_hi = static_cast<std::int16_t>(HINum);
      dc.f_hei = static_cast<std::int16_t>(HeINum);
      dc.f_heii = static_cast<std::int16_t>(HeIINum);
      dc.f_h2i = (MultiSpecies > 1) ? static_cast<std::int16_t>(H2INum) : -1;
      dc.f_hii = static_cast<std::int16_t>(HIINum);
      dc.f_hm = (MultiSpecies > 1) ? static_cast<std::int16_t>(HMNum) : -1;
      dc.f_h2ii = (MultiSpecies > 1) ? static_cast<std::int16_t>(H2IINum) : -1;
      dc.f_de = static_cast<std::int16_t>(DeNum);
      dc.f_kph0 = static_cast<std::int16_t>(kphHINum);
      dc.f_kph1 =
          (RadiativeTransferHydrogenOnly == FALSE) ? static_cast<std::int16_t>(kphHeINum) : -1;
      dc.f_kph2 =
          (RadiativeTransferHydrogenOnly == FALSE) ? static_cast<std::int16_t>(kphHeIINum) : -1;
      dc.f_gamma = static_cast<std::int16_t>(gammaNum);
      dc.f_kdissH2I =
          (MultiSpecies > 1 && kdissH2INum >= 0) ? static_cast<std::int16_t>(kdissH2INum) : -1;
      dc.f_kphHM = (MultiSpecies > 1 && kphHMNum >= 0) ? static_cast<std::int16_t>(kphHMNum) : -1;
      dc.f_kdissH2II =
          (MultiSpecies > 1 && kdissH2IINum >= 0) ? static_cast<std::int16_t>(kdissH2IINum) : -1;
      if (RadiationPressure) {
        Eint RPresNum1 = 0, RPresNum2 = 0, RPresNum3 = 0;
        g->IdentifyRadiationPressureFields(RPresNum1, RPresNum2, RPresNum3);
        dc.f_rpres0 = static_cast<std::int16_t>(RPresNum1);
        dc.f_rpres1 = static_cast<std::int16_t>(RPresNum2);
        dc.f_rpres2 = static_cast<std::int16_t>(RPresNum3);
      }
      if (RadiativeTransferLoadBalance) {
        const Eint rs_num = FindField(RaySegments, g->FieldType, g->NumberOfBaryonFields);
        dc.f_ray_seg = (rs_num >= 0) ? static_cast<std::int16_t>(rs_num) : -1;
      }
    }

    // Pack MorayStepParams + RTDeviceGridCtx[] into 1 single pinned staging slab + 1 H2D
    const std::size_t prm_off = 0;
    const std::size_t dctx_off = enzo_rt::AlignUp128(sizeof(enzo_rt::MorayStepParams));
    const std::size_t dctx_bytes =
        static_cast<std::size_t>(total_grids) * sizeof(enzo_rt::RTDeviceGridCtx);
    const std::size_t meta_bytes = dctx_off + dctx_bytes;
    enzo::device_pool::ScopedStagingBuffer meta_stage(meta_bytes);
    std::memcpy(meta_stage.host() + prm_off, &prm, sizeof(enzo_rt::MorayStepParams));
    std::memcpy(meta_stage.host() + dctx_off, h_dctx.data(), dctx_bytes);
    meta_stage.upload(meta_bytes, 0, enzo::target::FieldGroupIndex::kCount);
    auto *d_prm = reinterpret_cast<enzo_rt::MorayStepParams *>(meta_stage.device() + prm_off);
    auto *d_grid_ctx = reinterpret_cast<enzo_rt::RTDeviceGridCtx *>(meta_stage.device() + dctx_off);

    // Control buffers (counters[5], grid_touched[N], kdiss_touched[N], escaped[4]) in 1 pinned staging slab
    const std::size_t off_cnt = 0;
    const std::size_t off_gt = enzo_rt::AlignUp128(enzo_rt::kNumCounters * sizeof(std::int32_t));
    const std::size_t off_kt = enzo_rt::AlignUp128(off_gt + static_cast<std::size_t>(total_grids));
    const std::size_t off_esc = enzo_rt::AlignUp128(off_kt + static_cast<std::size_t>(total_grids));
    const std::size_t ctrl_bytes = enzo_rt::AlignUp128(off_esc + 4 * sizeof(double));
    enzo::device_pool::ScopedStagingBuffer ctrl_stage(ctrl_bytes);
    std::memset(ctrl_stage.host(), 0, ctrl_bytes);
    ctrl_stage.upload(ctrl_bytes, 0, enzo::target::FieldGroupIndex::kCount);
    auto *d_counters = reinterpret_cast<std::int32_t *>(ctrl_stage.device() + off_cnt);
    auto *d_grid_touched = reinterpret_cast<std::uint8_t *>(ctrl_stage.device() + off_gt);
    auto *d_kdiss_touched = reinterpret_cast<std::uint8_t *>(ctrl_stage.device() + off_kt);
    auto *d_escaped = reinterpret_cast<double *>(ctrl_stage.device() + off_esc);

    // Persistent GPU photon queues (reused across RT steps; intentionally no static destructor
    // touching device_pool at process exit, matching SubgridMarkerDeviceCache).
    struct PersistentMorayQueues {
      enzo_rt::DevicePhotonQueue cur_q, nxt_q, remote_q, finished_q, paused_q;
      ~PersistentMorayQueues() = default;
    };
    static PersistentMorayQueues s_moray_q;
    enzo_rt::DevicePhotonQueue &d_cur_q = s_moray_q.cur_q;
    enzo_rt::DevicePhotonQueue &d_nxt_q = s_moray_q.nxt_q;
    enzo_rt::DevicePhotonQueue &d_remote_q = s_moray_q.remote_q;
    enzo_rt::DevicePhotonQueue &d_finished_q = s_moray_q.finished_q;
    enzo_rt::DevicePhotonQueue &d_paused_q = s_moray_q.paused_q;
    static PhotonPackageSoA h_tmp_q;
    const std::size_t kMaxRaysPerLaunch = 2097152;
    auto *h_cnt_pinned = reinterpret_cast<std::int32_t *>(ctrl_stage.host() + off_cnt);

    // 6. Main MPI-hop + source-clustering loop on GPU
    for (;;) {
      std::size_t n_active = g_queue_a.size();
#ifdef BITWISE_IDENTICALITY
      if (n_active > 1) {
        enzo_rt::SortPhotonSoAInPlace(g_queue_a);
      }
#endif
      outgoing_remote.clear();

      if (n_active > 0) {
        bool hi_only_rays = (RadiativeTransferHydrogenOnly == TRUE);
        if (hi_only_rays) {
          for (std::size_t ri = 0; ri < n_active; ri++) {
            if (g_queue_a.Type[ri] != iHI) {
              hi_only_rays = false;
              break;
            }
          }
        }
        bool host_backed = (n_active > kMaxRaysPerLaunch);
        if (!host_backed) {
          d_cur_q.upload_from_host(g_queue_a, 0, n_active);
        }

        while (n_active > 0) {
          if (!host_backed && n_active <= kMaxRaysPerLaunch) {
            const std::size_t next_cap = std::max<std::size_t>(4 * n_active, 1024);
            d_nxt_q.ensure_capacity(next_cap);
            d_nxt_q.rebind_full_capacity();

            std::int32_t rem_cap = 0, fin_cap = 0, pau_cap = 0;
            if (NumberOfProcessors > 1) {
              d_remote_q.ensure_capacity(n_active);
              d_remote_q.rebind_full_capacity();
              rem_cap = static_cast<std::int32_t>(d_remote_q.capacity);
            }
            if (!RadiativeTransferAdaptiveTimestep) {
              d_finished_q.ensure_capacity(n_active);
              d_finished_q.rebind_full_capacity();
              fin_cap = static_cast<std::int32_t>(d_finished_q.capacity);
            }
            if (RadiativeTransferSourceClustering) {
              d_paused_q.ensure_capacity(n_active);
              d_paused_q.rebind_full_capacity();
              pau_cap = static_cast<std::int32_t>(d_paused_q.capacity);
            }

            std::memset(h_cnt_pinned, 0, enzo_rt::kNumCounters * sizeof(std::int32_t));
            ctrl_stage.upload_slice(off_cnt, enzo_rt::kNumCounters * sizeof(std::int32_t), 0,
                                    enzo::target::FieldGroupIndex::kCount);

            PhotonSoAConstView cur_cv;
            cur_cv.Photons = d_cur_q.d_view.Photons;
            cur_cv.Radius = d_cur_q.d_view.Radius;
            cur_cv.SourcePositionX = d_cur_q.d_view.SourcePositionX;
            cur_cv.SourcePositionY = d_cur_q.d_view.SourcePositionY;
            cur_cv.SourcePositionZ = d_cur_q.d_view.SourcePositionZ;
            cur_cv.ipix = d_cur_q.d_view.ipix;
            cur_cv.level = d_cur_q.d_view.level;
            cur_cv.Type = d_cur_q.d_view.Type;
            cur_cv.Energy = d_cur_q.d_view.Energy;
            cur_cv.CrossSection = d_cur_q.d_view.CrossSection;
            cur_cv.ColumnDensity = d_cur_q.d_view.ColumnDensity;
            cur_cv.SourcePositionDiff = d_cur_q.d_view.SourcePositionDiff;
            cur_cv.EmissionTimeInterval = d_cur_q.d_view.EmissionTimeInterval;
            cur_cv.EmissionTime = d_cur_q.d_view.EmissionTime;
            cur_cv.CurrentTime = d_cur_q.d_view.CurrentTime;
            cur_cv.SuperSourceID = d_cur_q.d_view.SuperSourceID;
            cur_cv.GridFlatID = d_cur_q.d_view.GridFlatID;

            enzo_rt::RunMorayWavefrontStepDevice(
                prm, d_prm, d_grid_ctx, static_cast<std::int32_t>(n_active), cur_cv, d_nxt_q.d_view,
                static_cast<std::int32_t>(d_nxt_q.capacity), d_remote_q.d_view, rem_cap,
                d_finished_q.d_view, fin_cap, d_paused_q.d_view, pau_cap, d_counters,
                d_grid_touched, d_kdiss_touched, d_escaped, hi_only_rays);

            ctrl_stage.download_slice(off_cnt, enzo_rt::kNumCounters * sizeof(std::int32_t), 0,
                                      enzo::target::FieldGroupIndex::kCount);
            const std::int32_t *h_cnt = h_cnt_pinned;

            if (h_cnt[enzo_rt::kCntErr] != 0) {
              any_err = h_cnt[enzo_rt::kCntErr];
              break;
            }
            if (h_cnt[enzo_rt::kCntRemote] > 0) {
              d_remote_q.download_to_host(static_cast<std::size_t>(h_cnt[enzo_rt::kCntRemote]),
                                          h_tmp_q);
              for (std::size_t k = 0; k < h_tmp_q.size(); k++) {
                PhotonRaySlot slot = h_tmp_q.load_slot(k);
                char pf = FALSE;
                Eint dfid = slot.GridFlatID;
                if (dfid < 0) {
                  pf = TRUE;
                  dfid = -1 - dfid;
                }
                if (dfid >= 0 && dfid < total_grids) {
                  RemotePhotonPacket rp;
                  rp.ToProcessor = grid_ctx[dfid].proc;
                  rp.pkt.PausedPhoton = pf;
                  rp.pkt.ToLevel = grid_ctx[dfid].level;
                  rp.pkt.ToGrid = grid_ctx[dfid].grid_num;
                  rp.pkt.buffer.pack_from(slot);
                  outgoing_remote.push_back(rp);
                }
              }
            }
            if (h_cnt[enzo_rt::kCntFinished] > 0) {
              d_finished_q.download_to_host(static_cast<std::size_t>(h_cnt[enzo_rt::kCntFinished]),
                                            h_tmp_q);
              for (std::size_t k = 0; k < h_tmp_q.size(); k++) {
                PhotonRaySlot slot = h_tmp_q.load_slot(k);
                const Eint dfid = slot.GridFlatID;
                slot.GridFlatID = -1;
                if (dfid >= 0 && dfid < total_grids)
                  grid_ctx[dfid].g->FinishedPhotonPackages.append(slot);
              }
            }
            if (h_cnt[enzo_rt::kCntPaused] > 0) {
              d_paused_q.download_to_host(static_cast<std::size_t>(h_cnt[enzo_rt::kCntPaused]),
                                          h_tmp_q);
              for (std::size_t k = 0; k < h_tmp_q.size(); k++) {
                PhotonRaySlot slot = h_tmp_q.load_slot(k);
                const Eint dfid = slot.GridFlatID;
                slot.GridFlatID = -1;
                if (dfid >= 0 && dfid < total_grids) {
                  grid_ctx[dfid].g->PausedPhotonPackages.append(slot);
                  if (paused_grid_seen[dfid] == 0) {
                    paused_grid_seen[dfid] = 1;
                    grids_with_paused.push_back(dfid);
                  }
                }
              }
            }

            d_cur_q.swap_with(d_nxt_q);
            n_active = static_cast<std::size_t>(h_cnt[enzo_rt::kCntNext]);
            if (n_active > kMaxRaysPerLaunch) {
              d_cur_q.download_to_host(n_active, g_queue_a);
              host_backed = true;
            }
          } else {
            // Large-batch chunked mode (bounded VRAM on 2 GiB GPUs)
            g_queue_b.clear();
            for (std::size_t off = 0; off < n_active; off += kMaxRaysPerLaunch) {
              const std::size_t chunk = std::min(kMaxRaysPerLaunch, n_active - off);
              d_cur_q.upload_from_host(g_queue_a, off, chunk);
              d_nxt_q.ensure_capacity(4 * chunk);
              d_nxt_q.rebind_full_capacity();
              std::int32_t rem_cap = 0, fin_cap = 0, pau_cap = 0;
              if (NumberOfProcessors > 1) {
                d_remote_q.ensure_capacity(chunk);
                d_remote_q.rebind_full_capacity();
                rem_cap = static_cast<std::int32_t>(d_remote_q.capacity);
              }
              if (!RadiativeTransferAdaptiveTimestep) {
                d_finished_q.ensure_capacity(chunk);
                d_finished_q.rebind_full_capacity();
                fin_cap = static_cast<std::int32_t>(d_finished_q.capacity);
              }
              if (RadiativeTransferSourceClustering) {
                d_paused_q.ensure_capacity(chunk);
                d_paused_q.rebind_full_capacity();
                pau_cap = static_cast<std::int32_t>(d_paused_q.capacity);
              }
              std::memset(h_cnt_pinned, 0, enzo_rt::kNumCounters * sizeof(std::int32_t));
              ctrl_stage.upload_slice(off_cnt, enzo_rt::kNumCounters * sizeof(std::int32_t), 0,
                                      enzo::target::FieldGroupIndex::kCount);

              PhotonSoAConstView cur_cv;
              cur_cv.Photons = d_cur_q.d_view.Photons;
              cur_cv.Radius = d_cur_q.d_view.Radius;
              cur_cv.SourcePositionX = d_cur_q.d_view.SourcePositionX;
              cur_cv.SourcePositionY = d_cur_q.d_view.SourcePositionY;
              cur_cv.SourcePositionZ = d_cur_q.d_view.SourcePositionZ;
              cur_cv.ipix = d_cur_q.d_view.ipix;
              cur_cv.level = d_cur_q.d_view.level;
              cur_cv.Type = d_cur_q.d_view.Type;
              cur_cv.Energy = d_cur_q.d_view.Energy;
              cur_cv.CrossSection = d_cur_q.d_view.CrossSection;
              cur_cv.ColumnDensity = d_cur_q.d_view.ColumnDensity;
              cur_cv.SourcePositionDiff = d_cur_q.d_view.SourcePositionDiff;
              cur_cv.EmissionTimeInterval = d_cur_q.d_view.EmissionTimeInterval;
              cur_cv.EmissionTime = d_cur_q.d_view.EmissionTime;
              cur_cv.CurrentTime = d_cur_q.d_view.CurrentTime;
              cur_cv.SuperSourceID = d_cur_q.d_view.SuperSourceID;
              cur_cv.GridFlatID = d_cur_q.d_view.GridFlatID;

              enzo_rt::RunMorayWavefrontStepDevice(
                  prm, d_prm, d_grid_ctx, static_cast<std::int32_t>(chunk), cur_cv, d_nxt_q.d_view,
                  static_cast<std::int32_t>(d_nxt_q.capacity), d_remote_q.d_view, rem_cap,
                  d_finished_q.d_view, fin_cap, d_paused_q.d_view, pau_cap, d_counters,
                  d_grid_touched, d_kdiss_touched, d_escaped, hi_only_rays);

              ctrl_stage.download_slice(off_cnt, enzo_rt::kNumCounters * sizeof(std::int32_t), 0,
                                        enzo::target::FieldGroupIndex::kCount);
              const std::int32_t *h_cnt = h_cnt_pinned;
              if (h_cnt[enzo_rt::kCntErr] != 0) {
                any_err = h_cnt[enzo_rt::kCntErr];
                break;
              }
              if (h_cnt[enzo_rt::kCntNext] > 0) {
                d_nxt_q.download_to_host(static_cast<std::size_t>(h_cnt[enzo_rt::kCntNext]),
                                         h_tmp_q);
                g_queue_b.append_all(h_tmp_q);
              }
              if (h_cnt[enzo_rt::kCntRemote] > 0) {
                d_remote_q.download_to_host(static_cast<std::size_t>(h_cnt[enzo_rt::kCntRemote]),
                                            h_tmp_q);
                for (std::size_t k = 0; k < h_tmp_q.size(); k++) {
                  PhotonRaySlot slot = h_tmp_q.load_slot(k);
                  char pf = FALSE;
                  Eint dfid = slot.GridFlatID;
                  if (dfid < 0) {
                    pf = TRUE;
                    dfid = -1 - dfid;
                  }
                  if (dfid >= 0 && dfid < total_grids) {
                    RemotePhotonPacket rp;
                    rp.ToProcessor = grid_ctx[dfid].proc;
                    rp.pkt.PausedPhoton = pf;
                    rp.pkt.ToLevel = grid_ctx[dfid].level;
                    rp.pkt.ToGrid = grid_ctx[dfid].grid_num;
                    rp.pkt.buffer.pack_from(slot);
                    outgoing_remote.push_back(rp);
                  }
                }
              }
              if (h_cnt[enzo_rt::kCntFinished] > 0) {
                d_finished_q.download_to_host(
                    static_cast<std::size_t>(h_cnt[enzo_rt::kCntFinished]), h_tmp_q);
                for (std::size_t k = 0; k < h_tmp_q.size(); k++) {
                  PhotonRaySlot slot = h_tmp_q.load_slot(k);
                  const Eint dfid = slot.GridFlatID;
                  slot.GridFlatID = -1;
                  if (dfid >= 0 && dfid < total_grids)
                    grid_ctx[dfid].g->FinishedPhotonPackages.append(slot);
                }
              }
              if (h_cnt[enzo_rt::kCntPaused] > 0) {
                d_paused_q.download_to_host(static_cast<std::size_t>(h_cnt[enzo_rt::kCntPaused]),
                                            h_tmp_q);
                for (std::size_t k = 0; k < h_tmp_q.size(); k++) {
                  PhotonRaySlot slot = h_tmp_q.load_slot(k);
                  const Eint dfid = slot.GridFlatID;
                  slot.GridFlatID = -1;
                  if (dfid >= 0 && dfid < total_grids) {
                    grid_ctx[dfid].g->PausedPhotonPackages.append(slot);
                    if (paused_grid_seen[dfid] == 0) {
                      paused_grid_seen[dfid] = 1;
                      grids_with_paused.push_back(dfid);
                    }
                  }
                }
              }
            }
            if (any_err)
              break;
            g_queue_a.swap(g_queue_b);
            n_active = g_queue_a.size();
            if (n_active > 0 && n_active <= kMaxRaysPerLaunch) {
              d_cur_q.upload_from_host(g_queue_a, 0, n_active);
              host_backed = false;
            }
          }
        }
      }

      if (any_err)
        break;

      g_queue_a.clear();
      if (NumberOfProcessors > 1) {
        Eint global_moved = 0;
        std::vector<Eint> recv_paused_fids;
        if (CommunicationTransferPhotonsSoA(Grids, nGrids, outgoing_remote, g_queue_a,
                                            recv_paused_fids, global_moved) == FAIL) {
          ENZO_FAIL("Error in CommunicationTransferPhotonsSoA.\n");
        }
        for (Eint fid : recv_paused_fids) {
          if (paused_grid_seen[fid] == 0) {
            paused_grid_seen[fid] = 1;
            grids_with_paused.push_back(fid);
          }
        }
        if (global_moved > 0)
          continue;
      }

      Eint local_merges = 0;
      if (RadiativeTransferSourceClustering && !grids_with_paused.empty()) {
        const std::size_t npg = grids_with_paused.size();
        for (std::size_t pgi = 0; pgi < npg; pgi++) {
          const Eint fid = grids_with_paused[pgi];
          paused_grid_seen[fid] = 0;
          local_merges += grid_ctx[fid].g->MergePausedPhotonPackages(&ss_table);
        }
        grids_with_paused.clear();
      }
      Eint global_merges = local_merges;
      if (NumberOfProcessors > 1 && RadiativeTransferSourceClustering) {
        global_merges = CommunicationMaxValue(local_merges);
      }
      if (global_merges > 0) {
        gather_local_rays(g_queue_a);
        continue;
      }
      break;
    }

    // 7. Single coalesced pinned D2H readback of control flags & escaped counts (1 PCIe call)
    ctrl_stage.download(ctrl_bytes, 0, enzo::target::FieldGroupIndex::kCount);
    const auto *h_gt = ctrl_stage.host() + off_gt;
    const auto *h_kt = ctrl_stage.host() + off_kt;
    const auto *h_esc = reinterpret_cast<const double *>(ctrl_stage.host() + off_esc);

    for (int ei = 1; ei < 4; ei++)
      EscapedPhotonCount[ei] += h_esc[ei];

    std::vector<enzo_rt::IfrontReduceSlot> if_slots;
    for (Eint fid = 0; fid < total_grids; fid++) {
      if (!grid_ctx[fid].is_local || !grid_ctx[fid].valid)
        continue;
      grid *g = grid_ctx[fid].g;
      if (h_gt[fid] != 0) {
        g->HasRadiation = TRUE;
        g->RTFieldsDirty = TRUE;
        if (track_ifront && h_dctx[fid].d_ifront_mask != nullptr) {
          enzo_rt::IfrontReduceSlot sl;
          sl.d_kph0 = h_dctx[fid].d_baryon_slab +
                      static_cast<std::int64_t>(h_dctx[fid].f_kph0) * h_dctx[fid].field_stride;
          sl.d_mask = h_dctx[fid].d_ifront_mask;
          sl.size = h_dctx[fid].size;
          sl.fid = static_cast<std::int32_t>(fid);
          if_slots.push_back(sl);
        }
      }
      if (h_kt[fid] != 0) {
        g->kdissH2IDirty = TRUE;
      }
      g->NumberOfPhotonPackages =
          static_cast<Eint>(g->PhotonPackages.size() + g->FinishedPhotonPackages.size());
    }

    if (track_ifront && !if_slots.empty()) {
      const std::int32_t nsl = static_cast<std::int32_t>(if_slots.size());
      const std::size_t sl_bytes = if_slots.size() * sizeof(enzo_rt::IfrontReduceSlot);
      enzo::device_pool::ScopedStagingBuffer sl_stage(sl_bytes);
      std::memcpy(sl_stage.host(), if_slots.data(), sl_bytes);
      sl_stage.upload(sl_bytes, 0, enzo::target::FieldGroupIndex::kCount);
      auto *d_sl = reinterpret_cast<enzo_rt::IfrontReduceSlot *>(sl_stage.device());
      std::vector<Real> h_mv;
      std::vector<std::int32_t> h_mi;
      enzo_rt::ReduceMorayIfrontMaxDevice(d_sl, nsl, h_mv, h_mi);
      for (std::size_t s = 0; s < if_slots.size(); s++) {
        if (h_mi[s] >= 0) {
          grid *g = grid_ctx[if_slots[s].fid].g;
          if (h_mv[s] > g->MaximumkphIfront) {
            g->MaximumkphIfront = h_mv[s];
            g->IndexOfMaximumkph = static_cast<Eint>(h_mi[s]);
          }
        }
      }
    }

    // Release only optional temporary pooled device slabs (Moray queues stay persistent)
    if (d_aux_temp_slab != nullptr)
      enzo::device_pool::free_device_slab(d_aux_temp_slab, aux_temp_bytes);
    if (d_ifront_slab != nullptr)
      enzo::device_pool::free_device_slab(d_ifront_slab, ifront_total_bytes);
    if (d_ss_slab != nullptr)
      enzo::device_pool::free_device_slab(d_ss_slab, ss_slab_bytes);

    if (any_err) {
      ENZO_VFAIL("Error {} in GPU EvolvePhotonsSoADDA.", any_err);
    }
    return SUCCESS;
  }

  // Host fallback when GPU is active (e.g. TRACINGSPECTRUM or USE_H2II_LOOKUP):
  // ensure host BaryonField slabs are up-to-date before host transport.
  if (enzo::target::gpu_active()) {
    for (Eint fid = 0; fid < total_grids; fid++) {
      if (grid_ctx[fid].is_local && grid_ctx[fid].valid) {
        grid_ctx[fid].g->RequireOnHost(enzo::target::kBaryons,
                                       enzo::target::AccessMode::kReadWrite);
      }
    }
  }

  /* Main MPI hop + source-clustering merge loop (tile buffers stay open!) */
  for (;;) {
    std::size_t n_active = g_queue_a.size();

#ifdef BITWISE_IDENTICALITY
    if (n_active > 1) {
      enzo_rt::SortPhotonSoAInPlace(g_queue_a);
    }
#endif

    if (n_active > 0) {
      PhotonPackageSoA *cur_q = &g_queue_a;
      PhotonPackageSoA *nxt_q = &g_queue_b;
      const int nthr = (rt_max_t > 1) ? rt_max_t : 1;

      std::size_t next_cap =
          std::max<std::size_t>(4 * n_active + 256 * static_cast<std::size_t>(nthr), 16384);
      nxt_q->clear();
      nxt_q->reserve(next_cap);

      std::atomic<std::size_t> shared_cursor(0);
      std::atomic<std::size_t> next_count(0);

#ifdef _OPENMP
#pragma omp parallel num_threads(nthr)
#endif
      {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        ThrRTState &thr = g_thr_states[tid];
        thr.prepare_hop();
        RayPhysicsCache phys_cache;

        while (n_active > 0) {
          const PhotonSoAConstView cur_v = cur_q->const_view();
          const PhotonSoAView nxt_v = nxt_q->view();
          const std::size_t tail_guard = static_cast<std::size_t>(2 * nthr);
          const std::size_t tail_cutoff = (n_active > tail_guard) ? (n_active - tail_guard) : 0;
          const std::size_t bulk_chunk_thresh = static_cast<std::size_t>(8 * nthr);

          for (;;) {
            const std::size_t cur_pos = shared_cursor.load(std::memory_order_relaxed);
            if (cur_pos >= n_active)
              break;
            const std::size_t rem = n_active - cur_pos;
            const std::size_t want = (rem > bulk_chunk_thresh) ? 4 : 1;
            const std::size_t beg = shared_cursor.fetch_add(want, std::memory_order_relaxed);
            if (beg >= n_active)
              break;
            const std::size_t end = std::min(beg + want, n_active);

            for (std::size_t ri = beg; ri < end; ri++) {
              PhotonRaySlot cur_ray;
              cur_ray.load(cur_v, ri);
              bool has_ray = true;
              bool known_patch_entry = false;
              Eint known_gidx[3] = {0, 0, 0};
              FLOAT known_cell_left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};

              while (has_ray) {
                /* Basic early termination checks */
                if (cur_ray.Photons <= Real(0.0)) {
                  has_ray = false;
                } else if (cur_ray.CurrentTime >= TransportEndTime) {
                  if (!RadiativeTransferAdaptiveTimestep) {
                    thr.finished_out.emplace_back(cur_ray, static_cast<Eint>(cur_ray.GridFlatID));
                  }
                  has_ray = false;
                }

                if (has_ray) {
                  /* Ray-invariant properties computed ONCE across all patch crossings */
                  const std::int32_t type = cur_ray.Type;
                  enzo_rt::RayDirData rd;
                  ray_table.GetRayDir(cur_ray.level, cur_ray.ipix, rd);

                  FLOAT s0[3] = {cur_ray.SourcePositionX, cur_ray.SourcePositionY,
                                 cur_ray.SourcePositionZ};

                  FLOAT PauseRadius = enzo_rt::HugeRayDist();
                  if (RadiativeTransferSourceClustering && ss_table.Valid(cur_ray.SuperSourceID)) {
                    const std::int32_t sid = cur_ray.SuperSourceID;
                    const FLOAT r_merge =
                        RadiativeTransferPhotonMergeRadius * ss_table.ClusteringRadius[sid];
                    const FLOAT d0 = s0[0] - ss_table.PosX[sid];
                    const FLOAT d1 = s0[1] - ss_table.PosY[sid];
                    const FLOAT d2 = s0[2] - ss_table.PosZ[sid];
                    const FLOAT d2_ss = d0 * d0 + d1 * d1 + d2 * d2;
                    const FLOAT u_dot_d =
                        rd.dir_vec[0] * d0 + rd.dir_vec[1] * d1 + rd.dir_vec[2] * d2;
                    const FLOAT disc = u_dot_d * u_dot_d - d2_ss + r_merge * r_merge;
                    if (disc >= FLOAT(0.0)) {
                      const FLOAT sqrt_term = std::sqrt(disc);
                      PauseRadius =
                          (sqrt_term > u_dot_d) ? (-u_dot_d + sqrt_term) : (-u_dot_d - sqrt_term);
                      if (PauseRadius < FLOAT(0.0))
                        PauseRadius = enzo_rt::HugeRayDist();
                    }
                  }

                  if (type != phys_cache.type || cur_ray.Energy != phys_cache.energy ||
                      cur_ray.CrossSection != phys_cache.xsec ||
                      cur_ray.EmissionTimeInterval != phys_cache.dt_emit) {
                    phys_cache.type = type;
                    phys_cache.energy = cur_ray.Energy;
                    phys_cache.xsec = cur_ray.CrossSection;
                    phys_cache.dt_emit = cur_ray.EmissionTimeInterval;
                    phys_cache.nSecondaryHII = Real(1.0);
                    phys_cache.nSecondaryHeII = Real(1.0);
                    CalculateCrossSectionSoA(cur_ray, phys_cache.sigma, LengthUnits,
                                             phys_cache.nSecondaryHII, phys_cache.nSecondaryHeII);
                    phys_cache.MinTauIfront =
                        (type >= 0 && type <= H2II && phys_cache.sigma[type] > FLOAT(0.0))
                            ? static_cast<Real>(enzo_rt::kMinTauIfront /
                                                (phys_cache.sigma[type] / LengthUnits))
                            : Real(1.0e30);
                    phys_cache.tau_delete =
                        (type >= 0 && type <= H2II && phys_cache.sigma[type] > FLOAT(0.0))
                            ? static_cast<Real>(enzo_rt::kTauDeletePhoton /
                                                (phys_cache.sigma[type] / LengthUnits))
                            : Real(1.0e30);
                    phys_cache.emission_dt_inv = FLOAT(1.0) / cur_ray.EmissionTimeInterval;
                    phys_cache.factor1 = phys_cache.emission_dt_inv;
                    for (int sp = 0; sp < 5; sp++)
                      phys_cache.ExcessEnergyfactor[sp] = FLOAT(0.0);
                    if (type == XRAYS) {
                      for (int sp = 0; sp < 3; sp++) {
                        phys_cache.ExcessEnergyfactor[sp] =
                            RadiationXRaySecondaryIon
                                ? (phys_cache.factor1 * cur_ray.Energy)
                                : (phys_cache.factor1 *
                                   (cur_ray.Energy - enzo_rt::kEnergyThresholds[sp]));
                      }
                    } else if (type != TRACINGSPECTRUM && type >= 0 && type < 5) {
                      for (int sp = 0; sp <= type; sp++) {
                        if (type == LW)
                          phys_cache.ExcessEnergyfactor[LW] = FLOAT(0.0);
                        else
                          phys_cache.ExcessEnergyfactor[sp] =
                              phys_cache.factor1 *
                              (cur_ray.Energy - enzo_rt::kEnergyThresholds[sp]);
                      }
                    }
                    phys_cache.flux_floor = Real(0.0);
                    if (RadiationFieldType > 0 && RadiativeTransferSourceClustering > 0 &&
                        type >= 0 && type <= 2 && phys_cache.sigma[type] > FLOAT(0.0)) {
                      phys_cache.flux_floor = static_cast<Real>(
                          dtPhoton * RadiativeTransferFluxBackgroundLimit / phys_cache.sigma[type]);
                      if (type == iHI)
                        phys_cache.flux_floor *= RateData.k24;
                      else if (type == iHeI)
                        phys_cache.flux_floor *= RateData.k25;
                      else if (type == iHeII)
                        phys_cache.flux_floor *= RateData.k26;
                    }
                  }

                  const FLOAT *const sigma = phys_cache.sigma;
                  const Real nSecondaryHII = phys_cache.nSecondaryHII;
                  const Real nSecondaryHeII = phys_cache.nSecondaryHeII;
                  const Real MinTauIfront = phys_cache.MinTauIfront;
                  const Real tau_delete = phys_cache.tau_delete;
                  const FLOAT emission_dt_inv = phys_cache.emission_dt_inv;
                  const FLOAT factor1 = phys_cache.factor1;
                  const FLOAT *const ExcessEnergyfactor = phys_cache.ExcessEnergyfactor;
                  const Real flux_floor = phys_cache.flux_floor;
                  const Real half_dtheta = Real(0.5) * static_cast<Real>(rd.dtheta);

                  Eint cur_fid = static_cast<Eint>(cur_ray.GridFlatID);
                  bool ray_alive = true;
                  bool spawn_child_in_register = false;
                  PhotonRaySlot next_in_reg;
                  int zero_step_hops = 0;

                  /* Continuous cross-patch Amanatides-Woo DDA walk */
                  while (ray_alive) {
                    if (cur_fid < 0 || cur_fid >= total_grids) {
                      known_patch_entry = false;
                      ray_alive = false;
                      break;
                    }
                    const RTGridCtx &ctx = grid_ctx[cur_fid];
                    if (!ctx.is_local) {
                      known_patch_entry = false;
                      EmitRemotePacket(thr, cur_ray, ctx, FALSE);
                      ray_alive = false;
                      break;
                    }
                    if (!ctx.valid) {
                      known_patch_entry = false;
                      ray_alive = false;
                      break;
                    }
                    grid *cur_grid = ctx.g;
                    grid *const *const SubgridMarker = cur_grid->SubgridMarker;

                    /* Patch entry: compute initial voxel (gidx) and cell_left without CellLeftEdge */
                    FLOAT r[3], cell_left[3];
                    Eint gidx[3];
                    bool used_fast_entry = false;
                    if (known_patch_entry) {
                      known_patch_entry = false;
                      used_fast_entry = true;
                      for (int d = 0; d < 3; d++) {
                        r[d] = s0[d] + cur_ray.Radius * rd.u[d];
                        gidx[d] = known_gidx[d];
                        cell_left[d] = known_cell_left[d];
                        if (r[d] < cell_left[d] || r[d] > cell_left[d] + ctx.dx[d] ||
                            (r[d] == cell_left[d] && rd.dir[d] < 0)) {
                          used_fast_entry = false;
                          break;
                        }
                      }
                    }

                    if (!used_fast_entry) {
                      const bool in_ghost = enzo_rt::LocateInitialDDACell(
                          s0, rd, cur_ray.Radius, ctx.GridLeftEdge, ctx.dx, ctx.inv_dx,
                          ctx.GridStartIndex, ctx.GridDimension, r, gidx, cell_left);

                      if (!in_ghost) {
                        if (ctx.parent != nullptr && ++zero_step_hops <= 16) {
                          cur_fid = ctx.parent->RTGridFlatID;
                          continue;
                        }
                        ray_alive = false;
                        break;
                      }

                      Eint init_cindex =
                          gidx[0] + gidx[1] * ctx.offset[1] + gidx[2] * ctx.offset[2];
                      const bool init_out_act =
                          (gidx[0] < ctx.GridStartIndex[0] || gidx[0] > ctx.GridEndIndex[0] ||
                           gidx[1] < ctx.GridStartIndex[1] || gidx[1] > ctx.GridEndIndex[1] ||
                           gidx[2] < ctx.GridStartIndex[2] || gidx[2] > ctx.GridEndIndex[2]);

                      if (init_out_act || SubgridMarker[init_cindex] != cur_grid) {
                        if (++zero_step_hops > 16) {
                          ray_alive = false;
                          break;
                        }
                        const bool use_periodic_entry =
                            (cur_grid->GravityBoundaryType != SubGridIsolated && nGrids0 == 1 &&
                             SubgridMarker[init_cindex] == cur_grid);
                        if (!RoutePhotonAtPatchBoundary(ctx, init_cindex, gidx, rd, DomainWidth,
                                                        use_periodic_entry, FLOAT(0.0), s0, cur_ray,
                                                        cur_fid)) {
                          ray_alive = false;
                          break;
                        }
                        continue;
                      }
                    }

                    /* Prepare per-thread sparse tile buffer or direct grid pointers */
                    const bool use_buf =
                        (ctx.use_thr_buf && nthr > 1 &&
                         (type == iHI || type == iHeI || type == iHeII || type == XRAYS ||
                          type == TRACINGSPECTRUM || (type == LW && kdiss_slot >= 0)));
                    Real *acc_kph[3] = {ctx.kph[0], ctx.kph[1], ctx.kph[2]};
                    Real *acc_gamma = ctx.gamma;
                    Real *acc_rpres[3] = {ctx.rpres[0], ctx.rpres[1], ctx.rpres[2]};
                    Real *acc_kdiss = ctx.kdissH2I;
                    uint8_t *acc_ifront = nullptr;
                    if (use_buf) {
                      const std::size_t off =
                          thr.ensure_buf(cur_fid, ctx.size, n_acc, track_ifront);
                      Real *base = thr.arena.data() + off;
                      const std::size_t szu = static_cast<std::size_t>(ctx.size);
                      acc_kph[0] = base;
                      acc_kph[1] = base + szu;
                      acc_kph[2] = base + 2 * szu;
                      acc_gamma = base + 3 * szu;
                      if (rpres_slot >= 0) {
                        acc_rpres[0] = base + static_cast<std::size_t>(rpres_slot) * szu;
                        acc_rpres[1] = base + static_cast<std::size_t>(rpres_slot + 1) * szu;
                        acc_rpres[2] = base + static_cast<std::size_t>(rpres_slot + 2) * szu;
                      }
                      if (kdiss_slot >= 0) {
                        acc_kdiss = base + static_cast<std::size_t>(kdiss_slot) * szu;
                      }
                      if (track_ifront) {
                        acc_ifront = thr.ifront_arena.data() + thr.ifront_off[cur_fid];
                      }
                    } else {
                      thr.mark_direct_touch(cur_fid);
                    }
                    const bool no_atomic = (use_buf || nthr == 1);

                    /* Initialize register-resident Amanatides & Woo 3D DDA state */
                    enzo_rt::AmanatidesWooState dda;
                    enzo_rt::InitAmanatidesWooState(s0, rd, cur_ray.Radius, ctx.dx, ctx.dxhalf,
                                                    ctx.offset, gidx, cell_left, dda);

                    const bool can_split = (cur_ray.level < enzo_rt::kMaxHealpixLevel);
                    const FLOAT s_split =
                        can_split ? enzo::min(SplitWithinRadius,
                                              static_cast<FLOAT>(ctx.dx0) *
                                                  ray_table.split_unit_factor[cur_ray.level])
                                  : enzo_rt::HugeRayDist();
                    const double rp_ray_scale =
                        RadiationPressure ? (erg_eV * static_cast<double>(emission_dt_inv) *
                                             static_cast<double>(ctx.Volume_inv) *
                                             static_cast<double>(RadiationPressureScale) *
                                             static_cast<double>(cur_ray.Energy) / rp_unit_denom)
                                          : 0.0;

                    const Eint gs0 = ctx.GridStartIndex[0], ge0 = ctx.GridEndIndex[0];
                    const Eint gs1 = ctx.GridStartIndex[1], ge1 = ctx.GridEndIndex[1];
                    const Eint gs2 = ctx.GridStartIndex[2], ge2 = ctx.GridEndIndex[2];
                    const Real *const density = ctx.density;
                    const Real *const *fields = ctx.fields;

                    /* Tight Amanatides-Woo voxel traversal loop (0 CellLeftEdge loads) */
                    for (;;) {
                      const bool out_act =
                          (dda.gidx[0] < gs0 || dda.gidx[0] > ge0 || dda.gidx[1] < gs1 ||
                           dda.gidx[1] > ge1 || dda.gidx[2] < gs2 || dda.gidx[2] > ge2);
                      if (out_act || SubgridMarker[dda.cindex] != cur_grid) {
                        cur_ray.Radius = dda.s_curr;
                        const bool use_periodic_exit =
                            (out_act && cur_grid->GravityBoundaryType != SubGridIsolated &&
                             nGrids0 == 1);
                        if (!RoutePhotonAtPatchBoundary(ctx, dda.cindex, dda.gidx, rd, DomainWidth,
                                                        use_periodic_exit, enzo::coord_epsilon, s0,
                                                        cur_ray, cur_fid)) {
                          ray_alive = false;
                        }
                        break;
                      }

                      const FLOAT s_face = enzo_rt::NextAmanatidesWooFace(dda);

                      /* Analytical 1 -> 4 HEALPix split check */
                      if (can_split && s_face > s_split && s_face < SplitWithinRadius) {
                        cur_ray.Radius = dda.s_curr;
                        cur_ray.GridFlatID = static_cast<std::int32_t>(cur_fid);
                        const std::int64_t nipix = cur_ray.ipix * 4;
                        const Real child_photons = Real(0.25) * cur_ray.Photons;
                        const std::int32_t child_level = cur_ray.level + 1;

                        PhotonRaySlot children[4];
                        for (int cr = 0; cr < 4; cr++) {
                          children[cr] = cur_ray;
                          children[cr].Photons = child_photons;
                          children[cr].level = child_level;
                          children[cr].ipix = nipix + cr;
                        }

                        const bool in_tail =
                            (nthr > 1) &&
                            (shared_cursor.load(std::memory_order_relaxed) >= tail_cutoff);

                        if (eff_stack_limit > 0 && !in_tail &&
                            thr.micro_stack.size() + 3 <=
                                static_cast<std::size_t>(eff_stack_limit)) {
                          thr.micro_stack.push_back(children[3]);
                          thr.micro_stack.push_back(children[2]);
                          thr.micro_stack.push_back(children[1]);
                          next_in_reg = children[0];
                          spawn_child_in_register = true;
                          known_patch_entry = true;
                          for (int d = 0; d < 3; d++) {
                            known_gidx[d] = dda.gidx[d];
                            known_cell_left[d] = dda.cell_center[d] - ctx.dxhalf[d];
                          }
                        } else {
                          if (!thr.micro_stack.empty()) {
                            PushSlotsToNextQueue(thr.micro_stack.data(), thr.micro_stack.size(),
                                                 next_count, next_cap, nxt_v, thr);
                            thr.micro_stack.clear();
                          }
                          PushSlotsToNextQueue(children, 4, next_count, next_cap, nxt_v, thr);
                        }
                        ray_alive = false;
                        break;
                      }

                      const FLOAT oldr = dda.s_curr;
                      const FLOAT dr = s_face - oldr;
                      if (dr <= FLOAT(0.0)) {
                        enzo_rt::AdvanceAmanatidesWooCell(dda, rd, s_face);
                        continue;
                      }
                      zero_step_hops = 0;

                      const Eint index = dda.cindex;
                      FLOAT ddr = enzo::min(dr, LightSpeed * (WalkEndTime - cur_ray.CurrentTime));
                      FLOAT cdt = ddr * c_inv;
                      bool PauseMe = false;

                      if (oldr + ddr > PauseRadius) {
                        Real fraction = static_cast<Real>((PauseRadius - oldr) / ddr);
                        fraction = enzo::max(fraction, static_cast<Real>(enzo::coord_epsilon));
                        ddr *= fraction;
                        cdt *= fraction;
                        PauseMe = true;
                      }

                      if (RadiativeTransferPhotonEscapeRadius > 0 && type == iHI) {
                        for (int ei = 0; ei < 3; ei++) {
                          if (s_face > PhotonEscapeRadius[ei] && oldr < PhotonEscapeRadius[ei]) {
                            thr.escaped[ei + 1] += cur_ray.Photons;
                          }
                        }
                      }

#ifdef GEO_CORRECTION
                      const FLOAT midpoint = oldr + FLOAT(0.5) * ddr;
                      const Real m0 = static_cast<Real>(
                          std::fabs(s0[0] + midpoint * rd.u[0] - dda.cell_center[0]));
                      const Real m1 = static_cast<Real>(
                          std::fabs(s0[1] + midpoint * rd.u[1] - dda.cell_center[1]));
                      const Real m2 = static_cast<Real>(
                          std::fabs(s0[2] + midpoint * rd.u[2] - dda.cell_center[2]));
                      const Real nearest_edge = enzo::max(m0, enzo::max(m1, m2));
                      const Real edge_margin = ctx.dxhalf0 - nearest_edge;
                      const Real half_cone =
                          half_dtheta * static_cast<Real>(enzo::max(s_face, enzo::coord_epsilon));
                      Real slice_factor2 = Real(1.0);
                      if (edge_margin < half_cone) {
                        const Real slice_factor = Real(0.5) + Real(0.5) * (edge_margin / half_cone);
                        slice_factor2 = slice_factor * slice_factor;
                      }
#else
                      const Real slice_factor2 = Real(1.0);
#endif

                      FLOAT dP = FLOAT(0.0);
                      if (type == iHI || type == iHeI || type == iHeII) {
                        FLOAT thisDensity = FLOAT(0.0);
                        Real dgamma_sum = Real(0.0);
                        for (int sp = 0; sp <= type; sp++) {
                          thisDensity = PopulationFractions[sp] * fields[sp][index] *
                                        ConvertToProperNumberDensity;
                          const Real taua = static_cast<Real>(thisDensity * ddr * sigma[sp]);
                          const FLOAT dPi_sp = cur_ray.Photons * enzo_rt::FastOneMinusExpNeg(taua);
                          const FLOAT dP1_loc = dPi_sp * slice_factor2;
                          const Real dkph = static_cast<Real>(dP1_loc * factor1);
                          AddScalarField(acc_kph[sp], index, dkph, no_atomic);
                          dgamma_sum += static_cast<Real>(dP1_loc * ExcessEnergyfactor[sp]);
                          dP += dPi_sp;
                          if (taua > enzo_rt::kTauThickLimit)
                            break;
                        }
                        AddScalarField(acc_gamma, index, dgamma_sum, no_atomic);
                        cur_ray.ColumnDensity += static_cast<Real>(thisDensity * ddr * LengthUnits);
                      } else if (type == LW) {
                        if (MultiSpecies >= 2 && fields[H2IField] != NULL && acc_kdiss != NULL) {
                          const FLOAT thisDensity = PopulationFractions[H2IField] *
                                                    fields[H2IField][index] *
                                                    ConvertToProperNumberDensity;
                          if (RadiativeTransferUseH2Shielding) {
                            const FLOAT dissrate =
                                emission_dt_inv * sigma[LW] * (ddr * ctx.Volume_inv);
                            Real shield1 = Real(1.0), shield2 = Real(1.0);
                            bool h2_thin = false;
                            if (RadiativeTransferH2ShieldType == 0) {
                              shield1 = EvalH2ShieldDB36(cur_ray.ColumnDensity);
                              cur_ray.ColumnDensity +=
                                  static_cast<Real>(thisDensity * ddr * LengthUnits);
                              shield2 = EvalH2ShieldDB36(cur_ray.ColumnDensity);
                              h2_thin = (cur_ray.ColumnDensity < kThresholdDensityDB36);
                            } else if (RadiativeTransferH2ShieldType == 1 &&
                                       ctx.temp_h2_shield != NULL) {
                              const Real b5 =
                                  std::sqrt(2.0 * kboltz * ctx.temp_h2_shield[index] / (2.0 * mh)) /
                                  Real(1.0e5);
                              shield1 = EvalH2ShieldWG11(cur_ray.ColumnDensity, b5);
                              cur_ray.ColumnDensity +=
                                  static_cast<Real>(thisDensity * ddr * LengthUnits);
                              shield2 = EvalH2ShieldWG11(cur_ray.ColumnDensity, b5);
                              h2_thin = (cur_ray.ColumnDensity < kThresholdDensityDB37);
                            }
                            dP = h2_thin ? FLOAT(0.0)
                                         : (cur_ray.Photons * (Real(1.0) - shield2 / shield1));
                            const Real dkdiss = enzo::max<Real>(
                                static_cast<Real>(slice_factor2 * cur_ray.Photons * dissrate),
                                tiny_number);
                            AddScalarField(acc_kdiss, index, dkdiss, no_atomic);
                          } else {
                            const double dN = static_cast<double>(thisDensity * ddr);
                            const Real tau_lw = static_cast<Real>(dN * sigma[LW]);
                            dP = cur_ray.Photons * enzo_rt::FastOneMinusExpNeg(tau_lw) *
                                 slice_factor2;
                            const Real dkdiss = static_cast<Real>(dP * factor1);
                            AddScalarField(acc_kdiss, index, dkdiss, no_atomic);
                            cur_ray.ColumnDensity += static_cast<Real>(dN * LengthUnits);
                          }
                          thr.mark_kdiss_touch(cur_fid);

                          AccumulateH2IIDissociation(
                              ctx, cur_ray, index, ddr, ConvertToProperNumberDensity, sigma[H2II],
                              LengthUnits, slice_factor2, factor1, (nthr == 1));
                        }
                      } else if (type == IR) {
                        if (MultiSpecies >= 2 && fields[HMField] != NULL && ctx.kphHM != NULL) {
                          const FLOAT thisDensity = PopulationFractions[HMField] *
                                                    fields[HMField][index] *
                                                    ConvertToProperNumberDensity;
                          const Real tau_ir = static_cast<Real>(thisDensity * ddr * sigma[IR]);
                          dP =
                              cur_ray.Photons * enzo_rt::FastOneMinusExpNeg(tau_ir) * slice_factor2;
                          const Real dkph_hm = static_cast<Real>(dP * factor1);
                          const Real dgamma_ir = static_cast<Real>(dP * ExcessEnergyfactor[IR]);
                          AddScalarField(ctx.kphHM, index, dkph_hm, (nthr == 1));
                          AddScalarField(acc_gamma, index, dgamma_ir, no_atomic);

                          AccumulateH2IIDissociation(
                              ctx, cur_ray, index, ddr, ConvertToProperNumberDensity, sigma[H2II],
                              LengthUnits, slice_factor2, factor1, (nthr == 1));
                        }
                      } else if (type == XRAYS) {
                        Real heat_factor = Real(1.0);
                        Real ion2_factor[3] = {Real(1.0), Real(1.0), Real(1.0)};
                        if (RadiationXRaySecondaryIon) {
                          /* Shull & van Steenberg (1985): ionized fraction HII / (HI + HII) */
                          const Real h_tot = fields[HIField][index] + fields[HIIField][index];
                          const Real xx =
                              (h_tot > Real(0.0))
                                  ? enzo::max(fields[HIIField][index] / h_tot, Real(1.0e-4))
                                  : Real(1.0e-4);
                          heat_factor =
                              Real(0.9971) *
                              (Real(1.0) -
                               std::pow(Real(1.0) - std::pow(xx, Real(0.2663)), Real(1.3163)));
                          ion2_factor[HIField] =
                              Real(0.3908) * nSecondaryHII *
                              std::pow(Real(1.0) - std::pow(xx, Real(0.4092)), Real(1.7592));
                          ion2_factor[HeIField] =
                              Real(0.0554) * nSecondaryHeII *
                              std::pow(Real(1.0) - std::pow(xx, Real(0.4614)), Real(1.6660));
                        }
                        double last_dN = 0.0;
                        Real dgamma_x_sum = Real(0.0);
                        for (int sp = 0; sp < 3; sp++) {
                          const FLOAT thisDensity = PopulationFractions[sp] * fields[sp][index] *
                                                    ConvertToProperNumberDensity;
                          last_dN = static_cast<double>(thisDensity * ddr);
                          const Real tau_x = static_cast<Real>(last_dN * sigma[sp]);
                          const FLOAT dPX_sp =
                              (tau_x > enzo_rt::kTauThickLimit)
                                  ? ((Real(1.0) + enzo::real_epsilon) * cur_ray.Photons)
                                  : (cur_ray.Photons * enzo_rt::FastOneMinusExpNeg(tau_x));
                          const Real dP1_loc = static_cast<Real>(dPX_sp * slice_factor2);
                          const Real dkph = static_cast<Real>(dP1_loc * factor1 * ion2_factor[sp]);
                          AddScalarField(acc_kph[sp], index, dkph, no_atomic);
                          dgamma_x_sum +=
                              static_cast<Real>(dP1_loc * ExcessEnergyfactor[sp] * heat_factor);
                          dP += dP1_loc;
                        }
                        AddScalarField(acc_gamma, index, dgamma_x_sum, no_atomic);
                        cur_ray.ColumnDensity += static_cast<Real>(last_dN * LengthUnits);

                        if (RadiationXRayComptonHeating && ctx.de_field != NULL &&
                            ctx.temp_compton != NULL) {
                          const FLOAT de_dens = ctx.de_field[index] * ConvertToProperNumberDensity;
                          const double dN_e = static_cast<double>(de_dens * ddr);
                          const FLOAT xE = cur_ray.Energy / FLOAT(5.11e5);
                          const FLOAT xray_sigma =
                              sigma_thompson *
                              (FLOAT(1.0) - FLOAT(2.0) * xE + FLOAT(26.0 / 5.0) * xE * xE) *
                              LengthUnits;
                          const FLOAT temp_c = ctx.temp_compton[index];
                          const FLOAT excess_heating = factor1 * FLOAT(4.0) * kboltz * temp_c * xE;
                          const FLOAT ratioE = FLOAT(4.0) * kboltz * temp_c * xE / cur_ray.Energy;
                          const Real tau_c = static_cast<Real>(dN_e * xray_sigma);
                          const FLOAT dP_c =
                              (tau_c > enzo_rt::kTauThickLimit)
                                  ? ((Real(1.0) + enzo::real_epsilon) * cur_ray.Photons)
                                  : (cur_ray.Photons * enzo_rt::FastOneMinusExpNeg(tau_c));
                          const FLOAT dP1_c = dP_c * slice_factor2;
                          const Real dcompton = static_cast<Real>(dP1_c * excess_heating);
                          AddScalarField(acc_gamma, index, dcompton, no_atomic);
                          dP += dP1_c * ratioE;
                        }
                      } else if (type == TRACINGSPECTRUM) {
                        const FLOAT thisDensity = PopulationFractions[HIField] *
                                                  fields[HIField][index] *
                                                  ConvertToProperNumberDensity;
                        const Real dColumnDensity =
                            static_cast<Real>(thisDensity * ddr * LengthUnits);
                        for (int sp = 0; sp < 3; sp++) {
                          const FLOAT dPX_sp =
                              cur_ray.Photons * ReturnValuesFromSpectrumTable(cur_ray.ColumnDensity,
                                                                              dColumnDensity, sp);
                          const FLOAT dP1_loc = dPX_sp * slice_factor2;
                          const Real dkph = static_cast<Real>(dP1_loc * factor1);
                          const Real dgamma = static_cast<Real>(
                              dkph * (ReturnValuesFromSpectrumTable(cur_ray.ColumnDensity,
                                                                    dColumnDensity, 3) -
                                      enzo_rt::kEnergyThresholds[sp]));
                          AddScalarField(acc_kph[sp], index, dkph, no_atomic);
                          AddScalarField(acc_gamma, index, dgamma, no_atomic);
                          dP += dP1_loc;
                        }
                        cur_ray.ColumnDensity += dColumnDensity;
                      } else {
                        thr.err_flag = 1;
                        ray_alive = false;
                        break;
                      }

                      if (track_ifront && (type == iHI || type == XRAYS) &&
                          cur_ray.ColumnDensity > MinTauIfront) {
                        if (use_buf) {
                          acc_ifront[index] = 1;
                        } else if (nthr == 1) {
                          if (acc_kph[0][index] > cur_grid->MaximumkphIfront) {
                            cur_grid->MaximumkphIfront = acc_kph[0][index];
                            cur_grid->IndexOfMaximumkph = index;
                          }
                        } else if (acc_kph[0][index] > cur_grid->MaximumkphIfront) {
#ifdef _OPENMP
#pragma omp critical(moray_max_kph)
#endif
                          {
                            if (acc_kph[0][index] > cur_grid->MaximumkphIfront) {
                              cur_grid->MaximumkphIfront = acc_kph[0][index];
                              cur_grid->IndexOfMaximumkph = index;
                            }
                          }
                        }
                      }

                      if (RadiationPressure && dP > FLOAT(0.0) &&
                          oldr >= cur_ray.SourcePositionDiff) {
                        const double rp_base = (rp_ray_scale * static_cast<double>(dP)) /
                                               static_cast<double>(density[index]);
                        AddScalarField(acc_rpres[0], index,
                                       static_cast<Real>(rp_base * rd.dir_vec[0]), no_atomic);
                        AddScalarField(acc_rpres[1], index,
                                       static_cast<Real>(rp_base * rd.dir_vec[1]), no_atomic);
                        AddScalarField(acc_rpres[2], index,
                                       static_cast<Real>(rp_base * rd.dir_vec[2]), no_atomic);
                      }

                      if (ctx.ray_segments != NULL) {
                        AddScalarField(ctx.ray_segments, index, Real(1.0), (nthr == 1));
                      }

                      cur_ray.CurrentTime += cdt;
                      cur_ray.Photons -= static_cast<Real>(dP);
                      dda.s_curr = oldr + ddr;
                      cur_ray.Radius = dda.s_curr;

                      if (PauseMe) {
                        grid *MoveToGrid = NULL;
                        Eint DeltaLevel = 0;
                        Eint DeleteMe = FALSE;
                        if (cur_grid->RegridPausedPhotonPackage(cur_ray, ss_table, ctx.parent,
                                                                &MoveToGrid, DeltaLevel, DeleteMe,
                                                                DomainWidth, LightSpeed) == FAIL) {
                          thr.err_flag = 1;
                          ray_alive = false;
                          break;
                        }
                        if (DeleteMe == FALSE) {
                          const Eint dst_fid =
                              (MoveToGrid != NULL) ? MoveToGrid->RTGridFlatID : cur_fid;
                          if (dst_fid >= 0 && dst_fid < total_grids) {
                            if (grid_ctx[dst_fid].is_local) {
                              cur_ray.GridFlatID = -1;
                              thr.paused_out.emplace_back(cur_ray, dst_fid);
                            } else {
                              EmitRemotePacket(thr, cur_ray, grid_ctx[dst_fid], TRUE);
                            }
                          }
                        }
                        ray_alive = false;
                        break;
                      }

                      const Real solid_angle = static_cast<Real>(s_face * s_face * rd.omega);
                      if (cur_ray.Photons < ctx.MinimumPhotonFlux * (solid_angle * ctx.Area_inv) ||
                          cur_ray.ColumnDensity > tau_delete) {
                        ray_alive = false;
                        break;
                      }

                      if (RadiationFieldType > 0 && RadiativeTransferSourceClustering > 0 &&
                          cur_ray.Photons < flux_floor * solid_angle) {
                        ray_alive = false;
                        break;
                      }

                      if (cur_ray.CurrentTime >= WalkEndTime) {
                        if (!RadiativeTransferAdaptiveTimestep) {
                          cur_ray.GridFlatID = -1;
                          thr.finished_out.emplace_back(cur_ray, cur_fid);
                        }
                        ray_alive = false;
                        break;
                      }

                      enzo_rt::AdvanceAmanatidesWooCell(dda, rd, s_face);
                    }  // inner Amanatides-Woo voxel loop
                  }  // cross-patch while (ray_alive)

                  if (spawn_child_in_register) {
                    cur_ray = next_in_reg;
                    continue;
                  }
                }  // if (has_ray)

                /* Pop next local micro-stack ray (or spill to queue_next if in tail) */
                if (!thr.micro_stack.empty()) {
                  if (nthr > 1 && shared_cursor.load(std::memory_order_relaxed) >= tail_cutoff) {
                    PushSlotsToNextQueue(thr.micro_stack.data(), thr.micro_stack.size(), next_count,
                                         next_cap, nxt_v, thr);
                    thr.micro_stack.clear();
                    has_ray = false;
                  } else {
                    cur_ray = thr.micro_stack.back();
                    thr.micro_stack.pop_back();
                    has_ray = true;
                  }
                } else {
                  has_ray = false;
                }
              }  // while (has_ray)
            }  // for ri in [beg, end)
          }  // dynamic chunk loop

#ifdef _OPENMP
#pragma omp barrier
#pragma omp single
#endif
          {
            const std::size_t raw_next = next_count.load(std::memory_order_relaxed);
            const std::size_t written_next = std::min(raw_next, next_cap);
            nxt_q->set_size_unchecked(written_next);

            for (int t = 0; t < nthr; t++) {
              if (!g_thr_states[t].spill_overflow.empty()) {
                const auto &ov = g_thr_states[t].spill_overflow;
                const std::size_t off = nxt_q->size();
                nxt_q->resize_uninit(off + ov.size());
                PhotonSoAView ov_v = nxt_q->view();
                for (std::size_t k = 0; k < ov.size(); k++)
                  ov[k].store(ov_v, off + k);
                g_thr_states[t].spill_overflow.clear();
              }
            }

            std::swap(cur_q, nxt_q);
            n_active = cur_q->size();
            nxt_q->clear();
            if (n_active > 0) {
              next_cap =
                  std::max<std::size_t>(4 * n_active + 256 * static_cast<std::size_t>(nthr), 16384);
              nxt_q->reserve(next_cap);
            }
            shared_cursor.store(0, std::memory_order_relaxed);
            next_count.store(0, std::memory_order_relaxed);
          }  // omp single (implicit barrier)
        }  // while (n_active > 0)
      }  // omp parallel
    }  // if (n_active > 0)

    /* Collect off-rank outgoing photons and any locally paused rays */
    outgoing_remote.clear();
    for (int t = 0; t < rt_max_t; t++) {
      ThrRTState &ts = g_thr_states[t];
      if (ts.err_flag)
        any_err = 1;
      if (!ts.remote_out.empty()) {
        outgoing_remote.insert(outgoing_remote.end(), ts.remote_out.begin(), ts.remote_out.end());
        ts.remote_out.clear();
      }
      if (!ts.paused_out.empty()) {
        for (const auto &pr : ts.paused_out) {
          const Eint dst_fid = pr.second;
          grid_ctx[dst_fid].g->PausedPhotonPackages.append(pr.first);
          if (paused_grid_seen[dst_fid] == 0) {
            paused_grid_seen[dst_fid] = 1;
            grids_with_paused.push_back(dst_fid);
          }
        }
        ts.paused_out.clear();
      }
    }

    if (any_err)
      break;

    /* Exchange off-rank photons if running with MPI */
    g_queue_a.clear();
    if (NumberOfProcessors > 1) {
      Eint global_moved = 0;
      std::vector<Eint> recv_paused_fids;
      if (CommunicationTransferPhotonsSoA(Grids, nGrids, outgoing_remote, g_queue_a,
                                          recv_paused_fids, global_moved) == FAIL) {
        ENZO_FAIL("Error in CommunicationTransferPhotonsSoA.\n");
      }
      for (Eint fid : recv_paused_fids) {
        if (paused_grid_seen[fid] == 0) {
          paused_grid_seen[fid] = 1;
          grids_with_paused.push_back(fid);
        }
      }
      if (global_moved > 0)
        continue;
    }

    /* All in-flight rays finished this round; merge paused rays if clustering is on */
    Eint local_merges = 0;
    if (RadiativeTransferSourceClustering && !grids_with_paused.empty()) {
      const std::size_t npg = grids_with_paused.size();
#ifdef _OPENMP
#pragma omp parallel for if (rt_max_t > 1 && npg > 1) reduction(+ : local_merges) \
    schedule(dynamic, 1)
#endif
      for (std::size_t pgi = 0; pgi < npg; pgi++) {
        const Eint fid = grids_with_paused[pgi];
        paused_grid_seen[fid] = 0;
        local_merges += grid_ctx[fid].g->MergePausedPhotonPackages(&ss_table);
      }
      grids_with_paused.clear();
    }

    Eint global_merges = local_merges;
    if (NumberOfProcessors > 1 && RadiativeTransferSourceClustering) {
      global_merges = CommunicationMaxValue(local_merges);
    }

    if (global_merges > 0) {
      gather_local_rays(g_queue_a);
      continue;
    }

    break;
  }  // end MPI hop + clustering loop

  /* Single end-of-transport parallel lock-free reduction of per-thread sparse tile buffers */
  std::vector<Eint> all_touched_fids;
  std::vector<uint8_t> touched_seen(static_cast<std::size_t>(total_grids), 0);
  std::vector<int> contrib_threads;
  std::vector<ReduceChunk> red_chunks;

  for (int t = 0; t < rt_max_t; t++) {
    ThrRTState &ts = g_thr_states[t];
    for (int ei = 1; ei < 4; ei++)
      EscapedPhotonCount[ei] += ts.escaped[ei];
    for (Eint fid : ts.direct_touched_fids) {
      grid_ctx[fid].g->HasRadiation = TRUE;
      grid_ctx[fid].g->RTFieldsDirty = TRUE;
    }
    for (Eint fid : ts.kdiss_touched_fids) {
      grid_ctx[fid].g->kdissH2IDirty = TRUE;
    }
    for (Eint fid : ts.touched_fids) {
      if (touched_seen[fid] == 0) {
        touched_seen[fid] = 1;
        all_touched_fids.push_back(fid);
      }
    }
    for (const auto &fr : ts.finished_out) {
      grid *dst = grid_ctx[fr.second].g;
      dst->FinishedPhotonPackages.append(fr.first);
    }
    ts.finished_out.clear();
  }

  const Eint chunk_cells = 2048;
  for (Eint fid : all_touched_fids) {
    grid_ctx[fid].g->HasRadiation = TRUE;
    grid_ctx[fid].g->RTFieldsDirty = TRUE;
    const Eint c_begin = static_cast<Eint>(contrib_threads.size());
    for (int t = 0; t < rt_max_t; t++) {
      if (g_thr_states[t].buf_off[fid] != kRTNoSlot)
        contrib_threads.push_back(t);
    }
    const Eint c_cnt = static_cast<Eint>(contrib_threads.size()) - c_begin;
    const Eint sz = grid_ctx[fid].size;
    for (Eint c0 = 0; c0 < sz; c0 += chunk_cells) {
      const Eint c1 = enzo::min(c0 + chunk_cells, sz);
      red_chunks.push_back({fid, c0, c1, c_begin, c_cnt, Real(0.0), INT_UNDEFINED});
    }
  }

  const Eint nchunks = static_cast<Eint>(red_chunks.size());
  if (nchunks > 0) {
#ifdef _OPENMP
#pragma omp parallel for if (rt_max_t > 1 && nchunks > 1) schedule(dynamic, 1)
#endif
    for (Eint ci = 0; ci < nchunks; ci++) {
      ReduceChunk &rc = red_chunks[ci];
      const RTGridCtx &ctx = grid_ctx[rc.fid];
      const std::size_t szu = static_cast<std::size_t>(ctx.size);
      const Eint c0 = rc.c0;
      const Eint c1 = rc.c1;

      Real *dst_kph0 = ctx.kph[0];
      Real *dst_kph1 = ctx.kph[1];
      Real *dst_kph2 = ctx.kph[2];
      Real *dst_gamma = ctx.gamma;
      Real *dst_rp0 = ctx.rpres[0];
      Real *dst_rp1 = ctx.rpres[1];
      Real *dst_rp2 = ctx.rpres[2];
      Real *dst_kdiss = ctx.kdissH2I;

      for (Eint k = 0; k < rc.contrib_count; k++) {
        const int t = contrib_threads[rc.contrib_begin + k];
        const Real *src_base = g_thr_states[t].arena.data() + g_thr_states[t].buf_off[rc.fid];
        const Real *src_k0 = src_base;
        const Real *src_g = src_base + 3 * szu;
#ifdef _OPENMP
#pragma omp simd
#endif
        for (Eint c = c0; c < c1; c++) {
          dst_kph0[c] += src_k0[c];
          dst_gamma[c] += src_g[c];
        }
        if (RadiativeTransferHydrogenOnly == FALSE && dst_kph1 != NULL && dst_kph2 != NULL) {
          const Real *src_k1 = src_base + szu;
          const Real *src_k2 = src_base + 2 * szu;
#ifdef _OPENMP
#pragma omp simd
#endif
          for (Eint c = c0; c < c1; c++) {
            dst_kph1[c] += src_k1[c];
            dst_kph2[c] += src_k2[c];
          }
        }
        if (rpres_slot >= 0 && dst_rp0 != NULL) {
          const Real *src_rp0 = src_base + static_cast<std::size_t>(rpres_slot) * szu;
          const Real *src_rp1 = src_base + static_cast<std::size_t>(rpres_slot + 1) * szu;
          const Real *src_rp2 = src_base + static_cast<std::size_t>(rpres_slot + 2) * szu;
#ifdef _OPENMP
#pragma omp simd
#endif
          for (Eint c = c0; c < c1; c++) {
            dst_rp0[c] += src_rp0[c];
            dst_rp1[c] += src_rp1[c];
            dst_rp2[c] += src_rp2[c];
          }
        }
        if (kdiss_slot >= 0 && dst_kdiss != NULL) {
          const Real *src_kd = src_base + static_cast<std::size_t>(kdiss_slot) * szu;
#ifdef _OPENMP
#pragma omp simd
#endif
          for (Eint c = c0; c < c1; c++) {
            dst_kdiss[c] += src_kd[c];
          }
        }
      }

      if (track_ifront) {
        Real local_max = Real(0.0);
        Eint local_idx = INT_UNDEFINED;
        for (Eint k = 0; k < rc.contrib_count; k++) {
          const int t = contrib_threads[rc.contrib_begin + k];
          const uint8_t *imask =
              g_thr_states[t].ifront_arena.data() + g_thr_states[t].ifront_off[rc.fid];
          for (Eint c = c0; c < c1; c++) {
            if (imask[c] != 0 && dst_kph0[c] > local_max) {
              local_max = dst_kph0[c];
              local_idx = c;
            }
          }
        }
        rc.max_kph = local_max;
        rc.max_idx = local_idx;
      }
    }
  }

  for (int t = 0; t < rt_max_t; t++) {
    g_thr_states[t].reset_slots();
  }

  if (track_ifront) {
    for (const ReduceChunk &rc : red_chunks) {
      if (rc.max_idx != INT_UNDEFINED) {
        grid *g = grid_ctx[rc.fid].g;
        if (rc.max_kph > g->MaximumkphIfront) {
          g->MaximumkphIfront = rc.max_kph;
          g->IndexOfMaximumkph = rc.max_idx;
        }
      }
    }
  }

  /* Synchronize per-grid package counts */
  for (Eint fid = 0; fid < total_grids; fid++) {
    if (grid_ctx[fid].is_local) {
      grid *g = grid_ctx[fid].g;
      g->NumberOfPhotonPackages =
          static_cast<Eint>(g->PhotonPackages.size() + g->FinishedPhotonPackages.size());
    }
  }

  if (any_err) {
    ENZO_FAIL("Bad photon type in EvolvePhotonsSoADDA.");
  }

  return SUCCESS;
}
