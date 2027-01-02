#define DEBUG 0
/***********************************************************************
/
/  GRID CLASS (SOA + AMANATIDES-WOO 3D DDA ADAPTIVE RAY TRACING)
/
/  written by: Tom Abel & John Wise (original Moray)
/  modified1:  December, 2026 (Pointer-free PhotonPackageSoA,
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
#if defined(__AVX2__)
#include <immintrin.h>
#endif
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <memory>
#include <new>
#include <utility>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoEOS.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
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
#include "cooling/CoupledDust.h"
#include "rt/MorayDeviceKernels.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoTarget.h"
#include "graph/GpuGraphBackend.h"
#include "graph/MorayWavefrontGraph.h"
#include "mpi/EnzoMpiGpuIpcP2P.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"
#include "CommunicationUtilities.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "particles/RankParticleStore.h"
#include "mpi/EnzoMpiAsyncRT.h"
#include "rt/EnzoRTCostModel.h"
#include "rt/PausedRayMerger.h"
#include "rt/RTLoadBalanceOverlay.h"
#include "rt/SuperSourceBuilder.h"

extern bool MorayCanComputeTempOnDevice() noexcept;
extern bool MorayCanEmitDirectOnGpu() noexcept;

bool MorayCanEmitDirectOnGpu() noexcept {
#if defined(TRANSFER) && defined(ENZO_GPU_GRAPHS) && defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  return enzo::target::gpu_active() && !enzo::target::unified_memory_compiled() &&
         enzo::graph::graphs_enabled() &&
         enzo::graph::global_moray_wavefront_graph().ensure_ready();
#else
  return false;
#endif
}

bool MorayCanComputeTempOnDevice() noexcept {
  return enzo::target::gpu_active() && RadiativeTransferTraceSpectrum != TRUE &&
         !(HydroMethod == MHD_Li && EOSType == 3) && EOSType == 0 && !GadgetEquilibriumCooling &&
         !enzo::hydro::is_mhd_ct(HydroMethod) && !CRModel && ProblemType != 60 &&
         ProblemType != 61 && ProblemType != 7 && ProblemType != 31 &&
         !enzo::rt::NeedsH2IIRadiationField();
}

namespace {

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
struct MorayTempGridDesc {
  const Real *d_baryon_slab = nullptr;
  Real *d_temp_out = nullptr;
  std::int64_t field_stride = 0;
  int size = 0;
  int f_dens = -1;
  int f_te = -1;
  int f_ge = -1;
  int f_v1 = -1;
  int f_v2 = -1;
  int f_v3 = -1;
  int f_b1 = -1;
  int f_b2 = -1;
  int f_b3 = -1;
  int f_de = -1;
  int f_hi = -1;
  int f_hii = -1;
  int f_hei = -1;
  int f_heii = -1;
  int f_heiii = -1;
  int f_hm = -1;
  int f_h2i = -1;
  int f_h2ii = -1;
  int f_metal = -1;
  Real temp_units = Real(1.0);
  Real gamma = Real(5.0 / 3.0);
  Real mu_const = Real(1.0);
  Real min_support_coeff = Real(0.0);
  int multi_species = 0;
  int use_dual = 0;
  int is_mhd = 0;
  int is_zeus = 0;
  int max_vel = 3;
};

// Determine the maximum photon rays launched per GPU wavefront batch, honoring
// ENZO_RT_MAX_RAYS_PER_LAUNCH or budgeting ~20% of free VRAM across ~6 SoA queues
// (~640 B/ray), clamped to [2M, 33M] rays for bounded memory on 2 GiB GPUs.
std::size_t query_moray_max_rays_per_launch() noexcept {
  static const long long env_rays = []() noexcept -> long long {
    const char *env = std::getenv("ENZO_RT_MAX_RAYS_PER_LAUNCH");
    if (env != nullptr && env[0] != '\0') {
      char *end = nullptr;
      const long long v = std::strtoll(env, &end, 10);
      if (end != env && v > 0) {
        return v;
      }
    }
    return -1;
  }();
  if (env_rays > 0) {
    return static_cast<std::size_t>(env_rays);
  }
  constexpr std::size_t kMinRays = 2097152u;
  constexpr std::size_t kMaxRays = 33554432u;
  std::size_t free_bytes = 0;
  std::size_t total_bytes = 0;
  if (enzo::device_pool::query_vram_info_cached(0, &free_bytes, &total_bytes) && free_bytes > 0) {
    // Budget ~20% of free VRAM across ~6 queues (~640 B/ray total SoA footprint).
    const std::size_t est = (free_bytes / 5u) / 640u;
    return std::clamp<std::size_t>(est, kMinRays, kMaxRays);
  }
  return kMinRays;
}
#endif  // defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)

}  // namespace

#define GEO_CORRECTION
#define HIField 0
#define HeIField 1
#define HeIIField 2
#define H2IField 3
#define HIIField 4
#define HMField 5
#define H2IIField 6

FLOAT FindCrossSection(int type, Real energy);
Real ReturnValuesFromSpectrumTable(Real ColumnDensity, Real dColumnDensity, int mode);
int CommunicationTransferPhotonsSoA(HierarchyEntry **Grids[], const int *nGrids,
                                    const std::vector<RemotePhotonPacket> &outgoing,
                                    PhotonPackageSoA &recv_active_out,
                                    std::vector<int> &grids_with_paused_out, int &global_moved_out);

namespace {

constexpr std::size_t kRTNoSlot = static_cast<std::size_t>(-1);

struct RTGridCtx {
  grid *g = nullptr;
  grid *parent = nullptr;
  int level = 0;
  int grid_num = 0;
  int proc = 0;
  bool is_local = false;
  bool is_secondary_replica = false;
  bool valid = false;

  int GridDimension[3] = {0, 0, 0};
  int GridStartIndex[3] = {0, 0, 0};
  int GridEndIndex[3] = {0, 0, 0};
  int act_dim[3] = {0, 0, 0};
  int act_size = 0;
  FLOAT GridLeftEdge[3] = {0, 0, 0};
  FLOAT GridRightEdge[3] = {0, 0, 0};
  int size = 0;
  int offset[3] = {1, 1, 1};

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
  const Real *metal = nullptr;
  const Real *sn_colour = nullptr;
  const Real *dust[6] = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};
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
  Real *fuv_rate = nullptr;
  Real *rpres[3] = {nullptr, nullptr, nullptr};
  Real *ray_segments = nullptr;
  grid *const *subgrid_marker = nullptr;
  bool use_thr_buf = false;
  bool all_self_marker = false;

  // Cached int16 field indices populated during parallel Phase 1 so GPU Phase 2 avoids
  // repeating IdentifyPhysicalQuantities/Species/RT/RPres serially across all grids.
  std::int16_t f_dens = -1, f_hi = -1, f_hei = -1, f_heii = -1, f_h2i = -1;
  std::int16_t f_hii = -1, f_hm = -1, f_h2ii = -1, f_de = -1;
  std::int16_t f_kph0 = -1, f_kph1 = -1, f_kph2 = -1, f_gamma = -1;
  std::int16_t f_kdissH2I = -1, f_kphHM = -1, f_kdissH2II = -1;
  std::int16_t f_rpres0 = -1, f_rpres1 = -1, f_rpres2 = -1;
  std::int16_t f_ray_seg = -1, f_metal = -1, f_sn_colour = -1, f_fuv_rate = -1;
  std::int16_t f_dust[6] = {-1, -1, -1, -1, -1, -1};
};

// 64-byte aligned uninitialized grow-only buffer for per-thread AoS RT tile arenas.
// Guarantees every tile_stride=4/8 cell fits inside one 64B cache line without straddling
// and avoids std::vector::resize() double-zeroing newly grown tails.
class AlignedTileArena {
 public:
  AlignedTileArena() = default;
  ~AlignedTileArena() { release(); }
  AlignedTileArena(const AlignedTileArena &) = delete;
  AlignedTileArena &operator=(const AlignedTileArena &) = delete;
  AlignedTileArena(AlignedTileArena &&o) noexcept : data_(o.data_), cap_(o.cap_) {
    o.data_ = nullptr;
    o.cap_ = 0;
  }
  AlignedTileArena &operator=(AlignedTileArena &&o) noexcept {
    if (this != &o) {
      release();
      data_ = o.data_;
      cap_ = o.cap_;
      o.data_ = nullptr;
      o.cap_ = 0;
    }
    return *this;
  }

  Real *data() noexcept { return data_; }
  const Real *data() const noexcept { return data_; }
  std::size_t capacity() const noexcept { return cap_; }

  void ensure_capacity(std::size_t need_total, std::size_t used_elems) {
    if (need_total <= cap_) {
      return;
    }
    std::size_t new_cap = std::max(need_total, cap_ * 2u + (need_total - used_elems));
    // Round up to multiple of 16 Reals (>= 64 bytes).
    new_cap = (new_cap + 15u) & ~static_cast<std::size_t>(15u);
    auto *nb = static_cast<Real *>(::operator new(new_cap * sizeof(Real), std::align_val_t{64}));
    if (data_ != nullptr) {
      if (used_elems > 0) {
        std::memcpy(nb, data_, used_elems * sizeof(Real));
      }
      ::operator delete(data_, std::align_val_t{64});
    }
    data_ = nb;
    cap_ = new_cap;
  }

 private:
  void release() noexcept {
    if (data_ != nullptr) {
      ::operator delete(data_, std::align_val_t{64});
      data_ = nullptr;
      cap_ = 0;
    }
  }

  Real *data_ = nullptr;
  std::size_t cap_ = 0;
};

struct ThrRTState {
  std::vector<std::size_t> buf_off;
  std::vector<std::size_t> ifront_off;
  std::vector<int> touched_fids;
  std::vector<int> ifront_touched_fids;
  std::vector<int> direct_touched_fids;
  std::vector<uint8_t> direct_touched_flag;
  std::vector<int> kdiss_touched_fids;
  std::vector<uint8_t> kdiss_touched_flag;
  std::vector<std::uint64_t> ray_seg_counts;
  AlignedTileArena arena;
  std::vector<uint8_t> ifront_arena;
  std::size_t arena_used = 0;
  std::size_t ifront_used = 0;

  std::vector<PhotonRaySlot> micro_stack;
  std::vector<PhotonRaySlot> spill_overflow;
  std::vector<std::pair<PhotonRaySlot, int>> paused_out;
  std::vector<std::pair<PhotonRaySlot, int>> finished_out;
  std::vector<RemotePhotonPacket> remote_out;
  bool has_paused_remote = false;
  int err_flag = 0;

  // Reset per-thread sparse tile index maps, ray-segment counters, arenas, and
  // ray-output vectors at the start of an RT step across all global flat grid IDs.
  void prepare_step(int ngrids) {
    if (static_cast<int>(buf_off.size()) < ngrids) {
      buf_off.assign(static_cast<std::size_t>(ngrids), kRTNoSlot);
      ifront_off.assign(static_cast<std::size_t>(ngrids), kRTNoSlot);
      direct_touched_flag.assign(static_cast<std::size_t>(ngrids), 0);
      kdiss_touched_flag.assign(static_cast<std::size_t>(ngrids), 0);
      ray_seg_counts.assign(static_cast<std::size_t>(ngrids), 0ull);
    }
    touched_fids.clear();
    ifront_touched_fids.clear();
    direct_touched_fids.clear();
    kdiss_touched_fids.clear();
    arena_used = 0;
    ifront_used = 0;
    micro_stack.clear();
    spill_overflow.clear();
    paused_out.clear();
    finished_out.clear();
    remote_out.clear();
    has_paused_remote = false;
    err_flag = 0;
  }

  void prepare_hop() {
    micro_stack.clear();
    spill_overflow.clear();
  }

  // Clear only touched sparse-tile slots and flags after end-of-step reduction,
  // preserving arena and lookup-vector capacity for reuse on subsequent RT steps.
  void reset_slots() {
    for (int fid : touched_fids) {
      buf_off[fid] = kRTNoSlot;
      ray_seg_counts[static_cast<std::size_t>(fid)] = 0ull;
    }
    for (int fid : ifront_touched_fids) {
      ifront_off[fid] = kRTNoSlot;
    }
    for (int fid : direct_touched_fids) {
      direct_touched_flag[fid] = 0;
      ray_seg_counts[static_cast<std::size_t>(fid)] = 0ull;
    }
    for (int fid : kdiss_touched_fids) {
      kdiss_touched_flag[fid] = 0;
      ray_seg_counts[static_cast<std::size_t>(fid)] = 0ull;
    }
    touched_fids.clear();
    ifront_touched_fids.clear();
    direct_touched_fids.clear();
    kdiss_touched_fids.clear();
    arena_used = 0;
    ifront_used = 0;
  }

  // Lazily allocate a zero-initialized interleaved AoS tile slice (`tile_stride * sz` Reals)
  // for flat grid fid in this thread's 64B-aligned arena, returning its starting element offset.
  std::size_t ensure_buf(int fid, int sz, int tile_stride) {
    std::size_t off = buf_off[fid];
    if (off != kRTNoSlot)
      return off;
    // Align each grid slice to 16 Reals (>= 64B) so every AoS cell stays inside 1 cache line.
    off = (arena_used + 15u) & ~static_cast<std::size_t>(15u);
    const std::size_t need = static_cast<std::size_t>(tile_stride) * static_cast<std::size_t>(sz);
    arena.ensure_capacity(off + need, arena_used);
    std::memset(arena.data() + off, 0, need * sizeof(Real));
    arena_used = off + need;
    buf_off[fid] = off;
    touched_fids.push_back(fid);
    return off;
  }

  // Lazily allocate a zero-initialized byte-per-cell ionization-front mask for
  // flat grid fid in this thread's arena and record fid for end-of-step reduction.
  uint8_t *ensure_ifront(int fid, int sz) {
    std::size_t ioff = ifront_off[fid];
    if (ioff == kRTNoSlot) {
      ioff = ifront_used;
      const std::size_t isz = static_cast<std::size_t>(sz);
      if (ioff + isz > ifront_arena.size()) {
        ifront_arena.resize(std::max(ioff + isz, ifront_arena.size() * 2 + isz));
      }
      std::memset(ifront_arena.data() + ioff, 0, isz);
      ifront_used = ioff + isz;
      ifront_off[fid] = ioff;
      ifront_touched_fids.push_back(fid);
    }
    return ifront_arena.data() + ioff;
  }

  void mark_direct_touch(int fid) {
    if (direct_touched_flag[fid] == 0) {
      direct_touched_flag[fid] = 1;
      direct_touched_fids.push_back(fid);
    }
  }

  void mark_kdiss_touch(int fid) {
    if (kdiss_touched_flag[fid] == 0) {
      kdiss_touched_flag[fid] = 1;
      kdiss_touched_fids.push_back(fid);
    }
  }
};

struct ReduceChunk {
  int fid;
  int c0;
  int c1;
  int contrib_begin;
  int contrib_count;
  Real max_kph;
  int max_idx;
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
  // Precomputed ray-invariant ionizing scales (valid for type in {iHI, iHeI, iHeII}).
  FLOAT tau_scale_d[3] = {0.0, 0.0, 0.0};
  FLOAT col_scale_d[3] = {0.0, 0.0, 0.0};
  Real tau_scale_r[3] = {0.0, 0.0, 0.0};
  Real f1_r = Real(0.0);
  Real ex_r[3] = {0.0, 0.0, 0.0};
  bool safe_f32_tau = false;
};

// Populate code-length-scaled photoionization/dissociation cross sections sigma[0..H2II]
// (cm^2 * LengthUnits) and X-ray secondary-ion yield ratios from ray type and energy (eV).
inline void CalculateCrossSectionSoA(const PhotonRaySlot &ray, FLOAT *sigma, Real LengthUnits,
                                     Real &nSecondaryHII, Real &nSecondaryHeII) {
  for (int i = 0; i <= H2II; i++)
    sigma[i] = FLOAT(0.0);

  if (ray.Type == iHI || ray.Type == iHeI || ray.Type == iHeII) {
    for (int i = 0; i <= ray.Type; i++) {
      if (i == ray.Type)
        sigma[i] = ray.CrossSection * LengthUnits;
      else
        sigma[i] = FindCrossSection(i, ray.Energy) * LengthUnits;
    }
  } else if (ray.Type == LW) {
    sigma[LW] = static_cast<Real>(sigmaH2I_LW) * LengthUnits;
    sigma[H2II] = static_cast<FLOAT>(enzo_rt::ComputeH2IICrossSectionCGS(ray.Energy) * LengthUnits);
  } else if (ray.Type == XRAYS) {
    for (int i = 0; i < 3; i++)
      sigma[i] = FindCrossSection(i, ray.Energy) * LengthUnits;
    nSecondaryHII = ray.Energy / enzo_rt::kEnergyThresholds[iHI];
    nSecondaryHeII = ray.Energy / enzo_rt::kEnergyThresholds[iHeI];
  } else if (ray.Type == IR) {
    sigma[IR] = static_cast<FLOAT>(enzo_rt::ComputeIRCrossSectionCGS(ray.Energy) * LengthUnits);
    sigma[H2II] = static_cast<FLOAT>(enzo_rt::ComputeH2IICrossSectionCGS(ray.Energy) * LengthUnits);
  }
}

// Choose the MPI destination rank for an off-rank photon, steering active rays across
// Tier-2 secondary replicas by HEALPix base cone48 while paused rays target primary.
inline int ResolveRemotePacketDestRank(const PhotonRaySlot &ray, int dst_fid,
                                       const RTGridCtx &dst_ctx, char paused_flag,
                                       const enzo_rt::HealpixRayTable &ray_table) {
  auto &overlay = enzo::rt::RTLoadBalanceOverlay::instance();
  if (paused_flag == FALSE && overlay.has_tier2_replicas() && overlay.ReplicaCount(dst_fid) > 1) {
    if (ray.level >= 2) {
      return overlay.ChooseIncomingReplicaRankByRay(dst_fid, ray.level, ray.ipix, 0,
                                                    /*is_paused=*/false);
    }
    enzo_rt::RayDirData rd;
    ray_table.GetRayDir(ray.level, ray.ipix, rd);
    const int cone48 = enzo::rt::HealpixBaseCone48(rd.dir_vec[0], rd.dir_vec[1], rd.dir_vec[2]);
    return overlay.ChooseIncomingReplicaRank(dst_fid, cone48, /*is_paused=*/false);
  }
  return dst_ctx.proc;
}

// Pack a photon ray crossing into a remote MPI hop packet and append to thr.remote_out;
// force_primary routes Tier-2 replica carry-over rays back to the grid's owner rank.
inline void EmitRemotePacket(ThrRTState &thr, const PhotonRaySlot &ray, int dst_fid,
                             const RTGridCtx &dst_ctx, char paused_flag,
                             const enzo_rt::HealpixRayTable &ray_table,
                             bool force_primary = false) {
  RemotePhotonPacket rp;
  rp.ToProcessor = force_primary
                       ? dst_ctx.proc
                       : ResolveRemotePacketDestRank(ray, dst_fid, dst_ctx, paused_flag, ray_table);
  rp.pkt.PausedPhoton = paused_flag;
  rp.pkt.ToLevel = dst_ctx.level;
  rp.pkt.ToGrid = dst_ctx.grid_num;
  rp.pkt.buffer.pack_from(ray);
  if (paused_flag != FALSE) {
    thr.has_paused_remote = true;
  }
  thr.remote_out.push_back(rp);
}

// Lock-free atomic reservation into the shared next-wavefront SoA queue; any slots
// exceeding next_cap spill into thr.spill_overflow for serial append at the barrier.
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

inline void AddScalarField(Real *dst, int index, Real val, bool no_atomic) {
  if (no_atomic) {
    dst[index] += val;
  } else {
    enzo_rt::DeviceAtomicAdd(&dst[index], val);
  }
}

inline void AddTileOrField(Real *tile_base, std::size_t tile_stride, int slot, Real *dst_field,
                           int tile_idx, int field_idx, Real val, bool use_buf, bool no_atomic) {
  if (use_buf) {
    tile_base[static_cast<std::size_t>(tile_idx) * tile_stride + static_cast<std::size_t>(slot)] +=
        val;
  } else if (no_atomic) {
    dst_field[field_idx] += val;
  } else {
    enzo_rt::DeviceAtomicAdd(&dst_field[field_idx], val);
  }
}

// Accumulate H2II photodissociation rate (code time^-1) into ctx.kdissH2II using either
// cached sigma_h2ii or temperature-dependent lookup when USE_H2II_LOOKUP is enabled.
inline void AccumulateH2IIDissociation(const RTGridCtx &ctx, const PhotonRaySlot &cur_ray,
                                       int index, FLOAT ddr, Real convert_num_dens,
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

// Advance a photon leaving the active grid domain or entering a refined child via either
// single-root-grid periodic wrap (probed by periodic_probe_eps) or FindPhotonNewGrid,
// updating source origin s0, radius, and destination flat ID cur_fid.
inline bool RoutePhotonAtPatchBoundary(const RTGridCtx &ctx, int cindex, const int g_in[3],
                                       const enzo_rt::RayDirData &rd, const Real *DomainWidth,
                                       bool allow_periodic_shortcut, FLOAT periodic_probe_eps,
                                       FLOAT s0[3], PhotonRaySlot &cur_ray, int &cur_fid) {
  grid *cur_grid = ctx.g;
  int g_exit[3] = {g_in[0], g_in[1], g_in[2]};
  grid *MoveToGrid = NULL;
  int DeleteMe = FALSE;

  if (allow_periodic_shortcut) {
    const FLOAT r_probe_s = cur_ray.Radius + periodic_probe_eps;
    FLOAT r_exit[3] = {s0[0] + r_probe_s * rd.u[0], s0[1] + r_probe_s * rd.u[1],
                       s0[2] + r_probe_s * rd.u[2]};
    int c_exit = cindex;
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
  int DeltaLevel = 0;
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

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
// Persistent per-level epoch-keyed device cache for packed SubgridMarkerFlatID arrays.
// Lazy per-grid device cache for SubgridMarkerFlatID arrays.
// Only grids actually entered by photons are scanned and uploaded (instead of all N_grids
// across the hierarchy), while still retaining cached slabs across steps when a level's
// epoch and neighborhood signature are unchanged.
struct SubgridMarkerDeviceCache {
  struct LevelCache {
    std::uint64_t cached_epoch = 0;
    std::uint64_t cached_sig = 0;
    std::uint64_t cached_lvl_hash = 0;
    int cached_ng = -1;
    int cached_base = -1;
    int cached_dev = -1;
    std::vector<std::uint8_t> cached_state;  // enzo_rt::SubgridMarkerState values
    std::vector<const std::int32_t *> d_ptr;
    std::vector<std::pair<void *, std::size_t>> slabs;

    // Free every pooled SubgridMarkerFlatID device slab for this level and reset
    // epoch/signature tracking so the next step lazily rebuilds on demand.
    void Release() noexcept {
      for (const auto &s : slabs) {
        if (s.first != nullptr) {
          enzo::device_pool::free_device_slab(s.first, s.second);
        }
      }
      slabs.clear();
      cached_epoch = 0;
      cached_sig = 0;
      cached_lvl_hash = 0;
      cached_ng = -1;
      cached_base = -1;
      cached_dev = -1;
      cached_state.clear();
      d_ptr.clear();
    }
  };

  LevelCache levels[MAX_DEPTH_OF_HIERARCHY];
  int fid_start[MAX_DEPTH_OF_HIERARCHY] = {};
  int total_grids_cached = 0;
  std::uint64_t step_sig = 0;
  void *h_stage_pinned = nullptr;
  std::size_t h_stage_bytes = 0;
  std::uint64_t h_stage_busy_epoch = 0;

  void *ensure_stage_pinned(std::size_t need_bytes) {
#if defined(ENZO_GPU_GRAPHS)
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

  void Release() noexcept {
#if defined(ENZO_GPU_GRAPHS)
    if (h_stage_busy_epoch != 0u && h_stage_busy_epoch == enzo::graph::current_sync_epoch()) {
      enzo::graph::sync_active_backend_if_dirty();
      h_stage_busy_epoch = 0u;
    }
#endif
    if (h_stage_pinned != nullptr) {
      enzo::device_pool::free_host_slab(h_stage_pinned, h_stage_bytes);
      h_stage_pinned = nullptr;
      h_stage_bytes = 0;
    }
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

  // Compute per-level topology/pointer signatures across grid_ctx and invalidate only
  // levels whose epoch, device ID, or adjacent-level signature changed since last step.
  // Primary local grids own SubgridMarker caching; secondary replicas are skipped.
  void PrepareForStep(const std::vector<RTGridCtx> &grid_ctx, int total_grids, const int *nGrids,
                      int stable_prefix_levels = 0) {
    const int dev = enzo::target::target_device();
    total_grids_cached = total_grids;

    std::uint64_t lvl_hash[MAX_DEPTH_OF_HIERARCHY];
    int cursor = 0;
    // Hash per-level grid pointers, sizes, and ownership bits to detect hierarchy changes.
    // Unchanged coarse prefix levels whose RTGridCtx and SubgridMarker epochs match reuse
    // their cached per-level hash in O(1), avoiding 37k serial pointer hashes per RT step.
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      fid_start[l] = cursor;
      const int ng = nGrids[l];
      const LevelCache &lc = levels[l];
      const std::uint64_t ep =
          enzo_rt::SubgridMarkerLevelEpoch(l).load(std::memory_order_relaxed) + 1ull;
      if (l < stable_prefix_levels && ng > 0 && lc.cached_dev == dev && lc.cached_ng == ng &&
          lc.cached_base == cursor && lc.cached_epoch == ep) {
        lvl_hash[l] = lc.cached_lvl_hash;
        cursor += ng;
        continue;
      }
      std::uint64_t h = mix_u64(0xcbf29ce484222325ull, static_cast<std::uint64_t>(ng));
      h = mix_u64(h, static_cast<std::uint64_t>(cursor));
      for (int k = 0; k < ng; ++k) {
        const RTGridCtx &ctx = grid_ctx[cursor + k];
        const bool sm_owner = ctx.is_local && !ctx.is_secondary_replica;
        h = mix_u64(h, reinterpret_cast<std::uintptr_t>(ctx.g));
        h = mix_u64(h, reinterpret_cast<std::uintptr_t>(ctx.subgrid_marker));
        h = mix_u64(h, static_cast<std::uint64_t>(ctx.size));
        h = mix_u64(h, static_cast<std::uint64_t>((sm_owner ? 1u : 0u) | (ctx.valid ? 2u : 0u)));
      }
      lvl_hash[l] = h;
      cursor += ng;
    }

    // Compare each level's epoch and parent/child signature against the cached state.
    bool invalidated_level[MAX_DEPTH_OF_HIERARCHY] = {};
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      const int ng = nGrids[l];
      LevelCache &lc = levels[l];
      if (ng <= 0) {
        if (!lc.slabs.empty() || !lc.cached_state.empty())
          lc.Release();
        continue;
      }

      const std::uint64_t ep =
          enzo_rt::SubgridMarkerLevelEpoch(l).load(std::memory_order_relaxed) + 1ull;
      std::uint64_t sig = lvl_hash[l];
      if (l > 0)
        sig = mix_u64(sig, lvl_hash[l - 1]);
      if (l + 1 < MAX_DEPTH_OF_HIERARCHY)
        sig = mix_u64(sig, lvl_hash[l + 1]);
      if (total_grids <= 1)
        sig = mix_u64(sig, 1ull);

      if (lc.cached_epoch == ep && lc.cached_sig == sig && lc.cached_dev == dev &&
          static_cast<int>(lc.cached_state.size()) == ng) {
        lc.cached_lvl_hash = lvl_hash[l];
        lc.cached_ng = ng;
        lc.cached_base = fid_start[l];
        continue;
      }

      lc.Release();
      lc.cached_state.assign(static_cast<std::size_t>(ng), enzo_rt::kSubgridMarkerUnknownLazy);
      lc.d_ptr.assign(static_cast<std::size_t>(ng), nullptr);
      lc.cached_epoch = ep;
      lc.cached_sig = sig;
      lc.cached_lvl_hash = lvl_hash[l];
      lc.cached_ng = ng;
      lc.cached_base = fid_start[l];
      lc.cached_dev = dev;
      invalidated_level[l] = true;
    }

    // Eagerly pre-materialize invalidated levels in one parallel scan + async H2D per level,
    // eliminating mid-wavefront CUDA-graph `need_grid` bailouts and host round-trips on both
    // L0 full rebuilds and fine-level L5..Lmax rebuilds.
    if (total_grids > 1) {
      constexpr int kEagerMaxGridsPerLevel = 4096;
      constexpr std::int64_t kEagerMaxCellsPerLevel = 16000000;
      std::vector<int> eager_fids;
      for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
        if (!invalidated_level[l]) {
          continue;
        }
        const int ng = nGrids[l];
        if (ng <= 0 || ng > kEagerMaxGridsPerLevel) {
          continue;
        }
        std::int64_t lvl_cells = 0;
        const int base = fid_start[l];
        for (int k = 0; k < ng; ++k) {
          const RTGridCtx &ctx = grid_ctx[base + k];
          if (ctx.is_local && !ctx.is_secondary_replica && ctx.valid &&
              ctx.subgrid_marker != nullptr) {
            lvl_cells += static_cast<std::int64_t>(ctx.size);
          }
        }
        if (lvl_cells > 0 && lvl_cells <= kEagerMaxCellsPerLevel) {
          for (int k = 0; k < ng; ++k) {
            const RTGridCtx &ctx = grid_ctx[base + k];
            if (ctx.is_local && !ctx.is_secondary_replica && ctx.valid &&
                ctx.subgrid_marker != nullptr) {
              eager_fids.push_back(base + k);
            }
          }
        }
      }
      if (!eager_fids.empty()) {
        EnsureGridsBatch(eager_fids, grid_ctx, nullptr);
      }
    }

    std::uint64_t csig = mix_u64(0x9e3779b97f4a7c15ull, static_cast<std::uint64_t>(total_grids));
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      csig = mix_u64(csig, static_cast<std::uint64_t>(nGrids[l]));
      csig = mix_u64(csig, levels[l].cached_epoch);
      csig = mix_u64(csig, levels[l].cached_sig);
    }
    step_sig = csig;
  }

  // Read-only cache lookup for flat grid fid's SubgridMarkerFlatID device state and
  // slab pointer; returns kSubgridMarkerAllSelf for trivial, remote, or replica grids.
  void LookupGrid(int fid, const RTGridCtx &ctx, std::uint8_t &out_all_self,
                  const std::int32_t *&out_d_ptr) const noexcept {
    if (total_grids_cached <= 1 || !ctx.is_local || ctx.is_secondary_replica || !ctx.valid ||
        ctx.subgrid_marker == nullptr || ctx.level < 0 || ctx.level >= MAX_DEPTH_OF_HIERARCHY) {
      out_all_self = 1;
      out_d_ptr = nullptr;
      return;
    }
    const LevelCache &lc = levels[ctx.level];
    const int k = fid - fid_start[ctx.level];
    if (k < 0 || k >= static_cast<int>(lc.cached_state.size())) {
      out_all_self = enzo_rt::kSubgridMarkerAllSelf;
      out_d_ptr = nullptr;
      return;
    }
    const std::uint8_t st = lc.cached_state[static_cast<std::size_t>(k)];
    out_all_self = st;
    out_d_ptr =
        (st == enzo_rt::kSubgridMarkerHasSlab) ? lc.d_ptr[static_cast<std::size_t>(k)] : nullptr;
  }

  // Coalesced batch materialization for multiple lazily-requested grids: scans self-only grids
  // in parallel across host cores, packs all non-self grids per level into ONE contiguous host
  // staging buffer, and uploads ONE contiguous device slab per level instead of N per-grid H2Ds.
  void EnsureGridsBatch(const std::vector<int> &fids, const std::vector<RTGridCtx> &grid_ctx,
                        enzo_rt::RTDeviceGridCtx *h_dctx_arr) {
    if (fids.empty()) {
      return;
    }
    if (fids.size() == 1u) {
      const int fid = fids[0];
      std::uint8_t st = enzo_rt::kSubgridMarkerAllSelf;
      const std::int32_t *dp = nullptr;
      EnsureGrid(fid, grid_ctx[fid], st, dp);
      if (h_dctx_arr != nullptr) {
        h_dctx_arr[fid].all_self_marker = st;
        h_dctx_arr[fid].d_subgrid_marker = dp;
      }
      return;
    }

    const int nf = static_cast<int>(fids.size());
    std::vector<std::uint8_t> need_slab(static_cast<std::size_t>(nf), 0u);

#ifdef _OPENMP
#pragma omp parallel for if (nf >= 16) schedule(dynamic, 4)
#endif
    for (int i = 0; i < nf; ++i) {
      const int fid = fids[static_cast<std::size_t>(i)];
      const RTGridCtx &ctx = grid_ctx[fid];
      if (total_grids_cached <= 1 || !ctx.is_local || ctx.is_secondary_replica || !ctx.valid ||
          ctx.subgrid_marker == nullptr || ctx.level < 0 || ctx.level >= MAX_DEPTH_OF_HIERARCHY) {
        continue;
      }
      const LevelCache &lc = levels[ctx.level];
      const int k = fid - fid_start[ctx.level];
      if (k < 0 || k >= static_cast<int>(lc.cached_state.size()) ||
          lc.cached_state[static_cast<std::size_t>(k)] != enzo_rt::kSubgridMarkerUnknownLazy) {
        continue;
      }
      grid *const g = ctx.g;
      grid *const *const sm = ctx.subgrid_marker;
      bool self_only = true;
      for (int c = 0; c < ctx.size; ++c) {
        if (sm[c] != g) {
          self_only = false;
          break;
        }
      }
      need_slab[static_cast<std::size_t>(i)] = self_only ? 1u : 2u;
    }

    struct PendingSmUpload {
      int fid = 0;
      int k = 0;
      std::size_t byte_off = 0;
      int size = 0;
    };
    std::vector<PendingSmUpload> by_level[MAX_DEPTH_OF_HIERARCHY];
    std::size_t level_bytes[MAX_DEPTH_OF_HIERARCHY] = {};

    for (int i = 0; i < nf; ++i) {
      const int fid = fids[static_cast<std::size_t>(i)];
      const RTGridCtx &ctx = grid_ctx[fid];
      const std::uint8_t tag = need_slab[static_cast<std::size_t>(i)];
      if (tag == 0u) {
        if (h_dctx_arr != nullptr) {
          LookupGrid(fid, ctx, h_dctx_arr[fid].all_self_marker, h_dctx_arr[fid].d_subgrid_marker);
        }
        continue;
      }
      LevelCache &lc = levels[ctx.level];
      const int k = fid - fid_start[ctx.level];
      if (tag == 1u) {
        lc.cached_state[static_cast<std::size_t>(k)] = enzo_rt::kSubgridMarkerAllSelf;
        lc.d_ptr[static_cast<std::size_t>(k)] = nullptr;
        if (h_dctx_arr != nullptr) {
          h_dctx_arr[fid].all_self_marker = enzo_rt::kSubgridMarkerAllSelf;
          h_dctx_arr[fid].d_subgrid_marker = nullptr;
        }
      } else {
        const std::size_t off = enzo::staging::align128(level_bytes[ctx.level]);
        by_level[ctx.level].push_back(PendingSmUpload{fid, k, off, ctx.size});
        level_bytes[ctx.level] = off + static_cast<std::size_t>(ctx.size) * sizeof(std::int32_t);
      }
    }

    struct StagedSmLevel {
      int level = 0;
      void *h_ptr = nullptr;
      void *d_slab = nullptr;
      std::size_t total_bytes = 0;
    };
    StagedSmLevel staged[MAX_DEPTH_OF_HIERARCHY];
    int n_staged = 0;
    std::size_t sum_stage_bytes = 0;
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      if (!by_level[l].empty()) {
        sum_stage_bytes =
            enzo::staging::align128(sum_stage_bytes) + enzo::staging::align128(level_bytes[l]);
      }
    }
    char *const h_stage_base = (sum_stage_bytes > 0u)
                                   ? static_cast<char *>(ensure_stage_pinned(sum_stage_bytes))
                                   : nullptr;
    std::size_t stage_cursor = 0;

    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      const auto &items = by_level[l];
      if (items.empty()) {
        continue;
      }
      const std::size_t total_bytes = enzo::staging::align128(level_bytes[l]);
      const std::size_t cur_off = enzo::staging::align128(stage_cursor);
      stage_cursor = cur_off + total_bytes;
      char *const h_slab =
          (h_stage_base != nullptr)
              ? (h_stage_base + cur_off)
              : static_cast<char *>(enzo::device_pool::alloc_host_slab(total_bytes));
      const int ni = static_cast<int>(items.size());
#ifdef _OPENMP
#pragma omp parallel for if (ni >= 8) schedule(dynamic, 4)
#endif
      for (int ii = 0; ii < ni; ++ii) {
        const PendingSmUpload &it = items[static_cast<std::size_t>(ii)];
        grid *const *const sm = grid_ctx[it.fid].subgrid_marker;
        auto *dst = reinterpret_cast<std::int32_t *>(h_slab + it.byte_off);
        grid *prev_g = nullptr;
        std::int32_t prev_fid = -1;
        for (int c = 0; c < it.size; ++c) {
          grid *cur_g = sm[c];
          if (cur_g != prev_g) {
            prev_g = cur_g;
            prev_fid =
                (cur_g != nullptr) ? static_cast<std::int32_t>(cur_g->GetRTGridFlatID()) : -1;
          }
          dst[c] = prev_fid;
        }
      }
      void *d_slab = enzo::device_pool::alloc_device_slab(total_bytes);
      staged[n_staged++] = StagedSmLevel{l, h_slab, d_slab, total_bytes};
      LevelCache &lc = levels[l];
      lc.slabs.emplace_back(d_slab, total_bytes);
      auto *d_base = static_cast<char *>(d_slab);
      for (const PendingSmUpload &it : items) {
        const auto *d_typed = reinterpret_cast<const std::int32_t *>(d_base + it.byte_off);
        lc.cached_state[static_cast<std::size_t>(it.k)] = enzo_rt::kSubgridMarkerHasSlab;
        lc.d_ptr[static_cast<std::size_t>(it.k)] = d_typed;
        if (h_dctx_arr != nullptr) {
          h_dctx_arr[it.fid].all_self_marker = enzo_rt::kSubgridMarkerHasSlab;
          h_dctx_arr[it.fid].d_subgrid_marker = d_typed;
        }
      }
    }
    if (n_staged > 0) {
      bool uploaded_async = false;
#if defined(ENZO_GPU_GRAPHS)
      if (h_stage_base != nullptr && enzo::graph::async_pipeline_enabled()) {
        auto *be = enzo::graph::active_backend();
        if (be != nullptr && be->is_available()) {
          bool ok_all = true;
          for (int si = 0; si < n_staged && ok_all; ++si) {
            ok_all =
                be->memcpy_h2d_async(staged[si].d_slab, staged[si].h_ptr, staged[si].total_bytes);
          }
          if (ok_all) {
            h_stage_busy_epoch = enzo::graph::current_sync_epoch();
            uploaded_async = true;
          } else {
            be->sync();
          }
        }
      }
#endif
      if (!uploaded_async) {
        {
          enzo::device_pool::ScopedBatchH2D batch_sm;
          for (int si = 0; si < n_staged; ++si) {
            enzo::device_pool::memcpy_h2d(staged[si].d_slab, staged[si].h_ptr,
                                          staged[si].total_bytes, staged[si].level,
                                          enzo::target::FieldGroupIndex::kRtFields);
          }
        }
        if (h_stage_base == nullptr) {
          for (int si = 0; si < n_staged; ++si) {
            enzo::device_pool::free_host_slab(staged[si].h_ptr, staged[si].total_bytes);
          }
        }
      }
    }
  }

  // Lazily scan flat grid fid's host SubgridMarker array on first photon entry; marks
  // self-only grids without allocating VRAM, otherwise packs int32 flat IDs into a
  // staging buffer and uploads once to a persistent device-pool slab.
  void EnsureGrid(int fid, const RTGridCtx &ctx, std::uint8_t &out_all_self,
                  const std::int32_t *&out_d_ptr) {
    if (total_grids_cached <= 1 || !ctx.is_local || ctx.is_secondary_replica || !ctx.valid ||
        ctx.subgrid_marker == nullptr || ctx.level < 0 || ctx.level >= MAX_DEPTH_OF_HIERARCHY) {
      out_all_self = enzo_rt::kSubgridMarkerAllSelf;
      out_d_ptr = nullptr;
      return;
    }
    LevelCache &lc = levels[ctx.level];
    const int k = fid - fid_start[ctx.level];
    if (k < 0 || k >= static_cast<int>(lc.cached_state.size())) {
      out_all_self = enzo_rt::kSubgridMarkerAllSelf;
      out_d_ptr = nullptr;
      return;
    }
    if (lc.cached_state[static_cast<std::size_t>(k)] == enzo_rt::kSubgridMarkerAllSelf) {
      out_all_self = enzo_rt::kSubgridMarkerAllSelf;
      out_d_ptr = nullptr;
      return;
    }
    if (lc.cached_state[static_cast<std::size_t>(k)] == enzo_rt::kSubgridMarkerHasSlab) {
      out_all_self = enzo_rt::kSubgridMarkerHasSlab;
      out_d_ptr = lc.d_ptr[static_cast<std::size_t>(k)];
      return;
    }

    // First-touch host scan: skip VRAM allocation if no cell points to a child grid.
    grid *const g = ctx.g;
    grid *const *const sm = ctx.subgrid_marker;
    bool self_only = true;
    for (int c = 0; c < ctx.size; ++c) {
      if (sm[c] != g) {
        self_only = false;
        break;
      }
    }
    if (self_only) {
      lc.cached_state[static_cast<std::size_t>(k)] = enzo_rt::kSubgridMarkerAllSelf;
      lc.d_ptr[static_cast<std::size_t>(k)] = nullptr;
      out_all_self = enzo_rt::kSubgridMarkerAllSelf;
      out_d_ptr = nullptr;
      return;
    }

    // Pack int32 flat IDs into a pooled pinned host buffer and upload once to VRAM
    // (avoids allocating and discarding a duplicate unused StagingPack GPU slab per grid).
    const std::size_t bytes = static_cast<std::size_t>(ctx.size) * sizeof(std::int32_t);
    auto *dst = static_cast<std::int32_t *>(enzo::device_pool::alloc_host_slab(bytes));
    for (int c = 0; c < ctx.size; ++c) {
      dst[c] = (sm[c] != nullptr) ? static_cast<std::int32_t>(sm[c]->GetRTGridFlatID()) : -1;
    }
    void *d_ptr_raw = enzo::device_pool::alloc_device_slab(bytes);
    enzo::device_pool::memcpy_h2d(d_ptr_raw, dst, bytes, ctx.level,
                                  enzo::target::FieldGroupIndex::kRtFields);
    enzo::device_pool::free_host_slab(dst, bytes);
    lc.slabs.emplace_back(d_ptr_raw, bytes);
    const auto *d_typed = reinterpret_cast<const std::int32_t *>(d_ptr_raw);
    lc.cached_state[static_cast<std::size_t>(k)] = enzo_rt::kSubgridMarkerHasSlab;
    lc.d_ptr[static_cast<std::size_t>(k)] = d_typed;
    out_all_self = enzo_rt::kSubgridMarkerHasSlab;
    out_d_ptr = d_typed;
  }
};
#endif  // defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)

double g_last_rt_walk_compute_sec = 0.0;

#ifdef USE_MPI
// Drains all active in-flight MPI packets across all ranks (`ConsensusStatus::kDone` when zero
// active rays and zero unreceived packets remain anywhere in `MPI_COMM_WORLD`).
// Non-rank-local / cross-rank paused rays wait for this global active-ray consensus before
// advancing the global frontier so no parent `SuperSource` node ever flushes ahead of an in-flight
// off-rank child ray!
template <typename UnpackFn, typename ActiveCountFn>
bool drain_async_rt_active_rays(enzo::mpi::PhotonAsyncSession &session,
                                const std::vector<RemotePhotonPacket> &outgoing_remote,
                                std::int32_t &any_err, UnpackFn &&unpack_pkt,
                                ActiveCountFn &&active_count, std::size_t min_coalesce_batch = 0) {
  auto coalesce_small_batch = [&]() {
    if (min_coalesce_batch == 0 || any_err != 0) {
      return;
    }
    std::size_t cnt = active_count();
    if (cnt == 0 || cnt >= min_coalesce_batch) {
      return;
    }
    const double t_start = enzo_omp::profile_wtime();
    const double max_wait = session.using_shm_ring() ? 6.0e-5 : 1.0e-4;
    const double idle_wait = session.using_shm_ring() ? 2.0e-5 : 4.0e-5;
    int idle_polls = 0;
    while (cnt < min_coalesce_batch && idle_polls < 64) {
      session.reap_sends();
      const std::size_t got = session.poll_incoming(unpack_pkt);
      cnt = active_count();
      if (got > 0) {
        idle_polls = 0;
      } else {
        ++idle_polls;
        if (session.active_send_count() == 0 && (enzo_omp::profile_wtime() - t_start) > idle_wait) {
          break;
        }
#if defined(__x86_64__) || defined(_M_X64)
        __builtin_ia32_pause();
#endif
      }
      if ((enzo_omp::profile_wtime() - t_start) > max_wait) {
        break;
      }
    }
  };

  // Post outgoing packets, poll arrivals, and enter NBX consensus once local queue drains.
  if (any_err == 0 && !outgoing_remote.empty()) {
    session.post_outgoing(outgoing_remote);
  }
  session.poll_incoming(unpack_pkt);
  if (any_err == 0 && active_count() > 0) {
    coalesce_small_batch();
    return false;
  }
  for (;;) {
    const bool has_work = (any_err == 0) && (active_count() > 0);
    const auto cs = session.step_consensus(has_work, any_err != 0 ? 1 : 0, unpack_pkt);
    if (cs == enzo::mpi::ConsensusStatus::kDone) {
      return true;
    }
    if (cs == enzo::mpi::ConsensusStatus::kError) {
      any_err = 1;
      return true;
    }
    if (any_err == 0 && active_count() > 0) {
      coalesce_small_batch();
      return false;
    }
#if defined(__x86_64__) || defined(_M_X64)
    __builtin_ia32_pause();
#endif
  }
}
#endif  // USE_MPI

}  // namespace

double grid::GetLastRTWalkComputeSec() noexcept {
  return g_last_rt_walk_compute_sec;
}

namespace enzo::rt {
bool g_last_moray_step_ionizing_only = false;
}  // namespace enzo::rt

namespace {

// Step-invariant units, flattened global grid descriptors, overlay handles, and
// persistent wavefront queues shared across Moray transport phase helpers.
struct MorayTransportStepCtx {
  HierarchyEntry ***Grids = nullptr;
  const int *nGrids = nullptr;
  int nGrids0 = 0;
  int eff_stack_limit = 64;
  int total_grids = 0;
  int rt_max_t = 1;

  // Step-invariant physical units and transport limits (code units unless noted).
  Real DensityUnits = Real(1.0);
  Real LengthUnits = Real(1.0);
  Real VelocityUnits = Real(1.0);
  Real LightSpeed = Real(1.0);
  Real c_inv = Real(1.0);
  FLOAT TransportEndTime = FLOAT(0.0);
  FLOAT WalkEndTime = FLOAT(0.0);
  Real RaysPerCell = Real(1.0);
  Real ConvertToProperNumberDensity = Real(1.0);
  FLOAT SplitWithinRadius = enzo_rt::HugeRayDist();
  Real DomainWidth[MAX_DIMENSION] = {};
  double rp_unit_denom = 1.0;
  Real level_min_flux[MAX_DEPTH_OF_HIERARCHY] = {};

  // Feature flags and sparse tile accumulator slot layout.
  bool track_ifront = false;
  bool fuv_ray_active = false;
  bool use_live_dust = false;
  enzo::dust::CoupledDustDerived dust_derived{};
  double fuv_code_factor = 0.0;
  Real h_mass_frac = Real(0.76);
  int n_acc = 4;
  int tile_stride = 4;
  int rpres_slot = -1;
  int kdiss_slot = -1;
  int fuv_slot = -1;

  // Precomputed HEALPix table, SuperSource clustering table, and Tier-2 overlay.
  enzo_rt::HealpixRayTable *ray_table = nullptr;
  enzo_rt::SuperSourceTable fallback_ss_table;
  const enzo_rt::SuperSourceTable *ss_table = nullptr;
  bool using_cached_ss_mgr = false;
  std::int32_t ss_count = 0;
  std::vector<std::uint8_t> sid_tainted_remote;
  enzo::rt::RTLoadBalanceOverlay *rt_overlay = nullptr;
  bool overlay_active = false;

  // Flattened global grid contexts and persistent transport queues/thread states.
  std::vector<RTGridCtx> grid_ctx;
  std::vector<int> local_fids;
  std::vector<int> local_valid_fids;
  int stable_prefix_levels = 0;
  int stable_prefix_grids = 0;
  PhotonPackageSoA *queue_a = nullptr;
  PhotonPackageSoA *queue_b = nullptr;
  std::vector<ThrRTState> *thr_states = nullptr;

  // Per-step MPI, paused-grid, and error state.
  std::vector<int> grids_with_paused;
  std::vector<std::uint8_t> paused_grid_seen;
  std::vector<RemotePhotonPacket> outgoing_remote;
  std::int32_t any_err = 0;

  // Persistent CPU tile-reduction scratch buffers (avoid per-substep heap churn).
  std::vector<int> red_all_touched_fids;
  std::vector<std::uint8_t> red_touched_seen;
  std::vector<int> red_contrib_threads;
  std::vector<std::uint8_t> red_sec_ray_touched;
  std::vector<std::uint8_t> red_sec_kdiss_touched;
  std::vector<std::uint8_t> red_primary_ifront_masks;
  std::vector<int> red_primary_ifront_offsets;
  std::vector<int> red_ifront_fids;
  std::vector<std::uint8_t> red_ifront_seen;
  std::vector<int> red_ifront_contrib_threads;

  // Mark a SuperSource node and its ancestor chain as tainted by an off-rank ray
  // so eager rank-local wavefront flushes never fire ahead of remote children.
  void taint_remote_super_source(std::int32_t sid) noexcept {
    int guard = 0;
    while (sid >= 0 && sid < ss_count && ++guard <= ss_count) {
      if (sid_tainted_remote[static_cast<std::size_t>(sid)] != 0) {
        break;
      }
      sid_tainted_remote[static_cast<std::size_t>(sid)] = 1;
      sid = ss_table->ParentID[static_cast<std::size_t>(sid)];
    }
  }

  // Record a flat grid ID once in `grids_with_paused` for deferred paused-ray draining.
  void record_paused_grid(int fid) {
    if (paused_grid_seen[static_cast<std::size_t>(fid)] == 0) {
      paused_grid_seen[static_cast<std::size_t>(fid)] = 1;
      grids_with_paused.push_back(fid);
    }
  }
};

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
// Device-resident metadata, staging packs, and optional pooled slabs for one GPU Moray
// transport step. Non-movable because `StagingPack` owns RAII pinned/device buffers.
struct MorayGpuTransportState {
  std::vector<std::uint8_t> grid_dev_ready;
  SubgridMarkerDeviceCache *sm_cache = nullptr;

  enzo_rt::MorayStepParams prm{};
  void *d_ss_slab = nullptr;
  std::size_t ss_slab_bytes = 0;

  std::size_t ifront_total_bytes = 0;
  std::size_t aux_temp_bytes = 0;
  void *d_ifront_slab = nullptr;
  bool ifront_is_persistent = false;
  bool *ifront_dirty_flag = nullptr;
  void *d_aux_temp_slab = nullptr;

  std::vector<enzo_rt::RTDeviceGridCtx> h_dctx;

  enzo::staging::StagingPack meta_pack;
  enzo::staging::Slice<enzo_rt::RTDeviceGridCtx> sl_dctx{};
  enzo_rt::MorayStepParams *d_prm = nullptr;
  enzo_rt::RTDeviceGridCtx *d_grid_ctx = nullptr;
  enzo_rt::RTDeviceGridCtx *h_dctx_pinned_cache = nullptr;
  bool using_cached_dctx = false;
  bool track_ray_seg = true;

  enzo::staging::StagingPack ctrl_pack;
  enzo::staging::Slice<std::int32_t> sl_cnt{};
  enzo::staging::Slice<unsigned long long> sl_rseg{};
  enzo::staging::Slice<std::uint8_t> sl_gt{};
  enzo::staging::Slice<std::uint8_t> sl_kt{};
  enzo::staging::Slice<std::uint8_t> sl_need{};
  enzo::staging::Slice<std::int32_t> sl_ss_hist{};
  std::int32_t *d_counters = nullptr;
  unsigned long long *d_grid_ray_seg = nullptr;
  std::uint8_t *d_grid_touched = nullptr;
  std::uint8_t *d_kdiss_touched = nullptr;
  std::uint8_t *d_need_grid = nullptr;
  std::int32_t *d_ss_hist = nullptr;
  std::int32_t *h_cnt_pinned = nullptr;
  std::uint8_t *h_need_pinned = nullptr;
  std::int32_t *h_ss_hist_pinned = nullptr;

  // Release optional temporary pooled device slabs; persistent Moray queues stay live.
  void release_temp_slabs() noexcept {
    if (d_aux_temp_slab != nullptr) {
      enzo::device_pool::free_device_slab(d_aux_temp_slab, aux_temp_bytes);
      d_aux_temp_slab = nullptr;
      aux_temp_bytes = 0;
    }
    if (d_ifront_slab != nullptr) {
      if (!ifront_is_persistent) {
        enzo::device_pool::free_device_slab(d_ifront_slab, ifront_total_bytes);
      }
      d_ifront_slab = nullptr;
      ifront_total_bytes = 0;
      ifront_is_persistent = false;
      ifront_dirty_flag = nullptr;
    }
    if (d_ss_slab != nullptr) {
      enzo::device_pool::free_device_slab(d_ss_slab, ss_slab_bytes);
      d_ss_slab = nullptr;
      ss_slab_bytes = 0;
    }
  }

  ~MorayGpuTransportState() { release_temp_slabs(); }
};
#endif  // defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)

// CPU wavefront paused-ray queue, O(M) hash merger, histograms, and walk timer.
struct MorayCpuTransportState {
  PhotonPackageSoA *paused_q = nullptr;
  enzo::rt::FlatMergeHashTable rank_merger;
  std::vector<std::int32_t> paused_hist;
  std::vector<std::int32_t> active_hist;
  std::vector<std::uint8_t> ready_sid_mask;
#ifdef USE_MPI
  enzo::mpi::PhotonAsyncSession *async_session = nullptr;
#endif
  double walk_compute_sec = 0.0;
};

}  // namespace

namespace enzo::rt {

// Friend access struct declared in `Grid.h` grouping cold-boundary phase helpers for
// `grid::EvolvePhotonsSoADDA` with private `grid` access and no inner-loop call overhead.
struct MorayTransportPhaseAccess {
  // Synchronize `NumberOfPhotonPackages` on all local primary (non-secondary-replica)
  // grids after transport and Tier-2 replica fan-in complete.
  static void SyncPrimaryGridPhotonCounts(const MorayTransportStepCtx &step) noexcept {
    const int nloc = static_cast<int>(step.local_fids.size());
#ifdef _OPENMP
#pragma omp parallel for if (nloc >= 256) schedule(static)
#endif
    for (int i = 0; i < nloc; ++i) {
      const int fid = step.local_fids[static_cast<std::size_t>(i)];
      const RTGridCtx &ctx = step.grid_ctx[fid];
      if (!ctx.is_secondary_replica) {
        grid *g = ctx.g;
        g->NumberOfPhotonPackages =
            static_cast<int>(g->PhotonPackages.size() + g->FinishedPhotonPackages.size());
      }
    }
  }

  // Drain all MPI-received paused rays stored on local grids into `dst_q`, stamping
  // each ray's `GridFlatID` and resetting `paused_grid_seen` flags.
  static void DrainPausedGridsToSoA(MorayTransportStepCtx &step, PhotonPackageSoA &dst_q) {
    for (int fid : step.grids_with_paused) {
      step.paused_grid_seen[static_cast<std::size_t>(fid)] = 0;
      PhotonPackageSoA &gpau = step.grid_ctx[fid].g->PausedPhotonPackages;
      const std::size_t np = gpau.size();
      for (std::size_t i = 0; i < np; ++i) {
        PhotonRaySlot slot = gpau.load_slot(i);
        slot.GridFlatID = static_cast<std::int32_t>(fid);
        dst_q.append(slot);
      }
      gpau.clear();
    }
    step.grids_with_paused.clear();
  }

#ifdef USE_MPI
  // Unpack one asynchronously received MPI photon packet into the active queue or the
  // destination grid's `PausedPhotonPackages` queue, tracking touched paused grids.
  static void UnpackAsyncRemotePacket(MorayTransportStepCtx &step, const GroupPhotonList &gp) {
    enzo::mpi::unpack_remote_photon_packet(
        gp, step.Grids, step.nGrids, MyProcessorNumber, RadiativeTransferSourceClustering != FALSE,
        /*warn_invalid=*/false, *step.queue_a, [&](int dfid) { step.record_paused_grid(dfid); });
  }
#endif

  // Purpose:
  //   Phase 1 of `grid::EvolvePhotonsSoADDA`: initialize step-invariant physical units,
  //   flux floors, HEALPix lookup/split tables, SuperSource clustering table, flattened
  //   global `RTGridCtx[]` metadata, per-thread scratch states, and the initial active
  //   SoA photon queue gathered from local grids.
  //
  // Algorithm Steps:
  //   Step 1: Compute CGS/code unit conversions, light speed, and transport end times.
  //   Step 2: Ensure HEALPix tables and SuperSourceTable (reusing cached manager state
  //           when valid) and seed `sid_tainted_remote` for non-local source nodes.
  //   Step 3: Compute per-level `MinimumPhotonFlux` and accumulator slot layout.
  //   Step 4: Flatten all global grids (local, remote, secondary replicas) and populate
  //           geometry and baryon/RT field pointers in parallel across OpenMP threads.
  //   Step 5: Prepare per-thread scratch arenas and gather initial local photon packages.
  //
  // Preconditions & Invariants:
  //   Geometry and `dx0` are populated for ALL global grids so coarse-fine paused-ray
  //   regridding always resolves `dst_dx0`. Returns false when `total_grids == 0`.
  static bool BuildGlobalMorayGridContexts(MorayTransportStepCtx &step, int local_stack_limit) {
    HierarchyEntry ***Grids = step.Grids;
    const int *nGrids = step.nGrids;
    const int nGrids0 = nGrids[0];
    step.nGrids0 = nGrids0;

    // Step 1: Step-invariant physical units and transport limits.
    Real LengthUnits, TimeUnits, TemperatureUnits, VelocityUnits, DensityUnits;
    if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                 PhotonTime) == FAIL) {
      ENZO_FAIL("Error in GetUnits.\n");
    }
    const double len_u = static_cast<double>(LengthUnits);
    const double len_u3 = len_u * len_u * len_u;
    const double MassUnits = static_cast<double>(DensityUnits) * len_u3;
    const double RT_Units = static_cast<double>(TimeUnits) / len_u3;
    for (int dim = 0; dim < MAX_DIMENSION; dim++)
      step.DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
    const Real LightSpeed = RadiativeTransferPropagationSpeedFraction * (clight / VelocityUnits);
    const Real c_inv = Real(1.0) / LightSpeed;
    const FLOAT MaxRayLengthCode =
        enzo_rt::ComputeMaxRayLengthCode(RadiativeTransferRayMaximumLength, step.DomainWidth);
    const Real LightCrossingTime = static_cast<Real>(MaxRayLengthCode) * (VelocityUnits) /
                                   (clight * RadiativeTransferPropagationSpeedFraction);
    const FLOAT TransportEndTime = RadiativeTransferAdaptiveTimestep
                                       ? (PhotonTime + LightCrossingTime)
                                       : (PhotonTime + dtPhoton - enzo::coord_epsilon);
    const FLOAT WalkEndTime = RadiativeTransferAdaptiveTimestep ? (PhotonTime + LightCrossingTime)
                                                                : (PhotonTime + dtPhoton);
    const Real RaysPerCell = RadiativeTransferRaysPerCell;
    const Real ConvertToProperNumberDensity = DensityUnits / mh;
    const FLOAT SplitWithinRadius =
        (RadiativeTransferSplitPhotonRadius > 0)
            ? RadiativeTransferSplitPhotonRadius * (kpc_cm / LengthUnits)
            : enzo_rt::HugeRayDist();

    step.DensityUnits = DensityUnits;
    step.LengthUnits = LengthUnits;
    step.VelocityUnits = VelocityUnits;
    step.LightSpeed = LightSpeed;
    step.c_inv = c_inv;
    step.TransportEndTime = TransportEndTime;
    step.WalkEndTime = WalkEndTime;
    step.RaysPerCell = RaysPerCell;
    step.ConvertToProperNumberDensity = ConvertToProperNumberDensity;
    step.SplitWithinRadius = SplitWithinRadius;
    step.rp_unit_denom =
        static_cast<double>(DensityUnits) * static_cast<double>(VelocityUnits) * clight;

    // Step 2: Ensure precomputed HEALPix tables and SuperSourceTable are ready.
    enzo_rt::HealpixRayTable &ray_table = enzo_rt::HealpixRayTable::Instance();
    ray_table.EnsureBuilt(RaysPerCell);
    step.ray_table = &ray_table;

    // Reuse substep-cached flat SuperSourceTable when owned by SuperSourceManager.
    const enzo_rt::SuperSourceTable *ss_table_ptr = &step.fallback_ss_table;
    bool using_cached_ss_mgr = false;
    if (RadiativeTransferSourceClustering) {
      auto &ss_mgr = enzo::rt::SuperSourceManager::instance();
      if (SourceClusteringTree != NULL && ss_mgr.valid() &&
          ss_mgr.OwnsTreePointer(SourceClusteringTree)) {
        ss_table_ptr = &ss_mgr.current_table();
        using_cached_ss_mgr = true;
      } else {
        step.fallback_ss_table.Build(SourceClusteringTree);
      }
    }
    const enzo_rt::SuperSourceTable &ss_table = *ss_table_ptr;
    const std::int32_t ss_count = ss_table.Count();
    step.ss_table = ss_table_ptr;
    step.using_cached_ss_mgr = using_cached_ss_mgr;
    step.ss_count = ss_count;
    step.sid_tainted_remote.assign(static_cast<std::size_t>(std::max(0, ss_count)), 0);
    for (std::int32_t sid = 0; sid < ss_count; ++sid) {
      if (static_cast<std::size_t>(sid) >= ss_table.IsRankLocal.size() ||
          ss_table.IsRankLocal[static_cast<std::size_t>(sid)] == 0) {
        step.sid_tainted_remote[static_cast<std::size_t>(sid)] = 1;
      }
    }

    // Resolve local micro-stack limit (0 = pure GPU ping-pong wavefront mode).
    int eff_stack_limit = local_stack_limit;
    if (eff_stack_limit < 0) {
      const char *wf_env = std::getenv("ENZO_RT_WAVEFRONT");
      eff_stack_limit =
          (wf_env != nullptr && wf_env[0] == '1') ? 0 : ((enzo_omp::max_threads() > 1) ? 12 : 64);
    }
    step.eff_stack_limit = eff_stack_limit;

    // Step 3: Precompute MinimumPhotonFlux per AMR level and accumulator slot layout.
    const double alphaB = 2.6e-13;
    int gmethod = INT_UNDEFINED;
    for (int i = 0; i < MAX_FLAGGING_METHODS; i++)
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
    for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++) {
      Real mf = (gmethod == INT_UNDEFINED)
                    ? enzo::pow(TopGridDx[0], 3) * enzo::pow(RefineBy, lvl)
                    : MinimumMassForRefinement[gmethod] *
                          enzo::pow(RefineBy, lvl * MinimumMassForRefinementLevelExponent[gmethod]);
      level_min_flux[lvl] = mf * flux_scale;
      step.level_min_flux[lvl] = level_min_flux[lvl];
    }

    // Step 4: Flatten all global grids (local + remote) and precompute RTGridCtx once.
    int total_grids = 0;
    for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++)
      total_grids += nGrids[lvl];
    step.total_grids = total_grids;
    if (total_grids == 0)
      return false;

    // Configure sparse tile accumulator slot offsets and bind Tier-2 load-balance overlay.
    const int rt_max_t = enzo_omp::max_threads();
    const bool track_ifront = (RadiativeTransferHIIRestrictedTimestep != FALSE);
    const bool buf_kdiss = (MultiSpecies > 1 && RadiativeTransferOpticallyThinH2 == FALSE);
    const bool fuv_ray_active = enzo::rt::IsRayTracedFUVActive();
    const double fuv_code_factor =
        fuv_ray_active ? enzo::pe::FUVPhotonEnergyToCodeFactor(static_cast<double>(DensityUnits),
                                                               static_cast<double>(VelocityUnits))
                       : 0.0;
    const Real h_mass_frac = (CoolData.HydrogenFractionByMass > Real(0.0))
                                 ? CoolData.HydrogenFractionByMass
                                 : Real(0.76);
    int n_acc = 4;
    const int rpres_slot = RadiationPressure ? n_acc : -1;
    if (RadiationPressure)
      n_acc += 3;
    const int kdiss_slot = buf_kdiss ? n_acc : -1;
    if (buf_kdiss)
      n_acc += 1;
    const int fuv_slot = fuv_ray_active ? n_acc : -1;
    if (fuv_ray_active)
      n_acc += 1;

    step.rt_max_t = rt_max_t;
    step.track_ifront = track_ifront;
    step.fuv_ray_active = fuv_ray_active;
    step.use_live_dust = (fuv_ray_active && enzo::dust::IsCoupledDustEnabled());
    if (step.use_live_dust) {
      step.dust_derived = enzo::dust::MakeCoupledDustDerived(enzo::dust::GlobalCoupledDustParams());
    }
    step.fuv_code_factor = fuv_code_factor;
    step.h_mass_frac = h_mass_frac;
    step.n_acc = n_acc;
    step.tile_stride = (n_acc <= 4) ? 4 : ((n_acc <= 8) ? 8 : n_acc);
    step.rpres_slot = rpres_slot;
    step.kdiss_slot = kdiss_slot;
    step.fuv_slot = fuv_slot;

    auto &rt_overlay = enzo::rt::RTLoadBalanceOverlay::instance();
    const bool overlay_active = rt_overlay.is_active();
    step.rt_overlay = &rt_overlay;
    step.overlay_active = overlay_active;

    // Flatten hierarchy pointers to contiguous flat IDs and flag local/secondary replicas.
    const double t_rt_ctx0 = enzo_omp::profile_enabled() ? enzo_omp::profile_wtime() : 0.0;
    const bool need_all_geom = enzo::target::gpu_active();
    std::vector<RTGridCtx> &grid_ctx = step.grid_ctx;
    if (static_cast<int>(grid_ctx.size()) < total_grids) {
      grid_ctx.resize(static_cast<std::size_t>(total_grids));
    }
    step.stable_prefix_levels = 0;
    step.stable_prefix_grids = 0;
    {
      int level_base[MAX_DEPTH_OF_HIERARCHY] = {};
      int fid_cursor = 0;
      for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++) {
        level_base[lvl] = fid_cursor;
        fid_cursor += nGrids[lvl];
      }
      const bool all_local_single_rank = (NumberOfProcessors == 1 && !overlay_active);

      // Persistent per-level host RTGridCtx cache for GPU transport (single- and multi-rank
      // whenever ATPHR overlay is inactive): unchanged coarse prefix levels (typically
      // L0..L7 = >99% of grids) retain their geometry, ownership, field indices, and
      // SubgridMarker pointers in O(1) across consecutive RT substeps.
      struct HostRTLevelMeta {
        int ng = -1;
        int base = -1;
        std::uint64_t topo_ep = 0u;
        std::uint64_t store_ep = 0u;
        std::uint64_t sm_ep = 0u;
        grid *head_grid = nullptr;
        std::uint64_t head_inst = 0u;
        int head_proc = -1;
        int head_pstore_idx = -1;
        grid *tail_grid = nullptr;
        std::uint64_t tail_inst = 0u;
        int tail_proc = -1;
        int tail_pstore_idx = -1;
        int local_prefix_end = 0;
        int valid_prefix_end = 0;
        bool valid = false;
      };
      struct HostRTCtxCache {
        std::uint64_t cfg_sig = 0u;
        HostRTLevelMeta lvls[MAX_DEPTH_OF_HIERARCHY];
      };
      static HostRTCtxCache s_hctx_cache;

      const auto &pstore_m = enzo::particles::RankParticleStore::instance();
      const bool can_cache_host = (!overlay_active && need_all_geom && pstore_m.is_initialized() &&
                                   RadiativeTransferTraceSpectrum == FALSE);
      std::uint64_t cur_cfg_sig = static_cast<std::uint64_t>(MultiSpecies) + 1u;
      cur_cfg_sig = (cur_cfg_sig << 4) ^ static_cast<std::uint64_t>(fuv_ray_active ? 1u : 0u);
      cur_cfg_sig = (cur_cfg_sig << 4) ^ static_cast<std::uint64_t>(RadiationPressure != 0);
      cur_cfg_sig =
          (cur_cfg_sig << 4) ^ static_cast<std::uint64_t>(RadiativeTransferOutputRaySegments != 0);
      cur_cfg_sig = (cur_cfg_sig << 4) ^ static_cast<std::uint64_t>(RadiativeTransferH2ShieldType);
      cur_cfg_sig =
          (cur_cfg_sig << 4) ^ static_cast<std::uint64_t>(RadiationXRayComptonHeating != 0);

      int first_changed_lvl = 0;
      if (can_cache_host && s_hctx_cache.cfg_sig == cur_cfg_sig) {
        first_changed_lvl = MAX_DEPTH_OF_HIERARCHY;
        for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
          const int nl = nGrids[lvl];
          const HostRTLevelMeta &m = s_hctx_cache.lvls[lvl];
          if (nl == 0) {
            if (!m.valid || m.ng != 0 || m.base != level_base[lvl]) {
              first_changed_lvl = lvl;
              break;
            }
            continue;
          }
          grid *hg = Grids[lvl][0]->GridData;
          grid *tg = Grids[lvl][nl - 1]->GridData;
          const std::uint64_t tep = enzo::mpi::level_topology_epoch(lvl);
          const std::uint64_t sep = pstore_m.level_layout_epoch(lvl) + 1u;
          const std::uint64_t smep =
              enzo_rt::SubgridMarkerLevelEpoch(lvl).load(std::memory_order_relaxed) + 1u;
          const bool witness_ok =
              (m.valid && hg != nullptr && tg != nullptr &&
               hg->GetGridInstanceID() == m.head_inst && tg->GetGridInstanceID() == m.tail_inst &&
               hg->ProcessorNumber == m.head_proc && tg->ProcessorNumber == m.tail_proc &&
               hg->GetParticleStoreLocalGridIdx() == m.head_pstore_idx &&
               tg->GetParticleStoreLocalGridIdx() == m.tail_pstore_idx);
          // Also ensure child-level existence did not change ctx.all_self_marker on level lvl.
          const bool child_changed =
              (lvl + 1 < MAX_DEPTH_OF_HIERARCHY) &&
              ((nGrids[lvl + 1] > 0) != (s_hctx_cache.lvls[lvl + 1].ng > 0) ||
               enzo::mpi::level_topology_epoch(lvl + 1) != s_hctx_cache.lvls[lvl + 1].topo_ep);
          if (!witness_ok || child_changed || m.ng != nl || m.base != level_base[lvl] ||
              m.topo_ep != tep || m.store_ep != sep || m.sm_ep != smep || m.head_grid != hg ||
              m.tail_grid != tg) {
            first_changed_lvl = lvl;
            break;
          }
        }
      }
      if (!can_cache_host) {
        s_hctx_cache.cfg_sig = 0u;
      }
      const int stable_end = (first_changed_lvl >= MAX_DEPTH_OF_HIERARCHY)
                                 ? total_grids
                                 : level_base[first_changed_lvl];
      step.stable_prefix_levels = first_changed_lvl;
      step.stable_prefix_grids = stable_end;

      for (int lvl = first_changed_lvl; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++) {
        const int nl = nGrids[lvl];
        const int base = level_base[lvl];
#ifdef _OPENMP
#pragma omp parallel for if (rt_max_t > 1 && nl >= 256) schedule(static)
#endif
        for (int gi = 0; gi < nl; gi++) {
          const int fid = base + gi;
          HierarchyEntry *he = Grids[lvl][gi];
          grid *g = he->GridData;
          g->RTGridFlatID = fid;
          RTGridCtx &ctx = grid_ctx[fid];
          ctx.g = g;
          ctx.parent = (he->ParentGrid != NULL) ? he->ParentGrid->GridData : NULL;
          ctx.level = lvl;
          ctx.grid_num = gi;
          ctx.proc = g->ProcessorNumber;
          ctx.is_secondary_replica =
              overlay_active && rt_overlay.IsSecondaryReplica(fid, MyProcessorNumber);
          ctx.is_local = (g->ProcessorNumber == MyProcessorNumber) || ctx.is_secondary_replica;
          ctx.all_self_marker = (he->NextGridNextLevel == NULL);
          ctx.valid = false;
          if (g->ProcessorNumber == MyProcessorNumber) {
            g->SetRTRaySegmentsLastStep(0);
          }
        }
      }
      if (all_local_single_rank) {
        const int prev_n = static_cast<int>(step.local_fids.size());
        step.local_fids.resize(static_cast<std::size_t>(total_grids));
        if (total_grids > prev_n) {
#ifdef _OPENMP
#pragma omp parallel for if (rt_max_t > 1 && (total_grids - prev_n) >= 1024) schedule(static)
#endif
          for (int fid = prev_n; fid < total_grids; ++fid) {
            step.local_fids[static_cast<std::size_t>(fid)] = fid;
          }
        }
      } else if (can_cache_host && first_changed_lvl > 0) {
        const int prefix_loc_n = (first_changed_lvl >= MAX_DEPTH_OF_HIERARCHY)
                                     ? static_cast<int>(step.local_fids.size())
                                     : s_hctx_cache.lvls[first_changed_lvl - 1].local_prefix_end;
        step.local_fids.resize(static_cast<std::size_t>(prefix_loc_n));
        for (int fid = stable_end; fid < total_grids; ++fid) {
          if (grid_ctx[fid].is_local) {
            step.local_fids.push_back(fid);
          }
        }
      } else {
        step.local_fids.clear();
        step.local_fids.reserve(static_cast<std::size_t>(total_grids));
        for (int fid = 0; fid < total_grids; ++fid) {
          if (grid_ctx[fid].is_local) {
            step.local_fids.push_back(fid);
          }
        }
      }

      // Pre-resolve common baryon/species/RT/rpres field indices once from the first
      // primary local grid so 37k-grid parallel setup avoids 4x linear FieldType scans per grid.
      struct RefRTFieldLayout {
        bool valid = false;
        int nbf = 0;
        int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
        int DensNum = -1, DeNum = -1, HINum = -1, HIINum = -1, HeINum = -1, HeIINum = -1;
        int HMNum = -1, H2INum = -1, H2IINum = -1;
        int kphHINum = -1, gammaNum = -1, kphHeINum = -1, kphHeIINum = -1;
        int kdissH2INum = -1, kphHMNum = -1, kdissH2IINum = -1;
        int RPresNum1 = -1, RPresNum2 = -1, RPresNum3 = -1;
        int f_met = -1, f_snc = -1, f_fuv = -1, rs_num = -1;
        int f_dust[6] = {-1, -1, -1, -1, -1, -1};
      };
      RefRTFieldLayout ref_fl;
      if (MultiSpecies >= 1) {
        for (int fid : step.local_fids) {
          const RTGridCtx &c0 = grid_ctx[fid];
          grid *g0 = c0.g;
          if (!c0.is_local || c0.is_secondary_replica || g0 == nullptr || g0->GridRank != 3 ||
              g0->NumberOfBaryonFields <= 0 ||
              g0->NumberOfBaryonFields > MAX_NUMBER_OF_BARYON_FIELDS) {
            continue;
          }
          int GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
          if (g0->IdentifyPhysicalQuantities(ref_fl.DensNum, GENum, Vel1Num, Vel2Num, Vel3Num,
                                             TENum) == FAIL) {
            break;
          }
          int HeIIINum = 0, DINum = 0, DIINum = 0, HDINum = 0;
          g0->IdentifySpeciesFields(ref_fl.DeNum, ref_fl.HINum, ref_fl.HIINum, ref_fl.HeINum,
                                    ref_fl.HeIINum, HeIIINum, ref_fl.HMNum, ref_fl.H2INum,
                                    ref_fl.H2IINum, DINum, DIINum, HDINum);
          g0->IdentifyRadiativeTransferFields(ref_fl.kphHINum, ref_fl.gammaNum, ref_fl.kphHeINum,
                                              ref_fl.kphHeIINum, ref_fl.kdissH2INum,
                                              ref_fl.kphHMNum, ref_fl.kdissH2IINum);
          if (fuv_ray_active) {
            ref_fl.f_met = FindField(Metallicity, g0->FieldType, g0->NumberOfBaryonFields);
            ref_fl.f_snc = FindField(SNColour, g0->FieldType, g0->NumberOfBaryonFields);
            ref_fl.f_fuv = FindField(FUVRate, g0->FieldType, g0->NumberOfBaryonFields);
            if (step.use_live_dust) {
              for (int di = 0; di < enzo::chem::kNumCoupledDustSpecies; ++di) {
                ref_fl.f_dust[di] =
                    FindField(CoupledDustBase + di, g0->FieldType, g0->NumberOfBaryonFields);
              }
            }
          }
          if (RadiationPressure) {
            g0->IdentifyRadiationPressureFields(ref_fl.RPresNum1, ref_fl.RPresNum2,
                                                ref_fl.RPresNum3);
          }
          if (RadiativeTransferOutputRaySegments) {
            ref_fl.rs_num = FindField(RaySegments, g0->FieldType, g0->NumberOfBaryonFields);
          }
          ref_fl.nbf = g0->NumberOfBaryonFields;
          std::memcpy(ref_fl.ft, g0->FieldType, static_cast<std::size_t>(ref_fl.nbf) * sizeof(int));
          ref_fl.valid = true;
          break;
        }
      }

      // Populate per-grid descriptors for all grids on GPU (for device RegridPaused and
      // SubgridMarkerDeviceCache) or local/replica grids only on CPU.
      auto populate_grid_ctx = [&](int fid, std::atomic<int> &ctx_err) {
        RTGridCtx &ctx = grid_ctx[fid];
        grid *g = ctx.g;
        if (g->GridRank != 3) {
          return;
        }
        for (int d = 0; d < 3; d++) {
          ctx.GridDimension[d] = g->GridDimension[d];
          ctx.GridStartIndex[d] = g->GridStartIndex[d];
          ctx.GridEndIndex[d] = g->GridEndIndex[d];
          ctx.GridLeftEdge[d] = g->GridLeftEdge[d];
          ctx.GridRightEdge[d] = g->GridRightEdge[d];
          const int nact = enzo::max(1, ctx.GridEndIndex[d] - ctx.GridStartIndex[d] + 1);
          ctx.act_dim[d] = nact;
          ctx.dx[d] = (g->CellWidth[d] != NULL && g->CellWidth[d][0] > FLOAT(0))
                          ? g->CellWidth[d][0]
                          : ((ctx.GridRightEdge[d] - ctx.GridLeftEdge[d]) / FLOAT(nact));
          ctx.inv_dx[d] = (ctx.dx[d] > FLOAT(0)) ? (FLOAT(1.0) / ctx.dx[d]) : FLOAT(1.0);
          ctx.dxhalf[d] = FLOAT(0.5) * ctx.dx[d];
        }
        ctx.act_size = ctx.act_dim[0] * ctx.act_dim[1] * ctx.act_dim[2];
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
        ctx.use_thr_buf = (rt_max_t > 1 && static_cast<std::size_t>(ctx.act_size) *
                                                   static_cast<std::size_t>(rt_max_t) <=
                                               4194304u);

        if (!ctx.is_local || MultiSpecies < 1) {
          return;
        }

        // Reset optional per-grid pointers so persistent `grid_ctx` never leaks stale state.
        ctx.density = nullptr;
        for (int f = 0; f < 7; ++f) {
          ctx.fields[f] = nullptr;
        }
        ctx.de_field = nullptr;
        ctx.metal = nullptr;
        ctx.sn_colour = nullptr;
        for (int di = 0; di < 6; ++di) {
          ctx.dust[di] = nullptr;
          ctx.f_dust[di] = -1;
        }
        ctx.temp_h2_shield = nullptr;
        ctx.temp_compton = nullptr;
#if USE_H2II_LOOKUP
        ctx.temp_h2ii = nullptr;
#endif
        for (int k = 0; k < 3; ++k) {
          ctx.kph[k] = nullptr;
          ctx.rpres[k] = nullptr;
        }
        ctx.gamma = nullptr;
        ctx.kdissH2I = nullptr;
        ctx.kphHM = nullptr;
        ctx.kdissH2II = nullptr;
        ctx.fuv_rate = nullptr;
        ctx.ray_segments = nullptr;
        ctx.subgrid_marker = nullptr;
        ctx.f_dens = ctx.f_hi = ctx.f_hei = ctx.f_heii = ctx.f_h2i = -1;
        ctx.f_hii = ctx.f_hm = ctx.f_h2ii = ctx.f_de = -1;
        ctx.f_kph0 = ctx.f_kph1 = ctx.f_kph2 = ctx.f_gamma = -1;
        ctx.f_kdissH2I = ctx.f_kphHM = ctx.f_kdissH2II = -1;
        ctx.f_rpres0 = ctx.f_rpres1 = ctx.f_rpres2 = -1;
        ctx.f_ray_seg = ctx.f_metal = ctx.f_sn_colour = ctx.f_fuv_rate = -1;

        // Bind Tier-2 secondary replica views on CPU; GPU binds device slabs in Phase 2.
        if (ctx.is_secondary_replica) {
          if (!enzo::target::gpu_active()) {
            enzo::rt::Tier2HostReplicaView t2v;
            if (rt_overlay.BindSecondaryReplicaCPU(fid, t2v)) {
              ctx.density = t2v.density;
              for (int f = 0; f < 7; ++f) {
                ctx.fields[f] = t2v.fields[f];
              }
              ctx.de_field = t2v.de_field;
              ctx.temp_h2_shield = t2v.temp_h2_shield;
              ctx.temp_compton = t2v.temp_compton;
#if USE_H2II_LOOKUP
              ctx.temp_h2ii = t2v.temp_h2ii;
#endif
              for (int k = 0; k < 3; ++k) {
                ctx.kph[k] = t2v.kph[k];
                ctx.rpres[k] = t2v.rpres[k];
              }
              ctx.gamma = t2v.gamma;
              ctx.kdissH2I = t2v.kdissH2I;
              ctx.kphHM = t2v.kphHM;
              ctx.kdissH2II = t2v.kdissH2II;
              ctx.fuv_rate = t2v.fuv_rate;
              ctx.metal = t2v.metal;
              ctx.sn_colour = t2v.sn_colour;
              for (int di = 0; di < 6; ++di) {
                ctx.dust[di] = t2v.dust[di];
              }
              ctx.ray_segments = t2v.ray_segments;
              ctx.subgrid_marker = t2v.subgrid_marker;
              ctx.valid = true;
            }
          } else {
            ctx.valid = true;
          }
          return;
        }

        // Resolve physical, species, and RT baryon field indices on primary local grids
        // (O(1) signature match against ref_fl avoids 4x linear FieldType scans on 37k grids).
        if (g->NumberOfBaryonFields == 0) {
          return;
        }

        const bool use_ref = (ref_fl.valid && g->NumberOfBaryonFields == ref_fl.nbf &&
                              std::memcmp(g->FieldType, ref_fl.ft,
                                          static_cast<std::size_t>(ref_fl.nbf) * sizeof(int)) == 0);
        int DensNum = 0, DeNum = 0, HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0;
        int HMNum = 0, H2INum = 0, H2IINum = 0;
        int kphHINum = 0, gammaNum = 0, kphHeINum = 0, kphHeIINum = 0, kdissH2INum = 0,
            kphHMNum = 0, kdissH2IINum = 0;
        if (use_ref) {
          DensNum = ref_fl.DensNum;
          DeNum = ref_fl.DeNum;
          HINum = ref_fl.HINum;
          HIINum = ref_fl.HIINum;
          HeINum = ref_fl.HeINum;
          HeIINum = ref_fl.HeIINum;
          HMNum = ref_fl.HMNum;
          H2INum = ref_fl.H2INum;
          H2IINum = ref_fl.H2IINum;
          kphHINum = ref_fl.kphHINum;
          gammaNum = ref_fl.gammaNum;
          kphHeINum = ref_fl.kphHeINum;
          kphHeIINum = ref_fl.kphHeIINum;
          kdissH2INum = ref_fl.kdissH2INum;
          kphHMNum = ref_fl.kphHMNum;
          kdissH2IINum = ref_fl.kdissH2IINum;
        } else {
          int GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
          if (g->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) ==
              FAIL) {
            ctx_err.store(1, std::memory_order_relaxed);
            return;
          }
          int HeIIINum = 0, DINum = 0, DIINum = 0, HDINum = 0;
          g->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                   H2IINum, DINum, DIINum, HDINum);
          g->IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                             kphHMNum, kdissH2IINum);
        }

        // Bind read-only species pointers and rate/FUV/radiation-pressure output pointers.
        ctx.f_dens = static_cast<std::int16_t>(DensNum);
        ctx.f_hi = static_cast<std::int16_t>(HINum);
        ctx.f_hei = static_cast<std::int16_t>(HeINum);
        ctx.f_heii = static_cast<std::int16_t>(HeIINum);
        ctx.f_h2i = (MultiSpecies > 1) ? static_cast<std::int16_t>(H2INum) : -1;
        ctx.f_hii = static_cast<std::int16_t>(HIINum);
        ctx.f_hm = (MultiSpecies > 1) ? static_cast<std::int16_t>(HMNum) : -1;
        ctx.f_h2ii = (MultiSpecies > 1) ? static_cast<std::int16_t>(H2IINum) : -1;
        ctx.f_de = static_cast<std::int16_t>(DeNum);
        ctx.f_kph0 = static_cast<std::int16_t>(kphHINum);
        ctx.f_kph1 =
            (RadiativeTransferHydrogenOnly == FALSE) ? static_cast<std::int16_t>(kphHeINum) : -1;
        ctx.f_kph2 =
            (RadiativeTransferHydrogenOnly == FALSE) ? static_cast<std::int16_t>(kphHeIINum) : -1;
        ctx.f_gamma = static_cast<std::int16_t>(gammaNum);
        ctx.f_kdissH2I =
            (MultiSpecies > 1 && kdissH2INum >= 0) ? static_cast<std::int16_t>(kdissH2INum) : -1;
        ctx.f_kphHM =
            (MultiSpecies > 1 && kphHMNum >= 0) ? static_cast<std::int16_t>(kphHMNum) : -1;
        ctx.f_kdissH2II =
            (MultiSpecies > 1 && kdissH2IINum >= 0) ? static_cast<std::int16_t>(kdissH2IINum) : -1;

        ctx.density = g->BaryonField[DensNum];
        ctx.fields[HIField] = g->BaryonField[HINum];
        ctx.fields[HeIField] = g->BaryonField[HeINum];
        ctx.fields[HeIIField] = g->BaryonField[HeIINum];
        ctx.fields[H2IField] = (MultiSpecies > 1) ? g->BaryonField[H2INum] : NULL;
        ctx.fields[HIIField] = g->BaryonField[HIINum];
        ctx.fields[HMField] = (MultiSpecies > 1) ? g->BaryonField[HMNum] : NULL;
        ctx.fields[H2IIField] = (MultiSpecies > 1) ? g->BaryonField[H2IINum] : NULL;
        ctx.de_field = g->BaryonField[DeNum];

        // Bind physical, species, and RT output field pointers from this grid.
        ctx.kph[0] = g->BaryonField[kphHINum];
        ctx.kph[1] = (RadiativeTransferHydrogenOnly == FALSE) ? g->BaryonField[kphHeINum] : NULL;
        ctx.kph[2] = (RadiativeTransferHydrogenOnly == FALSE) ? g->BaryonField[kphHeIINum] : NULL;
        ctx.gamma = g->BaryonField[gammaNum];
        ctx.kdissH2I = (MultiSpecies > 1 && kdissH2INum >= 0) ? g->BaryonField[kdissH2INum] : NULL;
        ctx.kphHM = (MultiSpecies > 1 && kphHMNum >= 0) ? g->BaryonField[kphHMNum] : NULL;
        ctx.kdissH2II =
            (MultiSpecies > 1 && kdissH2IINum >= 0) ? g->BaryonField[kdissH2IINum] : NULL;
        if (fuv_ray_active) {
          const int f_met = use_ref ? ref_fl.f_met
                                    : FindField(Metallicity, g->FieldType, g->NumberOfBaryonFields);
          const int f_snc =
              use_ref ? ref_fl.f_snc : FindField(SNColour, g->FieldType, g->NumberOfBaryonFields);
          const int f_fuv =
              use_ref ? ref_fl.f_fuv : FindField(FUVRate, g->FieldType, g->NumberOfBaryonFields);
          ctx.f_metal = (f_met >= 0) ? static_cast<std::int16_t>(f_met) : -1;
          ctx.f_sn_colour = (f_snc >= 0) ? static_cast<std::int16_t>(f_snc) : -1;
          ctx.f_fuv_rate = (f_fuv >= 0) ? static_cast<std::int16_t>(f_fuv) : -1;
          ctx.metal = (f_met >= 0) ? g->BaryonField[f_met] : NULL;
          ctx.sn_colour = (f_snc >= 0) ? g->BaryonField[f_snc] : NULL;
          ctx.fuv_rate = (f_fuv >= 0) ? g->BaryonField[f_fuv] : NULL;
          if (step.use_live_dust) {
            for (int di = 0; di < enzo::chem::kNumCoupledDustSpecies; ++di) {
              const int f_d =
                  use_ref ? ref_fl.f_dust[di]
                          : FindField(CoupledDustBase + di, g->FieldType, g->NumberOfBaryonFields);
              ctx.f_dust[di] = (f_d >= 0) ? static_cast<std::int16_t>(f_d) : -1;
              ctx.dust[di] = (f_d >= 0) ? g->BaryonField[f_d] : NULL;
            }
          }
        }

        if (RadiationPressure) {
          int RPresNum1 = 0, RPresNum2 = 0, RPresNum3 = 0;
          if (use_ref) {
            RPresNum1 = ref_fl.RPresNum1;
            RPresNum2 = ref_fl.RPresNum2;
            RPresNum3 = ref_fl.RPresNum3;
          } else {
            g->IdentifyRadiationPressureFields(RPresNum1, RPresNum2, RPresNum3);
          }
          ctx.f_rpres0 = static_cast<std::int16_t>(RPresNum1);
          ctx.f_rpres1 = static_cast<std::int16_t>(RPresNum2);
          ctx.f_rpres2 = static_cast<std::int16_t>(RPresNum3);
          ctx.rpres[0] = g->BaryonField[RPresNum1];
          ctx.rpres[1] = g->BaryonField[RPresNum2];
          ctx.rpres[2] = g->BaryonField[RPresNum3];
        }
        // Bind optional ray-segment diagnostic, H2-shielding, Compton, and H2II lookup fields.
        if (RadiativeTransferOutputRaySegments) {
          const int rs_num = use_ref
                                 ? ref_fl.rs_num
                                 : FindField(RaySegments, g->FieldType, g->NumberOfBaryonFields);
          ctx.f_ray_seg = (rs_num >= 0) ? static_cast<std::int16_t>(rs_num) : -1;
          ctx.ray_segments = (rs_num >= 0) ? g->BaryonField[rs_num] : NULL;
        }
        if (RadiativeTransferH2ShieldType == 1) {
          const int tf = g->GetTemperatureFieldNumberForH2Shield();
          ctx.temp_h2_shield = (tf >= 0) ? g->BaryonField[tf] : NULL;
        }
        if (RadiationXRayComptonHeating) {
          const int tf = g->GetTemperatureFieldNumberForComptonHeating();
          ctx.temp_compton = (tf >= 0) ? g->BaryonField[tf] : NULL;
        }
#if USE_H2II_LOOKUP
        if (enzo::rt::NeedsH2IIRadiationField()) {
          const int tf = g->GetTemperatureFieldNumberForH2IICrossSection();
          ctx.temp_h2ii = (tf >= 0) ? g->BaryonField[tf] : NULL;
        }
#endif
        ctx.subgrid_marker = g->SubgridMarker;
        ctx.valid = true;
      };

      // Populate all global grids on GPU (tail [stable_end..total_grids) when prefix cached)
      // or local/replica grids only on CPU.
      std::atomic<int> ctx_err(0);
      if (need_all_geom) {
#ifdef _OPENMP
        const int tail_n = total_grids - stable_end;
#pragma omp parallel for if (rt_max_t > 1 && tail_n >= 32) schedule(static)
#endif
        for (int fid = stable_end; fid < total_grids; fid++) {
          populate_grid_ctx(fid, ctx_err);
        }
      } else {
        const int nloc_f = static_cast<int>(step.local_fids.size());
#ifdef _OPENMP
#pragma omp parallel for if (rt_max_t > 1 && nloc_f >= 32) schedule(static)
#endif
        for (int li = 0; li < nloc_f; li++) {
          populate_grid_ctx(step.local_fids[static_cast<std::size_t>(li)], ctx_err);
        }
      }
      if (ctx_err.load(std::memory_order_relaxed) != 0) {
        ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
      }
      if (can_cache_host && first_changed_lvl > 0) {
        const int prefix_valid_n = (first_changed_lvl >= MAX_DEPTH_OF_HIERARCHY)
                                       ? static_cast<int>(step.local_valid_fids.size())
                                       : s_hctx_cache.lvls[first_changed_lvl - 1].valid_prefix_end;
        step.local_valid_fids.resize(static_cast<std::size_t>(prefix_valid_n));
        for (int fid = stable_end; fid < total_grids; ++fid) {
          if (grid_ctx[fid].valid) {
            step.local_valid_fids.push_back(fid);
          }
        }
      } else {
        step.local_valid_fids.clear();
        step.local_valid_fids.reserve(step.local_fids.size());
        for (int fid : step.local_fids) {
          if (grid_ctx[fid].valid) {
            step.local_valid_fids.push_back(fid);
          }
        }
      }
      if (can_cache_host) {
        s_hctx_cache.cfg_sig = cur_cfg_sig;
        int l_cursor = (first_changed_lvl > 0 && first_changed_lvl < MAX_DEPTH_OF_HIERARCHY)
                           ? s_hctx_cache.lvls[first_changed_lvl - 1].local_prefix_end
                           : 0;
        int v_cursor = (first_changed_lvl > 0 && first_changed_lvl < MAX_DEPTH_OF_HIERARCHY)
                           ? s_hctx_cache.lvls[first_changed_lvl - 1].valid_prefix_end
                           : 0;
        for (int lvl = first_changed_lvl; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
          HostRTLevelMeta &m = s_hctx_cache.lvls[lvl];
          const int nl = nGrids[lvl];
          m.ng = nl;
          m.base = level_base[lvl];
          m.topo_ep = enzo::mpi::level_topology_epoch(lvl);
          m.store_ep = pstore_m.level_layout_epoch(lvl) + 1u;
          m.sm_ep = enzo_rt::SubgridMarkerLevelEpoch(lvl).load(std::memory_order_relaxed) + 1u;
          if (nl > 0) {
            m.head_grid = Grids[lvl][0]->GridData;
            m.tail_grid = Grids[lvl][nl - 1]->GridData;
            m.head_inst = (m.head_grid != nullptr) ? m.head_grid->GetGridInstanceID() : 0u;
            m.tail_inst = (m.tail_grid != nullptr) ? m.tail_grid->GetGridInstanceID() : 0u;
            m.head_proc = (m.head_grid != nullptr) ? m.head_grid->ProcessorNumber : -1;
            m.tail_proc = (m.tail_grid != nullptr) ? m.tail_grid->ProcessorNumber : -1;
            m.head_pstore_idx =
                (m.head_grid != nullptr) ? m.head_grid->GetParticleStoreLocalGridIdx() : -1;
            m.tail_pstore_idx =
                (m.tail_grid != nullptr) ? m.tail_grid->GetParticleStoreLocalGridIdx() : -1;
            m.valid = (m.head_grid != nullptr && m.tail_grid != nullptr);
            for (int gi = 0; gi < nl; ++gi) {
              const RTGridCtx &c = grid_ctx[level_base[lvl] + gi];
              if (c.is_local) {
                ++l_cursor;
              }
              if (c.valid) {
                ++v_cursor;
              }
            }
          } else {
            m.head_grid = nullptr;
            m.tail_grid = nullptr;
            m.head_inst = 0u;
            m.tail_inst = 0u;
            m.head_proc = -1;
            m.tail_proc = -1;
            m.head_pstore_idx = -1;
            m.tail_pstore_idx = -1;
            m.valid = true;
          }
          m.local_prefix_end = l_cursor;
          m.valid_prefix_end = v_cursor;
        }
      }
    }

    // Step 5: Prepare persistent SoA wavefront queues, per-thread states, and initial rays.
    PhotonPackageSoA &g_queue_a = *step.queue_a;
    std::vector<ThrRTState> &g_thr_states = *step.thr_states;
    if (static_cast<int>(g_thr_states.size()) < rt_max_t) {
      g_thr_states.resize(static_cast<std::size_t>(rt_max_t));
    }

    if (!enzo::target::gpu_active()) {
      for (int t = 0; t < rt_max_t; t++) {
        g_thr_states[t].prepare_step(total_grids);
      }
    }

    step.grids_with_paused.clear();
    step.paused_grid_seen.assign(static_cast<std::size_t>(total_grids), 0);
    step.outgoing_remote.clear();
    step.any_err = 0;

    // Gather local PhotonPackages into flat SoA dst_q; scan in parallel across OpenMP threads
    // when local_fids is large (37k grids) so sparse emitter grids (~80) are found in <0.1 ms.
    auto gather_local_rays = [&](PhotonPackageSoA &dst_q) {
      dst_q.clear();
      std::vector<std::pair<int, std::size_t>> src_grids;
      std::size_t tot = 0;
      const std::size_t n_loc = step.local_fids.size();
      if (rt_max_t > 1 && n_loc >= 1024u) {
        std::vector<std::vector<std::pair<int, std::size_t>>> thr_hits(
            static_cast<std::size_t>(rt_max_t));
#ifdef _OPENMP
#pragma omp parallel num_threads(rt_max_t)
#endif
        {
#ifdef _OPENMP
          const int tid = omp_get_thread_num();
#else
          const int tid = 0;
#endif
          auto &local_h = thr_hits[static_cast<std::size_t>(tid)];
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
          for (std::size_t li = 0; li < n_loc; ++li) {
            const int fid = step.local_fids[li];
            const std::size_t n = grid_ctx[fid].g->PhotonPackages.size();
            if (n > 0) {
              local_h.emplace_back(fid, n);
            }
          }
        }
        for (int t = 0; t < rt_max_t; ++t) {
          for (const auto &p : thr_hits[static_cast<std::size_t>(t)]) {
            src_grids.emplace_back(p.first, tot);
            tot += p.second;
          }
        }
      } else {
        for (int fid : step.local_fids) {
          const std::size_t n = grid_ctx[fid].g->PhotonPackages.size();
          if (n > 0) {
            src_grids.emplace_back(fid, tot);
            tot += n;
          }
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
        const int fid = src_grids[si].first;
        const std::size_t off = src_grids[si].second;
        grid *g = grid_ctx[fid].g;
        g->PhotonPackages.copy_into_at(dst_v, off, static_cast<std::int32_t>(fid));
        g->PhotonPackages.clear();
        g->NumberOfPhotonPackages = static_cast<int>(g->FinishedPhotonPackages.size());
      }
    };

    /* Gather initial rays from all local grids into g_queue_a (skipped when GPU-direct
       emission queued compact MorayGpuEmitBinPOD descriptors directly for VRAM synthesis). */
    if (rt_overlay.has_pending_gpu_emit()) {
      g_queue_a.clear();
    } else {
      gather_local_rays(g_queue_a);
    }
    if (enzo_omp::profile_enabled()) {
      enzo_omp::profile_add(enzo_omp::PROF_RT_TR_RED, 0,
                            std::max(0.0, enzo_omp::profile_wtime() - t_rt_ctx0));
    }
    return true;
  }

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  // Purpose:
  //   Phase 2 (GPU offload) of `grid::EvolvePhotonsSoADDA`: stage baryon residency,
  //   epoch-keyed `SubgridMarkerFlatID` cache, `MorayStepParams`, optional SuperSource,
  //   I-front mask, and temperature slabs, and upload coalesced metadata/control packs.
  //
  // Algorithm Steps:
  //   Step 1: Enforce eager baryon residency only when device temperature fields need it.
  //   Step 2: Refresh `SubgridMarkerDeviceCache` and populate `MorayStepParams`.
  //   Step 3: Bind cached or upload one-shot `SuperSourceTable` device descriptors.
  //   Step 4: Allocate optional I-front mask and auxiliary temperature slabs (running the
  //           batched EOS temperature kernel for grids lacking a precomputed field).
  //   Step 5: Build compact `RTDeviceGridCtx[]` descriptors across all global grids.
  //   Step 6: Coalesce metadata and control buffers into two pooled pinned staging packs.
  //
  // Preconditions & Invariants:
  //   Guarded by `defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)`. `MorayGpuTransportState`
  //   owns temporary pooled device slabs freed deterministically on step completion.
  static void StageMorayGpuTransportState(MorayTransportStepCtx &step,
                                          MorayGpuTransportState &gpu) {
    const int *nGrids = step.nGrids;
    const int nGrids0 = step.nGrids0;
    const int total_grids = step.total_grids;
    const Real DensityUnits = step.DensityUnits;
    const Real LengthUnits = step.LengthUnits;
    const Real VelocityUnits = step.VelocityUnits;
    const Real LightSpeed = step.LightSpeed;
    const Real c_inv = step.c_inv;
    const FLOAT TransportEndTime = step.TransportEndTime;
    const FLOAT WalkEndTime = step.WalkEndTime;
    const Real RaysPerCell = step.RaysPerCell;
    const Real ConvertToProperNumberDensity = step.ConvertToProperNumberDensity;
    const FLOAT SplitWithinRadius = step.SplitWithinRadius;
    const Real *DomainWidth = step.DomainWidth;
    const double rp_unit_denom = step.rp_unit_denom;
    const bool track_ifront = step.track_ifront;
    const double fuv_code_factor = step.fuv_code_factor;
    const Real h_mass_frac = step.h_mass_frac;
    // Bind table, overlay, and staged GPU buffer references for this transport step.
    enzo_rt::HealpixRayTable &ray_table = *step.ray_table;
    const enzo_rt::SuperSourceTable &ss_table = *step.ss_table;
    const bool using_cached_ss_mgr = step.using_cached_ss_mgr;
    const std::int32_t ss_count = step.ss_count;
    auto &rt_overlay = *step.rt_overlay;
    const auto &grid_ctx = step.grid_ctx;
    auto &grid_dev_ready = gpu.grid_dev_ready;
    auto &prm = gpu.prm;
    auto &d_ss_slab = gpu.d_ss_slab;
    auto &ss_slab_bytes = gpu.ss_slab_bytes;
    auto &ifront_total_bytes = gpu.ifront_total_bytes;
    auto &aux_temp_bytes = gpu.aux_temp_bytes;
    auto &d_ifront_slab = gpu.d_ifront_slab;
    auto &d_aux_temp_slab = gpu.d_aux_temp_slab;
    auto &h_dctx = gpu.h_dctx;
    auto &meta_pack = gpu.meta_pack;
    auto &ctrl_pack = gpu.ctrl_pack;

    // Step 1: Optional H2-shielding / Compton temperature flags (eager residency only when
    // needed). Parallelize across threads when lazy_baryons is true (no H2D/alloc occurs
    // for already device-valid grids; only per-grid mutex state update).
    const bool need_h2sh_dev =
        (RadiativeTransferH2ShieldType == 1 && MorayCanComputeTempOnDevice());
    const bool need_comp_dev = (RadiationXRayComptonHeating && MorayCanComputeTempOnDevice());
    const bool lazy_baryons = !(need_h2sh_dev || need_comp_dev);
    grid_dev_ready.assign(static_cast<std::size_t>(total_grids), 0);
    const int n_local_fids = static_cast<int>(step.local_fids.size());
    const int *const local_fids_ptr = step.local_fids.data();
#ifdef _OPENMP
#pragma omp parallel for if (lazy_baryons && n_local_fids >= 64) schedule(static)
#endif
    for (int li = 0; li < n_local_fids; li++) {
      const int fid = local_fids_ptr[li];
      if (!grid_ctx[fid].valid)
        continue;
      if (grid_ctx[fid].is_secondary_replica) {
        grid_dev_ready[fid] = 1;
        continue;
      }
      if (grid_ctx[fid].g->IsBaryonsStrictlyDeviceResident()) {
        grid_dev_ready[fid] = 1;
      } else if (!lazy_baryons || grid_ctx[fid].g->GetDeviceState().is_device_valid(
                                      enzo::target::FieldGroupIndex::kBaryons)) {
        grid_ctx[fid].g->RequireOnDevice(enzo::target::kBaryons,
                                         enzo::target::AccessMode::kReadWrite);
        grid_dev_ready[fid] = 1;
      }
    }

    // Step 2: Persistent HealpixRayTable & lazy per-grid epoch-cached SubgridMarkerFlatID.
    static SubgridMarkerDeviceCache g_sm_cache;
    g_sm_cache.PrepareForStep(grid_ctx, total_grids, nGrids, step.stable_prefix_levels);
    gpu.sm_cache = &g_sm_cache;

    prm = enzo_rt::MorayStepParams{};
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
      prm.DomainLeftEdge[d] = DomainLeftEdge[d];
      prm.DomainRightEdge[d] = DomainRightEdge[d];
      prm.DomainWidth[d] = DomainWidth[d];
    }
    prm.rp_unit_denom = rp_unit_denom;
    prm.fuv_code_factor = fuv_code_factor;
    prm.use_live_dust = step.use_live_dust ? 1 : 0;
    prm.dust_area[0] = step.dust_derived.area_c_s;
    prm.dust_area[1] = step.dust_derived.area_c_l;
    prm.dust_area[2] = step.dust_derived.area_mg_s;
    prm.dust_area[3] = step.dust_derived.area_mg_l;
    prm.dust_area[4] = step.dust_derived.area_fe_s;
    prm.dust_area[5] = step.dust_derived.area_fe_l;
    prm.h_mass_frac = h_mass_frac;
    prm.RadiationPressureScale = RadiationPressureScale;
    prm.RadiativeTransferPhotonMergeRadius = RadiativeTransferPhotonMergeRadius;
    prm.RadiativeTransferFluxBackgroundLimit = RadiativeTransferFluxBackgroundLimit;
    prm.kphHI_bg = RateData.k24;
    prm.kphHeI_bg = RateData.k26;
    prm.kphHeII_bg = RateData.k25;
    prm.kdissH2I_bg = RateData.k31;
    prm.kphHM_bg = RateData.k27;
    // Pack integer physics/feature flags, GEO_CORRECTION toggle, and device HEALPix table.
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
    prm.has_source_radius = (RadiativeTransferSourceRadius != Real(0.0)) ? 1 : 0;
    prm.ray_table =
        enzo_rt::HealpixRayTableDeviceCache::Instance().EnsureOnDevice(ray_table, RaysPerCell);
    for (int lvl = 0;
         lvl < MAX_DEPTH_OF_HIERARCHY && lvl < enzo_rt::MorayStepParams::kMaxMorayLevels; ++lvl) {
      prm.level_min_flux[lvl] = step.level_min_flux[lvl];
    }

    // Step 3: Cached or one-shot SuperSourceTable device view (0 H2D bytes on substeps 2..K_sub!)
    d_ss_slab = nullptr;
    ss_slab_bytes = 0;
    if (RadiativeTransferSourceClustering && !ss_table.Empty()) {
      if (using_cached_ss_mgr) {
        prm.ss_table = enzo::rt::SuperSourceManager::instance().EnsureDeviceView();
      } else {
        const std::size_t ns = static_cast<std::size_t>(ss_table.Count());
        const std::size_t o_px = 0;
        const std::size_t o_py = enzo::staging::align128(o_px + ns * sizeof(FLOAT));
        const std::size_t o_pz = enzo::staging::align128(o_py + ns * sizeof(FLOAT));
        const std::size_t o_cr = enzo::staging::align128(o_pz + ns * sizeof(FLOAT));
        const std::size_t o_pi = enzo::staging::align128(o_cr + ns * sizeof(Real));
        const std::size_t o_va = enzo::staging::align128(o_pi + ns * sizeof(std::int32_t));
        const std::size_t o_rl = enzo::staging::align128(o_va + ns * sizeof(std::uint8_t));
        ss_slab_bytes = enzo::staging::align128(o_rl + ns * sizeof(std::uint8_t));
        d_ss_slab = enzo::device_pool::alloc_device_slab(ss_slab_bytes);
        void *h_ss = enzo::device_pool::alloc_host_slab(ss_slab_bytes);
        char *hb = static_cast<char *>(h_ss);
        std::memcpy(hb + o_px, ss_table.PosX.data(), ns * sizeof(FLOAT));
        std::memcpy(hb + o_py, ss_table.PosY.data(), ns * sizeof(FLOAT));
        std::memcpy(hb + o_pz, ss_table.PosZ.data(), ns * sizeof(FLOAT));
        std::memcpy(hb + o_cr, ss_table.ClusteringRadius.data(), ns * sizeof(Real));
        std::memcpy(hb + o_pi, ss_table.ParentID.data(), ns * sizeof(std::int32_t));
        // Convert node validity flags, upload the 128B-aligned slab once, and bind pointers.
        auto *hval = reinterpret_cast<std::uint8_t *>(hb + o_va);
        auto *hrl = reinterpret_cast<std::uint8_t *>(hb + o_rl);
        for (std::size_t s = 0; s < ns; s++) {
          hval[s] = ss_table.Valid(static_cast<std::int32_t>(s)) ? 1 : 0;
          hrl[s] = (s < ss_table.IsRankLocal.size()) ? ss_table.IsRankLocal[s] : 0;
        }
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
        prm.ss_table.IsRankLocal = reinterpret_cast<const std::uint8_t *>(db + o_rl);
        prm.ss_table.count = static_cast<std::int32_t>(ns);
      }
    }

    // Step 4: Optional I-front mask slab & optional out-of-slab temp fields.
    // Reuse persistent `s_ifront_off` across steps and incrementally extend only from the
    // first changed level when no aux temperature slabs are active (eliminates 37k serial
    // prefix-sum iterations and 1.2 MiB per-step temporary vector allocations).
    ifront_total_bytes = 0;
    aux_temp_bytes = 0;
    static std::vector<std::size_t> s_ifront_off;
    static std::size_t s_lvl_ifront_end[MAX_DEPTH_OF_HIERARCHY] = {};
    static bool s_ifront_off_valid = false;
    static bool s_ifront_off_track = false;
    static int s_ifront_off_n[MAX_DEPTH_OF_HIERARCHY] = {};
    if (static_cast<int>(s_ifront_off.size()) < total_grids) {
      s_ifront_off.resize(static_cast<std::size_t>(total_grids), 0);
    }
    const bool need_aux_temp_scan =
        (need_h2sh_dev || need_comp_dev || RadiativeTransferH2ShieldType == 1 ||
         RadiationXRayComptonHeating != FALSE);
    std::vector<std::size_t> h2sh_off;
    std::vector<std::size_t> comp_off;
    std::vector<std::size_t> dev_temp_off;
    if (need_aux_temp_scan) {
      h2sh_off.assign(static_cast<std::size_t>(total_grids), kRTNoSlot);
      comp_off.assign(static_cast<std::size_t>(total_grids), kRTNoSlot);
      dev_temp_off.assign(static_cast<std::size_t>(total_grids), kRTNoSlot);
    }

    int ifront_start_lvl = 0;
    if (!need_aux_temp_scan && !step.overlay_active && s_ifront_off_valid &&
        s_ifront_off_track == track_ifront && step.stable_prefix_levels > 0) {
      ifront_start_lvl = step.stable_prefix_levels;
      for (int l = 0; l < ifront_start_lvl; ++l) {
        if (s_ifront_off_n[l] != nGrids[l]) {
          ifront_start_lvl = l;
          break;
        }
      }
    }
    if (ifront_start_lvl > 0) {
      ifront_total_bytes = s_lvl_ifront_end[ifront_start_lvl - 1];
    }
    if (need_aux_temp_scan) {
      for (int fid = 0; fid < total_grids; fid++) {
        const RTGridCtx &ctx = grid_ctx[fid];
        if (!ctx.is_local || ctx.is_secondary_replica || !ctx.valid)
          continue;
        if (track_ifront) {
          s_ifront_off[fid] = ifront_total_bytes;
          ifront_total_bytes =
              enzo::staging::align128(ifront_total_bytes + static_cast<std::size_t>(ctx.size));
        }
        const bool dev_h2sh = (need_h2sh_dev && ctx.temp_h2_shield == nullptr);
        const bool dev_comp = (need_comp_dev && ctx.temp_compton == nullptr);
        if (dev_h2sh || dev_comp) {
          // Share 1 GPU-computed temperature buffer per grid when both features are active.
          const std::size_t off = aux_temp_bytes;
          dev_temp_off[fid] = off;
          if (dev_h2sh) {
            h2sh_off[fid] = off;
          }
          if (dev_comp) {
            comp_off[fid] = off;
          }
          aux_temp_bytes = enzo::staging::align128(
              aux_temp_bytes + static_cast<std::size_t>(ctx.size) * sizeof(Real));
        }
        if (!dev_h2sh && ctx.temp_h2_shield != nullptr) {
          h2sh_off[fid] = aux_temp_bytes;
          aux_temp_bytes = enzo::staging::align128(
              aux_temp_bytes + static_cast<std::size_t>(ctx.size) * sizeof(Real));
        }
        if (!dev_comp && ctx.temp_compton != nullptr) {
          comp_off[fid] = aux_temp_bytes;
          aux_temp_bytes = enzo::staging::align128(
              aux_temp_bytes + static_cast<std::size_t>(ctx.size) * sizeof(Real));
        }
      }
      s_ifront_off_valid = false;
    } else {
      for (int l = ifront_start_lvl; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
        const int base = g_sm_cache.fid_start[l];
        const int ng = nGrids[l];
        if (track_ifront) {
          for (int k = 0; k < ng; ++k) {
            const int fid = base + k;
            const RTGridCtx &ctx = grid_ctx[fid];
            if (!ctx.is_local || ctx.is_secondary_replica || !ctx.valid)
              continue;
            s_ifront_off[fid] = ifront_total_bytes;
            ifront_total_bytes =
                enzo::staging::align128(ifront_total_bytes + static_cast<std::size_t>(ctx.size));
          }
        }
        s_lvl_ifront_end[l] = ifront_total_bytes;
        s_ifront_off_n[l] = ng;
      }
      s_ifront_off_valid = !step.overlay_active;
      s_ifront_off_track = track_ifront;
    }
    const auto &ifront_off = s_ifront_off;

    // Persistent grow-only device I-front mask slab (cleaned in-place during
    // ReduceMorayIfrontMaxDevice so steady-state RT steps skip 358 MiB zeroing/alloc
    // AND keep d_ifront_mask pointers stable for MorayDeviceGridCtxCache!).
    struct PersistentIfrontSlab {
      void *d_ptr = nullptr;
      std::size_t cap = 0;
      int dev = -1;
      bool dirty = true;
      ~PersistentIfrontSlab() = default;
    };
    static PersistentIfrontSlab s_ifront_cache;

    d_ifront_slab = nullptr;
    gpu.ifront_is_persistent = false;
    gpu.ifront_dirty_flag = nullptr;
    if (ifront_total_bytes > 0) {
      if (!step.overlay_active) {
        const int cur_if_dev = enzo::target::target_device();
        if (s_ifront_cache.d_ptr == nullptr || s_ifront_cache.cap < ifront_total_bytes ||
            s_ifront_cache.dev != cur_if_dev) {
          if (s_ifront_cache.d_ptr != nullptr) {
            enzo::device_pool::free_device_slab(s_ifront_cache.d_ptr, s_ifront_cache.cap);
            s_ifront_cache.d_ptr = nullptr;
            s_ifront_cache.cap = 0;
          }
          const std::size_t alloc_bytes =
              enzo::staging::align128(ifront_total_bytes + ifront_total_bytes / 4u);
          s_ifront_cache.d_ptr = enzo::device_pool::alloc_device_slab(alloc_bytes);
          enzo::device_pool::zero_device_slab(s_ifront_cache.d_ptr, alloc_bytes);
          s_ifront_cache.cap = alloc_bytes;
          s_ifront_cache.dev = cur_if_dev;
          s_ifront_cache.dirty = false;
        } else if (s_ifront_cache.dirty) {
          enzo::device_pool::zero_device_slab(s_ifront_cache.d_ptr, ifront_total_bytes);
          s_ifront_cache.dirty = false;
        }
        s_ifront_cache.dirty = true;
        d_ifront_slab = s_ifront_cache.d_ptr;
        gpu.ifront_is_persistent = true;
        gpu.ifront_dirty_flag = &s_ifront_cache.dirty;
      } else {
        d_ifront_slab = enzo::device_pool::alloc_device_slab(ifront_total_bytes);
        enzo::device_pool::zero_device_slab(d_ifront_slab, ifront_total_bytes);
      }
    }

    d_aux_temp_slab = nullptr;
    if (aux_temp_bytes > 0) {
      d_aux_temp_slab = enzo::device_pool::alloc_device_slab(aux_temp_bytes);
      bool any_host_temp = false;
      std::vector<MorayTempGridDesc> h_tdescs;
      std::vector<enzo::batch::BatchTile> h_ttiles;
      for (int fid = 0; fid < total_grids; fid++) {
        const RTGridCtx &ctx = grid_ctx[fid];
        if (!ctx.is_local || ctx.is_secondary_replica || !ctx.valid)
          continue;
        // Populate field indices and grid-epoch CGS units for on-device EOS temperature.
        if (dev_temp_off[fid] != kRTNoSlot) {
          grid *g = ctx.g;
          int DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
          int B1Num = 0, B2Num = 0, B3Num = 0, PhiNum = 0;
          g->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                        B2Num, B3Num, PhiNum);
          int DeNum = 0, HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0;
          int HMNum = 0, H2INum = 0, H2IINum = 0, DINum = 0, DIINum = 0, HDINum = 0;
          if (MultiSpecies > 0) {
            g->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                     H2IINum, DINum, DIINum, HDINum);
          }
          int MetalNum = FindField(Metallicity, g->FieldType, g->NumberOfBaryonFields);
          if (MetalNum == -1) {
            MetalNum = FindField(SNColour, g->FieldType, g->NumberOfBaryonFields);
          }
          Real DensityUnits = 1, LengthUnitsG = 1, TemperatureUnitsG = 1, TimeUnitsG = 1,
               VelocityUnitsG = 1;
          GetUnits(&DensityUnits, &LengthUnitsG, &TemperatureUnitsG, &TimeUnitsG, &VelocityUnitsG,
                   g->Time);
          // Pack device baryon slab offset, field indices, and EOS parameters into td.
          MorayTempGridDesc td{};
          td.d_baryon_slab = g->GetDeviceBaryonSlab();
          td.d_temp_out =
              reinterpret_cast<Real *>(static_cast<char *>(d_aux_temp_slab) + dev_temp_off[fid]);
          td.field_stride = static_cast<std::int64_t>(g->GetBaryonFieldStride());
          td.size = ctx.size;
          td.f_dens = DensNum;
          td.f_te = TENum;
          td.f_ge = GENum;
          td.f_v1 = Vel1Num;
          td.f_v2 = Vel2Num;
          td.f_v3 = Vel3Num;
          td.f_b1 = B1Num;
          td.f_b2 = B2Num;
          td.f_b3 = B3Num;
          td.f_de = DeNum;
          td.f_hi = HINum;
          td.f_hii = HIINum;
          td.f_hei = HeINum;
          td.f_heii = HeIINum;
          td.f_heiii = HeIIINum;
          td.f_hm = HMNum;
          td.f_h2i = H2INum;
          td.f_h2ii = H2IINum;
          td.f_metal = MetalNum;
          td.temp_units = TemperatureUnitsG;
          // Copy EOS/hydro flags and append batch tiles for this grid.
          td.gamma = Gamma;
          td.mu_const = Mu;
          td.min_support_coeff = Real(0);
          td.multi_species = MultiSpecies;
          td.use_dual = (DualEnergyFormalism != 0) ? 1 : 0;
          td.is_mhd = enzo::eos::is_mhd_active() ? 1 : 0;
          td.is_zeus = enzo::eos::is_zeus_hydro() ? 1 : 0;
          td.max_vel = MaxVelocityIndex;
          const int ti = static_cast<int>(h_tdescs.size());
          h_tdescs.push_back(td);
          enzo::batch::append_batch_tiles(h_ttiles, static_cast<std::int32_t>(ti),
                                          static_cast<std::int32_t>(td.size));
        } else if (h2sh_off[fid] != kRTNoSlot || comp_off[fid] != kRTNoSlot) {
          any_host_temp = true;
        }
      }
      // Upload temperature descriptors/tiles and launch 256-thread tiled EOS kernel.
      if (!h_ttiles.empty()) {
        enzo::staging::StagingPack tpack;
        const auto s_td = tpack.reserve(h_tdescs);
        const auto s_tt = tpack.reserve(h_ttiles);
        tpack.allocate();
        tpack.copy_in(s_td, h_tdescs);
        tpack.copy_in(s_tt, h_ttiles);
        tpack.upload(0, enzo::target::FieldGroupIndex::kCount);
        const auto *d_td = tpack.device_ptr(s_td);
        const auto *d_tt = tpack.device_ptr(s_tt);
        const Real tiny_v = static_cast<Real>(tiny_number);
        const Real inv_mu_metal = Real(1.0) / Real(16.0);
        enzo::batch::for_each_tiled_batch<256>(
            d_tt, h_ttiles.size(),
            [d_td, tiny_v, inv_mu_metal](std::int32_t desc_idx, std::int32_t ci_i32) noexcept {
              const MorayTempGridDesc td = d_td[desc_idx];
              const int ci = static_cast<int>(ci_i32);
              if (ci >= td.size || td.d_baryon_slab == nullptr)
                return;
              const std::size_t st = static_cast<std::size_t>(td.field_stride);
              const std::size_t c = static_cast<std::size_t>(ci);
              // Extract conserved hydro/MHD state and specific internal energy per cell.
              const Real rho = td.d_baryon_slab[static_cast<std::size_t>(td.f_dens) * st + c];
              const Real te = td.d_baryon_slab[static_cast<std::size_t>(td.f_te) * st + c];
              const Real ge = td.use_dual
                                  ? td.d_baryon_slab[static_cast<std::size_t>(td.f_ge) * st + c]
                                  : Real(0.0);
              const Real v1 = td.d_baryon_slab[static_cast<std::size_t>(td.f_v1) * st + c];
              const Real v2 = (td.max_vel > 1)
                                  ? td.d_baryon_slab[static_cast<std::size_t>(td.f_v2) * st + c]
                                  : Real(0.0);
              const Real v3 = (td.max_vel > 2)
                                  ? td.d_baryon_slab[static_cast<std::size_t>(td.f_v3) * st + c]
                                  : Real(0.0);
              const Real b1 = td.is_mhd
                                  ? td.d_baryon_slab[static_cast<std::size_t>(td.f_b1) * st + c]
                                  : Real(0.0);
              const Real b2 = td.is_mhd
                                  ? td.d_baryon_slab[static_cast<std::size_t>(td.f_b2) * st + c]
                                  : Real(0.0);
              const Real b3 = td.is_mhd
                                  ? td.d_baryon_slab[static_cast<std::size_t>(td.f_b3) * st + c]
                                  : Real(0.0);
              const Real eint = enzo::eos::extract_internal_energy(te, ge, rho, v1, v2, v3, b1, b2,
                                                                   b3, td.use_dual != 0,
                                                                   td.is_mhd != 0, td.is_zeus != 0);
              Real pres = enzo::eos::apply_floor((td.gamma - Real(1.0)) * rho * eint, tiny_v);
              const Real min_p = td.min_support_coeff * (td.gamma - Real(1.0)) * rho * rho;
              pres = enzo::eos::apply_floor(pres, min_p);
              // Convert pressure to K using species mu and H2 vibrational gamma (6100 K).
              if (td.multi_species == 0) {
                td.d_temp_out[c] = enzo::eos::apply_floor(
                    td.temp_units * pres * td.mu_const / enzo::eos::apply_floor(rho, tiny_v),
                    Real(1.0));
              } else {
                const Real nd_base =
                    Real(0.25) * (td.d_baryon_slab[static_cast<std::size_t>(td.f_hei) * st + c] +
                                  td.d_baryon_slab[static_cast<std::size_t>(td.f_heii) * st + c] +
                                  td.d_baryon_slab[static_cast<std::size_t>(td.f_heiii) * st + c]) +
                    td.d_baryon_slab[static_cast<std::size_t>(td.f_hi) * st + c] +
                    td.d_baryon_slab[static_cast<std::size_t>(td.f_hii) * st + c] +
                    td.d_baryon_slab[static_cast<std::size_t>(td.f_de) * st + c];
                Real nd = nd_base;
                // Fold H2 rotational/vibrational modes (6100 K) into effective gamma.
                if (td.multi_species > 1) {
                  const Real nH2 =
                      Real(0.5) * (td.d_baryon_slab[static_cast<std::size_t>(td.f_h2i) * st + c] +
                                   td.d_baryon_slab[static_cast<std::size_t>(td.f_h2ii) * st + c]);
                  const Real nd_p = enzo::eos::apply_floor(nd_base, tiny_v);
                  const Real t_approx =
                      enzo::eos::apply_floor(td.temp_units * pres / (nd_p + nH2), Real(1.0));
                  const Real g1 = enzo::eos::compute_h2_gamma_eff(t_approx, nd_p, nH2, td.gamma);
                  pres *= (g1 - Real(1.0)) / (td.gamma - Real(1.0));
                  nd += td.d_baryon_slab[static_cast<std::size_t>(td.f_hm) * st + c] + nH2;
                }
                if (td.f_metal >= 0) {
                  nd += td.d_baryon_slab[static_cast<std::size_t>(td.f_metal) * st + c] *
                        inv_mu_metal;
                }
                td.d_temp_out[c] = enzo::eos::apply_floor(
                    pres * td.temp_units / enzo::eos::apply_floor(nd, tiny_v), Real(1.0));
              }
            });
      }
      // Upload host-computed H2-shielding/Compton temperatures bypassing the device EOS path.
      if (any_host_temp) {
        void *h_aux = enzo::device_pool::alloc_host_slab(aux_temp_bytes);
        for (int fid = 0; fid < total_grids; fid++) {
          const RTGridCtx &ctx = grid_ctx[fid];
          if (!ctx.is_local || ctx.is_secondary_replica || !ctx.valid ||
              dev_temp_off[fid] != kRTNoSlot)
            continue;
          if (h2sh_off[fid] != kRTNoSlot) {
            std::memcpy(static_cast<char *>(h_aux) + h2sh_off[fid], ctx.temp_h2_shield,
                        static_cast<std::size_t>(ctx.size) * sizeof(Real));
            enzo::device_pool::memcpy_h2d(static_cast<char *>(d_aux_temp_slab) + h2sh_off[fid],
                                          static_cast<char *>(h_aux) + h2sh_off[fid],
                                          static_cast<std::size_t>(ctx.size) * sizeof(Real), 0,
                                          enzo::target::FieldGroupIndex::kRtFields);
          }
          if (comp_off[fid] != kRTNoSlot) {
            std::memcpy(static_cast<char *>(h_aux) + comp_off[fid], ctx.temp_compton,
                        static_cast<std::size_t>(ctx.size) * sizeof(Real));
            enzo::device_pool::memcpy_h2d(static_cast<char *>(d_aux_temp_slab) + comp_off[fid],
                                          static_cast<char *>(h_aux) + comp_off[fid],
                                          static_cast<std::size_t>(ctx.size) * sizeof(Real), 0,
                                          enzo::target::FieldGroupIndex::kRtFields);
          }
        }
        enzo::device_pool::free_host_slab(h_aux, aux_temp_bytes);
      }
    }

    // Step 5 & 6: Per-level incremental VRAM-resident RTDeviceGridCtx cache keyed by each AMR
    // level's topology signature & SubgridMarker epoch. When fine levels (L6-L12, ~400 grids)
    // rebuild between RT substeps, coarse levels (L0-L5, ~36,800 grids) remain 100% resident in
    // VRAM and only the changed fine tail (~128 KiB vs 12 MiB) is rebuilt and uploaded!
    struct MorayDeviceGridCtxCache {
      int cached_dev = -1;
      int cached_nGrids0 = 0;
      void *cached_ifront_slab = nullptr;
      int cached_lvl_n[MAX_DEPTH_OF_HIERARCHY] = {};
      int cached_lvl_start[MAX_DEPTH_OF_HIERARCHY] = {};
      std::uint64_t cached_lvl_sig[MAX_DEPTH_OF_HIERARCHY] = {};
      std::uint64_t cached_lvl_epoch[MAX_DEPTH_OF_HIERARCHY] = {};
      std::size_t slab_bytes = 0;
      void *d_slab = nullptr;
      void *h_slab = nullptr;
      std::uint64_t busy_epoch = 0;
      ~MorayDeviceGridCtxCache() = default;

      void Release() noexcept {
#if defined(ENZO_GPU_GRAPHS)
        if (busy_epoch != 0u && busy_epoch == enzo::graph::current_sync_epoch()) {
          enzo::device_pool::sync_async_stream_if_dirty();
        }
#endif
        busy_epoch = 0u;
        if (d_slab != nullptr) {
          enzo::device_pool::free_device_slab(d_slab, slab_bytes);
          d_slab = nullptr;
        }
        if (h_slab != nullptr) {
          enzo::device_pool::free_host_slab(h_slab, slab_bytes);
          h_slab = nullptr;
        }
        slab_bytes = 0;
        cached_dev = -1;
        cached_nGrids0 = 0;
        cached_ifront_slab = nullptr;
        for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
          cached_lvl_n[l] = 0;
          cached_lvl_start[l] = 0;
          cached_lvl_sig[l] = 0;
          cached_lvl_epoch[l] = 0;
        }
      }
    };
    static MorayDeviceGridCtxCache g_dctx_cache;

    const bool can_cache_dctx =
        (!step.overlay_active && d_aux_temp_slab == nullptr && total_grids > 0);
    const int cur_dev = enzo::target::target_device();

    auto populate_dctx_entry = [&](int fid, enzo_rt::RTDeviceGridCtx &dc) {
      const RTGridCtx &ctx = grid_ctx[fid];
      dc = enzo_rt::RTDeviceGridCtx{};
      dc.level = static_cast<std::int32_t>(ctx.level);
      dc.grid_num = static_cast<std::int32_t>(ctx.grid_num);
      dc.proc = static_cast<std::int32_t>(ctx.proc);
      dc.parent_fid =
          (ctx.parent != nullptr) ? static_cast<std::int32_t>(ctx.parent->RTGridFlatID) : -1;
      dc.is_local = ctx.is_local ? 1 : 0;
      dc.valid = ctx.valid ? 1 : 0;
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
      if (!ctx.is_local || !ctx.valid) {
        return;
      }

      grid *g = ctx.g;
      dc.periodic_allowed = (g->GravityBoundaryType != SubGridIsolated && nGrids0 == 1) ? 1 : 0;
      if (ctx.is_secondary_replica) {
        if (!rt_overlay.BindSecondaryReplicaGPU(fid, dc)) {
          dc.valid = 0;
        }
        return;
      }

      dc.field_stride = static_cast<std::int64_t>(g->GetBaryonFieldStride());
      dc.d_baryon_slab = grid_dev_ready[fid] ? g->GetDeviceBaryonSlab() : nullptr;
      g_sm_cache.LookupGrid(fid, ctx, dc.all_self_marker, dc.d_subgrid_marker);
      if (track_ifront && d_ifront_slab != nullptr) {
        dc.d_ifront_mask = static_cast<std::uint8_t *>(d_ifront_slab) + ifront_off[fid];
      }
      if (d_aux_temp_slab != nullptr && !h2sh_off.empty() && h2sh_off[fid] != kRTNoSlot) {
        dc.d_temp_h2_shield =
            reinterpret_cast<const Real *>(static_cast<char *>(d_aux_temp_slab) + h2sh_off[fid]);
      }
      if (d_aux_temp_slab != nullptr && !comp_off.empty() && comp_off[fid] != kRTNoSlot) {
        dc.d_temp_compton =
            reinterpret_cast<const Real *>(static_cast<char *>(d_aux_temp_slab) + comp_off[fid]);
      }

      dc.f_dens = ctx.f_dens;
      dc.f_hi = ctx.f_hi;
      dc.f_hei = ctx.f_hei;
      dc.f_heii = ctx.f_heii;
      dc.f_h2i = ctx.f_h2i;
      dc.f_hii = ctx.f_hii;
      dc.f_hm = ctx.f_hm;
      dc.f_h2ii = ctx.f_h2ii;
      dc.f_de = ctx.f_de;
      dc.f_kph0 = ctx.f_kph0;
      dc.f_kph1 = ctx.f_kph1;
      dc.f_kph2 = ctx.f_kph2;
      dc.f_gamma = ctx.f_gamma;
      dc.f_kdissH2I = ctx.f_kdissH2I;
      dc.f_kphHM = ctx.f_kphHM;
      dc.f_kdissH2II = ctx.f_kdissH2II;
      dc.f_rpres0 = ctx.f_rpres0;
      dc.f_rpres1 = ctx.f_rpres1;
      dc.f_rpres2 = ctx.f_rpres2;
      dc.f_ray_seg = ctx.f_ray_seg;
      dc.f_metal = ctx.f_metal;
      dc.f_sn_colour = ctx.f_sn_colour;
      dc.f_fuv_rate = ctx.f_fuv_rate;
      for (int di = 0; di < 6; ++di) {
        dc.f_dust[di] = ctx.f_dust[di];
      }
    };

    int stable_end_cached = 0;
    int tail_cnt_cached = 0;
    if (can_cache_dctx) {
      const std::size_t need_bytes = enzo::staging::align128(static_cast<std::size_t>(total_grids) *
                                                             sizeof(enzo_rt::RTDeviceGridCtx));
      int first_changed_lvl = 0;
      const bool slab_reusable =
          (g_dctx_cache.d_slab != nullptr && g_dctx_cache.h_slab != nullptr &&
           g_dctx_cache.slab_bytes >= need_bytes && g_dctx_cache.cached_dev == cur_dev &&
           g_dctx_cache.cached_nGrids0 == nGrids0 &&
           g_dctx_cache.cached_ifront_slab == d_ifront_slab);
      if (slab_reusable) {
        first_changed_lvl = MAX_DEPTH_OF_HIERARCHY;
        for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
          if (nGrids[l] != g_dctx_cache.cached_lvl_n[l] ||
              g_sm_cache.fid_start[l] != g_dctx_cache.cached_lvl_start[l] ||
              g_sm_cache.levels[l].cached_sig != g_dctx_cache.cached_lvl_sig[l] ||
              g_sm_cache.levels[l].cached_epoch != g_dctx_cache.cached_lvl_epoch[l]) {
            first_changed_lvl = l;
            break;
          }
        }
      } else {
        g_dctx_cache.Release();
        // Reserve 1.25x headroom so minor fine-level grid count fluctuations never reallocate.
        const std::size_t alloc_bytes = enzo::staging::align128(need_bytes + need_bytes / 4u);
        g_dctx_cache.d_slab = enzo::device_pool::alloc_device_slab(alloc_bytes);
        g_dctx_cache.h_slab = enzo::device_pool::alloc_host_slab(alloc_bytes);
        g_dctx_cache.slab_bytes = alloc_bytes;
      }

      auto *hc = static_cast<enzo_rt::RTDeviceGridCtx *>(g_dctx_cache.h_slab);
      auto *dc_dev = static_cast<enzo_rt::RTDeviceGridCtx *>(g_dctx_cache.d_slab);
#if defined(ENZO_GPU_GRAPHS)
      if (g_dctx_cache.busy_epoch != 0u &&
          g_dctx_cache.busy_epoch == enzo::graph::current_sync_epoch()) {
        enzo::device_pool::sync_async_stream_if_dirty();
      }
#endif
      const int stable_end = (first_changed_lvl >= MAX_DEPTH_OF_HIERARCHY)
                                 ? total_grids
                                 : g_sm_cache.fid_start[first_changed_lvl];

      // 1) For stable prefix [0..stable_end), verify device slab & SubgridMarker pointers and
      // patch only any grids whose slab residency or marker state transitioned.
      if (stable_end > 0) {
        static std::vector<std::uint8_t> s_dirty_mask;
        s_dirty_mask.assign(static_cast<std::size_t>(stable_end), 0);
        std::uint8_t *dirty_ptr = s_dirty_mask.data();
        int dirty_count = 0;
#ifdef _OPENMP
#pragma omp parallel for if (n_local_fids >= 64) schedule(static) reduction(+ : dirty_count)
#endif
        for (int li = 0; li < n_local_fids; li++) {
          const int fid = local_fids_ptr[li];
          if (fid >= stable_end) {
            continue;
          }
          const RTGridCtx &ctx = grid_ctx[fid];
          if (!ctx.valid) {
            continue;
          }
          grid *g = ctx.g;
          enzo_rt::RTDeviceGridCtx &dc = hc[fid];
          Real *cur_slab = grid_dev_ready[fid] ? g->GetDeviceBaryonSlab() : nullptr;
          const std::int64_t cur_stride = static_cast<std::int64_t>(g->GetBaryonFieldStride());
          std::uint8_t cur_sm_st = enzo_rt::kSubgridMarkerAllSelf;
          const std::int32_t *cur_sm_ptr = nullptr;
          g_sm_cache.LookupGrid(fid, ctx, cur_sm_st, cur_sm_ptr);
          std::uint8_t *cur_if_ptr =
              (track_ifront && d_ifront_slab != nullptr)
                  ? (static_cast<std::uint8_t *>(d_ifront_slab) + ifront_off[fid])
                  : nullptr;
          if (dc.d_baryon_slab != cur_slab || dc.field_stride != cur_stride ||
              dc.all_self_marker != cur_sm_st || dc.d_subgrid_marker != cur_sm_ptr ||
              dc.d_ifront_mask != cur_if_ptr) {
            dc.d_baryon_slab = cur_slab;
            dc.field_stride = cur_stride;
            dc.all_self_marker = cur_sm_st;
            dc.d_subgrid_marker = cur_sm_ptr;
            dc.d_ifront_mask = cur_if_ptr;
            dirty_ptr[fid] = 1;
            ++dirty_count;
          }
        }
        if (dirty_count > 0) {
          bool patched_async = false;
#if defined(ENZO_GPU_GRAPHS)
          if (enzo::graph::async_pipeline_enabled()) {
            auto &mgraph = enzo::graph::global_moray_wavefront_graph();
            if (static_cast<std::size_t>(dirty_count) * 8u >=
                static_cast<std::size_t>(stable_end)) {
              patched_async = mgraph.upload_async(
                  dc_dev, hc,
                  static_cast<std::size_t>(stable_end) * sizeof(enzo_rt::RTDeviceGridCtx));
            } else {
              bool ok_all = true;
              int fid = 0;
              while (fid < stable_end && ok_all) {
                if (dirty_ptr[fid] == 0) {
                  ++fid;
                  continue;
                }
                const int run_beg = fid;
                while (fid < stable_end && dirty_ptr[fid] != 0) {
                  ++fid;
                }
                ok_all = mgraph.upload_async(
                    dc_dev + run_beg, hc + run_beg,
                    static_cast<std::size_t>(fid - run_beg) * sizeof(enzo_rt::RTDeviceGridCtx));
              }
              patched_async = ok_all;
            }
            if (patched_async) {
              g_dctx_cache.busy_epoch = enzo::graph::current_sync_epoch();
            } else {
              mgraph.sync_stream();
            }
          }
#endif
          if (!patched_async) {
            if (static_cast<std::size_t>(dirty_count) * 8u >=
                static_cast<std::size_t>(stable_end)) {
              enzo::device_pool::memcpy_h2d(
                  dc_dev, hc,
                  static_cast<std::size_t>(stable_end) * sizeof(enzo_rt::RTDeviceGridCtx), 0,
                  enzo::target::FieldGroupIndex::kCount);
            } else {
              enzo::device_pool::ScopedBatchH2D patch_h2d;
              for (int fid = 0; fid < stable_end; fid++) {
                if (dirty_ptr[fid] != 0) {
                  enzo::device_pool::memcpy_h2d(dc_dev + fid, hc + fid,
                                                sizeof(enzo_rt::RTDeviceGridCtx), 0,
                                                enzo::target::FieldGroupIndex::kCount);
                }
              }
            }
          }
        }
      }

      // 2) For changed tail [stable_end..total_grids), rebuild and batch tail + meta + ctrl H2D.
      const int tail_cnt = total_grids - stable_end;
      stable_end_cached = stable_end;
      tail_cnt_cached = tail_cnt;
      if (tail_cnt > 0) {
#ifdef _OPENMP
#pragma omp parallel for if (tail_cnt >= 64) schedule(static)
#endif
        for (int fid = stable_end; fid < total_grids; fid++) {
          populate_dctx_entry(fid, hc[fid]);
        }
      }

      g_dctx_cache.cached_dev = cur_dev;
      g_dctx_cache.cached_nGrids0 = nGrids0;
      g_dctx_cache.cached_ifront_slab = d_ifront_slab;
      for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
        g_dctx_cache.cached_lvl_n[l] = nGrids[l];
        g_dctx_cache.cached_lvl_start[l] = g_sm_cache.fid_start[l];
        g_dctx_cache.cached_lvl_sig[l] = g_sm_cache.levels[l].cached_sig;
        g_dctx_cache.cached_lvl_epoch[l] = g_sm_cache.levels[l].cached_epoch;
      }

      const auto sl_prm = meta_pack.reserve<enzo_rt::MorayStepParams>(1);
      meta_pack.allocate();
      meta_pack.copy_in_scalar(sl_prm, prm);
      gpu.d_prm = meta_pack.device_ptr(sl_prm);
      gpu.d_grid_ctx = dc_dev;
      gpu.h_dctx_pinned_cache = hc;
      gpu.using_cached_dctx = true;
    } else {
      h_dctx.resize(static_cast<std::size_t>(total_grids));
#ifdef _OPENMP
#pragma omp parallel for if (total_grids >= 64) schedule(static)
#endif
      for (int fid = 0; fid < total_grids; fid++) {
        populate_dctx_entry(fid, h_dctx[fid]);
      }
      const auto sl_prm = meta_pack.reserve<enzo_rt::MorayStepParams>(1);
      const auto sl_dctx = meta_pack.reserve(h_dctx);
      meta_pack.allocate();
      meta_pack.copy_in_scalar(sl_prm, prm);
      meta_pack.copy_in(sl_dctx, h_dctx);
      gpu.sl_dctx = sl_dctx;
      gpu.d_prm = meta_pack.device_ptr(sl_prm);
      gpu.d_grid_ctx = meta_pack.device_ptr(sl_dctx);
      gpu.h_dctx_pinned_cache = nullptr;
      gpu.using_cached_dctx = false;
    }

    // Control buffers (counters[6], optional ray_segments[N], grid_touched[N], kdiss_touched[N],
    // need_grid[N], ss_hist[2*ss_count]). Track per-grid ray segments only when segment output
    // is requested or when the ATPHR RT overlay is active / due to re-probe (skips millions of
    // 64-bit GPU atomics, 300 KiB D2H, and 37k-grid host writebacks during cooldown / LB=0).
    const bool track_ray_seg = (RadiativeTransferOutputRaySegments != FALSE) ||
                               (RadiativeTransferLoadBalance != FALSE &&
                                (step.overlay_active || !rt_overlay.is_in_deep_cooldown()));
    gpu.track_ray_seg = track_ray_seg;
    const auto sl_cnt = ctrl_pack.reserve<std::int32_t>(enzo_rt::kNumCounters);
    const auto sl_rseg = ctrl_pack.reserve<unsigned long long>(
        track_ray_seg ? static_cast<std::size_t>(total_grids) : 1u);
    const auto sl_gt = ctrl_pack.reserve<std::uint8_t>(static_cast<std::size_t>(total_grids));
    const auto sl_kt = ctrl_pack.reserve<std::uint8_t>(static_cast<std::size_t>(total_grids));
    const auto sl_need = ctrl_pack.reserve<std::uint8_t>(static_cast<std::size_t>(total_grids));
    const auto sl_ss_hist =
        ctrl_pack.reserve<std::int32_t>(static_cast<std::size_t>(std::max(1, 2 * ss_count)));
    ctrl_pack.allocate();
    std::memset(ctrl_pack.host_ptr(sl_cnt), 0, sl_cnt.bytes);
    {
      bool tail_uploaded_async = false;
#if defined(ENZO_GPU_GRAPHS)
      if (gpu.using_cached_dctx && tail_cnt_cached > 0 &&
          enzo::graph::global_moray_wavefront_graph().upload_async(
              static_cast<enzo_rt::RTDeviceGridCtx *>(g_dctx_cache.d_slab) + stable_end_cached,
              static_cast<enzo_rt::RTDeviceGridCtx *>(g_dctx_cache.h_slab) + stable_end_cached,
              static_cast<std::size_t>(tail_cnt_cached) * sizeof(enzo_rt::RTDeviceGridCtx))) {
        tail_uploaded_async = true;
        g_dctx_cache.busy_epoch = enzo::graph::current_sync_epoch();
      }
#endif
      if (gpu.using_cached_dctx && tail_cnt_cached > 0 && !tail_uploaded_async) {
        enzo::device_pool::ScopedBatchH2D stage_all_h2d;
        enzo::device_pool::memcpy_h2d(
            static_cast<enzo_rt::RTDeviceGridCtx *>(g_dctx_cache.d_slab) + stable_end_cached,
            static_cast<enzo_rt::RTDeviceGridCtx *>(g_dctx_cache.h_slab) + stable_end_cached,
            static_cast<std::size_t>(tail_cnt_cached) * sizeof(enzo_rt::RTDeviceGridCtx), 0,
            enzo::target::FieldGroupIndex::kCount);
      }
      bool meta_ctrl_async = false;
#if defined(ENZO_GPU_GRAPHS)
      {
        auto &mgraph = enzo::graph::global_moray_wavefront_graph();
        if (mgraph.upload_async(meta_pack.device_base(), meta_pack.host_base(),
                                meta_pack.total_bytes()) &&
            mgraph.memset_zero_async(ctrl_pack.device_base(), ctrl_pack.total_bytes())) {
          meta_ctrl_async = true;
        }
      }
#endif
      if (!meta_ctrl_async) {
        std::memset(ctrl_pack.host_base(), 0, ctrl_pack.total_bytes());
        meta_pack.upload(0, enzo::target::FieldGroupIndex::kCount);
        ctrl_pack.upload(0, enzo::target::FieldGroupIndex::kCount);
      }
    }
    gpu.sl_cnt = sl_cnt;
    gpu.sl_rseg = sl_rseg;
    gpu.sl_gt = sl_gt;
    gpu.sl_kt = sl_kt;
    gpu.sl_need = sl_need;
    gpu.sl_ss_hist = sl_ss_hist;
    gpu.d_counters = ctrl_pack.device_ptr(sl_cnt);
    gpu.d_grid_ray_seg = track_ray_seg ? ctrl_pack.device_ptr(sl_rseg) : nullptr;
    gpu.d_grid_touched = ctrl_pack.device_ptr(sl_gt);
    gpu.d_kdiss_touched = ctrl_pack.device_ptr(sl_kt);
    gpu.d_need_grid = ctrl_pack.device_ptr(sl_need);
    gpu.d_ss_hist = ctrl_pack.device_ptr(sl_ss_hist);
    gpu.h_cnt_pinned = ctrl_pack.host_ptr(sl_cnt);
    gpu.h_need_pinned = ctrl_pack.host_ptr(sl_need);
    gpu.h_ss_hist_pinned = ctrl_pack.host_ptr(sl_ss_hist);
  }

  struct PersistentMorayQueues {
    enzo_rt::DevicePhotonQueue cur_q, nxt_q, remote_q, finished_q, paused_q;
    void *ipc_send_buf = nullptr;
    std::size_t ipc_send_cap = 0;
    void *ipc_recv_buf = nullptr;
    std::size_t ipc_recv_cap = 0;
    void *ensure_ipc_send(std::size_t bytes) {
      if (bytes == 0) {
        return ipc_send_buf;
      }
      if (ipc_send_buf == nullptr || ipc_send_cap < bytes) {
        if (ipc_send_buf != nullptr) {
          enzo::device_pool::free_device_slab(ipc_send_buf, ipc_send_cap);
        }
        const std::size_t alloc_b =
            std::max<std::size_t>(enzo::staging::align128(bytes),
                                  std::max<std::size_t>(ipc_send_cap * 2u, 4u * 1024u * 1024u));
        ipc_send_buf = enzo::device_pool::alloc_device_slab(alloc_b);
        ipc_send_cap = alloc_b;
      }
      return ipc_send_buf;
    }
    void *ensure_ipc_recv(std::size_t bytes) {
      if (bytes == 0) {
        return ipc_recv_buf;
      }
      if (ipc_recv_buf == nullptr || ipc_recv_cap < bytes) {
        if (ipc_recv_buf != nullptr) {
          enzo::device_pool::free_device_slab(ipc_recv_buf, ipc_recv_cap);
        }
        const std::size_t alloc_b =
            std::max<std::size_t>(enzo::staging::align128(bytes),
                                  std::max<std::size_t>(ipc_recv_cap * 2u, 4u * 1024u * 1024u));
        ipc_recv_buf = enzo::device_pool::alloc_device_slab(alloc_b);
        ipc_recv_cap = alloc_b;
      }
      return ipc_recv_buf;
    }
    ~PersistentMorayQueues() = default;
  };

#if defined(USE_MPI) && defined(ENZO_GPU_GRAPHS)
  // Persistent wave-loop scratch buffers and peer activity state for multi-rank NVLink/NVSwitch
  // GPU IPC exchanges across consecutive wavefront waves in one RT transport step.
  struct MorayIpcWaveState {
    bool peers_were_active = true;
    std::int32_t last_peer_paused_cnt = 1;
    bool peer_paused_known = false;
    std::int32_t peer_paused_cnt = 0;
    int ranks_with_paused = 0;
    bool err_exchanged = false;
    bool wave_sent_paused_remote = false;
    std::size_t wave_rem_active = 0;
    bool inline_peer_cnts_valid = false;
    std::int32_t accum_peer_send_cnt[enzo::graph::kMorayMaxInlinePeers] = {};
    std::int32_t early_flush_base = 256;
    std::vector<enzo_rt::DevicePhotonQueue::FieldLayout> send_layouts;
    std::vector<enzo_rt::DevicePhotonQueue::FieldLayout> recv_layouts;
    std::vector<std::size_t> send_offs;
    std::vector<std::size_t> recv_offs;
    std::vector<PhotonSoAView> h_peer_views;
    std::vector<enzo::mpi::GpuIpcPeerSpan> single_send_spans;
    std::vector<enzo::mpi::GpuIpcPeerSpan> single_recv_spans;
    std::vector<enzo::mpi::GpuIpcPeerSpan> bulk_send_spans;
    std::vector<enzo::mpi::GpuIpcPeerSpan> bulk_recv_spans;
    std::vector<PhotonSoAConstView> batch_views;
    std::vector<std::int32_t> batch_counts;
    std::vector<std::int32_t> peer_send_cnt;
    std::vector<std::int32_t> peer_recv_cnt;
    std::vector<std::int32_t> send_meta;
    std::vector<std::int32_t> recv_meta;

    void init(int num_procs) {
      static const std::int32_t cached_early_flush = static_cast<std::int32_t>(
          enzo::mpi::parse_env_int("ENZO_RT_IPC_EARLY_FLUSH_RAYS", 256, 0, 10000000));
      early_flush_base = cached_early_flush;
      const std::size_t np_sz = static_cast<std::size_t>(std::max(1, num_procs));
      send_layouts.resize(np_sz);
      recv_layouts.resize(np_sz);
      send_offs.assign(np_sz, 0u);
      recv_offs.assign(np_sz, 0u);
      h_peer_views.resize(np_sz);
      single_send_spans.reserve(np_sz);
      single_recv_spans.reserve(np_sz);
      bulk_send_spans.reserve(np_sz);
      bulk_recv_spans.reserve(np_sz);
      batch_views.reserve(np_sz);
      batch_counts.reserve(np_sz);
      peer_send_cnt.assign(np_sz, 0);
      peer_recv_cnt.assign(np_sz, 0);
      send_meta.assign(np_sz * 6u, 0);
      recv_meta.assign(np_sz * 6u, 0);
    }
  };

  static bool RtIpcDirectSlotEnabled() noexcept {
    static const bool enabled = enzo::mpi::env_flag_enabled("ENZO_RT_IPC_DIRECT_SLOT", true);
    return enabled;
  }

  // Ensures destination cur_q and (if clustering) paused_q can hold incoming IPC rays.
  static void EnsureMorayIpcRecvQueueCaps(PersistentMorayQueues &s_moray_q, std::size_t dst_cur_off,
                                          std::int32_t incoming_cnt, std::int32_t gpu_paused_cnt) {
    const std::size_t inc = static_cast<std::size_t>(incoming_cnt);
    const std::size_t need_cur = (dst_cur_off > 0u)
                                     ? (dst_cur_off + std::max<std::size_t>(inc, 1024u))
                                     : std::max<std::size_t>(4u * inc, 1024u);
    if (dst_cur_off > 0u) {
      if (s_moray_q.cur_q.capacity < need_cur || !s_moray_q.cur_q.is_full_capacity_layout()) {
        s_moray_q.cur_q.grow_and_repack_full_capacity(
            std::max<std::size_t>(need_cur, s_moray_q.cur_q.capacity * 2u), dst_cur_off);
      }
    } else {
      s_moray_q.cur_q.ensure_capacity(need_cur);
      s_moray_q.cur_q.rebind_full_capacity();
    }
    if (RadiativeTransferSourceClustering) {
      const std::size_t need_pau =
          static_cast<std::size_t>(gpu_paused_cnt) + std::max<std::size_t>(inc, 1024u);
      if (s_moray_q.paused_q.capacity < need_pau ||
          (gpu_paused_cnt > 0 && !s_moray_q.paused_q.is_full_capacity_layout())) {
        if (gpu_paused_cnt > 0) {
          s_moray_q.paused_q.grow_and_repack_full_capacity(
              std::max<std::size_t>(need_pau, s_moray_q.paused_q.capacity * 2u),
              static_cast<std::size_t>(gpu_paused_cnt));
        } else {
          s_moray_q.paused_q.ensure_capacity(need_pau);
          s_moray_q.paused_q.rebind_full_capacity();
        }
      } else {
        s_moray_q.paused_q.rebind_full_capacity();
      }
    }
  }

  // Pair (P == 2) NVLink IPC ray exchange with direct-slot push/zero-copy unpack.
  template <typename ServiceNeededFn>
  static void RunMorayGpuIpcPairExchange(
      MorayTransportStepCtx &step, MorayGpuTransportState &gpu, PersistentMorayQueues &s_moray_q,
      std::int32_t send_cnt, std::int32_t peer_rem_cnt, std::size_t dst_cur_off,
      bool allow_async_unpack, std::int32_t &gpu_paused_cnt, bool &hi_only_step,
      bool &ionizing_only_step, std::int32_t &out_cur_added, bool &need_grid_err,
      ServiceNeededFn &&service_needed_grids, bool pre_sent_single = false,
      void *pre_d_send_buf = nullptr, std::size_t pre_send_bytes = 0u) {
    out_cur_added = 0;
    need_grid_err = false;
    if (send_cnt <= 0 && peer_rem_cnt <= 0) {
      return;
    }
    const int peer_r = 1 - MyProcessorNumber;
    auto &mgraph = enzo::graph::global_moray_wavefront_graph();
    auto &gipc_rt = enzo::mpi::NodeGpuIpcP2P::get(enzo::mpi::GpuIpcChannelId::kDefault);
    const bool allow_direct = RtIpcDirectSlotEnabled() && !gipc_rt.mpi_cuda_active();
    const auto send_l =
        (send_cnt > 0 && !pre_sent_single)
            ? enzo_rt::DevicePhotonQueue::ComputeLayout(static_cast<std::size_t>(send_cnt))
            : enzo_rt::DevicePhotonQueue::FieldLayout{};
    const std::size_t send_bytes = pre_sent_single ? pre_send_bytes : send_l.total_bytes;
    const auto recv_l =
        (peer_rem_cnt > 0)
            ? enzo_rt::DevicePhotonQueue::ComputeLayout(static_cast<std::size_t>(peer_rem_cnt))
            : enzo_rt::DevicePhotonQueue::FieldLayout{};
    void *d_send_buf = pre_sent_single
                           ? pre_d_send_buf
                           : ((send_bytes > 0u) ? s_moray_q.ensure_ipc_send(send_bytes) : nullptr);
    if (send_cnt > 0 && !pre_sent_single) {
      const PhotonSoAView dst_v = enzo_rt::DevicePhotonQueue::BindView(d_send_buf, send_l);
      if (!mgraph.try_copy_slots(dst_v, 0, enzo_rt::make_const_view(s_moray_q.remote_q.d_view),
                                 send_cnt, /*do_sync=*/false)) {
        ENZO_FAIL("Moray GPU IPC: try_copy_slots failed for outgoing remote rays.\n");
      }
    }
    std::vector<enzo::mpi::GpuIpcPeerSpan> single_send_spans;
    std::vector<enzo::mpi::GpuIpcPeerSpan> bulk_send_spans;
    std::vector<enzo::mpi::GpuIpcPeerSpan> single_recv_spans;
    std::vector<enzo::mpi::GpuIpcPeerSpan> bulk_recv_spans;
    if (send_bytes > 0u && !pre_sent_single) {
      if (allow_direct && gipc_rt.can_send_single_shot(peer_r, send_bytes)) {
        single_send_spans.push_back({peer_r, 0u, send_bytes});
      } else {
        bulk_send_spans.push_back({peer_r, 0u, send_bytes});
      }
    }
    if (recv_l.total_bytes > 0u) {
      if (allow_direct && gipc_rt.can_send_single_shot(peer_r, recv_l.total_bytes)) {
        single_recv_spans.push_back({peer_r, 0u, recv_l.total_bytes});
      } else {
        bulk_recv_spans.push_back({peer_r, 0u, recv_l.total_bytes});
      }
    }
    void *recv_slot_ptr = nullptr;
    bool direct_zero_copy_recv = false;
    void *d_recv_buf = nullptr;
    if (!single_send_spans.empty()) {
      gipc_rt.send_device_spans_single(single_send_spans, d_send_buf, 1u,
                                       /*defer_flush=*/!single_recv_spans.empty());
    }
    if (!single_recv_spans.empty()) {
      direct_zero_copy_recv =
          gipc_rt.acquire_device_recvs_single(single_recv_spans, 1u, &recv_slot_ptr);
      if (!direct_zero_copy_recv) {
        gipc_rt.flush_pending_sends();
        d_recv_buf = s_moray_q.ensure_ipc_recv(recv_l.total_bytes);
        gipc_rt.wait_and_copy_device_recvs_single(single_recv_spans, d_recv_buf, 1u);
      }
    } else if (pre_sent_single) {
      gipc_rt.flush_pending_sends();
    }
    if (!bulk_send_spans.empty() || !bulk_recv_spans.empty()) {
      if (recv_l.total_bytes > 0u && d_recv_buf == nullptr) {
        d_recv_buf = s_moray_q.ensure_ipc_recv(recv_l.total_bytes);
      }
      (void)mgraph.sync_stream();
      gipc_rt.exchange_device_spans_bulk(bulk_send_spans, d_send_buf, bulk_recv_spans, d_recv_buf,
                                         1u);
    }
    if (peer_rem_cnt > 0) {
      EnsureMorayIpcRecvQueueCaps(s_moray_q, dst_cur_off, peer_rem_cnt, gpu_paused_cnt);
      void *const unpack_base = direct_zero_copy_recv ? recv_slot_ptr : d_recv_buf;
      const PhotonSoAConstView src_v =
          enzo_rt::make_const_view(enzo_rt::DevicePhotonQueue::BindView(unpack_base, recv_l));
      std::int32_t out_cnts[5] = {0, 0, 0, 0, 0};
      const bool do_sync = !allow_async_unpack;
      if (!mgraph.try_unpack_ipc_rays(src_v, peer_rem_cnt, s_moray_q.cur_q.d_view,
                                      static_cast<std::int32_t>(dst_cur_off),
                                      s_moray_q.paused_q.d_view, gpu_paused_cnt, gpu.d_grid_ctx,
                                      do_sync ? gpu.d_need_grid : nullptr, step.total_grids, iHI,
                                      iHeII, out_cnts, do_sync)) {
        ENZO_FAIL("Moray GPU IPC: try_unpack_ipc_rays failed.\n");
      }
      if (direct_zero_copy_recv) {
        if (do_sync) {
          gipc_rt.complete_recvs_already_synced();
        } else {
          gipc_rt.mark_recvs_consumed_on_active_stream();
        }
      }
      if (do_sync) {
        if (out_cnts[2] != 0) {
          hi_only_step = false;
        }
        if (out_cnts[3] != 0) {
          ionizing_only_step = false;
        }
        gpu_paused_cnt += out_cnts[1];
        out_cur_added = out_cnts[0];
        if (out_cnts[4] != 0 && !service_needed_grids()) {
          need_grid_err = true;
        }
      } else {
        out_cur_added = out_cnts[0];
      }
    }
  }

  // Pipelined GPU pack + optional async single-shot push for P > 2 NVSwitch IPC.
  static void PrepareMorayGpuIpcMultiSend(MorayGpuTransportState &gpu,
                                          PersistentMorayQueues &s_moray_q, MorayIpcWaveState &ipc,
                                          std::int32_t send_cnt,
                                          const std::vector<std::int32_t> &peer_send_cnt,
                                          int total_grids, bool push_single_now,
                                          void *&out_d_send_buf) {
    out_d_send_buf = nullptr;
    ipc.single_send_spans.clear();
    ipc.bulk_send_spans.clear();
    if (send_cnt <= 0) {
      return;
    }
    auto &mgraph = enzo::graph::global_moray_wavefront_graph();
    auto &gipc_rt = enzo::mpi::NodeGpuIpcP2P::get(enzo::mpi::GpuIpcChannelId::kDefault);
    const bool allow_direct = RtIpcDirectSlotEnabled() && !gipc_rt.mpi_cuda_active();
    std::size_t total_send_bytes = 0u;
    int non_empty_send_peers = 0;
    int only_send_peer = -1;
    for (int p = 0; p < NumberOfProcessors; ++p) {
      const std::size_t pu = static_cast<std::size_t>(p);
      ipc.send_layouts[pu].total_bytes = 0u;
      ipc.send_offs[pu] = 0u;
      if (p == MyProcessorNumber) {
        continue;
      }
      const std::int32_t sc = peer_send_cnt[pu];
      if (sc > 0) {
        ipc.send_layouts[pu] =
            enzo_rt::DevicePhotonQueue::ComputeLayout(static_cast<std::size_t>(sc));
        ipc.send_offs[pu] = total_send_bytes;
        total_send_bytes += enzo::staging::align128(ipc.send_layouts[pu].total_bytes);
        ++non_empty_send_peers;
        only_send_peer = p;
      }
    }
    void *d_send_buf =
        (total_send_bytes > 0u) ? s_moray_q.ensure_ipc_send(total_send_bytes) : nullptr;
    out_d_send_buf = d_send_buf;
    if (non_empty_send_peers <= 0) {
      return;
    }
    if (non_empty_send_peers == 1 &&
        peer_send_cnt[static_cast<std::size_t>(only_send_peer)] == send_cnt) {
      const std::size_t opu = static_cast<std::size_t>(only_send_peer);
      const PhotonSoAView dst_v = enzo_rt::DevicePhotonQueue::BindView(
          static_cast<char *>(d_send_buf) + ipc.send_offs[opu], ipc.send_layouts[opu]);
      if (!mgraph.try_copy_slots(dst_v, 0, enzo_rt::make_const_view(s_moray_q.remote_q.d_view),
                                 send_cnt, /*do_sync=*/false)) {
        ENZO_FAIL("Moray GPU IPC: try_copy_slots failed for outgoing multi-rank rays.\n");
      }
    } else {
      for (int p = 0; p < NumberOfProcessors; ++p) {
        const std::size_t pu = static_cast<std::size_t>(p);
        if (p != MyProcessorNumber && peer_send_cnt[pu] > 0) {
          ipc.h_peer_views[pu] = enzo_rt::DevicePhotonQueue::BindView(
              static_cast<char *>(d_send_buf) + ipc.send_offs[pu], ipc.send_layouts[pu]);
        } else {
          ipc.h_peer_views[pu] = PhotonSoAView{};
        }
      }
      if (!mgraph.try_scatter_remote_peers(
              enzo_rt::make_const_view(s_moray_q.remote_q.d_view), send_cnt, gpu.d_grid_ctx,
              total_grids, NumberOfProcessors, ipc.h_peer_views.data(), peer_send_cnt.data(),
              /*do_sync=*/false)) {
        ENZO_FAIL("Moray GPU IPC: try_scatter_remote_peers failed.\n");
      }
    }
    for (int p = 0; p < NumberOfProcessors; ++p) {
      if (p == MyProcessorNumber) {
        continue;
      }
      const std::size_t pu = static_cast<std::size_t>(p);
      const std::size_t sb = ipc.send_layouts[pu].total_bytes;
      if (sb > 0u) {
        const enzo::mpi::GpuIpcPeerSpan sp{p, ipc.send_offs[pu], sb};
        if (allow_direct && gipc_rt.can_send_single_shot(p, sb)) {
          ipc.single_send_spans.push_back(sp);
        } else {
          ipc.bulk_send_spans.push_back(sp);
        }
      }
    }
    if (push_single_now && !ipc.single_send_spans.empty()) {
      gipc_rt.send_device_spans_single(ipc.single_send_spans, d_send_buf, 1u,
                                       /*defer_flush=*/true);
    }
  }

  // Multi-peer (P > 2) NVSwitch IPC exchange + batched try_unpack_ipc_rays_multi.
  template <typename ServiceNeededFn>
  static void RunMorayGpuIpcMultiExchange(
      MorayTransportStepCtx &step, MorayGpuTransportState &gpu, PersistentMorayQueues &s_moray_q,
      MorayIpcWaveState &ipc, std::int32_t send_cnt, const std::vector<std::int32_t> &peer_send_cnt,
      const std::vector<std::int32_t> &peer_recv_cnt, std::size_t dst_cur_off,
      bool allow_async_unpack, std::int32_t &gpu_paused_cnt, bool &hi_only_step,
      bool &ionizing_only_step, std::int32_t &out_cur_added, bool &need_grid_err,
      ServiceNeededFn &&service_needed_grids, bool pre_packed_sent = false,
      void *pre_d_send_buf = nullptr) {
    out_cur_added = 0;
    need_grid_err = false;
    std::int32_t total_recv_cnt = 0;
    for (int p = 0; p < NumberOfProcessors; ++p) {
      if (p != MyProcessorNumber) {
        total_recv_cnt += peer_recv_cnt[static_cast<std::size_t>(p)];
      }
    }
    if (send_cnt <= 0 && total_recv_cnt <= 0) {
      return;
    }
    auto &mgraph = enzo::graph::global_moray_wavefront_graph();
    auto &gipc_rt = enzo::mpi::NodeGpuIpcP2P::get(enzo::mpi::GpuIpcChannelId::kDefault);
    const bool allow_direct = RtIpcDirectSlotEnabled() && !gipc_rt.mpi_cuda_active();
    void *d_send_buf = pre_d_send_buf;
    if (!pre_packed_sent) {
      PrepareMorayGpuIpcMultiSend(gpu, s_moray_q, ipc, send_cnt, peer_send_cnt, step.total_grids,
                                  /*push_single_now=*/false, d_send_buf);
    }
    std::size_t total_recv_bytes = 0u;
    ipc.single_recv_spans.clear();
    ipc.bulk_recv_spans.clear();
    for (int p = 0; p < NumberOfProcessors; ++p) {
      const std::size_t pu = static_cast<std::size_t>(p);
      ipc.recv_layouts[pu].total_bytes = 0u;
      ipc.recv_offs[pu] = 0u;
      if (p == MyProcessorNumber) {
        continue;
      }
      const std::int32_t rc = peer_recv_cnt[pu];
      if (rc > 0) {
        ipc.recv_layouts[pu] =
            enzo_rt::DevicePhotonQueue::ComputeLayout(static_cast<std::size_t>(rc));
        ipc.recv_offs[pu] = total_recv_bytes;
        total_recv_bytes += enzo::staging::align128(ipc.recv_layouts[pu].total_bytes);
        const std::size_t rb = ipc.recv_layouts[pu].total_bytes;
        const enzo::mpi::GpuIpcPeerSpan sp{p, ipc.recv_offs[pu], rb};
        if (allow_direct && gipc_rt.can_send_single_shot(p, rb)) {
          ipc.single_recv_spans.push_back(sp);
        } else {
          ipc.bulk_recv_spans.push_back(sp);
        }
      }
    }
    void *single_recv_slot_ptrs[enzo::mpi::NodeGpuIpcP2P::kMaxNodeRanks] = {};
    bool direct_zero_copy_recvs = false;
    void *d_recv_buf = nullptr;
    const bool can_try_zero_copy =
        (!ipc.single_recv_spans.empty() && ipc.bulk_recv_spans.empty() &&
         ipc.single_recv_spans.size() <=
             static_cast<std::size_t>(enzo::mpi::NodeGpuIpcP2P::kMaxNodeRanks));
    if (!pre_packed_sent && !ipc.single_send_spans.empty()) {
      gipc_rt.send_device_spans_single(ipc.single_send_spans, d_send_buf, 1u,
                                       /*defer_flush=*/can_try_zero_copy);
    }
    if (!ipc.single_recv_spans.empty()) {
      if (can_try_zero_copy) {
        direct_zero_copy_recvs =
            gipc_rt.acquire_device_recvs_single(ipc.single_recv_spans, 1u, single_recv_slot_ptrs);
      }
      if (!direct_zero_copy_recvs) {
        gipc_rt.flush_pending_sends();
        d_recv_buf = s_moray_q.ensure_ipc_recv(total_recv_bytes);
        gipc_rt.wait_and_copy_device_recvs_single(ipc.single_recv_spans, d_recv_buf, 1u);
      }
    } else if (pre_packed_sent) {
      gipc_rt.flush_pending_sends();
    }
    if (!ipc.bulk_send_spans.empty() || !ipc.bulk_recv_spans.empty()) {
      if (total_recv_bytes > 0u && d_recv_buf == nullptr) {
        d_recv_buf = s_moray_q.ensure_ipc_recv(total_recv_bytes);
      }
      (void)mgraph.sync_stream();
      gipc_rt.exchange_device_spans_bulk(ipc.bulk_send_spans, d_send_buf, ipc.bulk_recv_spans,
                                         d_recv_buf, 1u);
    }
    if (total_recv_cnt <= 0) {
      return;
    }
    EnsureMorayIpcRecvQueueCaps(s_moray_q, dst_cur_off, total_recv_cnt, gpu_paused_cnt);
    ipc.batch_views.clear();
    ipc.batch_counts.clear();
    if (direct_zero_copy_recvs) {
      for (std::size_t si = 0; si < ipc.single_recv_spans.size(); ++si) {
        const std::size_t pu = static_cast<std::size_t>(ipc.single_recv_spans[si].peer);
        const std::int32_t rc = peer_recv_cnt[pu];
        if (rc <= 0 || single_recv_slot_ptrs[si] == nullptr) {
          continue;
        }
        ipc.batch_views.push_back(enzo_rt::make_const_view(
            enzo_rt::DevicePhotonQueue::BindView(single_recv_slot_ptrs[si], ipc.recv_layouts[pu])));
        ipc.batch_counts.push_back(rc);
      }
    } else {
      for (int p = 0; p < NumberOfProcessors; ++p) {
        if (p == MyProcessorNumber) {
          continue;
        }
        const std::size_t pu = static_cast<std::size_t>(p);
        const std::int32_t rc = peer_recv_cnt[pu];
        if (rc <= 0) {
          continue;
        }
        ipc.batch_views.push_back(enzo_rt::make_const_view(enzo_rt::DevicePhotonQueue::BindView(
            static_cast<char *>(d_recv_buf) + ipc.recv_offs[pu], ipc.recv_layouts[pu])));
        ipc.batch_counts.push_back(rc);
      }
    }
    if (!ipc.batch_views.empty()) {
      std::int32_t out_cnts[5] = {0, 0, 0, 0, 0};
      const bool do_sync = !allow_async_unpack;
      if (!mgraph.try_unpack_ipc_rays_multi(
              ipc.batch_views.data(), ipc.batch_counts.data(),
              static_cast<int>(ipc.batch_views.size()), s_moray_q.cur_q.d_view,
              static_cast<std::int32_t>(dst_cur_off), s_moray_q.paused_q.d_view, gpu_paused_cnt,
              gpu.d_grid_ctx, do_sync ? gpu.d_need_grid : nullptr, step.total_grids, iHI, iHeII,
              out_cnts, do_sync)) {
        ENZO_FAIL("Moray GPU IPC: try_unpack_ipc_rays_multi failed.\n");
      }
      if (direct_zero_copy_recvs) {
        if (do_sync) {
          gipc_rt.complete_recvs_already_synced();
        } else {
          gipc_rt.mark_recvs_consumed_on_active_stream();
        }
      }
      if (do_sync) {
        if (out_cnts[2] != 0) {
          hi_only_step = false;
        }
        if (out_cnts[3] != 0) {
          ionizing_only_step = false;
        }
        out_cur_added = out_cnts[0];
        gpu_paused_cnt += out_cnts[1];
        if (out_cnts[4] != 0 && !service_needed_grids()) {
          need_grid_err = true;
        }
      } else {
        out_cur_added = out_cnts[0];
      }
    }
  }

  // Ensures `remote_q` has capacity for deferred paused-ray MRA regridding.
  static std::int32_t RunDeferredPausedRegridMra(MorayGpuTransportState &gpu,
                                                 PersistentMorayQueues &s_moray_q,
                                                 std::int32_t &gpu_paused_cnt,
                                                 std::int32_t &gpu_paused_regridded,
                                                 std::int32_t &out_err) {
    out_err = 0;
    if (gpu_paused_cnt <= gpu_paused_regridded) {
      return 0;
    }
    const std::size_t unreg = static_cast<std::size_t>(gpu_paused_cnt - gpu_paused_regridded);
    if (s_moray_q.remote_q.capacity < unreg || !s_moray_q.remote_q.is_full_capacity_layout()) {
      enzo::device_pool::sync_async_stream_if_dirty();
      const std::size_t grow_cap = std::max<std::size_t>(
          unreg, std::max<std::size_t>(s_moray_q.remote_q.capacity * 2u, 4096u));
      s_moray_q.remote_q.ensure_capacity(grow_cap);
      s_moray_q.remote_q.rebind_full_capacity();
    }
    std::int32_t regrid_rem_cnt = 0;
    if (!enzo::graph::global_moray_wavefront_graph().try_regrid_paused_mra(
            gpu.d_prm, gpu.d_grid_ctx, s_moray_q.paused_q.d_view, gpu_paused_regridded,
            gpu_paused_cnt, s_moray_q.remote_q.d_view,
            static_cast<std::int32_t>(s_moray_q.remote_q.capacity), 0, regrid_rem_cnt, out_err)) {
      ENZO_FAIL("Moray GPU IPC: deferred try_regrid_paused_mra failed.\n");
    }
    gpu_paused_regridded = gpu_paused_cnt;
    return regrid_rem_cnt;
  }

  // Exchanges outgoing remote photon packets across intra-node ranks directly in VRAM via
  // CUDA IPC P2P (supporting P == 2 fast pair path and P > 2 NVSwitch multi-peer path) and
  // executes deferred paused-ray MRA regridding once active rays drain globally.
  template <typename ServiceNeededFn>
  static bool ExchangeMorayGpuIpcRays(MorayTransportStepCtx &step, MorayGpuTransportState &gpu,
                                      PersistentMorayQueues &s_moray_q, MorayIpcWaveState &ipc,
                                      std::int32_t ipc_rem_cnt, std::int32_t &gpu_paused_cnt,
                                      std::int32_t &gpu_paused_regridded, bool &d_cur_has_vram_rays,
                                      std::size_t &vram_cur_count, bool &hi_only_step,
                                      bool &ionizing_only_step,
                                      ServiceNeededFn &&service_needed_grids) {
    if (!step.outgoing_remote.empty()) {
      ENZO_FAIL(
          "ExecuteMorayGpuWavefrontTransport: unexpected host outgoing_remote in GPU IPC "
          "mode.\n");
    }
    step.queue_a->clear();
    if (NumberOfProcessors == 2) {
      const int peer_r = 1 - MyProcessorNumber;
      auto &gipc_rt2 = enzo::mpi::NodeGpuIpcP2P::get(enzo::mpi::GpuIpcChannelId::kDefault);
      gipc_rt2.try_poll_pending_recvs();
      bool pre_sent_p2 = false;
      void *pre_d_send_p2 = nullptr;
      std::size_t pre_send_bytes_p2 = 0u;
      if (ipc_rem_cnt > 0 && step.any_err == 0 && RtIpcDirectSlotEnabled() &&
          !gipc_rt2.mpi_cuda_active()) {
        const auto send_l =
            enzo_rt::DevicePhotonQueue::ComputeLayout(static_cast<std::size_t>(ipc_rem_cnt));
        if (gipc_rt2.can_send_single_shot(peer_r, send_l.total_bytes)) {
          pre_d_send_p2 = s_moray_q.ensure_ipc_send(send_l.total_bytes);
          pre_send_bytes_p2 = send_l.total_bytes;
          const PhotonSoAView dst_v = enzo_rt::DevicePhotonQueue::BindView(pre_d_send_p2, send_l);
          if (!enzo::graph::global_moray_wavefront_graph().try_copy_slots(
                  dst_v, 0, enzo_rt::make_const_view(s_moray_q.remote_q.d_view), ipc_rem_cnt,
                  /*do_sync=*/false)) {
            ENZO_FAIL("Moray GPU IPC: pre-meta try_copy_slots failed (P=2).\n");
          }
          const std::vector<enzo::mpi::GpuIpcPeerSpan> p2_sp{{peer_r, 0u, send_l.total_bytes}};
          gipc_rt2.send_device_spans_single(p2_sp, pre_d_send_p2, 1u, /*defer_flush=*/true);
          pre_sent_p2 = true;
        }
      }
      const std::int32_t my_need_regrid =
          (RadiativeTransferSourceClustering && gpu_paused_cnt > gpu_paused_regridded) ? 1 : 0;
      const std::int32_t p2_flags = my_need_regrid | (ipc.wave_sent_paused_remote ? 2 : 0) |
                                    (!hi_only_step ? 4 : 0) | (!ionizing_only_step ? 8 : 0) |
                                    (pre_sent_p2 ? 16 : 0);
      std::int32_t send_meta[4] = {ipc_rem_cnt, step.any_err, gpu_paused_cnt, p2_flags};
      std::int32_t recv_meta[4] = {0, 0, 0, 0};
      MPI_Request meta_reqs[2] = {MPI_REQUEST_NULL, MPI_REQUEST_NULL};
      MPI_Irecv(recv_meta, 4, MPI_INT32_T, peer_r, enzo::mpi::Tag::kRtIpcWaveMeta, MPI_COMM_WORLD,
                &meta_reqs[0]);
      MPI_Isend(send_meta, 4, MPI_INT32_T, peer_r, enzo::mpi::Tag::kRtIpcWaveMeta, MPI_COMM_WORLD,
                &meta_reqs[1]);
      int meta_done = 0;
      while (!meta_done) {
        gipc_rt2.try_poll_pending_sends();
        gipc_rt2.try_poll_pending_recvs();
        MPI_Testall(2, meta_reqs, &meta_done, MPI_STATUSES_IGNORE);
      }
      gipc_rt2.try_poll_pending_sends();
      const std::int32_t peer_rem_cnt = recv_meta[0];
      ipc.peer_paused_known = true;
      ipc.peer_paused_cnt = recv_meta[2];
      ipc.last_peer_paused_cnt = recv_meta[2];
      ipc.ranks_with_paused = (gpu_paused_cnt > 0 ? 1 : 0) + (recv_meta[2] > 0 ? 1 : 0);
      ipc.peers_were_active = (peer_rem_cnt > 0 || ipc_rem_cnt > 0);
      if (recv_meta[1] != 0 && step.any_err == 0) {
        step.any_err = recv_meta[1];
      }
      if (step.any_err != 0) {
        gipc_rt2.flush_pending_sends();
        if ((recv_meta[3] & 16) != 0 && peer_rem_cnt > 0) {
          const auto rl =
              enzo_rt::DevicePhotonQueue::ComputeLayout(static_cast<std::size_t>(peer_rem_cnt));
          const std::vector<enzo::mpi::GpuIpcPeerSpan> drain_sp{{peer_r, 0u, rl.total_bytes}};
          gipc_rt2.discard_device_recvs_single(drain_sp, 1u);
        }
        return false;
      }
      if (ipc_rem_cnt > 0 || peer_rem_cnt > 0) {
        if (peer_rem_cnt > 0 && (recv_meta[3] & 4) != 0) {
          hi_only_step = false;
        }
        const bool allow_async_p2 = (ionizing_only_step && (recv_meta[3] & (2 | 8)) == 0);
        std::int32_t added_cur = 0;
        bool ng_err = false;
        RunMorayGpuIpcPairExchange(step, gpu, s_moray_q, ipc_rem_cnt, peer_rem_cnt, 0u,
                                   allow_async_p2, gpu_paused_cnt, hi_only_step, ionizing_only_step,
                                   added_cur, ng_err, service_needed_grids, pre_sent_p2,
                                   pre_d_send_p2, pre_send_bytes_p2);
        if (added_cur > 0) {
          d_cur_has_vram_rays = true;
          vram_cur_count = static_cast<std::size_t>(added_cur);
        }
        if (ng_err) {
          step.any_err = 9;
          return false;
        }
        return true;
      }
      if (RadiativeTransferSourceClustering && (my_need_regrid != 0 || (recv_meta[3] & 1) != 0)) {
        std::int32_t regrid_err = 0;
        const std::int32_t regrid_rem_cnt = RunDeferredPausedRegridMra(
            gpu, s_moray_q, gpu_paused_cnt, gpu_paused_regridded, regrid_err);
        if (regrid_err != 0) {
          step.any_err = regrid_err;
        }
        std::int32_t rg_send[2] = {regrid_rem_cnt, step.any_err};
        std::int32_t rg_recv[2] = {0, 0};
        MPI_Sendrecv(rg_send, 2, MPI_INT32_T, peer_r, enzo::mpi::Tag::kRtIpcRegridMeta, rg_recv, 2,
                     MPI_INT32_T, peer_r, enzo::mpi::Tag::kRtIpcRegridMeta, MPI_COMM_WORLD,
                     MPI_STATUS_IGNORE);
        if (rg_recv[1] != 0 && step.any_err == 0) {
          step.any_err = rg_recv[1];
        }
        if (step.any_err != 0) {
          return false;
        }
        if (regrid_rem_cnt > 0 || rg_recv[0] > 0) {
          std::int32_t added_cur = 0;
          bool ng_err = false;
          RunMorayGpuIpcPairExchange(step, gpu, s_moray_q, regrid_rem_cnt, rg_recv[0], 0u,
                                     /*allow_async_unpack=*/false, gpu_paused_cnt, hi_only_step,
                                     ionizing_only_step, added_cur, ng_err, service_needed_grids);
          gpu_paused_regridded = gpu_paused_cnt;
          if (ng_err) {
            step.any_err = 9;
            return false;
          }
          ipc.peer_paused_cnt += regrid_rem_cnt;
          ipc.last_peer_paused_cnt = ipc.peer_paused_cnt;
          ipc.ranks_with_paused = (gpu_paused_cnt > 0 ? 1 : 0) + (ipc.peer_paused_cnt > 0 ? 1 : 0);
        }
      }
      return false;
    }

    // Multi-rank (P > 2) NVSwitch IPC path.
    std::fill(ipc.peer_send_cnt.begin(), ipc.peer_send_cnt.end(), 0);
    if (ipc_rem_cnt > 0 && step.any_err == 0) {
      bool use_inline = false;
      if (ipc.inline_peer_cnts_valid) {
        std::int64_t inline_sum = 0;
        for (int p = 0; p < NumberOfProcessors; ++p) {
          if (p != MyProcessorNumber) {
            const std::int32_t c = ipc.accum_peer_send_cnt[p];
            if (c < 0) {
              inline_sum = -1;
              break;
            }
            inline_sum += static_cast<std::int64_t>(c);
          }
        }
        if (inline_sum == static_cast<std::int64_t>(ipc_rem_cnt)) {
          use_inline = true;
          for (int p = 0; p < NumberOfProcessors; ++p) {
            ipc.peer_send_cnt[static_cast<std::size_t>(p)] =
                (p == MyProcessorNumber) ? 0 : ipc.accum_peer_send_cnt[p];
          }
        }
      }
      if (!use_inline) {
        if (!enzo::graph::global_moray_wavefront_graph().try_count_remote_peers(
                enzo_rt::make_const_view(s_moray_q.remote_q.d_view), ipc_rem_cnt, gpu.d_grid_ctx,
                step.total_grids, NumberOfProcessors, ipc.peer_send_cnt.data())) {
          ENZO_FAIL("Moray GPU IPC: try_count_remote_peers failed.\n");
        }
        ipc.peer_send_cnt[static_cast<std::size_t>(MyProcessorNumber)] = 0;
      }
    }
    std::int32_t my_out_total = 0;
    for (int p = 0; p < NumberOfProcessors; ++p) {
      my_out_total += ipc.peer_send_cnt[static_cast<std::size_t>(p)];
    }
    auto &gipc_rtm = enzo::mpi::NodeGpuIpcP2P::get(enzo::mpi::GpuIpcChannelId::kDefault);
    gipc_rtm.try_poll_pending_recvs();
    void *pre_d_send_multi = nullptr;
    bool pre_packed_multi = false;
    if (my_out_total > 0 && step.any_err == 0) {
      PrepareMorayGpuIpcMultiSend(gpu, s_moray_q, ipc, ipc_rem_cnt, ipc.peer_send_cnt,
                                  step.total_grids, /*push_single_now=*/true, pre_d_send_multi);
      pre_packed_multi = true;
    }
    const std::int32_t my_rem_act = static_cast<std::int32_t>(ipc.wave_rem_active);
    const bool my_need_regrid =
        (RadiativeTransferSourceClustering && gpu_paused_cnt > gpu_paused_regridded);
    const std::int32_t my_flags = (ipc.wave_sent_paused_remote ? 1 : 0) |
                                  (!ionizing_only_step ? 2 : 0) | (my_need_regrid ? 4 : 0) |
                                  (!hi_only_step ? 8 : 0);
    for (int p = 0; p < NumberOfProcessors; ++p) {
      const std::size_t base = static_cast<std::size_t>(p) * 6u;
      ipc.send_meta[base + 0u] = ipc.peer_send_cnt[static_cast<std::size_t>(p)];
      ipc.send_meta[base + 1u] = step.any_err;
      ipc.send_meta[base + 2u] = gpu_paused_cnt;
      ipc.send_meta[base + 3u] = my_out_total;
      ipc.send_meta[base + 4u] = my_rem_act;
      ipc.send_meta[base + 5u] = my_flags;
    }
    if (pre_packed_multi) {
      for (const auto &sp : ipc.single_send_spans) {
        ipc.send_meta[static_cast<std::size_t>(sp.peer) * 6u + 5u] |= 16;
      }
    }
    MPI_Request a2a_req = MPI_REQUEST_NULL;
    MPI_Ialltoall(ipc.send_meta.data(), 6, MPI_INT32_T, ipc.recv_meta.data(), 6, MPI_INT32_T,
                  MPI_COMM_WORLD, &a2a_req);
    int a2a_done = 0;
    while (!a2a_done) {
      gipc_rtm.try_poll_pending_sends();
      gipc_rtm.try_poll_pending_recvs();
      MPI_Test(&a2a_req, &a2a_done, MPI_STATUS_IGNORE);
    }
    gipc_rtm.try_poll_pending_sends();
    std::fill(ipc.peer_recv_cnt.begin(), ipc.peer_recv_cnt.end(), 0);
    std::int64_t global_sent = my_out_total;
    std::int64_t global_active = static_cast<std::int64_t>(ipc.wave_rem_active);
    std::int64_t peer_sent_or_active = 0;
    std::int64_t peer_paused_sum = 0;
    int paused_rank_cnt = (gpu_paused_cnt > 0) ? 1 : 0;
    bool any_recv_paused_or_nonion = false;
    bool any_rank_needs_regrid = my_need_regrid;
    for (int p = 0; p < NumberOfProcessors; ++p) {
      if (p == MyProcessorNumber) {
        continue;
      }
      const std::size_t pu = static_cast<std::size_t>(p);
      const std::size_t base = pu * 6u;
      const std::int32_t rc = ipc.recv_meta[base + 0u];
      ipc.peer_recv_cnt[pu] = rc;
      const std::int32_t rflags = ipc.recv_meta[base + 5u];
      if (rc > 0 && (rflags & 3) != 0) {
        any_recv_paused_or_nonion = true;
      }
      if (rc > 0 && (rflags & 8) != 0) {
        hi_only_step = false;
      }
      if ((rflags & 4) != 0) {
        any_rank_needs_regrid = true;
      }
      if (ipc.recv_meta[base + 1u] != 0 && step.any_err == 0) {
        step.any_err = ipc.recv_meta[base + 1u];
      }
      if (ipc.recv_meta[base + 2u] > 0) {
        ++paused_rank_cnt;
      }
      peer_paused_sum += static_cast<std::int64_t>(ipc.recv_meta[base + 2u]);
      global_sent += static_cast<std::int64_t>(ipc.recv_meta[base + 3u]);
      global_active += static_cast<std::int64_t>(ipc.recv_meta[base + 4u]);
      peer_sent_or_active += static_cast<std::int64_t>(ipc.recv_meta[base + 3u]) +
                             static_cast<std::int64_t>(ipc.recv_meta[base + 4u]) +
                             static_cast<std::int64_t>(ipc.peer_send_cnt[pu]);
    }
    ipc.peers_were_active = (peer_sent_or_active > 0);
    ipc.peer_paused_known = true;
    ipc.ranks_with_paused = paused_rank_cnt;
    ipc.peer_paused_cnt =
        (peer_paused_sum > static_cast<std::int64_t>(std::numeric_limits<std::int32_t>::max()))
            ? std::numeric_limits<std::int32_t>::max()
            : static_cast<std::int32_t>(peer_paused_sum);
    ipc.last_peer_paused_cnt = ipc.peer_paused_cnt;
    if (step.any_err != 0) {
      gipc_rtm.flush_pending_sends();
      std::vector<enzo::mpi::GpuIpcPeerSpan> drain_recvs;
      for (int p = 0; p < NumberOfProcessors; ++p) {
        if (p == MyProcessorNumber) {
          continue;
        }
        const std::size_t pu = static_cast<std::size_t>(p);
        const std::int32_t rc = ipc.peer_recv_cnt[pu];
        const std::int32_t rflags = ipc.recv_meta[pu * 6u + 5u];
        if (rc > 0 && (rflags & 16) != 0) {
          const auto rl = enzo_rt::DevicePhotonQueue::ComputeLayout(static_cast<std::size_t>(rc));
          drain_recvs.push_back({p, 0u, rl.total_bytes});
        }
      }
      if (!drain_recvs.empty()) {
        gipc_rtm.discard_device_recvs_single(drain_recvs, 1u);
      }
      return false;
    }
    if (global_sent > 0 || global_active > 0) {
      std::int32_t added_cur = 0;
      bool ng_err = false;
      const bool allow_async_unpack = (!any_recv_paused_or_nonion && ionizing_only_step);
      RunMorayGpuIpcMultiExchange(step, gpu, s_moray_q, ipc, ipc_rem_cnt, ipc.peer_send_cnt,
                                  ipc.peer_recv_cnt, ipc.wave_rem_active, allow_async_unpack,
                                  gpu_paused_cnt, hi_only_step, ionizing_only_step, added_cur,
                                  ng_err, service_needed_grids, pre_packed_multi, pre_d_send_multi);
      const std::size_t next_vram_cnt = ipc.wave_rem_active + static_cast<std::size_t>(added_cur);
      if (next_vram_cnt > 0u) {
        d_cur_has_vram_rays = true;
        vram_cur_count = next_vram_cnt;
      }
      if (ng_err) {
        step.any_err = 9;
        return false;
      }
      return true;
    }
    if (RadiativeTransferSourceClustering && any_rank_needs_regrid) {
      std::int32_t regrid_err = 0;
      const std::int32_t regrid_rem_cnt = RunDeferredPausedRegridMra(
          gpu, s_moray_q, gpu_paused_cnt, gpu_paused_regridded, regrid_err);
      if (regrid_err != 0) {
        step.any_err = regrid_err;
      }
      std::fill(ipc.peer_send_cnt.begin(), ipc.peer_send_cnt.end(), 0);
      if (regrid_rem_cnt > 0 && step.any_err == 0) {
        if (!enzo::graph::global_moray_wavefront_graph().try_count_remote_peers(
                enzo_rt::make_const_view(s_moray_q.remote_q.d_view), regrid_rem_cnt, gpu.d_grid_ctx,
                step.total_grids, NumberOfProcessors, ipc.peer_send_cnt.data())) {
          ENZO_FAIL("Moray GPU IPC: deferred try_count_remote_peers failed.\n");
        }
        ipc.peer_send_cnt[static_cast<std::size_t>(MyProcessorNumber)] = 0;
      }
      std::int32_t my_rg_total = 0;
      for (int p = 0; p < NumberOfProcessors; ++p) {
        my_rg_total += ipc.peer_send_cnt[static_cast<std::size_t>(p)];
      }
      for (int p = 0; p < NumberOfProcessors; ++p) {
        const std::size_t base = static_cast<std::size_t>(p) * 3u;
        ipc.send_meta[base + 0u] = ipc.peer_send_cnt[static_cast<std::size_t>(p)];
        ipc.send_meta[base + 1u] = step.any_err;
        ipc.send_meta[base + 2u] = my_rg_total;
      }
      MPI_Alltoall(ipc.send_meta.data(), 3, MPI_INT32_T, ipc.recv_meta.data(), 3, MPI_INT32_T,
                   MPI_COMM_WORLD);
      std::fill(ipc.peer_recv_cnt.begin(), ipc.peer_recv_cnt.end(), 0);
      std::int64_t global_rg_sent = my_rg_total;
      for (int p = 0; p < NumberOfProcessors; ++p) {
        if (p == MyProcessorNumber) {
          continue;
        }
        const std::size_t pu = static_cast<std::size_t>(p);
        const std::size_t base = pu * 3u;
        ipc.peer_recv_cnt[pu] = ipc.recv_meta[base + 0u];
        if (ipc.recv_meta[base + 1u] != 0 && step.any_err == 0) {
          step.any_err = ipc.recv_meta[base + 1u];
        }
        global_rg_sent += static_cast<std::int64_t>(ipc.recv_meta[base + 2u]);
      }
      if (step.any_err != 0) {
        return false;
      }
      if (global_rg_sent > 0) {
        std::int32_t added_cur = 0;
        bool ng_err = false;
        RunMorayGpuIpcMultiExchange(step, gpu, s_moray_q, ipc, regrid_rem_cnt, ipc.peer_send_cnt,
                                    ipc.peer_recv_cnt, 0u, /*allow_async_unpack=*/false,
                                    gpu_paused_cnt, hi_only_step, ionizing_only_step, added_cur,
                                    ng_err, service_needed_grids);
        gpu_paused_regridded = gpu_paused_cnt;
        if (ng_err) {
          step.any_err = 9;
          return false;
        }
        ipc.peer_paused_cnt = std::max<std::int32_t>(ipc.peer_paused_cnt, 1);
        ipc.last_peer_paused_cnt = ipc.peer_paused_cnt;
        ipc.ranks_with_paused = std::max(ipc.ranks_with_paused, 2);
      }
    }
    return false;
  }
#endif

  // Runs the end-of-hop SuperSource frontier merge directly in GPU VRAM
  // (using the single-rank / solo-paused-rank fused frontier path or MPI-reduced histogram +
  // MergePausedPhotonsDevice). Returns the local number of merged SuperSources.
  template <typename DrainPausedFn, typename RegridPausedFn>
  static int RunMorayGpuFrontierPausedMerge(
      MorayTransportStepCtx &step, MorayGpuTransportState &gpu, PersistentMorayQueues &s_moray_q,
      std::int32_t &gpu_paused_cnt, std::int32_t &gpu_paused_regridded, bool &d_cur_has_vram_rays,
      std::size_t &vram_cur_count, std::vector<std::uint8_t> &gpu_ready_sid_mask,
      bool ipc_peer_paused_known, std::int32_t ipc_peer_paused_cnt, int ipc_ranks_with_paused,
      bool &out_global_merges_known_nonzero, DrainPausedFn &&drain_recv_paused_grids_to_vram,
      RegridPausedFn &&ensure_paused_regridded) {
    int local_merges = 0;
    out_global_merges_known_nonzero = false;
    drain_recv_paused_grids_to_vram();
    ensure_paused_regridded();
    const std::int32_t ss_count = step.ss_count;
    const enzo_rt::SuperSourceTable &ss_table = *step.ss_table;
    if (ss_count > 0) {
      bool ran_fused_frontier = false;
#if defined(ENZO_GPU_GRAPHS)
      const bool solo_paused_rank =
          (NumberOfProcessors == 1) || (ipc_peer_paused_known && ipc_peer_paused_cnt == 0);
      if (solo_paused_rank && gpu_paused_cnt > 0 && enzo::graph::graphs_enabled()) {
        std::int32_t merged_vram_cnt = 0;
        ran_fused_frontier = enzo::rt::TryMergeFrontierPausedPhotonsDevice(
            s_moray_q.paused_q, gpu_paused_cnt, s_moray_q.cur_q, 0, merged_vram_cnt,
            gpu.prm.ss_table, gpu.d_ss_hist, local_merges);
        if (ran_fused_frontier) {
          gpu_paused_regridded = gpu_paused_cnt;
          if (merged_vram_cnt > 0) {
            d_cur_has_vram_rays = true;
            vram_cur_count = static_cast<std::size_t>(merged_vram_cnt);
          }
        }
      }
#endif
      const bool peer_solo_paused =
          (ipc_peer_paused_known && gpu_paused_cnt == 0 && ipc_ranks_with_paused == 1);
      if (!ran_fused_frontier && !peer_solo_paused) {
        std::memset(gpu.h_ss_hist_pinned, 0,
                    static_cast<std::size_t>(ss_count) * sizeof(std::int32_t));
        if (gpu_paused_cnt > 0) {
          bool ran_hist = false;
#if defined(ENZO_GPU_GRAPHS)
          if (enzo::graph::graphs_enabled()) {
            ran_hist = enzo::graph::global_moray_wavefront_graph().try_ss_hist(
                enzo_rt::make_const_view(s_moray_q.paused_q.d_view), gpu_paused_cnt, ss_count,
                gpu.d_ss_hist, gpu.h_ss_hist_pinned);
          }
#endif
          if (!ran_hist) {
            enzo::device_pool::sync_async_stream_if_dirty();
            gpu.ctrl_pack.upload_slice(gpu.sl_ss_hist, 0, enzo::target::FieldGroupIndex::kCount);
            enzo_rt::AccumulateSuperSourceHistDevice(
                enzo_rt::make_const_view(s_moray_q.paused_q.d_view), gpu_paused_cnt, ss_count,
                gpu.d_ss_hist);
            gpu.ctrl_pack.download_slice(gpu.sl_ss_hist, 0, enzo::target::FieldGroupIndex::kCount);
          }
        }
#ifdef USE_MPI
        const bool did_global_hist =
            (NumberOfProcessors > 1 && !(ipc_peer_paused_known && ipc_peer_paused_cnt == 0));
        if (did_global_hist) {
          MPI_Allreduce(MPI_IN_PLACE, gpu.h_ss_hist_pinned, ss_count, MPI_INT, MPI_SUM,
                        MPI_COMM_WORLD);
        }
#else
        const bool did_global_hist = false;
#endif
        const bool any_frontier_ready = enzo::rt::ComputeFrontierReadySuperSources(
            ss_table, gpu.h_ss_hist_pinned, gpu_ready_sid_mask);
        if (did_global_hist && any_frontier_ready) {
          out_global_merges_known_nonzero = true;
        }
        if (any_frontier_ready && gpu_paused_cnt > 0) {
          std::int32_t merged_vram_cnt = 0;
          local_merges = enzo::rt::MergePausedPhotonsDevice(
              s_moray_q.paused_q, gpu_paused_cnt, s_moray_q.cur_q, 0, merged_vram_cnt, ss_table,
              gpu.prm.ss_table, gpu_ready_sid_mask.data());
          gpu_paused_regridded = gpu_paused_cnt;
          if (merged_vram_cnt > 0) {
            d_cur_has_vram_rays = true;
            vram_cur_count = static_cast<std::size_t>(merged_vram_cnt);
          }
        }
      }
    } else if (gpu_paused_cnt > 0) {
      // Flat merge fallback when no SuperSource hierarchy exists (ss_count == 0).
      std::int32_t merged_vram_cnt = 0;
      local_merges =
          enzo::rt::MergePausedPhotonsDevice(s_moray_q.paused_q, gpu_paused_cnt, s_moray_q.cur_q, 0,
                                             merged_vram_cnt, ss_table, gpu.prm.ss_table, nullptr);
      gpu_paused_regridded = gpu_paused_cnt;
      if (merged_vram_cnt > 0) {
        d_cur_has_vram_rays = true;
        vram_cur_count = static_cast<std::size_t>(merged_vram_cnt);
      }
    }
    return local_merges;
  }

  // Performs the coalesced control-pack D2H readback, applies Tier-2 secondary
  // replica fan-in, runs ReduceMorayIfrontMaxDevice, syncs primary grid photon
  // counts, releases temporary device slabs, and checks transport error flags.
  static void FinalizeMorayGpuTransportReadback(MorayTransportStepCtx &step,
                                                MorayGpuTransportState &gpu,
                                                enzo_rt::RTDeviceGridCtx *h_dctx_arr,
                                                bool ionizing_only_step) {
    const auto &grid_ctx = step.grid_ctx;
    auto &rt_overlay = *step.rt_overlay;
    const bool overlay_active = step.overlay_active;
    const bool track_ifront = step.track_ifront;

    const std::size_t dl_beg = gpu.track_ray_seg ? gpu.sl_rseg.offset : gpu.sl_gt.offset;
    const std::size_t dl_end = gpu.sl_kt.offset + gpu.sl_kt.bytes;
    gpu.ctrl_pack.download_slice(
        enzo::staging::Slice<std::uint8_t>{dl_beg, dl_end - dl_beg, dl_end - dl_beg}, 0,
        enzo::target::FieldGroupIndex::kCount);
    auto *h_gt = gpu.ctrl_pack.host_ptr(gpu.sl_gt);
    auto *h_kt = gpu.ctrl_pack.host_ptr(gpu.sl_kt);
    const auto *h_rseg = gpu.ctrl_pack.host_ptr(gpu.sl_rseg);

    const int n_loc_post = static_cast<int>(step.local_fids.size());
    const int *const loc_post_ptr = step.local_fids.data();
    if (gpu.track_ray_seg) {
#ifdef _OPENMP
#pragma omp parallel for if (!overlay_active && n_loc_post >= 256) schedule(static)
#endif
      for (int li = 0; li < n_loc_post; li++) {
        const int fid = loc_post_ptr[li];
        if (!grid_ctx[fid].valid)
          continue;
        if (grid_ctx[fid].is_secondary_replica) {
          rt_overlay.NoteSecondaryReplicaTouched(fid, h_gt[fid] != 0, h_kt[fid] != 0,
                                                 static_cast<std::uint64_t>(h_rseg[fid]));
        } else {
          grid_ctx[fid].g->SetRTRaySegmentsLastStep(static_cast<std::uint64_t>(h_rseg[fid]));
        }
      }
    }

    if (overlay_active && rt_overlay.has_tier2_replicas()) {
      if (rt_overlay.ReduceTier2ReplicasAfterTransport(step.Grids, step.nGrids,
                                                       /*gpu_transport_used=*/true, h_gt, h_kt,
                                                       h_dctx_arr) == FAIL) {
        ENZO_FAIL("Error in ReduceTier2ReplicasAfterTransport (GPU).\n");
      }
    }

    std::vector<enzo_rt::IfrontReduceSlot> if_slots;
    if (!track_ifront) {
#ifdef _OPENMP
#pragma omp parallel for if (n_loc_post >= 256) schedule(static)
#endif
      for (int li = 0; li < n_loc_post; li++) {
        const int fid = loc_post_ptr[li];
        if (grid_ctx[fid].is_secondary_replica || !grid_ctx[fid].valid)
          continue;
        grid *g = grid_ctx[fid].g;
        if (h_gt[fid] != 0) {
          g->HasRadiation = TRUE;
          g->RTFieldsDirty = TRUE;
        }
        if (h_kt[fid] != 0) {
          g->kdissH2IDirty = TRUE;
          g->kdissH2ICacheGen = 0;
        }
      }
    } else {
      for (int li = 0; li < n_loc_post; li++) {
        const int fid = loc_post_ptr[li];
        if (grid_ctx[fid].is_secondary_replica || !grid_ctx[fid].valid)
          continue;
        grid *g = grid_ctx[fid].g;
        if (h_gt[fid] != 0) {
          g->HasRadiation = TRUE;
          g->RTFieldsDirty = TRUE;
          if (h_dctx_arr[fid].d_ifront_mask != nullptr) {
            enzo_rt::IfrontReduceSlot sl;
            sl.d_kph0 =
                h_dctx_arr[fid].d_baryon_slab +
                static_cast<std::int64_t>(h_dctx_arr[fid].f_kph0) * h_dctx_arr[fid].field_stride;
            sl.d_mask = h_dctx_arr[fid].d_ifront_mask;
            sl.size = h_dctx_arr[fid].size;
            sl.fid = static_cast<std::int32_t>(fid);
            if_slots.push_back(sl);
          }
        }
        if (h_kt[fid] != 0) {
          g->kdissH2IDirty = TRUE;
          g->kdissH2ICacheGen = 0;
        }
      }
    }

    if (track_ifront && !if_slots.empty()) {
      const std::int32_t nsl = static_cast<std::int32_t>(if_slots.size());
      enzo::staging::StagingPack sl_pack;
      const auto sl_slots = sl_pack.reserve(if_slots);
      sl_pack.allocate();
      sl_pack.copy_in(sl_slots, if_slots);
      sl_pack.upload(0, enzo::target::FieldGroupIndex::kCount);
      auto *d_sl = sl_pack.device_ptr(sl_slots);
      std::vector<Real> h_mv;
      std::vector<std::int32_t> h_mi;
      enzo_rt::ReduceMorayIfrontMaxDevice(d_sl, nsl, h_mv, h_mi,
                                          /*clear_mask=*/gpu.ifront_is_persistent);
      for (std::size_t s = 0; s < if_slots.size(); s++) {
        if (h_mi[s] >= 0) {
          grid *g = grid_ctx[if_slots[s].fid].g;
          if (h_mv[s] > g->MaximumkphIfront) {
            g->MaximumkphIfront = h_mv[s];
            g->IndexOfMaximumkph = static_cast<int>(h_mi[s]);
          }
        }
      }
    }
    if (gpu.ifront_is_persistent && gpu.ifront_dirty_flag != nullptr && step.any_err == 0) {
      *gpu.ifront_dirty_flag = false;
    }

    if (!(RadiativeTransferAdaptiveTimestep && !overlay_active)) {
      SyncPrimaryGridPhotonCounts(step);
    }
    gpu.release_temp_slabs();

    if (step.any_err) {
      ENZO_VFAIL("Error {} in GPU EvolvePhotonsSoADDA.", step.any_err);
    }
    enzo::rt::g_last_moray_step_ionizing_only = ionizing_only_step;
  }

  // Purpose:
  //   Phase 3 (GPU offload) of `grid::EvolvePhotonsSoADDA`: drive the persistent VRAM
  //   wavefront DDA kernel loop, lazy grid activation, cross-rank MPI ray exchanges,
  //   in-VRAM SuperSource frontier merges, coalesced control readback, Tier-2 replica
  //   fan-in, GPU I-front maximum reduction, package-count sync, and temp slab cleanup.
  //
  // Algorithm Steps:
  //   Step 1: Bind staged GPU buffers, lazy grid-activation helpers, and persistent queues.
  //   Step 2: Run the MPI-hop + in-VRAM wavefront/chunked loop until active and paused
  //           SuperSource frontiers drain globally across all ranks.
  //   Step 3: Perform 1 coalesced pinned D2H readback of touched flags and ray segments.
  //   Step 4: Fan in Tier-2 secondary replicas before `ReduceMorayIfrontMaxDevice`, sync
  //           primary package counts, release temporary device slabs, and check errors.
  //
  // Preconditions & Invariants:
  //   Guarded by `defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)`. Keeps `#pragma omp target`
  //   clauses verbatim and never touches `device_pool` from static destructors.
  static void ExecuteMorayGpuWavefrontTransport(MorayTransportStepCtx &step,
                                                MorayGpuTransportState &gpu) {
    // Step 1: Bind staged descriptors, queues, and lazy device-activation lambdas.
    HierarchyEntry ***Grids = step.Grids;
    const int *nGrids = step.nGrids;
    const int total_grids = step.total_grids;
    enzo_rt::HealpixRayTable &ray_table = *step.ray_table;
    const enzo_rt::SuperSourceTable &ss_table = *step.ss_table;
    const std::int32_t ss_count = step.ss_count;
    const auto &sid_tainted_remote = step.sid_tainted_remote;
    const auto &grid_ctx = step.grid_ctx;
    auto &rt_overlay = *step.rt_overlay;
    const bool overlay_active = step.overlay_active;
    PhotonPackageSoA &g_queue_a = *step.queue_a;
    PhotonPackageSoA &g_queue_b = *step.queue_b;
    auto &outgoing_remote = step.outgoing_remote;
    auto &any_err = step.any_err;

    auto &grid_dev_ready = gpu.grid_dev_ready;
    SubgridMarkerDeviceCache &g_sm_cache = *gpu.sm_cache;
    auto &prm = gpu.prm;
    auto &h_dctx = gpu.h_dctx;
    auto &meta_pack = gpu.meta_pack;
    const auto sl_dctx = gpu.sl_dctx;
    auto *d_prm = gpu.d_prm;
    auto *d_grid_ctx = gpu.d_grid_ctx;
    auto &ctrl_pack = gpu.ctrl_pack;
    const auto sl_cnt = gpu.sl_cnt;
    const auto sl_need = gpu.sl_need;
    const auto sl_ss_hist = gpu.sl_ss_hist;
    // Bind control-pack device/pinned pointers and lazy per-grid VRAM activator lambda.
    auto *d_counters = gpu.d_counters;
    auto *d_grid_ray_seg = gpu.d_grid_ray_seg;
    auto *d_grid_touched = gpu.d_grid_touched;
    auto *d_kdiss_touched = gpu.d_kdiss_touched;
    auto *d_need_grid = gpu.d_need_grid;
    auto *d_ss_hist = gpu.d_ss_hist;
    auto *h_cnt_pinned = gpu.h_cnt_pinned;
    auto *h_need_pinned = gpu.h_need_pinned;
    auto *h_ss_hist_pinned = gpu.h_ss_hist_pinned;

    enzo_rt::RTDeviceGridCtx *h_dctx_arr =
        gpu.using_cached_dctx ? gpu.h_dctx_pinned_cache : h_dctx.data();
    std::vector<int> dirty_dctx_fids;
    auto activate_grid_on_device = [&](int fid) -> bool {
      if (fid < 0 || fid >= total_grids || !grid_ctx[fid].is_local ||
          grid_ctx[fid].is_secondary_replica || !grid_ctx[fid].valid) {
        return false;
      }
      bool changed = false;
      if (!grid_dev_ready[fid]) {
        if (gpu.using_cached_dctx) {
          enzo::device_pool::sync_async_stream_if_dirty();
        }
        grid *g = grid_ctx[fid].g;
        g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
        Real *d_slab = g->GetDeviceBaryonSlab();
        if (d_slab != nullptr) {
          h_dctx_arr[fid].d_baryon_slab = d_slab;
          h_dctx_arr[fid].field_stride = static_cast<std::int64_t>(g->GetBaryonFieldStride());
          grid_dev_ready[fid] = 1;
          changed = true;
        }
      }
      if (h_dctx_arr[fid].all_self_marker == enzo_rt::kSubgridMarkerUnknownLazy) {
        if (gpu.using_cached_dctx) {
          enzo::device_pool::sync_async_stream_if_dirty();
        }
        g_sm_cache.EnsureGrid(fid, grid_ctx[fid], h_dctx_arr[fid].all_self_marker,
                              h_dctx_arr[fid].d_subgrid_marker);
        changed = true;
      }
      if (changed) {
        dirty_dctx_fids.push_back(fid);
      }
      return changed;
    };

    // Patch only activated descriptors via batched H2D unless >= 12.5% of grids changed.
    auto sync_activated_dctx = [&]() {
      if (dirty_dctx_fids.empty()) {
        return;
      }
      if (gpu.using_cached_dctx) {
        bool uploaded_async = false;
#if defined(ENZO_GPU_GRAPHS)
        if (enzo::graph::async_pipeline_enabled()) {
          auto &mgraph = enzo::graph::global_moray_wavefront_graph();
          if (dirty_dctx_fids.size() * 8u >= static_cast<std::size_t>(total_grids)) {
            uploaded_async = mgraph.upload_async(
                d_grid_ctx, h_dctx_arr,
                static_cast<std::size_t>(total_grids) * sizeof(enzo_rt::RTDeviceGridCtx));
          } else {
            if (dirty_dctx_fids.size() > 1u) {
              std::sort(dirty_dctx_fids.begin(), dirty_dctx_fids.end());
              dirty_dctx_fids.erase(std::unique(dirty_dctx_fids.begin(), dirty_dctx_fids.end()),
                                    dirty_dctx_fids.end());
            }
            bool ok_all = true;
            const std::size_t nd = dirty_dctx_fids.size();
            std::size_t i = 0;
            while (i < nd && ok_all) {
              const int run_beg = dirty_dctx_fids[i];
              std::size_t j = i + 1u;
              while (j < nd && dirty_dctx_fids[j] == dirty_dctx_fids[j - 1u] + 1) {
                ++j;
              }
              ok_all = mgraph.upload_async(d_grid_ctx + run_beg, h_dctx_arr + run_beg,
                                           (j - i) * sizeof(enzo_rt::RTDeviceGridCtx));
              i = j;
            }
            uploaded_async = ok_all;
          }
          if (!uploaded_async) {
            mgraph.sync_stream();
          }
        }
#endif
        if (!uploaded_async) {
          if (dirty_dctx_fids.size() * 8u >= static_cast<std::size_t>(total_grids)) {
            enzo::device_pool::memcpy_h2d(
                d_grid_ctx, h_dctx_arr,
                static_cast<std::size_t>(total_grids) * sizeof(enzo_rt::RTDeviceGridCtx), 0,
                enzo::target::FieldGroupIndex::kCount);
          } else {
            if (dirty_dctx_fids.size() > 1u) {
              std::sort(dirty_dctx_fids.begin(), dirty_dctx_fids.end());
              dirty_dctx_fids.erase(std::unique(dirty_dctx_fids.begin(), dirty_dctx_fids.end()),
                                    dirty_dctx_fids.end());
            }
            enzo::device_pool::ScopedBatchH2D patch_h2d;
            const std::size_t nd = dirty_dctx_fids.size();
            std::size_t i = 0;
            while (i < nd) {
              const int run_beg = dirty_dctx_fids[i];
              std::size_t j = i + 1u;
              while (j < nd && dirty_dctx_fids[j] == dirty_dctx_fids[j - 1u] + 1) {
                ++j;
              }
              const std::size_t run_len = j - i;
              enzo::device_pool::memcpy_h2d(d_grid_ctx + run_beg, h_dctx_arr + run_beg,
                                            run_len * sizeof(enzo_rt::RTDeviceGridCtx), 0,
                                            enzo::target::FieldGroupIndex::kCount);
              i = j;
            }
          }
        }
      } else if (dirty_dctx_fids.size() * 8u >= static_cast<std::size_t>(total_grids)) {
        meta_pack.copy_in(sl_dctx, h_dctx);
        meta_pack.upload_slice(sl_dctx, 0, enzo::target::FieldGroupIndex::kCount);
      } else {
        auto *h_dctx_pinned = meta_pack.host_ptr(sl_dctx);
        enzo::device_pool::ScopedBatchH2D patch_h2d;
        for (int fid : dirty_dctx_fids) {
          h_dctx_pinned[fid] = h_dctx[fid];
          enzo::device_pool::memcpy_h2d(d_grid_ctx + fid, h_dctx_pinned + fid,
                                        sizeof(enzo_rt::RTDeviceGridCtx), 0,
                                        enzo::target::FieldGroupIndex::kCount);
        }
      }
      dirty_dctx_fids.clear();
    };

    // Service device d_need_grid flags between launches for lazily materialized slabs,
    // coalescing all newly needed SubgridMarker uploads into 1 H2D per level.
    std::vector<int> need_sm_fids;
    auto service_needed_grids = [&]() -> bool {
      ctrl_pack.download_slice(sl_need, 0, enzo::target::FieldGroupIndex::kCount);
      need_sm_fids.clear();
      bool activated_any = false;
      for (int fid = 0; fid < total_grids; fid++) {
        if (h_need_pinned[fid] != 0) {
          h_need_pinned[fid] = 0;
          if (fid < 0 || fid >= total_grids || !grid_ctx[fid].is_local ||
              grid_ctx[fid].is_secondary_replica || !grid_ctx[fid].valid) {
            continue;
          }
          bool changed = false;
          if (!grid_dev_ready[fid]) {
            grid *g = grid_ctx[fid].g;
            g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
            Real *d_slab = g->GetDeviceBaryonSlab();
            if (d_slab != nullptr) {
              h_dctx_arr[fid].d_baryon_slab = d_slab;
              h_dctx_arr[fid].field_stride = static_cast<std::int64_t>(g->GetBaryonFieldStride());
              grid_dev_ready[fid] = 1;
              changed = true;
            }
          }
          if (h_dctx_arr[fid].all_self_marker == enzo_rt::kSubgridMarkerUnknownLazy) {
            need_sm_fids.push_back(fid);
            changed = true;
          }
          if (changed) {
            dirty_dctx_fids.push_back(fid);
            activated_any = true;
          }
        }
      }
      if (!need_sm_fids.empty()) {
        g_sm_cache.EnsureGridsBatch(need_sm_fids, grid_ctx, h_dctx_arr);
      }
      bool need_cleared_async = false;
#if defined(ENZO_GPU_GRAPHS)
      if (enzo::graph::async_pipeline_enabled()) {
        need_cleared_async = enzo::sbc::runtime::try_upload_staging_async(
            d_need_grid, h_need_pinned, static_cast<std::size_t>(total_grids));
      }
#endif
      if (!need_cleared_async) {
        ctrl_pack.upload_slice(sl_need, 0, enzo::target::FieldGroupIndex::kCount);
      }
      if (activated_any) {
        sync_activated_dctx();
      }
      return activated_any;
    };

    // Persistent GPU photon queues (reused across RT steps; intentionally no static destructor
    // touching device_pool at process exit, matching SubgridMarkerDeviceCache).
    static PersistentMorayQueues s_moray_q;
    enzo_rt::DevicePhotonQueue &d_cur_q = s_moray_q.cur_q;
    enzo_rt::DevicePhotonQueue &d_nxt_q = s_moray_q.nxt_q;
    enzo_rt::DevicePhotonQueue &d_remote_q = s_moray_q.remote_q;
    enzo_rt::DevicePhotonQueue &d_finished_q = s_moray_q.finished_q;
    enzo_rt::DevicePhotonQueue &d_paused_q = s_moray_q.paused_q;
    static PhotonPackageSoA h_tmp_q;
    const std::size_t kMaxRaysPerLaunch = query_moray_max_rays_per_launch();

    // Keep paused rays device-resident in `d_paused_q` across inner wavefront hops AND MPI rounds
    // (0 D2H/H2D paused-ray round-trips!). Any MPI-received paused packets stage in
    // `gpu_recv_paused_host` and upload directly onto the tail of `d_paused_q`.
    std::int32_t gpu_paused_cnt = 0;
    std::int32_t gpu_paused_regridded = 0;
    std::int32_t last_eager_paused = 0;
    bool d_cur_has_vram_rays = false;
    std::size_t vram_cur_count = 0;
    bool hi_only_step = (RadiativeTransferHydrogenOnly == TRUE);
    bool ionizing_only_step = true;
    PhotonPackageSoA gpu_recv_paused_host;
    std::vector<std::uint8_t> gpu_ready_sid_mask;

    auto ensure_paused_regridded = [&]() {
      if (gpu_paused_cnt > gpu_paused_regridded) {
        bool ran_direct = false;
#if defined(ENZO_GPU_GRAPHS)
        if (enzo::graph::graphs_enabled()) {
          // Keep stream-ordered on the active graph stream: every consumer
          // (try_ss_hist / MergePausedPhotonsDevice) executes on the same stream.
          ran_direct = enzo::graph::global_moray_wavefront_graph().try_regrid_paused(
              d_prm, d_grid_ctx, d_paused_q.d_view, gpu_paused_regridded, gpu_paused_cnt,
              d_counters, /*do_sync=*/false);
        }
#endif
        if (!ran_direct) {
          enzo_rt::RegridPausedRaysInPlaceDevice(d_prm, d_grid_ctx, d_paused_q.d_view,
                                                 gpu_paused_regridded, gpu_paused_cnt, d_counters);
        }
        gpu_paused_regridded = gpu_paused_cnt;
      }
    };

    auto drain_recv_paused_grids_to_vram = [&]() {
      DrainPausedGridsToSoA(step, gpu_recv_paused_host);
      if (!gpu_recv_paused_host.empty()) {
        d_paused_q.append_from_host(gpu_recv_paused_host, 0, gpu_recv_paused_host.size(),
                                    static_cast<std::size_t>(gpu_paused_cnt));
        gpu_paused_cnt += static_cast<std::int32_t>(gpu_recv_paused_host.size());
        gpu_recv_paused_host.clear();
      }
    };

    // Step 2: Consume pending GPU-direct emission descriptors before the MPI-hop loop.
#if defined(ENZO_GPU_GRAPHS)
    if (rt_overlay.has_pending_gpu_emit()) {
      const auto &gpu_bins = rt_overlay.pending_gpu_emits();
      const std::int32_t n_emit_rays = rt_overlay.pending_gpu_emit_rays();
      if (n_emit_rays > 0 && !gpu_bins.empty()) {
        bool pre_act_emit = false;
        int prev_fid = -1;
        for (const auto &eb : gpu_bins) {
          if (eb.grid_flat_id != prev_fid) {
            prev_fid = eb.grid_flat_id;
            if (activate_grid_on_device(eb.grid_flat_id)) {
              pre_act_emit = true;
            }
          }
          if (hi_only_step && eb.type != iHI) {
            hi_only_step = false;
          }
          if (ionizing_only_step && (eb.type < iHI || eb.type > iHeII)) {
            ionizing_only_step = false;
          }
        }
        if (pre_act_emit) {
          sync_activated_dctx();
        }
        const std::size_t n_act = static_cast<std::size_t>(n_emit_rays);
        const std::size_t next_cap = std::max<std::size_t>(4u * n_act, 1024u);
        const std::size_t graph_headroom_cap =
            (n_act <= 16384u) ? std::min<std::size_t>(kMaxRaysPerLaunch,
                                                      std::max<std::size_t>(16u * n_act, 4096u))
                              : next_cap;
        d_cur_q.size = n_act;
        d_cur_q.ensure_capacity(std::max<std::size_t>(n_act, graph_headroom_cap));
        d_cur_q.rebind_full_capacity();
        if (!enzo::graph::global_moray_wavefront_graph().try_emit_rays(
                gpu_bins.data(), static_cast<std::int32_t>(gpu_bins.size()), n_emit_rays,
                d_cur_q.d_view, /*do_sync=*/false)) {
          ENZO_FAIL("Moray GPU direct emission failed.\n");
        }
        d_cur_has_vram_rays = true;
        vram_cur_count = n_act;
      }
      rt_overlay.ClearPendingGpuEmits();
    }
#endif

    // Main MPI-hop + in-VRAM source-clustering loop on GPU.
#ifdef USE_MPI
    bool use_gpu_ipc_rt = false;
#if defined(ENZO_GPU_GRAPHS)
    // Only globally identical parameters guard the MPI_Allreduce; rank-local checks
    // (such as free-VRAM-derived kMaxRaysPerLaunch) feed into loc_ok to prevent deadlocks.
    if (NumberOfProcessors >= 2 && RadiativeTransferAdaptiveTimestep != FALSE &&
        !(overlay_active && rt_overlay.has_tier2_replicas()) && enzo::target::gpu_active() &&
        !enzo::target::unified_memory_compiled() && enzo::graph::graphs_enabled() &&
        enzo::mpi::env_flag_enabled("ENZO_RT_GPU_IPC", true)) {
      static int s_ipc_rt_cached_np = -1;
      static bool s_ipc_rt_cached_ok = false;
      if (s_ipc_rt_cached_np != NumberOfProcessors) {
        auto &gipc_rt = enzo::mpi::NodeGpuIpcP2P::get(enzo::mpi::GpuIpcChannelId::kDefault);
        bool peers_ok = gipc_rt.ensure_initialized();
        if (peers_ok && !gipc_rt.mpi_cuda_active()) {
          for (int p = 0; p < NumberOfProcessors; ++p) {
            if (p != MyProcessorNumber && !gipc_rt.is_intra_node_peer(p)) {
              peers_ok = false;
              break;
            }
          }
        }
        int loc_ok = peers_ok ? 1 : 0;
        int all_ok = 0;
        MPI_Allreduce(&loc_ok, &all_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        s_ipc_rt_cached_np = NumberOfProcessors;
        s_ipc_rt_cached_ok = (all_ok != 0);
      }
      use_gpu_ipc_rt = s_ipc_rt_cached_ok;
    }
    MorayIpcWaveState ipc_state;
    if (use_gpu_ipc_rt) {
      ipc_state.init(NumberOfProcessors);
    }
#endif
    const bool use_async_rt_gpu =
        !use_gpu_ipc_rt && (NumberOfProcessors > 1) && enzo::mpi::rt_async_mpi_enabled();
    std::unique_ptr<enzo::mpi::PhotonAsyncSession> rt_gpu_session;
    if (use_async_rt_gpu) {
      rt_gpu_session = std::make_unique<enzo::mpi::PhotonAsyncSession>();
    }
    auto unpack_gpu_async_pkt = [&](const GroupPhotonList &gp) {
      UnpackAsyncRemotePacket(step, gp);
    };
#else
    const bool use_gpu_ipc_rt = false;
#endif
    // Outer MPI-hop loop: append incoming rays to VRAM queue or sort host queue.
    for (;;) {
      std::int32_t ipc_rem_cnt = 0;
#if defined(USE_MPI) && defined(ENZO_GPU_GRAPHS)
      ipc_state.wave_rem_active = 0;
      ipc_state.err_exchanged = false;
      ipc_state.wave_sent_paused_remote = false;
      ipc_state.inline_peer_cnts_valid = (use_gpu_ipc_rt && NumberOfProcessors > 2 &&
                                          NumberOfProcessors <= enzo::graph::kMorayMaxInlinePeers);
      std::memset(ipc_state.accum_peer_send_cnt, 0, sizeof(ipc_state.accum_peer_send_cnt));
#endif
      std::size_t n_active = 0;
      if (d_cur_has_vram_rays) {
        if (!g_queue_a.empty()) {
          bool pre_act_vram = false;
          for (std::size_t ri = 0; ri < g_queue_a.size(); ++ri) {
            const std::int32_t rtype = g_queue_a.Type[ri];
            if (rtype != iHI) {
              hi_only_step = false;
            }
            if (rtype < iHI || rtype > iHeII) {
              ionizing_only_step = false;
            }
            if (activate_grid_on_device(g_queue_a.GridFlatID[ri])) {
              pre_act_vram = true;
            }
          }
          if (pre_act_vram) {
            sync_activated_dctx();
          }
          d_cur_q.append_from_host(g_queue_a, 0, g_queue_a.size(), vram_cur_count);
          vram_cur_count += g_queue_a.size();
          g_queue_a.clear();
        }
        n_active = vram_cur_count;
      } else {
        n_active = g_queue_a.size();
#ifdef BITWISE_IDENTICALITY
        if (n_active > 1) {
          enzo_rt::SortPhotonSoAInPlace(g_queue_a);
        }
#endif
      }
      outgoing_remote.clear();

      // Pre-activate touched grids, check HI-only kernel path, and select host-backed mode.
      if (n_active > 0) {
        if (!d_cur_has_vram_rays) {
          bool pre_activated = false;
          int prev_fid = -1;
          for (std::size_t ri = 0; ri < n_active; ri++) {
            const int fid = g_queue_a.GridFlatID[ri];
            if (fid != prev_fid) {
              prev_fid = fid;
              if (activate_grid_on_device(fid)) {
                pre_activated = true;
              }
            }
            if (hi_only_step || ionizing_only_step) {
              const std::int32_t rtype = g_queue_a.Type[ri];
              if (rtype != iHI) {
                hi_only_step = false;
              }
              if (rtype < iHI || rtype > iHeII) {
                ionizing_only_step = false;
              }
            }
          }
          if (pre_activated) {
            sync_activated_dctx();
          }
        }
        bool hi_only_rays = hi_only_step;
        bool ionizing_only_rays = ionizing_only_step;
        bool host_backed = (n_active > kMaxRaysPerLaunch);
        if (d_cur_has_vram_rays) {
          if (host_backed) {
            d_cur_q.download_to_host(n_active, g_queue_a);
          }
          d_cur_has_vram_rays = false;
          vram_cur_count = 0;
        } else if (!host_backed) {
          const bool want_graph_headroom =
              enzo::graph::graphs_enabled() &&
              ((hi_only_rays && prm.RadiativeTransferHydrogenOnly &&
                !prm.RadiativeTransferSourceClustering && !prm.RadiationPressure) ||
               ionizing_only_rays);
          if (want_graph_headroom) {
            const std::size_t next_cap = std::max<std::size_t>(4 * n_active, 1024);
            const std::size_t graph_headroom_cap =
                (n_active <= 16384)
                    ? std::min<std::size_t>(kMaxRaysPerLaunch,
                                            std::max<std::size_t>(16 * n_active, 4096))
                    : next_cap;
            bool uploaded_single_h2d = false;
#if defined(ENZO_GPU_GRAPHS)
            if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled() &&
                n_active > 0u) {
              d_cur_q.size = n_active;
              d_cur_q.ensure_capacity(std::max<std::size_t>(n_active, graph_headroom_cap));
              d_cur_q.rebind_full_capacity();
              const auto pack_l = enzo_rt::DevicePhotonQueue::ComputeLayout(n_active);
              void *h_buf = d_cur_q.ensure_pinned_host_stage(pack_l.total_bytes);
              void *d_stage = s_moray_q.ensure_ipc_send(pack_l.total_bytes);
              if (h_buf != nullptr && d_stage != nullptr) {
                const PhotonSoAView hv = enzo_rt::DevicePhotonQueue::BindView(h_buf, pack_l);
                enzo_rt::DevicePhotonQueue::copy_soa_to_view(hv, g_queue_a, 0, n_active);
                if (enzo::sbc::runtime::try_upload_staging_async(d_stage, h_buf,
                                                                 pack_l.total_bytes)) {
                  const PhotonSoAConstView sv = enzo_rt::make_const_view(
                      enzo_rt::DevicePhotonQueue::BindView(d_stage, pack_l));
                  if (enzo::graph::global_moray_wavefront_graph().try_copy_slots(
                          d_cur_q.d_view, 0, sv, static_cast<std::int32_t>(n_active),
                          /*do_sync=*/false)) {
                    enzo::device_pool::record_external_h2d(
                        pack_l.total_bytes, enzo::target::FieldGroupIndex::kRtFields);
                    d_cur_q.h_stage_busy_epoch = enzo::graph::current_sync_epoch();
                    uploaded_single_h2d = true;
                  }
                }
              }
            }
#endif
            if (!uploaded_single_h2d) {
              d_cur_q.upload_from_host_full_capacity(g_queue_a, 0, n_active, graph_headroom_cap);
            }
          } else {
            d_cur_q.upload_from_host(g_queue_a, 0, n_active);
          }
        }

        // Counter reset helpers: full reset drains aux queues; hop reset keeps them live.
        auto upload_cnt_fast = [&]() {
#if defined(ENZO_GPU_GRAPHS)
          if (enzo::graph::async_pipeline_enabled() &&
              enzo::sbc::runtime::try_upload_staging_async(
                  d_counters, h_cnt_pinned,
                  static_cast<std::size_t>(enzo_rt::kNumCounters) * sizeof(std::int32_t))) {
            return;
          }
#endif
          ctrl_pack.upload_slice(sl_cnt, 0, enzo::target::FieldGroupIndex::kCount);
        };
        auto reset_aux_counters = [&]() {
          h_cnt_pinned[enzo_rt::kCntRemote] = 0;
          h_cnt_pinned[enzo_rt::kCntFinished] = 0;
          h_cnt_pinned[enzo_rt::kCntPaused] = gpu_paused_cnt;
          h_cnt_pinned[enzo_rt::kCntNext] = 0;
          h_cnt_pinned[enzo_rt::kCntErr] = 0;
          h_cnt_pinned[enzo_rt::kCntNeedGrid] = 0;
          upload_cnt_fast();
        };

        auto reset_hop_counters = [&]() {
          h_cnt_pinned[enzo_rt::kCntPaused] = gpu_paused_cnt;
          h_cnt_pinned[enzo_rt::kCntNext] = 0;
          h_cnt_pinned[enzo_rt::kCntErr] = 0;
          h_cnt_pinned[enzo_rt::kCntNeedGrid] = 0;
          upload_cnt_fast();
        };

        // Grow device-resident d_paused_q with full-capacity SoA layout via device copy.
        auto ensure_paused_vram_capacity = [&](std::size_t extra_need) -> std::int32_t {
          if (!RadiativeTransferSourceClustering) {
            return 0;
          }
          const std::size_t need_pau =
              static_cast<std::size_t>(gpu_paused_cnt) + std::max<std::size_t>(extra_need, 1024);
          if (d_paused_q.capacity < need_pau ||
              (gpu_paused_cnt > 0 && !d_paused_q.is_full_capacity_layout())) {
            if (gpu_paused_cnt > 0) {
              enzo_rt::DevicePhotonQueue grown;
              grown.ensure_capacity(std::max<std::size_t>(need_pau, d_paused_q.capacity * 2));
              grown.rebind_full_capacity();
              const PhotonSoAConstView old_cv = enzo_rt::make_const_view(d_paused_q.d_view);
              const PhotonSoAView new_v = grown.d_view;
              const std::uint32_t live = static_cast<std::uint32_t>(gpu_paused_cnt);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
              enzo::exec::detail::invoke_pre_omp_offload_hook();
#pragma omp target teams distribute parallel for thread_limit(256) firstprivate(old_cv, new_v, live)
#endif
              for (std::uint32_t i = 0; i < live; ++i) {
                enzo_rt::copy_photon_slot(new_v, static_cast<std::size_t>(i), old_cv,
                                          static_cast<std::size_t>(i));
              }
              d_paused_q.swap_with(grown);
              grown.release();
            } else {
              d_paused_q.ensure_capacity(need_pau);
              d_paused_q.rebind_full_capacity();
            }
          } else {
            d_paused_q.rebind_full_capacity();
          }
          return static_cast<std::int32_t>(d_paused_q.capacity);
        };

        // Size optional remote, finished (non-adaptive step), and paused device queues.
        auto ensure_aux_capacities = [&](std::size_t aux_cap, std::int32_t &rem_cap,
                                         std::int32_t &fin_cap, std::int32_t &pau_cap) {
          rem_cap = 0;
          fin_cap = 0;
          pau_cap = 0;
          if (NumberOfProcessors > 1) {
            d_remote_q.ensure_capacity(aux_cap);
            d_remote_q.rebind_full_capacity();
            rem_cap = static_cast<std::int32_t>(d_remote_q.capacity);
          }
          if (!RadiativeTransferAdaptiveTimestep) {
            d_finished_q.ensure_capacity(aux_cap);
            d_finished_q.rebind_full_capacity();
            fin_cap = static_cast<std::int32_t>(d_finished_q.capacity);
          }
          pau_cap = ensure_paused_vram_capacity(aux_cap);
        };

        auto prepare_gpu_step_queues = [&](std::size_t next_cap, std::size_t aux_cap,
                                           std::int32_t &rem_cap, std::int32_t &fin_cap,
                                           std::int32_t &pau_cap) {
          d_nxt_q.ensure_capacity(next_cap);
          d_nxt_q.rebind_full_capacity();
          ensure_aux_capacities(aux_cap, rem_cap, fin_cap, pau_cap);
          reset_aux_counters();
        };

        // Host staging queue collecting remote rays if a rank enters chunked mode under GPU IPC.
        PhotonPackageSoA h_ipc_chunk_rem;

        // Download remote outputs, taint off-rank SuperSource ancestors, and queue MPI hops.
        auto drain_gpu_step_outputs = [&](const std::int32_t *h_cnt) {
          if (h_cnt[enzo_rt::kCntRemote] > 0) {
            d_remote_q.download_to_host(static_cast<std::size_t>(h_cnt[enzo_rt::kCntRemote]),
                                        h_tmp_q);
            if (use_gpu_ipc_rt) {
              h_ipc_chunk_rem.append_all(h_tmp_q);
            } else {
              for (std::size_t k = 0; k < h_tmp_q.size(); k++) {
                PhotonRaySlot slot = h_tmp_q.load_slot(k);
                char pf = FALSE;
                int dfid = slot.GridFlatID;
                if (dfid < 0) {
                  pf = TRUE;
                  dfid = -1 - dfid;
                }
                if (dfid >= 0 && dfid < total_grids) {
                  if (RadiativeTransferSourceClustering && slot.SuperSourceID >= 0) {
                    step.taint_remote_super_source(slot.SuperSourceID);
                  }
                  RemotePhotonPacket rp;
                  rp.ToProcessor =
                      ResolveRemotePacketDestRank(slot, dfid, grid_ctx[dfid], pf, ray_table);
                  rp.pkt.PausedPhoton = pf;
                  rp.pkt.ToLevel = grid_ctx[dfid].level;
                  rp.pkt.ToGrid = grid_ctx[dfid].grid_num;
                  rp.pkt.buffer.pack_from(slot);
                  outgoing_remote.push_back(rp);
                }
              }
            }
          }
          // Route Tier-2 replica carry-over rays to primary_proc; store local finished rays.
          if (h_cnt[enzo_rt::kCntFinished] > 0 && !RadiativeTransferAdaptiveTimestep) {
            d_finished_q.download_to_host(static_cast<std::size_t>(h_cnt[enzo_rt::kCntFinished]),
                                          h_tmp_q);
            for (std::size_t k = 0; k < h_tmp_q.size(); k++) {
              PhotonRaySlot slot = h_tmp_q.load_slot(k);
              const int dfid = slot.GridFlatID;
              if (dfid >= 0 && dfid < total_grids) {
                if (grid_ctx[dfid].is_secondary_replica) {
                  // Forward surviving carry-over ray on a Tier-2 secondary replica back to
                  // `primary_proc[dfid]`, which immediately lands it in `FinishedPhotonPackages`!
                  RemotePhotonPacket rp;
                  rp.ToProcessor = grid_ctx[dfid].proc;
                  rp.pkt.PausedPhoton = FALSE;
                  rp.pkt.ToLevel = grid_ctx[dfid].level;
                  rp.pkt.ToGrid = grid_ctx[dfid].grid_num;
                  rp.pkt.buffer.pack_from(slot);
                  outgoing_remote.push_back(rp);
                } else {
                  slot.GridFlatID = -1;
                  grid_ctx[dfid].g->FinishedPhotonPackages.append(slot);
                }
              }
            }
          }
        };

        // Accumulate remote/finished outputs on GPU across inner local wavefront hops and keep
        // paused rays resident in VRAM (`d_paused_q[0..gpu_paused_cnt-1]`) for 2-kernel GPU merge!
        bool aux_initialized = false;
        bool aux_dirty = false;
        std::int32_t accum_rem_cap = 0, accum_fin_cap = 0, accum_pau_cap = 0;
        std::int32_t accum_rem_cnt = 0, accum_fin_cnt = 0;

        auto flush_accumulated_outputs = [&]() {
          if (!aux_dirty) {
            return;
          }
          std::int32_t tmp_cnt[enzo_rt::kNumCounters] = {
              0, accum_rem_cnt, accum_fin_cnt, gpu_paused_cnt, 0, 0};
          drain_gpu_step_outputs(tmp_cnt);
          accum_rem_cnt = 0;
          accum_fin_cnt = 0;
          aux_dirty = false;
          reset_aux_counters();
        };

        // Ensure next-hop/aux VRAM queues have headroom before each local wavefront launch.
        if (gpu_paused_cnt < last_eager_paused) {
          last_eager_paused = gpu_paused_cnt;
        }
        bool ctrl_pack_counters_stale = false;
#if defined(USE_MPI) && defined(ENZO_GPU_GRAPHS)
        static const std::int32_t ipc_multi_wave_hops = static_cast<std::int32_t>(
            enzo::mpi::parse_env_int("ENZO_RT_MULTI_WAVE_HOPS", 1, 0, 256));
        static const std::int32_t ipc_multi_flush_rays = static_cast<std::int32_t>(
            enzo::mpi::parse_env_int("ENZO_RT_MULTI_FLUSH_RAYS", 128, 0, 10000000));
        std::int32_t ipc_rem_flush_thresh =
            (use_gpu_ipc_rt && NumberOfProcessors == 2)
                ? ipc_state.early_flush_base
                : ((use_gpu_ipc_rt && NumberOfProcessors > 2) ? ipc_multi_flush_rays : 0);
#endif
        while (n_active > 0) {
          if (!host_backed && n_active <= kMaxRaysPerLaunch) {
            const bool graph_fast_hi = hi_only_rays && prm.RadiativeTransferHydrogenOnly &&
                                       !prm.RadiativeTransferSourceClustering &&
                                       !prm.RadiationPressure;
            const bool graph_moray_ok = (graph_fast_hi || ionizing_only_rays);
            const bool will_try_graph = (graph_moray_ok && enzo::graph::graphs_enabled());

            const std::size_t next_cap = std::max<std::size_t>(4 * n_active, 1024);
            const std::size_t graph_headroom_cap =
                (will_try_graph && n_active <= 16384)
                    ? std::min<std::size_t>(kMaxRaysPerLaunch,
                                            std::max<std::size_t>(16 * n_active, 4096))
                    : next_cap;
            const std::size_t pau_need = n_active;

            d_nxt_q.ensure_capacity(graph_headroom_cap);
            d_nxt_q.rebind_full_capacity();
            if (!aux_initialized) {
              const std::size_t aux_cap = std::max<std::size_t>(4 * n_active, 1024);
              ensure_aux_capacities(will_try_graph ? std::max(aux_cap, pau_need) : aux_cap,
                                    accum_rem_cap, accum_fin_cap, accum_pau_cap);
              if (!will_try_graph) {
                reset_aux_counters();
              } else {
                ctrl_pack_counters_stale = true;
              }
              aux_initialized = true;
            } else {
              const bool rem_full =
                  (accum_rem_cap > 0 && static_cast<std::size_t>(accum_rem_cnt) + n_active >
                                            static_cast<std::size_t>(accum_rem_cap));
              const bool fin_full =
                  (accum_fin_cap > 0 && static_cast<std::size_t>(accum_fin_cnt) + n_active >
                                            static_cast<std::size_t>(accum_fin_cap));
              if (rem_full || fin_full) {
                if (use_gpu_ipc_rt && rem_full && !fin_full) {
#if defined(ENZO_GPU_GRAPHS)
                  enzo::graph::sync_active_backend_if_dirty();
#endif
                  const std::size_t grow_cap = std::max<std::size_t>(
                      static_cast<std::size_t>(accum_rem_cnt) + n_active,
                      std::max<std::size_t>(d_remote_q.capacity * 2u, 262144u));
                  d_remote_q.grow_and_repack_full_capacity(grow_cap,
                                                           static_cast<std::size_t>(accum_rem_cnt));
                  accum_rem_cap = static_cast<std::int32_t>(d_remote_q.capacity);
                  accum_pau_cap = ensure_paused_vram_capacity(pau_need);
                  if (will_try_graph) {
                    ctrl_pack_counters_stale = true;
                  }
                } else {
                  if (aux_dirty) {
                    flush_accumulated_outputs();
                  } else if (!will_try_graph) {
                    reset_aux_counters();
                  }
                  const std::size_t need_aux = std::min<std::size_t>(
                      kMaxRaysPerLaunch, std::max<std::size_t>(4 * n_active, 1024));
                  ensure_aux_capacities(will_try_graph ? std::max(need_aux, pau_need) : need_aux,
                                        accum_rem_cap, accum_fin_cap, accum_pau_cap);
                  if (will_try_graph) {
                    ctrl_pack_counters_stale = true;
                  }
                }
              } else {
                accum_pau_cap = ensure_paused_vram_capacity(pau_need);
                if (!will_try_graph) {
                  reset_hop_counters();
                } else {
                  ctrl_pack_counters_stale = true;
                }
              }
            }

            // Fast multi-hop GPU Command Graph path for HI-only and multi-species ionizing
            // (HI/HeI/HeII) local wavefront loops: runs ping-pong hops completely inside VRAM
            // without per-hop CPU counter round-trips.
            bool ran_moray_graph = false;
            if (!graph_moray_ok && enzo::graph::graphs_enabled()) {
              enzo::graph::record_moray_non_hi_skip();
            }
            if (will_try_graph) {
              auto &mgraph = enzo::graph::global_moray_wavefront_graph();
              if (mgraph.ensure_ready()) {
                d_cur_q.grow_and_repack_full_capacity(graph_headroom_cap, n_active);
                const bool sra = (prm.RadiativeTransferAdaptiveTimestep != 0 &&
                                  accum_rem_cap == 0 && accum_fin_cap == 0);
                const bool mra = (use_gpu_ipc_rt && !sra &&
                                  prm.RadiativeTransferAdaptiveTimestep != 0 && accum_fin_cap == 0);
                enzo::graph::MorayGraphLaunchConfig gcfg{};
                gcfg.d_prm = d_prm;
                gcfg.d_grid_ctx = d_grid_ctx;
                gcfg.q0_view = d_cur_q.d_view;
                gcfg.q1_view = d_nxt_q.d_view;
                gcfg.remote_view = d_remote_q.d_view;
                gcfg.finished_view = d_finished_q.d_view;
                gcfg.paused_view = d_paused_q.d_view;
                gcfg.d_grid_touched = d_grid_touched;
                gcfg.d_need_grid = d_need_grid;
                gcfg.d_grid_ray_segments = d_grid_ray_seg;
                gcfg.mode =
                    graph_fast_hi
                        ? enzo::graph::MorayKernelMode::kHiOnly
                        : (sra ? ((d_grid_ray_seg == nullptr)
                                      ? enzo::graph::MorayKernelMode::kIonizingSraNoSeg
                                      : enzo::graph::MorayKernelMode::kIonizingSra)
                               : (mra ? ((d_grid_ray_seg == nullptr)
                                             ? enzo::graph::MorayKernelMode::kIonizingMraNoSeg
                                             : enzo::graph::MorayKernelMode::kIonizingMra)
                                      : enzo::graph::MorayKernelMode::kIonizingGeneral));
                gcfg.burst_hops = 16;

                enzo::graph::DeviceMorayState mst{};
                mst.parity = 0;
                mst.n_active = static_cast<std::int32_t>(n_active);
                mst.hop_count = 0;
#if defined(USE_MPI) && defined(ENZO_GPU_GRAPHS)
                mst.max_hops = (use_gpu_ipc_rt && NumberOfProcessors > 2 &&
                                ipc_state.peers_were_active && ipc_multi_wave_hops > 0)
                                   ? ipc_multi_wave_hops
                                   : 256;
#else
                mst.max_hops = 256;
#endif
                mst.q_cap = static_cast<std::int32_t>(std::min(d_cur_q.capacity, d_nxt_q.capacity));
                mst.remote_cap = accum_rem_cap;
                mst.finished_cap = accum_fin_cap;
                mst.paused_cap = accum_pau_cap;
                mst.source_clustering = RadiativeTransferSourceClustering ? 1 : 0;
                mst.paused_flush_threshold = last_eager_paused + 2097152;
                mst.eager_hop_limit = 0;
#if defined(USE_MPI) && defined(ENZO_GPU_GRAPHS)
                mst.remote_flush_threshold = use_gpu_ipc_rt ? ipc_rem_flush_thresh : 0;
#endif
                mst.paused_parity = 0;
                mst.paused_regridded = gpu_paused_regridded;
                mst.counters[enzo_rt::kCntRemote] = accum_rem_cnt;
                mst.counters[enzo_rt::kCntFinished] = accum_fin_cnt;
                mst.counters[enzo_rt::kCntPaused] = gpu_paused_cnt;
#if defined(USE_MPI) && defined(ENZO_GPU_GRAPHS)
                if (use_gpu_ipc_rt && NumberOfProcessors > 2 && ipc_state.inline_peer_cnts_valid) {
                  if (gcfg.mode == enzo::graph::MorayKernelMode::kHiOnly) {
                    ipc_state.inline_peer_cnts_valid = false;
                  } else {
                    mst.inline_peer_count = NumberOfProcessors;
                    for (int p = 0; p < NumberOfProcessors; ++p) {
                      mst.peer_send_cnt[p] = ipc_state.accum_peer_send_cnt[p];
                    }
                  }
                }
#endif

                // Single-rank and solo-universe multi-rank CUDA conditional graph: fold the
                // entire SuperSource regrid/hist/frontier/hash/compact loop inside the WHILE
                // graph whenever no peer rank holds active or paused rays!
#if !defined(BITWISE_IDENTICALITY)
                const auto *gbe = enzo::graph::active_backend();
                const bool ipc_solo_universe =
#if defined(USE_MPI) && defined(ENZO_GPU_GRAPHS)
                    (use_gpu_ipc_rt && NumberOfProcessors > 1 && mra && accum_rem_cnt == 0 &&
                     !ipc_state.peers_were_active && ipc_state.last_peer_paused_cnt == 0);
#else
                    false;
#endif
                if (((NumberOfProcessors == 1 && sra) || ipc_solo_universe) &&
                    RadiativeTransferSourceClustering && ss_count > 0 && d_ss_hist != nullptr &&
                    prm.ss_table.ParentID != nullptr && prm.ss_table.Valid != nullptr &&
                    gbe != nullptr && gbe->supports_conditional_nodes()) {
                  enzo::rt::InGraphMergeWorkspaceView ig_ws{};
                  if (enzo::rt::PrepareInGraphSuperSourceMergeWorkspace(accum_pau_cap, ss_count,
                                                                        ig_ws)) {
                    gcfg.in_graph_merge = true;
                    gcfg.paused_unready_view = ig_ws.unready_view;
                    gcfg.d_ss_hist = d_ss_hist;
                    gcfg.d_ready_mask = ig_ws.d_ready_mask;
                    gcfg.d_ss_parent = prm.ss_table.ParentID;
                    gcfg.d_ss_valid = prm.ss_table.Valid;
                    gcfg.d_head_ray = ig_ws.d_head_ray;
                    gcfg.d_touched_slots = ig_ws.d_touched_slots;
                    gcfg.d_sum_photons = ig_ws.d_sum_photons;
                    gcfg.d_sum_w_edti = ig_ws.d_sum_w_edti;
                    gcfg.d_sum_w_col = ig_ws.d_sum_w_col;
                    gcfg.d_sum_w_rad = ig_ws.d_sum_w_rad;
                    gcfg.d_sum_w_ct = ig_ws.d_sum_w_ct;
                    gcfg.d_sum_w_et = ig_ws.d_sum_w_et;
                    gcfg.d_merge_counts = ig_ws.d_counts;
                    mst.in_graph_merge_enabled = 1;
                    mst.max_hops = 1024;
                    mst.paused_flush_threshold = ig_ws.chunk_cap;
                    mst.unready_cap = ig_ws.unready_cap;
                    mst.merge_chunk_cap = ig_ws.chunk_cap;
                    mst.hash_cap = ig_ws.hash_cap;
                    mst.ss_count = ss_count;
                  }
                }
#endif

                const auto gres = mgraph.run_wavefront_hops(gcfg, mst, /*max_launches=*/16);
                if (gres.ok) {
                  ran_moray_graph = true;
                  if (mst.parity != 0) {
                    d_cur_q.swap_with(d_nxt_q);
                  }
                  if (mst.paused_parity != 0) {
                    enzo::rt::SwapInGraphUnreadyPausedQueue(d_paused_q);
                  }
                  if (mst.counters[enzo_rt::kCntErr] != 0) {
                    any_err = mst.counters[enzo_rt::kCntErr];
                    break;
                  }
                  accum_rem_cnt = mst.counters[enzo_rt::kCntRemote];
                  accum_fin_cnt = mst.counters[enzo_rt::kCntFinished];
                  gpu_paused_cnt = mst.counters[enzo_rt::kCntPaused];
                  gpu_paused_regridded = mst.paused_regridded;
#if defined(USE_MPI) && defined(ENZO_GPU_GRAPHS)
                  if (mst.inline_peer_count > 0) {
                    for (int p = 0; p < mst.inline_peer_count; ++p) {
                      ipc_state.accum_peer_send_cnt[p] = mst.peer_send_cnt[p];
                    }
                  } else if (use_gpu_ipc_rt && NumberOfProcessors > 2) {
                    ipc_state.inline_peer_cnts_valid = false;
                  }
                  if (gres.merges_executed > 0 && accum_rem_cnt > 0) {
                    // `enzo_moray_regrid_paused_ind` may have routed paused rays into
                    // `d_remote_q`; fall back to exact peer count & sync unpack for this wave.
                    ipc_state.inline_peer_cnts_valid = false;
                    ipc_state.wave_sent_paused_remote = true;
                  }
#endif
                  if (gres.merges_executed > 0) {
                    last_eager_paused = gpu_paused_cnt;
                  }
                  h_cnt_pinned[enzo_rt::kCntRemote] = accum_rem_cnt;
                  h_cnt_pinned[enzo_rt::kCntFinished] = accum_fin_cnt;
                  h_cnt_pinned[enzo_rt::kCntPaused] = gpu_paused_cnt;
                  h_cnt_pinned[enzo_rt::kCntNext] = 0;
                  h_cnt_pinned[enzo_rt::kCntErr] = 0;
                  h_cnt_pinned[enzo_rt::kCntNeedGrid] = 0;
                  ctrl_pack_counters_stale = true;
                  if (accum_rem_cnt > 0 || accum_fin_cnt > 0) {
                    aux_dirty = true;
                  }
                  n_active = static_cast<std::size_t>(mst.n_active);
                  if ((gres.bailout_mask & enzo::graph::kMorayBailoutNeedGrid) != 0u) {
                    if (!service_needed_grids()) {
                      any_err = 9;
                      break;
                    }
                  }
#if defined(USE_MPI) && defined(ENZO_GPU_GRAPHS)
                  // Non-blocking idle-peer NVLink ray feed for P == 2 and bounded-wavefront
                  // break for P > 2 so peer GPUs trace simultaneously instead of serializing.
                  if (use_gpu_ipc_rt && NumberOfProcessors == 2 && any_err == 0 && n_active > 0 &&
                      accum_rem_cnt > 0 && ipc_rem_flush_thresh > 0) {
                    const int peer_r = 1 - MyProcessorNumber;
                    int peer_waiting = 0;
                    MPI_Iprobe(peer_r, enzo::mpi::Tag::kRtIpcWaveMeta, MPI_COMM_WORLD,
                               &peer_waiting, MPI_STATUS_IGNORE);
                    if (peer_waiting != 0) {
                      const std::int32_t mid_flags = (ipc_state.wave_sent_paused_remote ? 2 : 0) |
                                                     (!hi_only_step ? 4 : 0) |
                                                     (!ionizing_only_step ? 8 : 0);
                      std::int32_t recv_meta[4] = {0, 0, 0, 0};
                      std::int32_t send_meta[4] = {accum_rem_cnt, 0, gpu_paused_cnt, mid_flags};
                      MPI_Recv(recv_meta, 4, MPI_INT32_T, peer_r, enzo::mpi::Tag::kRtIpcWaveMeta,
                               MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                      MPI_Send(send_meta, 4, MPI_INT32_T, peer_r, enzo::mpi::Tag::kRtIpcWaveMeta,
                               MPI_COMM_WORLD);
                      if (recv_meta[1] != 0) {
                        any_err = recv_meta[1];
                        ipc_state.err_exchanged = true;
                        break;
                      }
                      const std::int32_t send_cnt = accum_rem_cnt;
                      accum_rem_cnt = 0;
                      ipc_state.wave_sent_paused_remote = false;
                      aux_dirty = false;
                      ctrl_pack_counters_stale = true;
                      ipc_rem_flush_thresh = ipc_state.early_flush_base;
                      if (recv_meta[0] > 0 && (recv_meta[3] & 4) != 0) {
                        hi_only_step = false;
                      }
                      const bool allow_async_mid =
                          (ionizing_only_step && (recv_meta[3] & (2 | 8)) == 0);
                      std::int32_t added_cur = 0;
                      bool ng_err = false;
                      RunMorayGpuIpcPairExchange(step, gpu, s_moray_q, send_cnt, recv_meta[0],
                                                 n_active, allow_async_mid, gpu_paused_cnt,
                                                 hi_only_step, ionizing_only_step, added_cur,
                                                 ng_err, service_needed_grids);
                      n_active += static_cast<std::size_t>(added_cur);
                      hi_only_rays = hi_only_step;
                      ionizing_only_rays = ionizing_only_step;
                      if (ng_err) {
                        any_err = 9;
                        break;
                      }
                    } else if ((gres.bailout_mask & enzo::graph::kMorayBailoutRemoteFlush) != 0u) {
                      static const std::int32_t ipc_backoff_cap = static_cast<std::int32_t>(
                          enzo::mpi::parse_env_int("ENZO_RT_IPC_BACKOFF_CAP", 4096, 256, 10000000));
                      ipc_rem_flush_thresh =
                          accum_rem_cnt + std::min<std::int32_t>(
                                              ipc_backoff_cap,
                                              std::max<std::int32_t>(ipc_state.early_flush_base * 4,
                                                                     accum_rem_cnt / 4));
                    }
                  } else if (use_gpu_ipc_rt && NumberOfProcessors > 2 && any_err == 0 &&
                             n_active > 0 &&
                             ((gres.bailout_mask & enzo::graph::kMorayBailoutRemoteFlush) != 0u ||
                              (ipc_state.peers_were_active && ipc_multi_wave_hops > 0 &&
                               (gres.bailout_mask & enzo::graph::kMorayBailoutMaxHops) != 0u))) {
                    ipc_state.wave_rem_active = n_active;
                    break;
                  }
#endif
                }
              }
            }

            if (!ran_moray_graph) {
#if defined(USE_MPI) && defined(ENZO_GPU_GRAPHS)
              ipc_state.inline_peer_cnts_valid = false;
#endif
              if (ctrl_pack_counters_stale) {
                h_cnt_pinned[enzo_rt::kCntRemote] = accum_rem_cnt;
                h_cnt_pinned[enzo_rt::kCntFinished] = accum_fin_cnt;
                h_cnt_pinned[enzo_rt::kCntPaused] = gpu_paused_cnt;
                h_cnt_pinned[enzo_rt::kCntNext] = 0;
                h_cnt_pinned[enzo_rt::kCntErr] = 0;
                h_cnt_pinned[enzo_rt::kCntNeedGrid] = 0;
                ctrl_pack.upload_slice(sl_cnt, 0, enzo::target::FieldGroupIndex::kCount);
                ctrl_pack_counters_stale = false;
              }
              // Launch device Amanatides-Woo wavefront kernel and read back device counters.
              const PhotonSoAConstView cur_cv = enzo_rt::make_const_view(d_cur_q.d_view);
              enzo_rt::RunMorayWavefrontStepDevice(
                  prm, d_prm, d_grid_ctx, static_cast<std::int32_t>(n_active), cur_cv,
                  d_nxt_q.d_view, static_cast<std::int32_t>(d_nxt_q.capacity), d_remote_q.d_view,
                  accum_rem_cap, d_finished_q.d_view, accum_fin_cap, d_paused_q.d_view,
                  accum_pau_cap, d_counters, d_grid_touched, d_kdiss_touched, hi_only_rays,
                  d_need_grid, d_grid_ray_seg, ionizing_only_rays);

              ctrl_pack.download_slice(sl_cnt, 0, enzo::target::FieldGroupIndex::kCount);
              const std::int32_t *h_cnt = h_cnt_pinned;

              if (h_cnt[enzo_rt::kCntErr] != 0) {
                any_err = h_cnt[enzo_rt::kCntErr];
                break;
              }
              if (h_cnt[enzo_rt::kCntNeedGrid] > 0) {
                if (!service_needed_grids()) {
                  any_err = 9;
                  break;
                }
              }
              // Record live queue counts, swap ping-pong buffers, and advance active count.
              accum_rem_cnt = h_cnt[enzo_rt::kCntRemote];
              accum_fin_cnt = h_cnt[enzo_rt::kCntFinished];
              gpu_paused_cnt = h_cnt[enzo_rt::kCntPaused];
              if (accum_rem_cnt > 0 || accum_fin_cnt > 0) {
                aux_dirty = true;
              }

              d_cur_q.swap_with(d_nxt_q);
              n_active = static_cast<std::size_t>(h_cnt[enzo_rt::kCntNext]);
            }

            // Eager zero-MPI in-VRAM wavefront flush for rank-contained SuperSource subtrees.
            // On multi-rank MPI, probe every 8th hop (or +128k paused rays) to overlap local
            // subtree merges ahead of MPI barriers. On single-rank runs, there is no MPI wait
            // and the natural wavefront frontier (n_active == 0) already merges all ready
            // SuperSource nodes in one coalesced VRAM pass, so only trigger an eager flush as
            // a 2M-ray VRAM safety valve (eliminates ~4.7k hist probes & ~6k tiny merges/cyc).
            const bool eager_due =
                (!use_gpu_ipc_rt && gpu_paused_cnt >= last_eager_paused + 2097152);
            if (RadiativeTransferSourceClustering && gpu_paused_cnt > 0 && n_active > 0 &&
                ss_count > 0 && eager_due) {
              last_eager_paused = gpu_paused_cnt;
              if (accum_rem_cnt > 0 && aux_dirty) {
                flush_accumulated_outputs();
              }
              std::memset(h_ss_hist_pinned, 0,
                          static_cast<std::size_t>(2 * ss_count) * sizeof(std::int32_t));
              bool ran_hist_pair = false;
#if defined(ENZO_GPU_GRAPHS)
              if (enzo::graph::graphs_enabled()) {
                ran_hist_pair = enzo::graph::global_moray_wavefront_graph().try_ss_hist_pair(
                    enzo_rt::make_const_view(d_cur_q.d_view), static_cast<std::int32_t>(n_active),
                    enzo_rt::make_const_view(d_paused_q.d_view), gpu_paused_cnt, ss_count,
                    d_ss_hist, h_ss_hist_pinned);
              }
#endif
              if (!ran_hist_pair) {
                ctrl_pack.upload_slice(sl_ss_hist, 0, enzo::target::FieldGroupIndex::kCount);
                enzo_rt::AccumulateSuperSourceHistPairDevice(
                    enzo_rt::make_const_view(d_cur_q.d_view), static_cast<std::int32_t>(n_active),
                    enzo_rt::make_const_view(d_paused_q.d_view), gpu_paused_cnt, ss_count,
                    d_ss_hist);
                ctrl_pack.download_slice(sl_ss_hist, 0, enzo::target::FieldGroupIndex::kCount);
              }
              if (enzo::rt::ComputeEagerReadySuperSources(ss_table, h_ss_hist_pinned,
                                                          h_ss_hist_pinned + ss_count,
                                                          gpu_ready_sid_mask)) {
                bool any_untainted_ready = false;
                for (std::int32_t sid = 0; sid < ss_count; ++sid) {
                  if (sid_tainted_remote[static_cast<std::size_t>(sid)] != 0) {
                    gpu_ready_sid_mask[static_cast<std::size_t>(sid)] = 0;
                  } else if (gpu_ready_sid_mask[static_cast<std::size_t>(sid)] != 0) {
                    any_untainted_ready = true;
                  }
                }
                // Merge ready untainted SuperSource nodes directly in VRAM with zero host copy.
                if (any_untainted_ready) {
                  ensure_paused_regridded();
                  std::int32_t new_n_active = static_cast<std::int32_t>(n_active);
                  enzo::rt::MergePausedPhotonsDevice(
                      d_paused_q, gpu_paused_cnt, d_cur_q, static_cast<std::int32_t>(n_active),
                      new_n_active, ss_table, prm.ss_table, gpu_ready_sid_mask.data());
                  gpu_paused_regridded = gpu_paused_cnt;
                  n_active = static_cast<std::size_t>(new_n_active);
                  last_eager_paused = gpu_paused_cnt;
                }
              }
            }

            if (n_active > kMaxRaysPerLaunch) {
              flush_accumulated_outputs();
              aux_initialized = false;
              d_cur_q.download_to_host(n_active, g_queue_a);
              host_backed = true;
            }
          } else {
#if defined(USE_MPI) && defined(ENZO_GPU_GRAPHS)
            ipc_state.inline_peer_cnts_valid = false;
#endif
            flush_accumulated_outputs();
            aux_initialized = false;
            // Large-batch chunked mode (bounded VRAM on 2 GiB GPUs)
            g_queue_b.clear();
            for (std::size_t off = 0; off < n_active; off += kMaxRaysPerLaunch) {
              const std::size_t chunk = std::min(kMaxRaysPerLaunch, n_active - off);
              d_cur_q.upload_from_host(g_queue_a, off, chunk);
              std::int32_t rem_cap = 0, fin_cap = 0, pau_cap = 0;
              prepare_gpu_step_queues(4 * chunk, chunk, rem_cap, fin_cap, pau_cap);

              // Launch device Amanatides-Woo wavefront kernel and read back device counters.
              const PhotonSoAConstView cur_cv = enzo_rt::make_const_view(d_cur_q.d_view);
              enzo_rt::RunMorayWavefrontStepDevice(
                  prm, d_prm, d_grid_ctx, static_cast<std::int32_t>(chunk), cur_cv, d_nxt_q.d_view,
                  static_cast<std::int32_t>(d_nxt_q.capacity), d_remote_q.d_view, rem_cap,
                  d_finished_q.d_view, fin_cap, d_paused_q.d_view, pau_cap, d_counters,
                  d_grid_touched, d_kdiss_touched, hi_only_rays, d_need_grid, d_grid_ray_seg,
                  ionizing_only_rays);

              ctrl_pack.download_slice(sl_cnt, 0, enzo::target::FieldGroupIndex::kCount);
              const std::int32_t *h_cnt = h_cnt_pinned;
              if (h_cnt[enzo_rt::kCntErr] != 0) {
                any_err = h_cnt[enzo_rt::kCntErr];
                break;
              }
              if (h_cnt[enzo_rt::kCntNeedGrid] > 0) {
                if (!service_needed_grids()) {
                  any_err = 9;
                  break;
                }
              }
              // Download surviving next-hop rays into g_queue_b and drain aux queues.
              gpu_paused_cnt = h_cnt[enzo_rt::kCntPaused];
              if (h_cnt[enzo_rt::kCntNext] > 0) {
                d_nxt_q.download_to_host(static_cast<std::size_t>(h_cnt[enzo_rt::kCntNext]),
                                         h_tmp_q);
                g_queue_b.append_all(h_tmp_q);
              }
              drain_gpu_step_outputs(h_cnt);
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
        if (any_err == 0) {
          if (use_gpu_ipc_rt) {
            // If a rank temporarily entered host-backed chunking (n_active > kMaxRaysPerLaunch),
            // stage its chunked remote rays back into d_remote_q so GPU IPC exchanges them
            // cleanly without a rank-local abort.
            if (!h_ipc_chunk_rem.empty()) {
              const std::size_t extra = h_ipc_chunk_rem.size();
              const std::size_t prev_rem = static_cast<std::size_t>(accum_rem_cnt);
              const std::size_t need_rem = prev_rem + extra;
              if (prev_rem > 0u) {
                d_remote_q.grow_and_repack_full_capacity(
                    std::max<std::size_t>(need_rem, d_remote_q.capacity * 2u), prev_rem);
              } else {
                d_remote_q.ensure_capacity(std::max<std::size_t>(need_rem, 1024u));
                d_remote_q.rebind_full_capacity();
              }
              d_remote_q.append_from_host(h_ipc_chunk_rem, 0u, extra, prev_rem);
              accum_rem_cnt = static_cast<std::int32_t>(need_rem);
              h_ipc_chunk_rem.clear();
#if defined(USE_MPI) && defined(ENZO_GPU_GRAPHS)
              ipc_state.inline_peer_cnts_valid = false;
#endif
            }
            ipc_rem_cnt = accum_rem_cnt;
            accum_rem_cnt = 0;
            aux_dirty = false;
          } else {
            flush_accumulated_outputs();
          }
        }
      }

      // Precombine outgoing paused packets before entering async or blocking MPI exchange.
      if (!use_gpu_ipc_rt && RadiativeTransferSourceClustering && !outgoing_remote.empty()) {
        enzo::rt::PrecombineOutgoingPausedPackets(outgoing_remote);
      }

#ifdef USE_MPI
      bool ipc_peer_paused_known = false;
      std::int32_t ipc_peer_paused_cnt = 0;
      int ipc_ranks_with_paused = 0;
      if (use_gpu_ipc_rt) {
#if defined(ENZO_GPU_GRAPHS)
        if (ipc_state.err_exchanged) {
          break;
        }
        const bool exchanged =
            ExchangeMorayGpuIpcRays(step, gpu, s_moray_q, ipc_state, ipc_rem_cnt, gpu_paused_cnt,
                                    gpu_paused_regridded, d_cur_has_vram_rays, vram_cur_count,
                                    hi_only_step, ionizing_only_step, service_needed_grids);
        ipc_peer_paused_known = ipc_state.peer_paused_known;
        ipc_peer_paused_cnt = ipc_state.peer_paused_cnt;
        ipc_ranks_with_paused = ipc_state.ranks_with_paused;
        if (any_err != 0) {
          break;
        }
        if (exchanged) {
          continue;
        }
#endif
      } else if (use_async_rt_gpu) {
        g_queue_a.clear();
        const bool active_drained = drain_async_rt_active_rays(
            *rt_gpu_session, outgoing_remote, any_err, unpack_gpu_async_pkt,
            [&]() -> std::size_t { return g_queue_a.size() + (d_cur_has_vram_rays ? 1024u : 0u); },
            /*min_coalesce_batch=*/8192u);
        if (!active_drained) {
          continue;
        }
        if (any_err) {
          break;
        }
      } else {
        // Blocking MPI fallback: reduce error flag and exchange outgoing photon batches.
        if (NumberOfProcessors > 1) {
          int global_err = static_cast<int>(any_err);
          CommunicationAllReduceValues(&global_err, 1, MPI_MAX);
          any_err = static_cast<std::int32_t>(global_err);
        }
        if (any_err)
          break;

        g_queue_a.clear();
        if (NumberOfProcessors > 1) {
          int global_moved = 0;
          std::vector<int> recv_paused_fids;
          if (CommunicationTransferPhotonsSoA(Grids, nGrids, outgoing_remote, g_queue_a,
                                              recv_paused_fids, global_moved) == FAIL) {
            ENZO_FAIL("Error in CommunicationTransferPhotonsSoA.\n");
          }
          for (int fid : recv_paused_fids) {
            step.record_paused_grid(fid);
          }
          if (global_moved > 0)
            continue;
        }
      }
#else
      if (any_err)
        break;
      g_queue_a.clear();
#endif

      // All active in-flight rays across all ranks have drained; execute global frontier merge
      // directly in GPU VRAM (`MergePausedPhotonsDevice`) with zero ray D2H/H2D!
      int local_merges = 0;
      bool global_merges_known_nonzero = false;
#ifdef USE_MPI
      const bool only_me_had_paused =
          (ipc_peer_paused_known && gpu_paused_cnt > 0 && ipc_peer_paused_cnt == 0);
      if (ipc_peer_paused_known && gpu_paused_cnt == 0 && ipc_peer_paused_cnt == 0) {
        break;
      }
      const bool pass_pp_known = ipc_peer_paused_known;
      const std::int32_t pass_pp_cnt = ipc_peer_paused_cnt;
      const int pass_rwp = ipc_ranks_with_paused;
#else
      const bool pass_pp_known = false;
      const std::int32_t pass_pp_cnt = 0;
      const int pass_rwp = 0;
#endif
      if (RadiativeTransferSourceClustering) {
        local_merges = RunMorayGpuFrontierPausedMerge(
            step, gpu, s_moray_q, gpu_paused_cnt, gpu_paused_regridded, d_cur_has_vram_rays,
            vram_cur_count, gpu_ready_sid_mask, pass_pp_known, pass_pp_cnt, pass_rwp,
            global_merges_known_nonzero, drain_recv_paused_grids_to_vram, ensure_paused_regridded);
      }

      int global_merges = global_merges_known_nonzero ? 1 : local_merges;
      if (!global_merges_known_nonzero && NumberOfProcessors > 1 &&
          RadiativeTransferSourceClustering) {
#ifdef USE_MPI
        if (ipc_peer_paused_known && NumberOfProcessors == 2) {
          const int peer_r = 1 - MyProcessorNumber;
          int peer_merges = 0;
          MPI_Sendrecv(&local_merges, 1, MPI_INT, peer_r, enzo::mpi::Tag::kRtIpcMergeMeta,
                       &peer_merges, 1, MPI_INT, peer_r, enzo::mpi::Tag::kRtIpcMergeMeta,
                       MPI_COMM_WORLD, MPI_STATUS_IGNORE);
          global_merges = std::max(local_merges, peer_merges);
        } else {
          global_merges = CommunicationMaxValue(local_merges);
        }
#else
        global_merges = CommunicationMaxValue(local_merges);
#endif
      }
      if (global_merges > 0) {
        last_eager_paused = gpu_paused_cnt;
#ifdef USE_MPI
#if defined(ENZO_GPU_GRAPHS)
        if (ipc_peer_paused_known) {
          ipc_state.peers_were_active = !only_me_had_paused;
          ipc_state.last_peer_paused_cnt = only_me_had_paused ? 0 : 1;
        }
#endif
        if (use_async_rt_gpu) {
          rt_gpu_session = std::make_unique<enzo::mpi::PhotonAsyncSession>();
        }
#endif
        continue;
      }
      break;
    }

    // Steps 3–4: Coalesced pinned D2H readback, Tier-2 replica fan-in, I-front
    // reduction, package-count sync, temporary slab release, and error checks.
    FinalizeMorayGpuTransportReadback(step, gpu, h_dctx_arr, ionizing_only_step);
  }
#endif  // defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)

#ifdef USE_MPI
  // Pipelines non-blocking /dev/shm and MPI_Isend outgoing photon packets from thread-local
  // remote buffers and polls already-arrived incoming packets into `*cur_q` while the OpenMP
  // team remains hot between wavefront iterations (cold path called only by masked/master).
  static void PipelineCpuWavefrontRemoteIO(MorayTransportStepCtx &step, MorayCpuTransportState &cpu,
                                           int nthr, PhotonPackageSoA *cur_q,
                                           std::size_t &n_active) {
    std::vector<ThrRTState> &g_thr_states = *step.thr_states;
#ifndef BITWISE_IDENTICALITY
    if (cpu.async_session == nullptr) {
      return;
    }
    bool any_thr_err = false;
    bool any_paused_rem = false;
    std::size_t rem_tot = 0;
    for (int t = 0; t < nthr; ++t) {
      if (g_thr_states[t].err_flag) {
        any_thr_err = true;
      }
      if (g_thr_states[t].has_paused_remote) {
        any_paused_rem = true;
      }
      rem_tot += g_thr_states[t].remote_out.size();
    }
    if (any_thr_err) {
      return;
    }
    const bool shm_ring_on = cpu.async_session->using_shm_ring();
    // Flush accumulated remote hops when local queue empties, /dev/shm ring is active, or batch fills.
    if (rem_tot > 0 && (n_active == 0u || shm_ring_on || rem_tot >= 16u)) {
      if (RadiativeTransferSourceClustering && any_paused_rem) {
        auto &outgoing_remote = step.outgoing_remote;
        outgoing_remote.clear();
        outgoing_remote.reserve(rem_tot);
        for (int t = 0; t < nthr; ++t) {
          if (!g_thr_states[t].remote_out.empty()) {
            outgoing_remote.insert(outgoing_remote.end(), g_thr_states[t].remote_out.begin(),
                                   g_thr_states[t].remote_out.end());
            g_thr_states[t].remote_out.clear();
            g_thr_states[t].has_paused_remote = false;
          }
        }
        enzo::rt::PrecombineOutgoingPausedPackets(outgoing_remote);
        if (!outgoing_remote.empty()) {
          cpu.async_session->post_outgoing(outgoing_remote);
          outgoing_remote.clear();
        }
      } else {
        for (int t = 0; t < nthr; ++t) {
          if (!g_thr_states[t].remote_out.empty()) {
            cpu.async_session->enqueue_outgoing(g_thr_states[t].remote_out);
            g_thr_states[t].remote_out.clear();
            g_thr_states[t].has_paused_remote = false;
          }
        }
        cpu.async_session->flush_outgoing();
      }
    }
    // Pull ready incoming remote packets directly into cur_q while the OpenMP team stays warm.
    if (n_active == 0u || shm_ring_on) {
      cpu.async_session->poll_incoming([&](const GroupPhotonList &gp) {
        enzo::mpi::unpack_remote_photon_packet(gp, step.Grids, step.nGrids, MyProcessorNumber,
                                               RadiativeTransferSourceClustering != FALSE,
                                               /*warn_invalid=*/false, *cur_q,
                                               [&](int dfid) { step.record_paused_grid(dfid); });
      });
      n_active = cur_q->size();
    }
#else
    if (cpu.async_session == nullptr || n_active < 64u) {
      return;
    }
    std::size_t rem_tot = 0;
    for (int t = 0; t < nthr; ++t) {
      rem_tot += g_thr_states[t].remote_out.size();
    }
    if (rem_tot >= 64u) {
      auto &outgoing_remote = step.outgoing_remote;
      outgoing_remote.clear();
      outgoing_remote.reserve(rem_tot);
      for (int t = 0; t < nthr; ++t) {
        if (!g_thr_states[t].remote_out.empty()) {
          outgoing_remote.insert(outgoing_remote.end(), g_thr_states[t].remote_out.begin(),
                                 g_thr_states[t].remote_out.end());
          g_thr_states[t].remote_out.clear();
        }
      }
      if (RadiativeTransferSourceClustering) {
        enzo::rt::PrecombineOutgoingPausedPackets(outgoing_remote);
      }
      if (!outgoing_remote.empty()) {
        cpu.async_session->post_outgoing(outgoing_remote);
        outgoing_remote.clear();
      }
    }
#endif
  }
#endif

  // Purpose:
  //   Execute one CPU OpenMP wavefront hop across all active photon packages in
  //   `step.queue_a`, leaving the 3D Amanatides & Woo (1987) DDA voxel walk and
  //   HEALPix 1->4 splitting inline inside the parallel region.
  //
  // Algorithm Steps:
  //   Step 1: Size the output wavefront queue and spawn OpenMP workers pulling dynamic
  //           chunks of active rays from `shared_cursor`.
  //   Step 2: Walk each ray across AMR patches using register-resident DDA, depositing
  //           rates into per-thread sparse tiles or direct fields, pausing at merge radii,
  //           or emitting off-rank hops.
  //   Step 3: At the end of each local wavefront, drain spill overflows, swap queues, and
  //           eagerly merge rank-contained untainted SuperSource subtrees.
  //
  // Preconditions & Invariants:
  //   Caller guarantees `step.queue_a->size() > 0`. Zero non-inlined calls are added
  //   inside per-cell or per-ray loops. `any_err` flags are deferred via `thr.err_flag`
  //   so C++ exceptions never escape the OpenMP region.
  static void AdvanceCpuWavefrontHop(MorayTransportStepCtx &step, MorayCpuTransportState &cpu) {
    const int nGrids0 = step.nGrids0;
    const int eff_stack_limit = step.eff_stack_limit;
    const int total_grids = step.total_grids;
    const int rt_max_t = step.rt_max_t;
    const Real DensityUnits = step.DensityUnits;
    const Real LengthUnits = step.LengthUnits;
    const Real LightSpeed = step.LightSpeed;
    const Real c_inv = step.c_inv;
    const FLOAT TransportEndTime = step.TransportEndTime;
    const FLOAT WalkEndTime = step.WalkEndTime;
    const Real ConvertToProperNumberDensity = step.ConvertToProperNumberDensity;
    const FLOAT SplitWithinRadius = step.SplitWithinRadius;
    const Real *DomainWidth = step.DomainWidth;
    const double rp_unit_denom = step.rp_unit_denom;
    const bool track_ifront = step.track_ifront;
    const bool use_live_dust = step.use_live_dust;
    const enzo::dust::CoupledDustDerived dust_derived = step.dust_derived;
    const double fuv_code_factor = step.fuv_code_factor;
    const Real h_mass_frac = step.h_mass_frac;
    const int tile_stride = step.tile_stride;
    const std::size_t tile_stride_u = static_cast<std::size_t>(tile_stride);
    const int rpres_slot = step.rpres_slot;
    const int kdiss_slot = step.kdiss_slot;
    const int fuv_slot = step.fuv_slot;
    enzo_rt::HealpixRayTable &ray_table = *step.ray_table;
    const enzo_rt::SuperSourceTable &ss_table = *step.ss_table;
    const std::int32_t ss_count = step.ss_count;
    const auto &sid_tainted_remote = step.sid_tainted_remote;
    const auto &grid_ctx = step.grid_ctx;
    PhotonPackageSoA &g_queue_a = *step.queue_a;
    PhotonPackageSoA &g_queue_b = *step.queue_b;
    std::vector<ThrRTState> &g_thr_states = *step.thr_states;

    // Bind CPU paused/merger state, size nxt_q (4x active + slack), and reset atomics.
    PhotonPackageSoA &g_cpu_paused_q = *cpu.paused_q;
    auto &cpu_rank_merger = cpu.rank_merger;
    auto &cpu_paused_hist = cpu.paused_hist;
    auto &cpu_active_hist = cpu.active_hist;
    auto &cpu_ready_sid_mask = cpu.ready_sid_mask;
    double &cpu_walk_compute_sec = cpu.walk_compute_sec;

    const Real PopulationFractions[7] = {1.0, 0.25, 0.25, 1.0, 1.0, 1.0, 1.0};
    std::size_t n_active = g_queue_a.size();
    const double t_walk0 = enzo_omp::profile_wtime();
    PhotonPackageSoA *cur_q = &g_queue_a;
    PhotonPackageSoA *nxt_q = &g_queue_b;

    // Step 1: Escalate from 1 -> rt_max_t OpenMP threads when wave size crosses threshold.
    while (n_active > 0) {
      const int nthr = (rt_max_t > 1 && n_active >= 8u) ? rt_max_t : 1;
      bool escalate_nthr = false;

      std::size_t next_cap =
          std::max<std::size_t>(4 * n_active + 256 * static_cast<std::size_t>(nthr), 16384);
      nxt_q->clear();
      nxt_q->reserve(next_cap);

      std::atomic<std::size_t> shared_cursor(0);
      std::atomic<std::size_t> next_count(0);

#ifdef _OPENMP
#pragma omp parallel if (nthr > 1) num_threads(nthr)
#endif
      {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        ThrRTState &thr = g_thr_states[tid];
        thr.prepare_hop();
        RayPhysicsCache phys_cache;

        while (n_active > 0 && !escalate_nthr) {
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
            // Bulk chunks (4-32 rays) amortize atomic fetch_add; drop to 1 inside tail guard.
            const std::size_t want =
                (rem > bulk_chunk_thresh)
                    ? std::min<std::size_t>(
                          32, std::max<std::size_t>(4, rem / (8 * static_cast<std::size_t>(nthr))))
                    : 1;
            const std::size_t beg = shared_cursor.fetch_add(want, std::memory_order_relaxed);
            if (beg >= n_active)
              break;
            const std::size_t end = std::min(beg + want, n_active);

            for (std::size_t ri = beg; ri < end; ri++) {
              PhotonRaySlot cur_ray;
              cur_ray.load(cur_v, ri);
              bool has_ray = true;
              bool known_patch_entry = false;
              int known_gidx[3] = {0, 0, 0};
              FLOAT known_cell_left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};

              while (has_ray) {
                /* Basic early termination checks */
                if (cur_ray.Photons <= Real(0.0)) {
                  has_ray = false;
                } else if (cur_ray.CurrentTime >= TransportEndTime) {
                  if (!RadiativeTransferAdaptiveTimestep) {
                    const int rfid = static_cast<int>(cur_ray.GridFlatID);
                    if (rfid >= 0 && rfid < total_grids && grid_ctx[rfid].is_secondary_replica) {
                      EmitRemotePacket(thr, cur_ray, rfid, grid_ctx[rfid], FALSE, ray_table,
                                       /*force_primary=*/true);
                    } else {
                      thr.finished_out.emplace_back(cur_ray, rfid);
                    }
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

                  // Refresh cached cross-sections, tau thresholds, and heating factors on change.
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
                    if (type == XRAYS) {
                      const double ms_cm2 = static_cast<double>(
                          enzo::min(phys_cache.sigma[0],
                                    enzo::min(phys_cache.sigma[1], phys_cache.sigma[2])) /
                          LengthUnits);
                      phys_cache.MinTauIfront =
                          (ms_cm2 > 0.0) ? static_cast<Real>(enzo_rt::kMinTauIfront / ms_cm2)
                                         : Real(1.0e30);
                      phys_cache.tau_delete = enzo_rt::ComputeTauDeleteColumn(type, ms_cm2, false);
                    } else if (type == FUVPEHEATING) {
                      phys_cache.MinTauIfront = Real(1.0e30);
                      phys_cache.tau_delete = enzo_rt::ComputeTauDeleteColumn(type, 0.0, false);
                    } else {
                      const double sig_cm2 =
                          (type >= 0 && type <= H2II && phys_cache.sigma[type] > FLOAT(0.0))
                              ? static_cast<double>(phys_cache.sigma[type] / LengthUnits)
                              : 0.0;
                      phys_cache.MinTauIfront =
                          (sig_cm2 > 0.0) ? static_cast<Real>(enzo_rt::kMinTauIfront / sig_cm2)
                                          : Real(1.0e30);
                      phys_cache.tau_delete = enzo_rt::ComputeTauDeleteColumn(
                          type, sig_cm2, RadiativeTransferUseH2Shielding != FALSE);
                    }
                    // Compute emission_dt_inv, excess-energy factors, and background flux floor.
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
                        phys_cache.flux_floor *= RateData.k26;
                      else if (type == iHeII)
                        phys_cache.flux_floor *= RateData.k25;
                    }
                    // Precompute ray-invariant tau/column scales and verify safe FP32 range.
                    phys_cache.f1_r = static_cast<Real>(phys_cache.factor1);
                    phys_cache.safe_f32_tau = false;
                    if (type == iHI || type == iHeI || type == iHeII) {
                      bool ok_f32 = true;
                      for (int sp = 0; sp <= type; sp++) {
                        const FLOAT nd_fac = static_cast<FLOAT>(PopulationFractions[sp]) *
                                             static_cast<FLOAT>(ConvertToProperNumberDensity);
                        phys_cache.tau_scale_d[sp] = nd_fac * phys_cache.sigma[sp];
                        phys_cache.col_scale_d[sp] = nd_fac * static_cast<FLOAT>(LengthUnits);
                        phys_cache.tau_scale_r[sp] = static_cast<Real>(phys_cache.tau_scale_d[sp]);
                        phys_cache.ex_r[sp] = static_cast<Real>(phys_cache.ExcessEnergyfactor[sp]);
                        const double abs_ts =
                            std::fabs(static_cast<double>(phys_cache.tau_scale_d[sp]));
                        if (abs_ts > 0.0 && (abs_ts < 1.0e-20 || abs_ts > 1.0e20)) {
                          ok_f32 = false;
                        }
                      }
                      phys_cache.safe_f32_tau = ok_f32;
                    }
                  }

                  // Cache ray-invariant physics in local registers across patch crossings.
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
                  const Real bg_flux_k =
                      (RadiationFieldType > 0 && RadiativeTransferSourceClustering > 0)
                          ? static_cast<Real>(flux_floor * rd.omega)
                          : Real(0.0);
                  const Real f1_r = phys_cache.f1_r;
                  const Real *const ex_r = phys_cache.ex_r;
                  const Real *const tau_scale_r = phys_cache.tau_scale_r;
                  const FLOAT *const tau_scale_d = phys_cache.tau_scale_d;
                  const FLOAT *const col_scale_d = phys_cache.col_scale_d;
                  const bool safe_f32_tau = phys_cache.safe_f32_tau;

                  int cur_fid = static_cast<int>(cur_ray.GridFlatID);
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
                      EmitRemotePacket(thr, cur_ray, cur_fid, ctx, FALSE, ray_table);
                      ray_alive = false;
                      break;
                    }
                    if (!ctx.valid) {
                      known_patch_entry = false;
                      ray_alive = false;
                      break;
                    }
                    grid *cur_grid = ctx.g;
                    grid *const *const SubgridMarker = ctx.subgrid_marker;
                    const bool all_self_marker = ctx.all_self_marker;

                    /* Patch entry: compute initial voxel (gidx) & cell_left without CellLeftEdge */
                    FLOAT r[3], cell_left[3];
                    int gidx[3];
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

                      // Route out-of-active-zone or subgrid-covered entry cells across patches.
                      int init_cindex = gidx[0] + gidx[1] * ctx.offset[1] + gidx[2] * ctx.offset[2];
                      const bool init_out_act =
                          (gidx[0] < ctx.GridStartIndex[0] || gidx[0] > ctx.GridEndIndex[0] ||
                           gidx[1] < ctx.GridStartIndex[1] || gidx[1] > ctx.GridEndIndex[1] ||
                           gidx[2] < ctx.GridStartIndex[2] || gidx[2] > ctx.GridEndIndex[2]);

                      if (init_out_act ||
                          (!all_self_marker && SubgridMarker[init_cindex] != cur_grid)) {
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

                    /* Prepare per-thread interleaved AoS sparse tile buffer or direct pointers */
                    const bool use_buf = (ctx.use_thr_buf && nthr > 1 &&
                                          (type == iHI || type == iHeI || type == iHeII ||
                                           type == XRAYS || type == TRACINGSPECTRUM ||
                                           (type == LW && (kdiss_slot >= 0 || fuv_slot >= 0)) ||
                                           (type == FUVPEHEATING && fuv_slot >= 0)));
                    Real *tile_base = nullptr;
                    uint8_t *acc_ifront = nullptr;
                    if (use_buf) {
                      const std::size_t off = thr.ensure_buf(cur_fid, ctx.act_size, tile_stride);
                      tile_base = thr.arena.data() + off;
                    } else {
                      thr.mark_direct_touch(cur_fid);
                    }
                    if (track_ifront && (type == iHI || type == XRAYS)) {
                      acc_ifront = thr.ensure_ifront(cur_fid, ctx.act_size);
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
                    const double rp_v0 = rp_ray_scale * rd.dir_vec[0];
                    const double rp_v1 = rp_ray_scale * rd.dir_vec[1];
                    const double rp_v2 = rp_ray_scale * rd.dir_vec[2];
                    const Real rp_v0_r = static_cast<Real>(rp_v0);
                    const Real rp_v1_r = static_cast<Real>(rp_v1);
                    const Real rp_v2_r = static_cast<Real>(rp_v2);
                    const Real stop_flux_k = enzo::max(
                        enzo_rt::UsesMinimumPhotonFluxFloor(type)
                            ? static_cast<Real>(ctx.MinimumPhotonFlux * (ctx.Area_inv * rd.omega))
                            : Real(0.0),
                        bg_flux_k);

                    const int gs0 = ctx.GridStartIndex[0];
                    const int gs1 = ctx.GridStartIndex[1];
                    const int gs2 = ctx.GridStartIndex[2];
                    const int act_d0 = ctx.act_dim[0];
                    const int act_d1 = ctx.act_dim[1];
                    const unsigned len0 = static_cast<unsigned>(ctx.GridEndIndex[0] - gs0);
                    const unsigned len1 = static_cast<unsigned>(ctx.GridEndIndex[1] - gs1);
                    const unsigned len2 = static_cast<unsigned>(ctx.GridEndIndex[2] - gs2);
                    const Real *const density = ctx.density;
                    const Real *const *fields = ctx.fields;
                    const Real *const f0_ptr = fields[0];
                    const Real *const f1_ptr = fields[1];
                    const Real *const f2_ptr = fields[2];
                    const bool do_ifront_ion = (track_ifront && type == iHI);
                    const bool has_rpres_tile = (RadiationPressure && use_buf && rpres_slot >= 0);
                    const std::size_t rp_slot_u =
                        (rpres_slot >= 0) ? static_cast<std::size_t>(rpres_slot) : 0u;
                    const int walked_fid = cur_fid;
                    std::uint64_t patch_segs = 0ull;

                    /* Tight Amanatides-Woo voxel traversal loop (0 CellLeftEdge loads) */
                    for (;;) {
                      const bool out_act = (static_cast<unsigned>(dda.gidx[0] - gs0) > len0) |
                                           (static_cast<unsigned>(dda.gidx[1] - gs1) > len1) |
                                           (static_cast<unsigned>(dda.gidx[2] - gs2) > len2);
                      if (out_act || (!all_self_marker && SubgridMarker[dda.cindex] != cur_grid)) {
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

                        // Keep child 0 in register outside tail to preserve L1 locality on DFS.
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

                      // Clamp segment to WalkEndTime, pause at merge sphere, apply geo factor.
                      const int index = dda.cindex;
                      const int act_idx =
                          (dda.gidx[0] - gs0) +
                          act_d0 * ((dda.gidx[1] - gs1) + act_d1 * (dda.gidx[2] - gs2));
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

#ifdef GEO_CORRECTION
                      const Real slice_factor2 = enzo_rt::DeviceEvalGeoCorrection(
                          oldr, ddr, s_face, s0[0], s0[1], s0[2], rd.u[0], rd.u[1], rd.u[2],
                          dda.cell_center[0], dda.cell_center[1], dda.cell_center[2], ctx.dxhalf0,
                          half_dtheta, enzo::coord_epsilon);
#else
                      const Real slice_factor2 = Real(1.0);
#endif

                      // Attenuate HI/HeI/HeII ionizing rays; stop early past kTauThickLimit.
                      FLOAT dP = FLOAT(0.0);
                      bool lw_shield_dead = false;
                      if (type == iHI || type == iHeI || type == iHeII) {
                        if (use_buf) {
                          // Single-cache-line AoS fast path (0 atomics, hoisted scales, unrolled).
                          Real *const cell =
                              tile_base + static_cast<std::size_t>(act_idx) * tile_stride_u;
                          const Real ddr_r = static_cast<Real>(ddr);
                          const Real phot = cur_ray.Photons;
                          const Real f0_v = f0_ptr[index];
                          const Real tau0 = safe_f32_tau
                                                ? (f0_v * ddr_r * tau_scale_r[0])
                                                : static_cast<Real>(static_cast<FLOAT>(f0_v) * ddr *
                                                                    tau_scale_d[0]);
                          const Real dP0 = phot * enzo_rt::FastOneMinusExpNeg(tau0);
                          const Real dP0_s = dP0 * slice_factor2;
                          cell[0] += dP0_s * f1_r;
                          Real dgam_sum = dP0_s * ex_r[0];
                          Real dP_tot = dP0;
                          Real col_f = f0_v;
                          int col_sp = 0;
                          if (type >= iHeI && tau0 <= enzo_rt::kTauThickLimit) {
                            const Real f1_v = f1_ptr[index];
                            const Real tau1 = safe_f32_tau
                                                  ? (f1_v * ddr_r * tau_scale_r[1])
                                                  : static_cast<Real>(static_cast<FLOAT>(f1_v) *
                                                                      ddr * tau_scale_d[1]);
                            const Real dP1 = phot * enzo_rt::FastOneMinusExpNeg(tau1);
                            const Real dP1_s = dP1 * slice_factor2;
                            cell[1] += dP1_s * f1_r;
                            dgam_sum += dP1_s * ex_r[1];
                            dP_tot += dP1;
                            col_f = f1_v;
                            col_sp = 1;
                            if (type == iHeII && tau1 <= enzo_rt::kTauThickLimit) {
                              const Real f2_v = f2_ptr[index];
                              const Real tau2 = safe_f32_tau
                                                    ? (f2_v * ddr_r * tau_scale_r[2])
                                                    : static_cast<Real>(static_cast<FLOAT>(f2_v) *
                                                                        ddr * tau_scale_d[2]);
                              const Real dP2 = phot * enzo_rt::FastOneMinusExpNeg(tau2);
                              const Real dP2_s = dP2 * slice_factor2;
                              cell[2] += dP2_s * f1_r;
                              dgam_sum += dP2_s * ex_r[2];
                              dP_tot += dP2;
                              col_f = f2_v;
                              col_sp = 2;
                            }
                          }
                          // Accumulate HI/HeI/HeII ionization, heating, and optional rad-pressure.
                          cell[3] += dgam_sum;
                          dP = static_cast<FLOAT>(dP_tot);
                          cur_ray.ColumnDensity += static_cast<Real>(static_cast<FLOAT>(col_f) *
                                                                     (ddr * col_scale_d[col_sp]));
                          if (has_rpres_tile && dP_tot > Real(0.0) &&
                              oldr >= cur_ray.SourcePositionDiff) {
                            const Real rp_f = dP_tot / density[index];
                            cell[rp_slot_u] += rp_f * rp_v0_r;
                            cell[rp_slot_u + 1] += rp_f * rp_v1_r;
                            cell[rp_slot_u + 2] += rp_f * rp_v2_r;
                          }
                        } else {
                          // Unbuffered direct-field fallback (atomic when threads share the grid).
                          FLOAT thisDensity = FLOAT(0.0);
                          Real dgamma_sum = Real(0.0);
                          for (int sp = 0; sp <= type; sp++) {
                            thisDensity = PopulationFractions[sp] * fields[sp][index] *
                                          ConvertToProperNumberDensity;
                            const Real taua = static_cast<Real>(thisDensity * ddr * sigma[sp]);
                            const FLOAT dPi_sp =
                                enzo_rt::DeviceAttenuatePhotons(cur_ray.Photons, taua);
                            const FLOAT dP1_loc = dPi_sp * slice_factor2;
                            const Real dkph = static_cast<Real>(dP1_loc * factor1);
                            AddScalarField(ctx.kph[sp], index, dkph, no_atomic);
                            dgamma_sum += static_cast<Real>(dP1_loc * ExcessEnergyfactor[sp]);
                            dP += dPi_sp;
                            if (taua > enzo_rt::kTauThickLimit)
                              break;
                          }
                          AddScalarField(ctx.gamma, index, dgamma_sum, no_atomic);
                          cur_ray.ColumnDensity +=
                              static_cast<Real>(thisDensity * ddr * LengthUnits);
                        }
                        // Attenuate LW rays with DB36 or WG11 H2 shielding (b5 Doppler width km/s).
                      } else if (type == LW) {
                        FLOAT dP_raw = FLOAT(0.0);
                        if (MultiSpecies >= 2 && fields[H2IField] != NULL &&
                            (use_buf ? (kdiss_slot >= 0) : (ctx.kdissH2I != NULL))) {
                          const FLOAT thisDensity = PopulationFractions[H2IField] *
                                                    fields[H2IField][index] *
                                                    ConvertToProperNumberDensity;
                          if (RadiativeTransferUseH2Shielding) {
                            const FLOAT dissrate =
                                emission_dt_inv * sigma[LW] * (ddr * ctx.Volume_inv);
                            Real shield1 = Real(1.0), shield2 = Real(1.0);
                            bool h2_thin = false;
                            if (RadiativeTransferH2ShieldType == 0) {
                              shield1 = enzo_rt::DeviceEvalH2ShieldDB36(cur_ray.ColumnDensity);
                              cur_ray.ColumnDensity +=
                                  static_cast<Real>(thisDensity * ddr * LengthUnits);
                              shield2 = enzo_rt::DeviceEvalH2ShieldDB36(cur_ray.ColumnDensity);
                              h2_thin = (cur_ray.ColumnDensity < enzo_rt::kDevThresholdDB36);
                            } else if (RadiativeTransferH2ShieldType == 1 &&
                                       ctx.temp_h2_shield != NULL) {
                              const Real b5 =
                                  enzo::sqrt(Real(2.0 * kboltz) * ctx.temp_h2_shield[index] /
                                             Real(2.0 * mh)) /
                                  Real(1.0e5);
                              shield1 = enzo_rt::DeviceEvalH2ShieldWG11(cur_ray.ColumnDensity, b5);
                              cur_ray.ColumnDensity +=
                                  static_cast<Real>(thisDensity * ddr * LengthUnits);
                              shield2 = enzo_rt::DeviceEvalH2ShieldWG11(cur_ray.ColumnDensity, b5);
                              h2_thin = (cur_ray.ColumnDensity < enzo_rt::kDevThresholdDB37);
                            }
                            dP_raw = h2_thin ? FLOAT(0.0)
                                             : (cur_ray.Photons * (Real(1.0) - shield2 / shield1));
                            dP = dP_raw;
                            if (!h2_thin && shield2 < enzo_rt::kMinH2ShieldDelete) {
                              lw_shield_dead = true;
                            }
                            const Real dkdiss = enzo::max<Real>(
                                static_cast<Real>(slice_factor2 * cur_ray.Photons * dissrate),
                                tiny_number);
                            AddTileOrField(tile_base, tile_stride_u, kdiss_slot, ctx.kdissH2I,
                                           act_idx, index, dkdiss, use_buf && kdiss_slot >= 0,
                                           no_atomic);
                          } else {
                            // Thin LW attenuation, H2II dissociation, and FUV increment.
                            const double dN = static_cast<double>(thisDensity * ddr);
                            const Real tau_lw = static_cast<Real>(dN * sigma[LW]);
                            dP_raw = enzo_rt::DeviceAttenuatePhotons(cur_ray.Photons, tau_lw);
                            dP = dP_raw * slice_factor2;
                            const Real dkdiss = static_cast<Real>(dP * factor1);
                            AddTileOrField(tile_base, tile_stride_u, kdiss_slot, ctx.kdissH2I,
                                           act_idx, index, dkdiss, use_buf && kdiss_slot >= 0,
                                           no_atomic);
                            cur_ray.ColumnDensity += static_cast<Real>(dN * LengthUnits);
                          }
                          thr.mark_kdiss_touch(cur_fid);

                          AccumulateH2IIDissociation(
                              ctx, cur_ray, index, ddr, ConvertToProperNumberDensity, sigma[H2II],
                              LengthUnits, slice_factor2, factor1, (nthr == 1));
                        }
                        if (ctx.fuv_rate != NULL) {
                          const Real dfuv = enzo::pe::EvaluateUnabsorbedLWFUVIncrement(
                              cur_ray.Photons, static_cast<Real>(dP_raw), ddr, ctx.Volume_inv,
                              static_cast<Real>(factor1), cur_ray.Energy, fuv_code_factor);
                          if (dfuv > Real(0.0)) {
                            AddTileOrField(tile_base, tile_stride_u, fuv_slot, ctx.fuv_rate,
                                           act_idx, index, dfuv, use_buf && fuv_slot >= 0,
                                           no_atomic);
                          }
                        }
                        // Evaluate dust-attenuated FUV PE heating segment and IR H-/H2II rays.
                      } else if (type == FUVPEHEATING) {
                        const auto fuv_dep = enzo_rt::DeviceEvaluateFUVCellSegment(
                            density, fields[HIField], fields[HIIField], fields[HMField],
                            fields[H2IField], fields[H2IIField], ctx.metal, ctx.sn_colour,
                            static_cast<std::int32_t>(index), MultiSpecies,
                            static_cast<double>(h_mass_frac), static_cast<double>(DensityUnits),
                            static_cast<double>(LengthUnits), ddr, ctx.Volume_inv, factor1,
                            cur_ray.Photons, cur_ray.Energy, fuv_code_factor, ctx.dust[0],
                            ctx.dust[1], ctx.dust[2], ctx.dust[3], ctx.dust[4], ctx.dust[5],
                            use_live_dust, &dust_derived);
                        dP = fuv_dep.dP;
                        if (ctx.fuv_rate != NULL) {
                          AddTileOrField(tile_base, tile_stride_u, fuv_slot, ctx.fuv_rate, act_idx,
                                         index, fuv_dep.dfuv_rate, use_buf && fuv_slot >= 0,
                                         no_atomic);
                        }
                        cur_ray.ColumnDensity += fuv_dep.dtau;
                      } else if (type == IR) {
                        if (MultiSpecies >= 2 && fields[HMField] != NULL && ctx.kphHM != NULL) {
                          const FLOAT thisDensity = PopulationFractions[HMField] *
                                                    fields[HMField][index] *
                                                    ConvertToProperNumberDensity;
                          const Real tau_ir = static_cast<Real>(thisDensity * ddr * sigma[IR]);
                          dP = enzo_rt::DeviceAttenuatePhotons(cur_ray.Photons, tau_ir) *
                               slice_factor2;
                          const Real dkph_hm = static_cast<Real>(dP * factor1);
                          const Real dgamma_ir = static_cast<Real>(dP * ExcessEnergyfactor[IR]);
                          AddScalarField(ctx.kphHM, index, dkph_hm, (nthr == 1));
                          AddTileOrField(tile_base, tile_stride_u, 3, ctx.gamma, act_idx, index,
                                         dgamma_ir, use_buf, no_atomic);
                          cur_ray.ColumnDensity +=
                              static_cast<Real>(thisDensity * ddr * LengthUnits);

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
                              enzo_rt::DeviceAttenuatePhotonsXRay(cur_ray.Photons, tau_x);
                          const Real dP1_loc = static_cast<Real>(dPX_sp * slice_factor2);
                          const Real dkph = static_cast<Real>(dP1_loc * factor1 * ion2_factor[sp]);
                          AddTileOrField(tile_base, tile_stride_u, sp, ctx.kph[sp], act_idx, index,
                                         dkph, use_buf, no_atomic);
                          dgamma_x_sum +=
                              static_cast<Real>(dP1_loc * ExcessEnergyfactor[sp] * heat_factor);
                          dP += dP1_loc;
                        }
                        AddTileOrField(tile_base, tile_stride_u, 3, ctx.gamma, act_idx, index,
                                       dgamma_x_sum, use_buf, no_atomic);
                        cur_ray.ColumnDensity += static_cast<Real>(last_dN * LengthUnits);

                        // X-ray Compton heating via Klein-Nishina expansion (xE = E / 511 keV).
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
                              enzo_rt::DeviceAttenuatePhotonsXRay(cur_ray.Photons, tau_c);
                          const FLOAT dP1_c = dP_c * slice_factor2;
                          const Real dcompton = static_cast<Real>(dP1_c * excess_heating);
                          AddTileOrField(tile_base, tile_stride_u, 3, ctx.gamma, act_idx, index,
                                         dcompton, use_buf, no_atomic);
                          dP += dP1_c * ratioE;
                        }
                        // Integrate broadband spectrum table increments over HI column density.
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
                          AddTileOrField(tile_base, tile_stride_u, sp, ctx.kph[sp], act_idx, index,
                                         dkph, use_buf, no_atomic);
                          AddTileOrField(tile_base, tile_stride_u, 3, ctx.gamma, act_idx, index,
                                         dgamma, use_buf, no_atomic);
                          dP += dP1_loc;
                        }
                        cur_ray.ColumnDensity += dColumnDensity;
                      } else {
                        thr.err_flag = 1;
                        ray_alive = false;
                        break;
                      }

                      // Mark I-front cells, add radiation pressure outside SourcePositionDiff.
                      if ((do_ifront_ion || (track_ifront && type == XRAYS)) &&
                          cur_ray.ColumnDensity > MinTauIfront) {
                        acc_ifront[act_idx] = 1;
                      }

                      if (RadiationPressure && !(has_rpres_tile && type <= iHeII) &&
                          dP > FLOAT(0.0) && oldr >= cur_ray.SourcePositionDiff) {
                        const double rp_f = static_cast<double>(dP) *
                                            static_cast<double>(Real(1.0) / density[index]);
                        AddTileOrField(tile_base, tile_stride_u, rpres_slot, ctx.rpres[0], act_idx,
                                       index, static_cast<Real>(rp_f * rp_v0),
                                       use_buf && rpres_slot >= 0, no_atomic);
                        AddTileOrField(tile_base, tile_stride_u, rpres_slot + 1, ctx.rpres[1],
                                       act_idx, index, static_cast<Real>(rp_f * rp_v1),
                                       use_buf && rpres_slot >= 0, no_atomic);
                        AddTileOrField(tile_base, tile_stride_u, rpres_slot + 2, ctx.rpres[2],
                                       act_idx, index, static_cast<Real>(rp_f * rp_v2),
                                       use_buf && rpres_slot >= 0, no_atomic);
                      }

                      if (ctx.ray_segments != NULL) {
                        AddScalarField(ctx.ray_segments, index, Real(1.0), (nthr == 1));
                      }
                      patch_segs += 1ull;

                      cur_ray.CurrentTime += cdt;
                      cur_ray.Photons -= static_cast<Real>(dP);
                      dda.s_curr = oldr + ddr;
                      cur_ray.Radius = dda.s_curr;

                      // Regrid paused ray onto target SuperSource grid; remote hits primary_proc.
                      if (PauseMe) {
                        grid *MoveToGrid = NULL;
                        int DeltaLevel = 0;
                        int DeleteMe = FALSE;
                        if (cur_grid->RegridPausedPhotonPackage(cur_ray, ss_table, ctx.parent,
                                                                &MoveToGrid, DeltaLevel, DeleteMe,
                                                                DomainWidth, LightSpeed) == FAIL) {
                          thr.err_flag = 1;
                          ray_alive = false;
                          break;
                        }
                        if (DeleteMe == FALSE) {
                          const int dst_fid =
                              (MoveToGrid != NULL) ? MoveToGrid->RTGridFlatID : cur_fid;
                          if (dst_fid >= 0 && dst_fid < total_grids) {
                            // Cross-rank paused rays always route to `primary_proc[dst_fid]`!
                            if (!grid_ctx[dst_fid].is_secondary_replica &&
                                grid_ctx[dst_fid].is_local) {
                              cur_ray.GridFlatID = static_cast<std::int32_t>(dst_fid);
                              thr.paused_out.emplace_back(cur_ray, dst_fid);
                            } else {
                              EmitRemotePacket(thr, cur_ray, dst_fid, grid_ctx[dst_fid], TRUE,
                                               ray_table);
                            }
                          }
                        }
                        ray_alive = false;
                        break;
                      }

                      if (cur_ray.Photons < stop_flux_k * static_cast<Real>(s_face * s_face) ||
                          cur_ray.ColumnDensity > tau_delete || lw_shield_dead) {
                        ray_alive = false;
                        break;
                      }

                      if (cur_ray.CurrentTime >= WalkEndTime) {
                        if (!RadiativeTransferAdaptiveTimestep) {
                          if (ctx.is_secondary_replica) {
                            // Forward carry-over ray back to `primary_proc[cur_fid]`.
                            EmitRemotePacket(thr, cur_ray, cur_fid, ctx, FALSE, ray_table,
                                             /*force_primary=*/true);
                          } else {
                            cur_ray.GridFlatID = -1;
                            thr.finished_out.emplace_back(cur_ray, cur_fid);
                          }
                        }
                        ray_alive = false;
                        break;
                      }

                      enzo_rt::AdvanceAmanatidesWooCell(dda, rd, s_face);
                    }  // inner Amanatides-Woo voxel loop
                    if (patch_segs > 0ull) {
                      thr.ray_seg_counts[static_cast<std::size_t>(walked_fid)] += patch_segs;
                    }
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
#if _OPENMP >= 202011
#pragma omp masked
#else
#pragma omp master
#endif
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

            // Eager zero-MPI wavefront flush on CPU for rank-contained SuperSource subtrees!
            if (RadiativeTransferSourceClustering && ss_count > 0) {
              for (int t = 0; t < nthr; ++t) {
                for (const RemotePhotonPacket &rp : g_thr_states[t].remote_out) {
                  if (rp.pkt.buffer.SuperSourceID >= 0) {
                    step.taint_remote_super_source(rp.pkt.buffer.SuperSourceID);
                  }
                }
                for (const auto &pr : g_thr_states[t].paused_out) {
                  PhotonRaySlot slot = pr.first;
                  slot.GridFlatID = static_cast<std::int32_t>(pr.second);
                  g_cpu_paused_q.append(slot);
                }
                g_thr_states[t].paused_out.clear();
              }
              if (!g_cpu_paused_q.empty() && n_active > 0) {
                cpu_active_hist.assign(static_cast<std::size_t>(ss_count), 0);
                cpu_paused_hist.assign(static_cast<std::size_t>(ss_count), 0);
                for (std::size_t i = 0; i < n_active; ++i) {
                  const std::int32_t sid = cur_q->SuperSourceID[i];
                  if (sid >= 0 && sid < ss_count) {
                    cpu_active_hist[static_cast<std::size_t>(sid)] += 1;
                  }
                }
                for (std::size_t i = 0; i < g_cpu_paused_q.size(); ++i) {
                  const std::int32_t sid = g_cpu_paused_q.SuperSourceID[i];
                  if (sid >= 0 && sid < ss_count) {
                    cpu_paused_hist[static_cast<std::size_t>(sid)] += 1;
                  }
                }
                // Filter remotely tainted nodes, merge ready subtrees, and resize nxt_q.
                if (enzo::rt::ComputeEagerReadySuperSources(ss_table, cpu_active_hist.data(),
                                                            cpu_paused_hist.data(),
                                                            cpu_ready_sid_mask)) {
                  bool any_untainted_ready = false;
                  for (std::int32_t sid = 0; sid < ss_count; ++sid) {
                    if (sid_tainted_remote[static_cast<std::size_t>(sid)] != 0) {
                      cpu_ready_sid_mask[static_cast<std::size_t>(sid)] = 0;
                    } else if (cpu_ready_sid_mask[static_cast<std::size_t>(sid)] != 0) {
                      any_untainted_ready = true;
                    }
                  }
                  // Merge ready untainted SuperSource nodes into cur_q via O(M) CPU hash table.
                  if (any_untainted_ready) {
                    cpu_rank_merger.MergeReadyPausedSoA(g_cpu_paused_q, *cur_q, ss_table,
                                                        cpu_ready_sid_mask.data());
                    n_active = cur_q->size();
                  }
                }
              }
            }

#ifdef USE_MPI
            PipelineCpuWavefrontRemoteIO(step, cpu, nthr, cur_q, n_active);
#endif

            if (n_active > 0) {
              if (nthr < rt_max_t && n_active >= 8u) {
                escalate_nthr = true;
              } else {
                next_cap = std::max<std::size_t>(
                    4 * n_active + 256 * static_cast<std::size_t>(nthr), 16384);
                nxt_q->reserve(next_cap);
              }
            }
            shared_cursor.store(0, std::memory_order_relaxed);
            next_count.store(0, std::memory_order_relaxed);
          }  // omp masked / master
#ifdef _OPENMP
#pragma omp barrier
#endif
        }  // while (n_active > 0 && !escalate_nthr)
      }  // omp parallel
    }  // while (n_active > 0) escalation loop
    const double dt_walk = std::max(0.0, enzo_omp::profile_wtime() - t_walk0);
    cpu_walk_compute_sec += dt_walk;
    if (enzo_omp::profile_enabled()) {
      enzo_omp::profile_add(enzo_omp::PROF_RT_TR_WALK, 0, dt_walk);
    }
  }

  // Purpose:
  //   Phase 4 (CPU path) of `grid::EvolvePhotonsSoADDA`: ensure host baryon residency
  //   when falling back from GPU, drive the cold MPI-hop loop calling
  //   `AdvanceCpuWavefrontHop`, exchange off-rank photon packets, and merge globally
  //   ready SuperSource frontiers using `FlatMergeHashTable`.
  //
  // Algorithm Steps:
  //   Step 1: Pull primary host slabs if `gpu_active()` is true (e.g. TRACINGSPECTRUM).
  //   Step 2: Run the MPI-hop loop: sort under `BITWISE_IDENTICALITY`, execute
  //           `AdvanceCpuWavefrontHop`, collect remote/paused outputs, and drain MPI hops.
  //   Step 3: Compute global SuperSource paused-ray histogram and execute O(M) frontier
  //           merge until zero merges remain across all ranks.
  //
  // Returns:
  //   Cumulative CPU wavefront walk wall time in seconds for `FinalizeMorayCpuTilesAndSyncCounts`.
  static double ExecuteMorayCpuWavefrontTransport(MorayTransportStepCtx &step) {
    HierarchyEntry ***Grids = step.Grids;
    const int *nGrids = step.nGrids;
    const int total_grids = step.total_grids;
    const int rt_max_t = step.rt_max_t;
    const enzo_rt::SuperSourceTable &ss_table = *step.ss_table;
    const std::int32_t ss_count = step.ss_count;
    const auto &grid_ctx = step.grid_ctx;
    PhotonPackageSoA &g_queue_a = *step.queue_a;
    std::vector<ThrRTState> &g_thr_states = *step.thr_states;
    auto &outgoing_remote = step.outgoing_remote;
    auto &any_err = step.any_err;

    // Step 1: Host fallback when GPU is active (e.g. TRACINGSPECTRUM or USE_H2II_LOOKUP).
    if (enzo::target::gpu_active()) {
      for (int fid = 0; fid < total_grids; fid++) {
        if (grid_ctx[fid].is_local && !grid_ctx[fid].is_secondary_replica && grid_ctx[fid].valid) {
          grid_ctx[fid].g->RequireOnHost(enzo::target::kBaryons,
                                         enzo::target::AccessMode::kReadWrite);
        }
      }
    }

    // Step 2: Main MPI hop + O(M) hash source-clustering merge loop (tile buffers stay open).
    static PhotonPackageSoA g_cpu_paused_q;
    g_cpu_paused_q.clear();
    MorayCpuTransportState cpu;
    cpu.paused_q = &g_cpu_paused_q;
    auto &cpu_rank_merger = cpu.rank_merger;
    auto &cpu_paused_hist = cpu.paused_hist;
    auto &cpu_ready_sid_mask = cpu.ready_sid_mask;

#ifdef USE_MPI
    const bool use_async_rt_cpu = (NumberOfProcessors > 1) && enzo::mpi::rt_async_mpi_enabled();
    enzo::mpi::PhotonAsyncSession *rt_cpu_session = nullptr;
    if (use_async_rt_cpu) {
      rt_cpu_session = &enzo::mpi::persistent_rt_async_session();
      rt_cpu_session->reset_for_reuse();
      cpu.async_session = rt_cpu_session;
    }
    auto unpack_cpu_async_pkt = [&](const GroupPhotonList &gp) {
      UnpackAsyncRemotePacket(step, gp);
    };
#endif

    for (;;) {
      std::size_t n_active = g_queue_a.size();

#ifdef BITWISE_IDENTICALITY
      if (n_active > 1) {
        enzo_rt::SortPhotonSoAInPlace(g_queue_a);
      }
#endif

      // Advance all active CPU rays across local wavefront hops until drained or paused.
      if (n_active > 0) {
        AdvanceCpuWavefrontHop(step, cpu);
      }

      /* Collect off-rank outgoing photons and any locally paused rays */
      outgoing_remote.clear();
      bool any_paused_rem_outer = false;
      for (int t = 0; t < rt_max_t; t++) {
        ThrRTState &ts = g_thr_states[t];
        if (ts.err_flag)
          any_err = 1;
        if (!ts.remote_out.empty()) {
          if (ts.has_paused_remote) {
            any_paused_rem_outer = true;
          }
          outgoing_remote.insert(outgoing_remote.end(), ts.remote_out.begin(), ts.remote_out.end());
          ts.remote_out.clear();
          ts.has_paused_remote = false;
        }
        if (!ts.paused_out.empty()) {
          for (const auto &pr : ts.paused_out) {
            PhotonRaySlot slot = pr.first;
            slot.GridFlatID = static_cast<std::int32_t>(pr.second);
            g_cpu_paused_q.append(slot);
          }
          ts.paused_out.clear();
        }
      }

      // Precombine outgoing paused packets before entering async or blocking MPI exchange.
      if (RadiativeTransferSourceClustering && any_paused_rem_outer && !outgoing_remote.empty()) {
        enzo::rt::PrecombineOutgoingPausedPackets(outgoing_remote);
      }

#ifdef USE_MPI
      if (use_async_rt_cpu) {
        const double t_mpi0 = enzo_omp::profile_enabled() ? enzo_omp::profile_wtime() : 0.0;
        g_queue_a.clear();
        const bool active_drained = drain_async_rt_active_rays(
            *rt_cpu_session, outgoing_remote, any_err, unpack_cpu_async_pkt,
            [&]() -> std::size_t { return g_queue_a.size(); }, /*min_coalesce_batch=*/0u);
        if (enzo_omp::profile_enabled()) {
          enzo_omp::profile_add(enzo_omp::PROF_RT_TR_MPI, 0,
                                std::max(0.0, enzo_omp::profile_wtime() - t_mpi0));
        }
        if (!active_drained) {
          continue;
        }
        if (any_err) {
          break;
        }
      } else
#endif
      {
#ifdef USE_MPI
        if (NumberOfProcessors > 1) {
          int global_err = static_cast<int>(any_err);
          CommunicationAllReduceValues(&global_err, 1, MPI_MAX);
          any_err = static_cast<std::int32_t>(global_err);
        }
#endif
        if (any_err)
          break;

        /* Exchange off-rank photons if running with MPI */
        g_queue_a.clear();
        if (NumberOfProcessors > 1) {
          int global_moved = 0;
          std::vector<int> recv_paused_fids;
          const double t_sync0 = enzo_omp::profile_enabled() ? enzo_omp::profile_wtime() : 0.0;
          if (CommunicationTransferPhotonsSoA(Grids, nGrids, outgoing_remote, g_queue_a,
                                              recv_paused_fids, global_moved) == FAIL) {
            ENZO_FAIL("Error in CommunicationTransferPhotonsSoA.\n");
          }
          if (enzo_omp::profile_enabled()) {
            enzo_omp::profile_add(enzo_omp::PROF_RT_TR_MPI, 0,
                                  std::max(0.0, enzo_omp::profile_wtime() - t_sync0));
          }
          for (int fid : recv_paused_fids) {
            step.record_paused_grid(fid);
          }
          if (global_moved > 0)
            continue;
        }
      }

      // Step 3: All in-flight rays finished; flush ready frontier in O(M) hash merge.
      int local_merges = 0;
      bool frontier_any_ready = true;
      if (RadiativeTransferSourceClustering) {
        DrainPausedGridsToSoA(step, g_cpu_paused_q);
        if (ss_count > 0) {
          cpu_paused_hist.assign(static_cast<std::size_t>(ss_count), 0);
          for (std::size_t i = 0; i < g_cpu_paused_q.size(); ++i) {
            const std::int32_t sid = g_cpu_paused_q.SuperSourceID[i];
            if (sid >= 0 && sid < ss_count) {
              cpu_paused_hist[static_cast<std::size_t>(sid)] += 1;
            }
          }
#ifdef USE_MPI
          if (NumberOfProcessors > 1) {
            const double t_mpi0 = enzo_omp::profile_enabled() ? enzo_omp::profile_wtime() : 0.0;
            MPI_Allreduce(MPI_IN_PLACE, cpu_paused_hist.data(), ss_count, MPI_INT, MPI_SUM,
                          MPI_COMM_WORLD);
            if (enzo_omp::profile_enabled()) {
              enzo_omp::profile_add(enzo_omp::PROF_RT_TR_MERGE, 0,
                                    std::max(0.0, enzo_omp::profile_wtime() - t_mpi0));
            }
          }
#endif
          // Merge globally ready SuperSource frontier in O(M) and reset async session.
          frontier_any_ready = enzo::rt::ComputeFrontierReadySuperSources(
              ss_table, cpu_paused_hist.data(), cpu_ready_sid_mask);
          if (frontier_any_ready && !g_cpu_paused_q.empty()) {
            local_merges = cpu_rank_merger.MergeReadyPausedSoA(g_cpu_paused_q, g_queue_a, ss_table,
                                                               cpu_ready_sid_mask.data());
          }
        } else if (!g_cpu_paused_q.empty()) {
          local_merges =
              cpu_rank_merger.MergeReadyPausedSoA(g_cpu_paused_q, g_queue_a, ss_table, nullptr);
        }
      }

      int global_merges = local_merges;
      if (NumberOfProcessors > 1 && RadiativeTransferSourceClustering) {
        if (ss_count > 0) {
          // ComputeFrontierReadySuperSources already ran on globally allreduced cpu_paused_hist:
          // frontier_any_ready == true mathematically guarantees >= 1 ready paused ray merged.
          global_merges = frontier_any_ready ? 1 : 0;
        } else {
          const double t_mg0 = enzo_omp::profile_enabled() ? enzo_omp::profile_wtime() : 0.0;
          global_merges = CommunicationMaxValue(local_merges);
          if (enzo_omp::profile_enabled()) {
            enzo_omp::profile_add(enzo_omp::PROF_RT_TR_MERGE, 0,
                                  std::max(0.0, enzo_omp::profile_wtime() - t_mg0));
          }
        }
      }

      if (global_merges > 0) {
#ifdef USE_MPI
        if (use_async_rt_cpu) {
          rt_cpu_session->reset_for_reuse();
          // Shard newly merged rays on Tier-2 replicated super-grids across secondary replicas
          // before walking so merged rays execute in parallel with primary_proc.
          if (step.overlay_active && step.rt_overlay->has_tier2_replicas() && !g_queue_a.empty()) {
            outgoing_remote.clear();
            const std::size_t n_merged_loc = g_queue_a.size();
            const PhotonSoAConstView mv = g_queue_a.const_view();
            PhotonSoAView dst_v = g_queue_a.view();
            std::size_t keep = 0;
            for (std::size_t ri = 0; ri < n_merged_loc; ++ri) {
              const int dfid = static_cast<int>(mv.GridFlatID[ri]);
              if (dfid >= 0 && dfid < total_grids && step.rt_overlay->ReplicaCount(dfid) > 1) {
                PhotonRaySlot slot;
                slot.load(mv, ri);
                const int dst_p =
                    ResolveRemotePacketDestRank(slot, dfid, grid_ctx[dfid], FALSE, *step.ray_table);
                if (dst_p != MyProcessorNumber) {
                  RemotePhotonPacket rp;
                  rp.ToProcessor = dst_p;
                  rp.pkt.PausedPhoton = FALSE;
                  rp.pkt.ToLevel = grid_ctx[dfid].level;
                  rp.pkt.ToGrid = grid_ctx[dfid].grid_num;
                  rp.pkt.buffer.pack_from(slot);
                  outgoing_remote.push_back(rp);
                  continue;
                }
              }
              if (keep != ri) {
                PhotonRaySlot slot;
                slot.load(mv, ri);
                slot.store(dst_v, keep);
              }
              ++keep;
            }
            if (keep < n_merged_loc) {
              g_queue_a.set_size_unchecked(keep);
            }
            if (!outgoing_remote.empty()) {
              rt_cpu_session->post_outgoing(outgoing_remote);
              outgoing_remote.clear();
            }
          }
        }
#endif
        continue;
      }

      break;
    }  // end MPI hop + clustering loop
    return cpu.walk_compute_sec;
  }

  // Purpose:
  //   Phase 5 (CPU path) of `grid::EvolvePhotonsSoADDA`: perform the single end-of-step
  //   lock-free OpenMP+SIMD reduction of per-thread sparse tile buffers into `BaryonField`,
  //   reduce Tier-2 secondary replicas before I-front max evaluation, synchronize primary
  //   package counts, store walk compute timing, and report deferred transport errors.
  //
  // Algorithm Steps:
  //   Step 1: Gather touched/dirty grid flags and finished photon packages from threads.
  //   Step 2: Reduce per-thread sparse tiles into `BaryonField` in 2048-cell SIMD chunks.
  //   Step 3: Accumulate ray segments and I-front masks and invoke Tier-2 replica fan-in.
  //   Step 4: Compute unified post-reduction `MaximumkphIfront` / `IndexOfMaximumkph`.
  //   Step 5: Reset per-thread slots, sync primary package counts, save timing, check err.
  static void FinalizeMorayCpuTilesAndSyncCounts(MorayTransportStepCtx &step,
                                                 double cpu_walk_compute_sec) {
    HierarchyEntry ***Grids = step.Grids;
    const int *nGrids = step.nGrids;
    const int total_grids = step.total_grids;
    const int rt_max_t = step.rt_max_t;
    const bool track_ifront = step.track_ifront;
    const int rpres_slot = step.rpres_slot;
    const int kdiss_slot = step.kdiss_slot;
    const int fuv_slot = step.fuv_slot;
    auto &rt_overlay = *step.rt_overlay;
    const bool overlay_active = step.overlay_active;
    const auto &grid_ctx = step.grid_ctx;
    std::vector<ThrRTState> &g_thr_states = *step.thr_states;
    const auto any_err = step.any_err;

    // Step 1: Collect touched grids and finished packages across OpenMP workers.
    const double t_red0 = enzo_omp::profile_wtime();
    auto &all_touched_fids = step.red_all_touched_fids;
    auto &touched_seen = step.red_touched_seen;
    auto &contrib_threads = step.red_contrib_threads;
    auto &sec_ray_touched = step.red_sec_ray_touched;
    auto &sec_kdiss_touched = step.red_sec_kdiss_touched;
    all_touched_fids.clear();
    touched_seen.assign(static_cast<std::size_t>(total_grids), 0);
    contrib_threads.clear();
    std::vector<ReduceChunk> red_chunks;
    sec_ray_touched.assign(static_cast<std::size_t>(total_grids), 0);
    sec_kdiss_touched.assign(static_cast<std::size_t>(total_grids), 0);

    for (int t = 0; t < rt_max_t; t++) {
      ThrRTState &ts = g_thr_states[t];
      for (int fid : ts.direct_touched_fids) {
        if (grid_ctx[fid].is_secondary_replica) {
          sec_ray_touched[fid] = 1;
        } else {
          grid_ctx[fid].g->HasRadiation = TRUE;
          grid_ctx[fid].g->RTFieldsDirty = TRUE;
        }
      }
      for (int fid : ts.kdiss_touched_fids) {
        if (grid_ctx[fid].is_secondary_replica) {
          sec_kdiss_touched[fid] = 1;
        } else {
          grid_ctx[fid].g->kdissH2IDirty = TRUE;
          grid_ctx[fid].g->kdissH2ICacheGen = 0;
        }
      }
      // Track tile-touched grids and collect finished packages from each thread.
      for (int fid : ts.touched_fids) {
        if (grid_ctx[fid].is_secondary_replica) {
          sec_ray_touched[fid] = 1;
        }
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

    const int chunk_cells = 1024;
    const std::size_t tile_stride_u = static_cast<std::size_t>(step.tile_stride);
    for (int fid : all_touched_fids) {
      if (!grid_ctx[fid].is_secondary_replica) {
        grid_ctx[fid].g->HasRadiation = TRUE;
        grid_ctx[fid].g->RTFieldsDirty = TRUE;
      }
      const int c_begin = static_cast<int>(contrib_threads.size());
      for (int t = 0; t < rt_max_t; t++) {
        if (g_thr_states[t].buf_off[fid] != kRTNoSlot)
          contrib_threads.push_back(t);
      }
      const int c_cnt = static_cast<int>(contrib_threads.size()) - c_begin;
      const int na0 = grid_ctx[fid].act_dim[0];
      const int n_rows = grid_ctx[fid].act_dim[1] * grid_ctx[fid].act_dim[2];
      const int rows_per_chunk = enzo::max(1, chunk_cells / enzo::max(1, na0));
      for (int r0 = 0; r0 < n_rows; r0 += rows_per_chunk) {
        const int r1 = enzo::min(r0 + rows_per_chunk, n_rows);
        red_chunks.push_back({fid, r0, r1, c_begin, c_cnt, Real(0.0), INT_UNDEFINED});
      }
    }

    // Step 2: Launch OpenMP active-interior reduction of compact per-thread AoS arenas into
    // BaryonField chunks, fusing all contributing threads per row with AVX2 8x8 transpose.
    const int nchunks = static_cast<int>(red_chunks.size());
    if (nchunks > 0) {
#ifdef _OPENMP
#pragma omp parallel for if (rt_max_t > 1 && nchunks > 1) schedule(dynamic, 1)
#endif
      for (int ci = 0; ci < nchunks; ci++) {
        ReduceChunk &rc = red_chunks[ci];
        const RTGridCtx &ctx = grid_ctx[rc.fid];
        const int r0 = rc.c0;
        const int r1 = rc.c1;
        const int na0 = ctx.act_dim[0];
        const int na1 = ctx.act_dim[1];
        const int gs0 = ctx.GridStartIndex[0];
        const int gs1 = ctx.GridStartIndex[1];
        const int gs2 = ctx.GridStartIndex[2];
        const std::size_t d0 = static_cast<std::size_t>(ctx.GridDimension[0]);
        const std::size_t d1 = static_cast<std::size_t>(ctx.GridDimension[1]);

        Real *const dst_kph0 = ctx.kph[0];
        Real *const dst_kph1 = ctx.kph[1];
        Real *const dst_kph2 = ctx.kph[2];
        Real *const dst_gamma = ctx.gamma;
        Real *const dst_rp0 = ctx.rpres[0];
        Real *const dst_rp1 = ctx.rpres[1];
        Real *const dst_rp2 = ctx.rpres[2];
        Real *const dst_kdiss = ctx.kdissH2I;
        Real *const dst_fuv = ctx.fuv_rate;
        const bool has_he =
            (RadiativeTransferHydrogenOnly == FALSE && dst_kph1 != NULL && dst_kph2 != NULL);
        const bool has_rp = (rpres_slot >= 0 && dst_rp0 != NULL);
        const bool has_kd = (kdiss_slot >= 0 && dst_kdiss != NULL);
        const bool has_fv = (fuv_slot >= 0 && dst_fuv != NULL);

        // Fast path: stride-8 AoS arena with He + radiation pressure uses AVX2 8x8 transpose.
        if (tile_stride_u == 8u && has_he && has_rp && rpres_slot == 4 && !has_kd && !has_fv &&
            rc.contrib_count > 0 && rc.contrib_count <= 64) {
          const Real *t_bases[64];
          const int nc = rc.contrib_count;
          for (int th = 0; th < nc; ++th) {
            const int t = contrib_threads[rc.contrib_begin + th];
            t_bases[th] = g_thr_states[t].arena.data() + g_thr_states[t].buf_off[rc.fid];
          }
          for (int r = r0; r < r1; ++r) {
            const int k_a = r / na1;
            const int j_a = r - k_a * na1;
            const std::size_t dst_row =
                (static_cast<std::size_t>(gs2 + k_a) * d1 + static_cast<std::size_t>(gs1 + j_a)) *
                    d0 +
                static_cast<std::size_t>(gs0);
            const std::size_t src_row =
                static_cast<std::size_t>(r) * static_cast<std::size_t>(na0) * 8u;
            int i = 0;
#if defined(__AVX2__)
            // Accumulate 8 consecutive stride-8 FP32 cells across all contributing threads.
            if constexpr (sizeof(Real) == 4) {
              for (; i + 8 <= na0; i += 8) {
                const std::size_t soff = src_row + static_cast<std::size_t>(i) * 8u;
                const float *p0 = reinterpret_cast<const float *>(t_bases[0] + soff);
                __m256 v0 = _mm256_loadu_ps(p0 + 0);
                __m256 v1 = _mm256_loadu_ps(p0 + 8);
                __m256 v2 = _mm256_loadu_ps(p0 + 16);
                __m256 v3 = _mm256_loadu_ps(p0 + 24);
                __m256 v4 = _mm256_loadu_ps(p0 + 32);
                __m256 v5 = _mm256_loadu_ps(p0 + 40);
                __m256 v6 = _mm256_loadu_ps(p0 + 48);
                __m256 v7 = _mm256_loadu_ps(p0 + 56);
                for (int th = 1; th < nc; ++th) {
                  const float *pt = reinterpret_cast<const float *>(t_bases[th] + soff);
                  v0 = _mm256_add_ps(v0, _mm256_loadu_ps(pt + 0));
                  v1 = _mm256_add_ps(v1, _mm256_loadu_ps(pt + 8));
                  v2 = _mm256_add_ps(v2, _mm256_loadu_ps(pt + 16));
                  v3 = _mm256_add_ps(v3, _mm256_loadu_ps(pt + 24));
                  v4 = _mm256_add_ps(v4, _mm256_loadu_ps(pt + 32));
                  v5 = _mm256_add_ps(v5, _mm256_loadu_ps(pt + 40));
                  v6 = _mm256_add_ps(v6, _mm256_loadu_ps(pt + 48));
                  v7 = _mm256_add_ps(v7, _mm256_loadu_ps(pt + 56));
                }
                const __m256 any_nz =
                    _mm256_or_ps(_mm256_or_ps(_mm256_or_ps(v0, v1), _mm256_or_ps(v2, v3)),
                                 _mm256_or_ps(_mm256_or_ps(v4, v5), _mm256_or_ps(v6, v7)));
                if (_mm256_testz_si256(_mm256_castps_si256(any_nz), _mm256_castps_si256(any_nz))) {
                  continue;
                }
                // Transpose 8x8 FP32 tile from cell-AoS to field-SoA and add into BaryonField.
                const __m256 t0 = _mm256_unpacklo_ps(v0, v1);
                const __m256 t1 = _mm256_unpackhi_ps(v0, v1);
                const __m256 t2 = _mm256_unpacklo_ps(v2, v3);
                const __m256 t3 = _mm256_unpackhi_ps(v2, v3);
                const __m256 t4 = _mm256_unpacklo_ps(v4, v5);
                const __m256 t5 = _mm256_unpackhi_ps(v4, v5);
                const __m256 t6 = _mm256_unpacklo_ps(v6, v7);
                const __m256 t7 = _mm256_unpackhi_ps(v6, v7);
                const __m256 s0 = _mm256_shuffle_ps(t0, t2, 0x44);
                const __m256 s1 = _mm256_shuffle_ps(t0, t2, 0xEE);
                const __m256 s2 = _mm256_shuffle_ps(t1, t3, 0x44);
                const __m256 s3 = _mm256_shuffle_ps(t1, t3, 0xEE);
                const __m256 s4 = _mm256_shuffle_ps(t4, t6, 0x44);
                const __m256 s5 = _mm256_shuffle_ps(t4, t6, 0xEE);
                const __m256 s6 = _mm256_shuffle_ps(t5, t7, 0x44);
                const __m256 s7 = _mm256_shuffle_ps(t5, t7, 0xEE);
                const std::size_t doff = dst_row + static_cast<std::size_t>(i);
                auto add_vec8 = [&](Real *dst_f, __m256 col) {
                  float *dp = reinterpret_cast<float *>(dst_f + doff);
                  _mm256_storeu_ps(dp, _mm256_add_ps(_mm256_loadu_ps(dp), col));
                };
                add_vec8(dst_kph0, _mm256_permute2f128_ps(s0, s4, 0x20));
                add_vec8(dst_kph1, _mm256_permute2f128_ps(s1, s5, 0x20));
                add_vec8(dst_kph2, _mm256_permute2f128_ps(s2, s6, 0x20));
                add_vec8(dst_gamma, _mm256_permute2f128_ps(s3, s7, 0x20));
                add_vec8(dst_rp0, _mm256_permute2f128_ps(s0, s4, 0x31));
                add_vec8(dst_rp1, _mm256_permute2f128_ps(s1, s5, 0x31));
                add_vec8(dst_rp2, _mm256_permute2f128_ps(s2, s6, 0x31));
              }
            }
#endif
            // Scalar tail for remaining < 8 active cells in the row (or FP64 builds).
            for (; i < na0; ++i) {
              const std::size_t soff = src_row + static_cast<std::size_t>(i) * 8u;
              const Real *p0 = t_bases[0] + soff;
              Real a0 = p0[0], a1 = p0[1], a2 = p0[2], a3 = p0[3];
              Real a4 = p0[4], a5 = p0[5], a6 = p0[6];
              for (int th = 1; th < nc; ++th) {
                const Real *pt = t_bases[th] + soff;
                a0 += pt[0];
                a1 += pt[1];
                a2 += pt[2];
                a3 += pt[3];
                a4 += pt[4];
                a5 += pt[5];
                a6 += pt[6];
              }
              const std::size_t c = dst_row + static_cast<std::size_t>(i);
              dst_kph0[c] += a0;
              dst_kph1[c] += a1;
              dst_kph2[c] += a2;
              dst_gamma[c] += a3;
              dst_rp0[c] += a4;
              dst_rp1[c] += a5;
              dst_rp2[c] += a6;
            }
          }
        } else {
          // General stride fallback supporting H-only, kdissH2I, FUV, or > 64 contributors.
          for (int k = 0; k < rc.contrib_count; k++) {
            const int t = contrib_threads[rc.contrib_begin + k];
            const Real *t_base = g_thr_states[t].arena.data() + g_thr_states[t].buf_off[rc.fid];
            for (int r = r0; r < r1; ++r) {
              const int k_a = r / na1;
              const int j_a = r - k_a * na1;
              const std::size_t dst_row =
                  (static_cast<std::size_t>(gs2 + k_a) * d1 + static_cast<std::size_t>(gs1 + j_a)) *
                      d0 +
                  static_cast<std::size_t>(gs0);
              const Real *src_cell = t_base + static_cast<std::size_t>(r) *
                                                  static_cast<std::size_t>(na0) * tile_stride_u;
              for (int i = 0; i < na0; ++i, src_cell += tile_stride_u) {
                const std::size_t c = dst_row + static_cast<std::size_t>(i);
                dst_kph0[c] += src_cell[0];
                dst_gamma[c] += src_cell[3];
                if (has_he) {
                  dst_kph1[c] += src_cell[1];
                  dst_kph2[c] += src_cell[2];
                }
                if (has_rp) {
                  dst_rp0[c] += src_cell[rpres_slot];
                  dst_rp1[c] += src_cell[rpres_slot + 1];
                  dst_rp2[c] += src_cell[rpres_slot + 2];
                }
                if (has_kd) {
                  dst_kdiss[c] += src_cell[kdiss_slot];
                }
                if (has_fv) {
                  dst_fuv[c] += src_cell[fuv_slot];
                }
              }
            }
          }
        }
      }
    }

    /* Record lock-free per-grid scalar ray-segment totals and reduce Tier-2 secondary replicas
     strictly BEFORE computing MaximumkphIfront / IndexOfMaximumkph! */
    const bool has_tier2_cpu = overlay_active && rt_overlay.has_tier2_replicas();
    auto &cpu_primary_ifront_masks = step.red_primary_ifront_masks;
    auto &cpu_primary_ifront_offsets = step.red_primary_ifront_offsets;
    if (has_tier2_cpu && track_ifront) {
      cpu_primary_ifront_offsets.assign(static_cast<std::size_t>(total_grids), -1);
      std::vector<int> prim_t2_fids;
      std::size_t tot_if = 0;
      for (int fid : step.local_valid_fids) {
        if (!grid_ctx[fid].is_secondary_replica && rt_overlay.ReplicaCount(fid) > 1) {
          cpu_primary_ifront_offsets[static_cast<std::size_t>(fid)] = static_cast<int>(tot_if);
          prim_t2_fids.push_back(fid);
          tot_if += static_cast<std::size_t>(grid_ctx[fid].size);
        }
      }
      cpu_primary_ifront_masks.assign(tot_if, 0);
      const int n_pt2 = static_cast<int>(prim_t2_fids.size());
#ifdef _OPENMP
#pragma omp parallel for if (rt_max_t > 1 && n_pt2 >= 2) schedule(dynamic, 1)
#endif
      for (int pi = 0; pi < n_pt2; ++pi) {
        const int fid = prim_t2_fids[static_cast<std::size_t>(pi)];
        const RTGridCtx &ctx = grid_ctx[fid];
        const int off = cpu_primary_ifront_offsets[static_cast<std::size_t>(fid)];
        std::uint8_t *dst_m = cpu_primary_ifront_masks.data() + off;
        const int na0 = ctx.act_dim[0];
        const int na1 = ctx.act_dim[1];
        const int na2 = ctx.act_dim[2];
        const int gs0 = ctx.GridStartIndex[0];
        const int gs1 = ctx.GridStartIndex[1];
        const int gs2 = ctx.GridStartIndex[2];
        const std::size_t d0 = static_cast<std::size_t>(ctx.GridDimension[0]);
        const std::size_t d1 = static_cast<std::size_t>(ctx.GridDimension[1]);
        // OR all thread-local active I-front masks into the primary grid's full-grid mask.
        for (int t = 0; t < rt_max_t; ++t) {
          if (g_thr_states[t].ifront_off[fid] != kRTNoSlot) {
            const std::uint8_t *src_m =
                g_thr_states[t].ifront_arena.data() + g_thr_states[t].ifront_off[fid];
            for (int k_a = 0; k_a < na2; ++k_a) {
              const std::size_t dst_k = static_cast<std::size_t>(gs2 + k_a) * d1;
              const std::size_t src_k =
                  static_cast<std::size_t>(k_a) * static_cast<std::size_t>(na1);
              for (int j_a = 0; j_a < na1; ++j_a) {
                const std::size_t dst_row = (dst_k + static_cast<std::size_t>(gs1 + j_a)) * d0 +
                                            static_cast<std::size_t>(gs0);
                const std::size_t src_row =
                    (src_k + static_cast<std::size_t>(j_a)) * static_cast<std::size_t>(na0);
                for (int i = 0; i < na0; ++i) {
                  dst_m[dst_row + static_cast<std::size_t>(i)] |=
                      src_m[src_row + static_cast<std::size_t>(i)];
                }
              }
            }
          }
        }
      }
    }

    // Step 3: Sum thread ray segments, OR secondary I-front masks, and run Tier-2 fan-in.
    const int n_lvf = static_cast<int>(step.local_valid_fids.size());
#ifdef _OPENMP
#pragma omp parallel if (rt_max_t > 1 && n_lvf >= 64)
#endif
    {
      std::vector<std::uint8_t> sec_ifront_tmp;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
      for (int li = 0; li < n_lvf; ++li) {
        const int fid = step.local_valid_fids[static_cast<std::size_t>(li)];
        std::uint64_t sum_seg = 0ull;
        for (int t = 0; t < rt_max_t; ++t) {
          sum_seg += g_thr_states[t].ray_seg_counts[static_cast<std::size_t>(fid)];
        }
        if (grid_ctx[fid].is_secondary_replica) {
          const std::uint8_t *if_ptr = nullptr;
          if (track_ifront && sec_ray_touched[fid] != 0) {
            const RTGridCtx &ctx = grid_ctx[fid];
            sec_ifront_tmp.assign(static_cast<std::size_t>(ctx.size), 0);
            const int na0 = ctx.act_dim[0];
            const int na1 = ctx.act_dim[1];
            const int na2 = ctx.act_dim[2];
            const int gs0 = ctx.GridStartIndex[0];
            const int gs1 = ctx.GridStartIndex[1];
            const int gs2 = ctx.GridStartIndex[2];
            const std::size_t d0 = static_cast<std::size_t>(ctx.GridDimension[0]);
            const std::size_t d1 = static_cast<std::size_t>(ctx.GridDimension[1]);
            // OR each thread's active-interior I-front mask into the full-grid secondary buffer.
            for (int t = 0; t < rt_max_t; ++t) {
              if (g_thr_states[t].ifront_off[fid] != kRTNoSlot) {
                const std::uint8_t *src_m =
                    g_thr_states[t].ifront_arena.data() + g_thr_states[t].ifront_off[fid];
                for (int k_a = 0; k_a < na2; ++k_a) {
                  const std::size_t dst_k = static_cast<std::size_t>(gs2 + k_a) * d1;
                  const std::size_t src_k =
                      static_cast<std::size_t>(k_a) * static_cast<std::size_t>(na1);
                  for (int j_a = 0; j_a < na1; ++j_a) {
                    const std::size_t dst_row = (dst_k + static_cast<std::size_t>(gs1 + j_a)) * d0 +
                                                static_cast<std::size_t>(gs0);
                    const std::size_t src_row =
                        (src_k + static_cast<std::size_t>(j_a)) * static_cast<std::size_t>(na0);
                    for (int i = 0; i < na0; ++i) {
                      sec_ifront_tmp[dst_row + static_cast<std::size_t>(i)] |=
                          src_m[src_row + static_cast<std::size_t>(i)];
                    }
                  }
                }
              }
            }
            if_ptr = sec_ifront_tmp.data();
          }
          rt_overlay.NoteSecondaryReplicaTouched(fid, sec_ray_touched[fid] != 0,
                                                 sec_kdiss_touched[fid] != 0, sum_seg, if_ptr,
                                                 grid_ctx[fid].size);
        } else {
          grid_ctx[fid].g->SetRTRaySegmentsLastStep(sum_seg);
        }
      }
    }

    const double dt_red = std::max(0.0, enzo_omp::profile_wtime() - t_red0);
    cpu_walk_compute_sec += dt_red;
    if (enzo_omp::profile_enabled()) {
      enzo_omp::profile_add(enzo_omp::PROF_RT_TR_RED, 0, dt_red);
    }
    if (has_tier2_cpu) {
      enzo_omp::ScopedProfile prof_t2red(enzo_omp::PROF_RT_TR_T2RED, 0);
      if (rt_overlay.ReduceTier2ReplicasAfterTransport(
              Grids, nGrids, /*gpu_transport_used=*/false, nullptr, nullptr, nullptr,
              track_ifront ? &cpu_primary_ifront_masks : nullptr,
              track_ifront ? cpu_primary_ifront_offsets.data() : nullptr) == FAIL) {
        ENZO_FAIL("Error in ReduceTier2ReplicasAfterTransport (CPU).\n");
      }
    }

    /* Step 4: Unified post-reduction I-front maximum across all CPU paths (matching GPU). */
    if (track_ifront) {
      auto &all_ifront_fids = step.red_ifront_fids;
      auto &ifront_seen = step.red_ifront_seen;
      auto &ifront_contrib_threads = step.red_ifront_contrib_threads;
      all_ifront_fids.clear();
      ifront_seen.assign(static_cast<std::size_t>(total_grids), 0);
      ifront_contrib_threads.clear();
      for (int t = 0; t < rt_max_t; t++) {
        for (int fid : g_thr_states[t].ifront_touched_fids) {
          if (!grid_ctx[fid].is_secondary_replica && ifront_seen[fid] == 0) {
            ifront_seen[fid] = 1;
            all_ifront_fids.push_back(fid);
          }
        }
      }
      if (has_tier2_cpu) {
        for (int fid = 0; fid < total_grids; ++fid) {
          if (cpu_primary_ifront_offsets[static_cast<std::size_t>(fid)] >= 0 &&
              grid_ctx[fid].g->RadiationPresent() == TRUE && ifront_seen[fid] == 0) {
            ifront_seen[fid] = 1;
            all_ifront_fids.push_back(fid);
          }
        }
      }
      std::vector<ReduceChunk> ifront_chunks;
      for (int fid : all_ifront_fids) {
        const int c_begin = static_cast<int>(ifront_contrib_threads.size());
        for (int t = 0; t < rt_max_t; t++) {
          if (g_thr_states[t].ifront_off[fid] != kRTNoSlot)
            ifront_contrib_threads.push_back(t);
        }
        const int c_cnt = static_cast<int>(ifront_contrib_threads.size()) - c_begin;
        const int na0 = grid_ctx[fid].act_dim[0];
        const int n_rows = grid_ctx[fid].act_dim[1] * grid_ctx[fid].act_dim[2];
        const int rows_per_chunk = enzo::max(1, chunk_cells / enzo::max(1, na0));
        // Enqueue active-row scan chunks for grids with touched I-front masks.
        for (int r0 = 0; r0 < n_rows; r0 += rows_per_chunk) {
          const int r1 = enzo::min(r0 + rows_per_chunk, n_rows);
          ifront_chunks.push_back({fid, r0, r1, c_begin, c_cnt, Real(0.0), INT_UNDEFINED});
        }
      }
      const int nif_chunks = static_cast<int>(ifront_chunks.size());
      if (nif_chunks > 0) {
#ifdef _OPENMP
#pragma omp parallel for if (rt_max_t > 1 && nif_chunks > 1) schedule(dynamic, 1)
#endif
        for (int ci = 0; ci < nif_chunks; ci++) {
          ReduceChunk &ic = ifront_chunks[ci];
          const RTGridCtx &ctx = grid_ctx[ic.fid];
          const Real *dst_kph0 = ctx.kph[0];
          const int prim_off =
              has_tier2_cpu ? cpu_primary_ifront_offsets[static_cast<std::size_t>(ic.fid)] : -1;
          const std::uint8_t *prim_mask =
              (prim_off >= 0) ? (cpu_primary_ifront_masks.data() + prim_off) : nullptr;
          const int na0 = ctx.act_dim[0];
          const int na1 = ctx.act_dim[1];
          const int gs0 = ctx.GridStartIndex[0];
          const int gs1 = ctx.GridStartIndex[1];
          const int gs2 = ctx.GridStartIndex[2];
          const std::size_t d0 = static_cast<std::size_t>(ctx.GridDimension[0]);
          const std::size_t d1 = static_cast<std::size_t>(ctx.GridDimension[1]);
          Real local_max = Real(0.0);
          int local_idx = INT_UNDEFINED;
          // Scan active interior rows for I-front marks and track maximum kphHI cell.
          for (int r = ic.c0; r < ic.c1; ++r) {
            const int k_a = r / na1;
            const int j_a = r - k_a * na1;
            const std::size_t dst_row =
                (static_cast<std::size_t>(gs2 + k_a) * d1 + static_cast<std::size_t>(gs1 + j_a)) *
                    d0 +
                static_cast<std::size_t>(gs0);
            const std::size_t src_row = static_cast<std::size_t>(r) * static_cast<std::size_t>(na0);
            for (int i = 0; i < na0; ++i) {
              const std::size_t dc = dst_row + static_cast<std::size_t>(i);
              const std::size_t sc = src_row + static_cast<std::size_t>(i);
              bool marked = (prim_mask != nullptr && prim_mask[dc] != 0);
              if (!marked) {
                for (int k = 0; k < ic.contrib_count; k++) {
                  const int t = ifront_contrib_threads[ic.contrib_begin + k];
                  const uint8_t *imask =
                      g_thr_states[t].ifront_arena.data() + g_thr_states[t].ifront_off[ic.fid];
                  if (imask[sc] != 0) {
                    marked = true;
                    break;
                  }
                }
              }
              if (marked && dst_kph0[dc] > local_max) {
                local_max = dst_kph0[dc];
                local_idx = static_cast<int>(dc);
              }
            }
          }
          ic.max_kph = local_max;
          ic.max_idx = local_idx;
        }
        for (const ReduceChunk &ic : ifront_chunks) {
          if (ic.max_idx != INT_UNDEFINED) {
            grid *g = grid_ctx[ic.fid].g;
            if (ic.max_kph > g->MaximumkphIfront) {
              g->MaximumkphIfront = ic.max_kph;
              g->IndexOfMaximumkph = ic.max_idx;
            }
          }
        }
      }
    }

    // Step 5: Reset thread slots, sync primary package counts, store timing, and report errors.
    for (int t = 0; t < rt_max_t; t++) {
      g_thr_states[t].reset_slots();
    }

    SyncPrimaryGridPhotonCounts(step);

    g_last_rt_walk_compute_sec = cpu_walk_compute_sec;

    if (any_err) {
      ENZO_FAIL("Bad photon type in EvolvePhotonsSoADDA.");
    }
  }
};  // struct MorayTransportPhaseAccess

}  // namespace enzo::rt

// Purpose:
//   Driver for pointer-free SoA + Amanatides & Woo (1987) 3D DDA radiative transfer across
//   all local AMR patches, delegating cold step-, level-, and grid-level phases to
//   `enzo::rt::MorayTransportPhaseAccess` without inner-loop call overhead.
//
// Algorithm Steps:
//   Step 1: Initialize persistent SoA queues/thread arenas and build global grid contexts.
//   Step 2: When GPU offload is eligible (no `TRACINGSPECTRUM` / `USE_H2II_LOOKUP`), stage
//           device slabs and execute the GPU wavefront transport phase.
//   Step 3: Otherwise execute the CPU OpenMP wavefront transport and sparse tile reduction.
//
// Preconditions & Invariants:
//   Preserves exact `#ifdef` guards (`USE_MPI`, `_OPENMP`, `ENZO_OMP_OFFLOAD`,
//   `USE_H2II_LOOKUP`), persistent queue lifetimes, and `GetLastRTWalkComputeSec()` timing.
int grid::EvolvePhotonsSoADDA(HierarchyEntry **Grids[], const int *nGrids, int local_stack_limit) {
  g_last_rt_walk_compute_sec = 0.0;
  enzo::rt::g_last_moray_step_ionizing_only = false;

  // Persistent SoA wavefront queues, per-thread states, and step context reused across steps.
  static PhotonPackageSoA g_queue_a;
  static PhotonPackageSoA g_queue_b;
  static std::vector<ThrRTState> g_thr_states;
  static MorayTransportStepCtx g_step;

  MorayTransportStepCtx &step = g_step;
  step.Grids = Grids;
  step.nGrids = nGrids;
  step.queue_a = &g_queue_a;
  step.queue_b = &g_queue_b;
  step.thr_states = &g_thr_states;

  // Step 1: Flatten hierarchy grids, units, flux thresholds, and initial local ray queue.
  if (!enzo::rt::MorayTransportPhaseAccess::BuildGlobalMorayGridContexts(step, local_stack_limit)) {
    return SUCCESS;
  }

  // Step 2: Run GPU Moray wavefront offload when eligible for this step.
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  bool use_gpu_moray = enzo::target::gpu_active();
  if (RadiativeTransferTraceSpectrum == TRUE) {
    use_gpu_moray = false;
  }
#if USE_H2II_LOOKUP
  if (enzo::rt::NeedsH2IIRadiationField()) {
    use_gpu_moray = false;
  }
#endif
  if (use_gpu_moray) {
    // When TraceSpectrum is off and adaptive timestepping is on (no carry-over rays), no rank
    // can ever hold a TRACINGSPECTRUM ray, skipping an unnecessary 178/cyc MPI_Allreduce barrier.
    const bool need_trace_scan =
        (RadiativeTransferTraceSpectrum != FALSE || RadiativeTransferAdaptiveTimestep == FALSE);
    if (need_trace_scan) {
      const std::size_t n0 = g_queue_a.size();
      for (std::size_t i = 0; i < n0; i++) {
        if (g_queue_a.Type[i] == TRACINGSPECTRUM) {
          use_gpu_moray = false;
          break;
        }
      }
#ifdef USE_MPI
      if (NumberOfProcessors > 1) {
        int gpu_flag = use_gpu_moray ? 1 : 0;
        CommunicationAllReduceValues(&gpu_flag, 1, MPI_MIN);
        use_gpu_moray = (gpu_flag != 0);
      }
#endif
    }
  }
  if (use_gpu_moray) {
    MorayGpuTransportState gpu;
    enzo::rt::MorayTransportPhaseAccess::StageMorayGpuTransportState(step, gpu);
    enzo::rt::MorayTransportPhaseAccess::ExecuteMorayGpuWavefrontTransport(step, gpu);
    return SUCCESS;
  }
#endif

  // Step 3: Execute CPU OpenMP wavefront transport and end-of-step sparse tile reduction.
  if (step.stable_prefix_grids > 0) {
    for (int fid = 0; fid < step.stable_prefix_grids; ++fid) {
      RTGridCtx &ctx = step.grid_ctx[fid];
      ctx.MinimumPhotonFlux = step.level_min_flux[ctx.level];
    }
  }
  const double cpu_walk_compute_sec =
      enzo::rt::MorayTransportPhaseAccess::ExecuteMorayCpuWavefrontTransport(step);
  enzo::rt::MorayTransportPhaseAccess::FinalizeMorayCpuTilesAndSyncCounts(step,
                                                                          cpu_walk_compute_sec);
  return SUCCESS;
}
