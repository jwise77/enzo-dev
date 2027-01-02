/***********************************************************************
/
/  DIRECT RANK-SLICE PARTICLE KERNELS (CPU OPENMP & GPU OFFLOAD)
/
/  PURPOSE:
/    Implements single-source CPU/GPU rank-slice particle operators over
/    RankParticleStore's level-partitioned Structure-of-Arrays slabs.
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <map>
#include <memory>
#include <unordered_map>
#include <vector>

#include "particles/HierarchyAABBIndex.h"
#include "particles/RankParticleKernels.h"
#include "particles/RankParticleStore.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/GpuGraphBackend.h"
#include "graph/SbcGraphRuntime.h"
#endif

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "graph/HfLevelCacheSnapshots.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelAdjacencyCache.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "CosmologyParameters.h"
#include "EnzoBatchExec.h"
#include "EnzoCICPrimitives.h"
#include "MustRefineParticleRules.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoHydroConfig.h"
#include "EnzoOpenMP.h"
#include "EnzoScratchPool.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiSparseNBX.h"

int CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);

namespace enzo::particles {

class RankParticleKernelsAccess {
 public:
  static int level_begin(const RankParticleStore &s, int lvl) noexcept {
    return s.level_offsets_[lvl];
  }
  static int level_end(const RankParticleStore &s, int lvl) noexcept {
    return s.level_offsets_[lvl + 1];
  }
  static int level_first_grid(const RankParticleStore &s, int lvl) noexcept {
    return s.level_first_grid_[lvl];
  }
  static int level_end_grid(const RankParticleStore &s, int lvl) noexcept {
    return s.level_first_grid_[lvl + 1];
  }
  static const std::vector<grid *> &local_grids(const RankParticleStore &s) noexcept {
    return s.local_grids_;
  }
  static const std::vector<int> &grid_offsets(const RankParticleStore &s) noexcept {
    return s.grid_offsets_;
  }
  static const std::vector<GridParticleGeomPOD> &grid_geom(const RankParticleStore &s) noexcept {
    return s.grid_geom_;
  }
};

namespace {

// Host/device target region: POD descriptors and inline scalar particle kernels (no allocations).
ENZO_BEGIN_DECLARE_TARGET

using AdvGridParamPOD = enzo::part_dev::AdvGridParamPOD;
using DepSourceGridDescPOD = enzo::part_dev::DepSourceGridDescPOD;
using ZeroGmfpDescPOD = enzo::part_dev::ZeroGmfpDescPOD;
using AccGatherGridDescPOD = enzo::part_dev::AccGatherGridDescPOD;
using enzo::part_dev::advance_particle_kdk_nd;
using enzo::part_dev::gather_cic_nd_vec;

using PmffRankGridDescPOD = enzo::part_dev::PmffRankGridDescPOD;

struct PotGatherGridDescPOD {
  const Real *pot_f;
  Coord ple0;
  Coord ple1;
  Coord ple2;
  int pdim0;
  int pdim1;
  int pdim2;
  int valid;
};

// CIC scalar potential gather at time-centered position `pos + half_coef * vel`.
inline Real gather_cic_nd_scalar(Coord px, Coord py, Coord pz, Real vx, Real vy, Real vz,
                                 Real half_coef, Coord inv_dx, int rank,
                                 const PotGatherGridDescPOD &pd) noexcept {
  if (rank == 3) {
    return enzo::cic::gather_cic_3d_scalar(px, py, pz, vx, vy, vz, half_coef, pd.ple0, pd.ple1,
                                           pd.ple2, inv_dx, pd.pdim0, pd.pdim1, pd.pdim2, pd.pot_f);
  }

  const Coord half = Coord(0.5001);
  const Coord edge0 = Coord(pd.pdim0) - half;
  const Coord xp = enzo::cic::cic_min(
      enzo::cic::cic_max((px + static_cast<Coord>(half_coef * vx) - pd.ple0) * inv_dx, half),
      edge0);
  int i1 = 0;
  Real dx = Real(1.0);
  enzo::cic::cic_index_and_weight(xp, Coord(0.5), Coord(1.0), pd.pdim0, i1, dx);
  const Real om_dx = Real(1.0) - dx;
  const int i_step = (pd.pdim0 > 1) ? 1 : 0;

  if (rank == 1) {
    return pd.pot_f[i1] * dx + pd.pot_f[i1 + i_step] * om_dx;
  }

  const Coord edge1 = Coord(pd.pdim1) - half;
  const Coord yp = enzo::cic::cic_min(
      enzo::cic::cic_max((py + static_cast<Coord>(half_coef * vy) - pd.ple1) * inv_dx, half),
      edge1);
  int j1 = 0;
  Real dy = Real(1.0);
  enzo::cic::cic_index_and_weight(yp, Coord(0.5), Coord(1.0), pd.pdim1, j1, dy);
  const Real om_dy = Real(1.0) - dy;
  const int j_step = (pd.pdim1 > 1) ? pd.pdim0 : 0;
  const int c00 = j1 * pd.pdim0 + i1;
  const int c01 = c00 + j_step;

  return (pd.pot_f[c00] * dx + pd.pot_f[c00 + i_step] * om_dx) * dy +
         (pd.pot_f[c01] * dx + pd.pot_f[c01 + i_step] * om_dx) * om_dy;
}

struct CflGridWidthPOD {
  Real dc0;
  Real dc1;
  Real dc2;
  int valid;
};

// Returns minimum per-axis cell-crossing time `dc_d / max(|v_d|, tiny_v)` over `ndim` axes.
// `dc0/dc1/dc2` are proper cell widths (`dx * a_exp`) matching particle velocities; caller
// multiplies the level minimum by `ParticleCourantSafetyNumber`. Host/GPU device safe.
inline Real particle_cfl_cell_dt(Real vx, Real vy, Real vz, int ndim, Real dc0, Real dc1, Real dc2,
                                 Real tiny_v) noexcept {
  Real v = dc0 / enzo::max(enzo::abs(vx), tiny_v);
  if (ndim > 1) {
    const Real vy_dt = dc1 / enzo::max(enzo::abs(vy), tiny_v);
    if (vy_dt < v) {
      v = vy_dt;
    }
  }
  if (ndim > 2) {
    const Real vz_dt = dc2 / enzo::max(enzo::abs(vz), tiny_v);
    if (vz_dt < v) {
      v = vz_dt;
    }
  }
  return v;
}

struct ZoneStampGridDescPOD {
  std::uint32_t *d_bits;
  Coord origin_left[3];
  Coord dx[3];
  Coord dom_w[3];
  int dims[3];
  int start_idx[3];
  int end_idx[3];
  int gsize;
  int nwords;
  int ndim;
  int zone_beg;
  int zone_end;
  std::uint8_t per[3];
  std::uint8_t valid;
};

inline Coord min_image_abs_dist_dev(Coord c, Coord p, Coord dom_w, bool periodic) noexcept {
  Coord d = (c >= p) ? (c - p) : (p - c);
  if (periodic && dom_w - d < d) {
    d = dom_w - d;
  }
  return d;
}

// Tests whether flattened row-major cell `cell_idx` in grid `gd` lies inside refinement zone
// `z` under optional periodic minimum-image wrapping. L_inf cubic zones clip to active cells
// `[start_idx, end_idx]` with radius `z.radius`; L2 spheres include ghost cells and expand
// the effective radius to `z.radius + gd.dx[0]`. Safe for host and GPU device execution.
inline bool cell_matches_refinement_zone_dev(int cell_idx, const ZoneStampGridDescPOD &gd,
                                             const RefinementZonePOD &z) noexcept {
  const int d0 = gd.dims[0];
  const int d1 = gd.dims[1];
  const int plane = d0 * d1;
  const int k = (gd.ndim > 2) ? (cell_idx / plane) : 0;
  const int rem = (gd.ndim > 2) ? (cell_idx - k * plane) : cell_idx;
  const int j = (gd.ndim > 1) ? (rem / d0) : 0;
  const int i = (gd.ndim > 1) ? (rem - j * d0) : rem;

  const bool is_sphere = (z.shape == static_cast<std::uint8_t>(RefinementZoneShape::kSphereL2));
  if (!is_sphere) {
    if (i < gd.start_idx[0] || i > gd.end_idx[0]) {
      return false;
    }
    if (gd.ndim > 1 && (j < gd.start_idx[1] || j > gd.end_idx[1])) {
      return false;
    }
    if (gd.ndim > 2 && (k < gd.start_idx[2] || k > gd.end_idx[2])) {
      return false;
    }
  }

  // Evaluate cell-center distance against L2 sphere (padded by dx[0]) or L_inf cube radius.
  const int idx_arr[3] = {i, j, k};
  if (is_sphere) {
    const Coord r_eff = z.radius + gd.dx[0];
    const Coord rad2 = r_eff * r_eff;
    Coord dist2 = Coord(0);
    for (int d = 0; d < gd.ndim; ++d) {
      const Coord c = gd.origin_left[d] + (static_cast<Coord>(idx_arr[d]) + Coord(0.5)) * gd.dx[d];
      const Coord ad = min_image_abs_dist_dev(c, z.pos[d], gd.dom_w[d], gd.per[d] != 0U);
      dist2 += ad * ad;
    }
    return dist2 <= rad2;
  }

  for (int d = 0; d < gd.ndim; ++d) {
    const Coord c = gd.origin_left[d] + (static_cast<Coord>(idx_arr[d]) + Coord(0.5)) * gd.dx[d];
    const Coord ad = min_image_abs_dist_dev(c, z.pos[d], gd.dom_w[d], gd.per[d] != 0U);
    if (ad > z.radius) {
      return false;
    }
  }
  return true;
}

ENZO_END_DECLARE_TARGET

// 1-bit-per-cell GPU ParticleMassFlaggingField level cache consumed by FindSubgridsLevelDevice.
struct RankDevicePMFFCache {
  bool valid = false;
  bool async_pending = false;
  int level = -1;
  std::size_t used_words = 0;
  std::vector<grid *> grids;
  std::vector<std::int64_t> word_offs;
  enzo::staging::PersistentDeviceBuffer bits_buf;
  void *async_pmff_slab = nullptr;
  std::size_t async_pmff_bytes = 0;
  std::unique_ptr<enzo::staging::StagingPack> async_pack;

  // Drains any in-flight async PMFF deposit+threshold launch and returns transient slabs.
  void finish_async() noexcept {
    if (async_pending) {
#if defined(ENZO_GPU_GRAPHS)
      enzo::graph::sync_active_backend_if_dirty();
#endif
      async_pending = false;
    }
    if (async_pmff_slab != nullptr) {
      enzo::device_pool::free_device_slab(async_pmff_slab, async_pmff_bytes);
      async_pmff_slab = nullptr;
      async_pmff_bytes = 0;
    }
    async_pack.reset();
  }

  // Releases the persistent GPU bitmask allocation and resets all cached level metadata.
  void release() noexcept {
    finish_async();
    bits_buf.release();
    valid = false;
    level = -1;
    used_words = 0;
    grids.clear();
    word_offs.clear();
  }
};

RankDevicePMFFCache &get_rank_pmff_cache() noexcept {
  static RankDevicePMFFCache cache;
  return cache;
}

// Recursively collects `node` and all descendant HierarchyEntry pointers into `by_lvl[lvl]`,
// bounded by `MAX_DEPTH_OF_HIERARCHY` for level-ordered RankParticleStore ingestion.
void collect_subtree_levels(HierarchyEntry *node, int cur_lvl,
                            std::vector<std::vector<HierarchyEntry *>> &by_lvl) {
  if (node == nullptr || cur_lvl < 0 || cur_lvl >= MAX_DEPTH_OF_HIERARCHY) {
    return;
  }
  by_lvl[static_cast<std::size_t>(cur_lvl)].push_back(node);
  for (HierarchyEntry *ch = node->NextGridNextLevel; ch != nullptr; ch = ch->NextGridThisLevel) {
    collect_subtree_levels(ch, cur_lvl + 1, by_lvl);
  }
}

// Zeroes all target GMFP slabs described in pre-staged VRAM descriptors with 0 bytes H2D.
bool launch_zero_gmfp_dev(const ZeroGmfpDescPOD *d_zd, const std::int32_t *d_toffs,
                          std::int32_t n_descs, std::int32_t total_tiles, bool do_sync = true) {
  if (n_descs <= 0 || total_tiles <= 0 || d_zd == nullptr || d_toffs == nullptr) {
    return false;
  }
#if defined(ENZO_GPU_GRAPHS)
  if (enzo::sbc::runtime::try_launch_part_zero_gmfp_direct(d_zd, d_toffs, n_descs, total_tiles,
                                                           do_sync)) {
    return true;
  }
#endif
  enzo::batch::for_each_tile_offsets_batch<256>(
      d_toffs, n_descs, total_tiles, [d_zd](std::int32_t di, std::int32_t idx_i32) noexcept {
        const ZeroGmfpDescPOD zd = d_zd[di];
        const int idx = static_cast<int>(idx_i32);
        if (idx < zd.n_elems) {
          zd.ptr[idx] = Real(0.0);
        }
      });
  return false;
}

// Single-source GPU flat rank-slice atomic CIC/NGP deposit kernel.
void launch_dep_rank_particles_gpu(RankParticleStore &store, int level, int p_begin,
                                   int n_dep_particles, int g_first, int num_src_grids,
                                   const DepSourceGridDescPOD *d_sd, void *d_sd_h2d_dst = nullptr,
                                   const void *h_sd_h2d_src = nullptr, std::size_t sd_h2d_bytes = 0,
                                   bool zero_pending_stream = false) {
  if (n_dep_particles <= 0 || num_src_grids <= 0 || d_sd == nullptr) {
#if defined(ENZO_GPU_GRAPHS)
    if (zero_pending_stream) {
      enzo::sbc::runtime::sync_direct_stream();
    }
#endif
    return;
  }
  const int ndim = store.rank_ndim();
  store.require_on_device(level, enzo::target::AccessMode::kReadOnly);
  RankParticleSoAView dv = store.device_view();
  const Coord *px = dv.pos[0];
  const Coord *py = (ndim > 1) ? dv.pos[1] : nullptr;
  const Coord *pz = (ndim > 2) ? dv.pos[2] : nullptr;
  const Real *vx = dv.vel[0];
  const Real *vy = (ndim > 1) ? dv.vel[1] : nullptr;
  const Real *vz = (ndim > 2) ? dv.vel[2] : nullptr;
  const Real *pm = dv.mass;
  const int *ptype = dv.type;
  const int *pgidx = dv.local_grid_idx;

#if defined(ENZO_GPU_GRAPHS)
  if (enzo::sbc::runtime::try_launch_part_dep_rank_direct(
          d_sd_h2d_dst, h_sd_h2d_src, sd_h2d_bytes, px, py, pz, vx, vy, vz, pm, ptype, pgidx, d_sd,
          p_begin, n_dep_particles, g_first, num_src_grids, kDeletedParticleType, true)) {
    return;
  }
  if (zero_pending_stream) {
    enzo::sbc::runtime::sync_direct_stream();
  }
#else
  (void)zero_pending_stream;
#endif
  if (sd_h2d_bytes > 0 && d_sd_h2d_dst != nullptr && h_sd_h2d_src != nullptr &&
      d_sd_h2d_dst != h_sd_h2d_src) {
    if (enzo::target::unified_memory_compiled()) {
      std::memcpy(d_sd_h2d_dst, h_sd_h2d_src, sd_h2d_bytes);
    } else {
      enzo::device_pool::memcpy_h2d(d_sd_h2d_dst, h_sd_h2d_src, sd_h2d_bytes, level,
                                    enzo::target::FieldGroupIndex::kGravMassParticles);
    }
  }

  enzo::exec::ExecPolicy pol;
  pol.allow_gpu = true;
  enzo::exec::parallel_for_1d(n_dep_particles, pol, [=](int i) {
    const int p = p_begin + i;
    if (ptype[p] == kDeletedParticleType) {
      return;
    }
    const int rel = pgidx[p] - g_first;
    if (rel < 0 || rel >= num_src_grids) {
      return;
    }
    const DepSourceGridDescPOD sd = d_sd[rel];
    if (sd.d_field == nullptr) {
      return;
    }
    const Coord py_v = (py != nullptr) ? py[p] : Coord(0);
    const Coord pz_v = (pz != nullptr) ? pz[p] : Coord(0);
    const Real vx_v = (vx != nullptr) ? vx[p] : Real(0);
    const Real vy_v = (vy != nullptr) ? vy[p] : Real(0);
    const Real vz_v = (vz != nullptr) ? vz[p] : Real(0);
    enzo::cic::deposit_particle_nd<true>(px[p], py_v, pz_v, vx_v, vy_v, vz_v, pm[p], sd.dp,
                                         sd.d_field);
  });
}

// Computes time-centered velocity drift coefficient (time_mid - src_time) / a(t_eval)
// with thread-local memoization of CosmologyComputeExpansionFactor across same-time grids.
inline Real compute_dep_drift_coef(FLOAT src_time, FLOAT time_mid) {
  const Real time_diff = static_cast<Real>(time_mid - src_time);
  if (time_diff == Real(0.0)) {
    return Real(0.0);
  }
  FLOAT a = FLOAT(1.0), dadt = FLOAT(0.0);
  if (ComovingCoordinates) {
    const FLOAT t_eval = src_time + Real(0.5) * std::fabs(time_diff);
    thread_local bool tl_have_a = false;
    thread_local FLOAT tl_t = FLOAT(0.0);
    thread_local FLOAT tl_a = FLOAT(1.0);
    if (tl_have_a && t_eval == tl_t) {
      a = tl_a;
    } else {
      if (CosmologyComputeExpansionFactor(t_eval, &a, &dadt) == FAIL) {
        ENZO_FAIL("DepositRankParticlesToLevel: CosmologyComputeExpansionFactor failed.");
      }
      tl_t = t_eval;
      tl_a = a;
      tl_have_a = true;
    }
  }
  return time_diff / static_cast<Real>(a);
}

struct DepActiveSrcEntry {
  int rel = 0;
  grid *src = nullptr;
  grid *tg = nullptr;
};

struct DepPartLevelCache {
  bool valid = false;
  bool in_use = false;
  int dev = -1;
  int level = -1;
  int start_grid = 0;
  int end_grid = 0;
  std::uint64_t cache_gen = 0;
  const grid *first_grid = nullptr;
  std::uint64_t first_grid_id = 0;
  std::uint64_t hier_epoch = 0;
  std::uint64_t layout_epoch = 0;
  int g_first = 0;
  int g_total = 0;
  int dep_mode = 0;
  Real smooth_radius = Real(0.0);
  std::uint64_t last_use = 0;

  void *d_zero_slab = nullptr;
  std::size_t zero_slab_bytes = 0;
  const ZeroGmfpDescPOD *d_zd = nullptr;
  const std::int32_t *d_ztoffs = nullptr;
  std::int32_t n_zero_descs = 0;
  std::int32_t zero_total_tiles = 0;

  void *d_sd_slab = nullptr;
  std::size_t sd_slab_bytes = 0;
  std::vector<DepSourceGridDescPOD> h_descs;
  std::vector<DepActiveSrcEntry> active_entries;
  std::vector<grid *> tg_grids;
  std::vector<std::uint64_t> tg_grid_ids;
  std::vector<const Real *> d_gmfp;
};

constexpr int kDepPartCacheSlots = 32;
static DepPartLevelCache g_dep_part_cache[kDepPartCacheSlots];
static std::uint64_t g_dep_part_lru = 0;
static bool g_dep_part_evictor_registered = false;

void evict_dep_part_vram_cache_from_level(int min_level) noexcept {
  for (int si = 0; si < kDepPartCacheSlots; ++si) {
    DepPartLevelCache &c = g_dep_part_cache[si];
    if (c.in_use) {
      continue;
    }
    if (c.level >= min_level || c.level < 0) {
      if (c.d_zero_slab != nullptr) {
        enzo::device_pool::free_device_slab(c.d_zero_slab, c.zero_slab_bytes);
        c.d_zero_slab = nullptr;
        c.zero_slab_bytes = 0;
      }
      if (c.d_sd_slab != nullptr) {
        enzo::device_pool::free_device_slab(c.d_sd_slab, c.sd_slab_bytes);
        c.d_sd_slab = nullptr;
        c.sd_slab_bytes = 0;
      }
      c.valid = false;
    }
  }
}

void ensure_dep_part_evictor_registered() {
  if (!g_dep_part_evictor_registered) {
    g_dep_part_evictor_registered = true;
    enzo::device_pool::register_vram_cache_evictor(
        []() noexcept { evict_dep_part_vram_cache_from_level(0); });
    enzo::device_pool::register_vram_cache_level_evictor(&evict_dep_part_vram_cache_from_level);
  }
}

}  // namespace

void ReleaseRankPMFFBitmask() noexcept {
  get_rank_pmff_cache().release();
}

// Exposes the cached 1-bit-per-cell device PMFF bitmask for `level` when the exact pointer
// sequence `grids[0..ngrids-1]` matches the cache. Writes per-grid uint32 word offsets (or -1
// for empty/unhit grids) to `per_grid_word_off_out`. Pointer remains valid until
// `ReleaseRankPMFFBitmask()` is called.
bool TryConsumeRankPMFFBitmask(int level, grid *const *grids, int ngrids,
                               const std::uint32_t *&d_bits_out,
                               std::int64_t *per_grid_word_off_out) {
  d_bits_out = nullptr;
  RankDevicePMFFCache &c = get_rank_pmff_cache();
  if (!c.valid || c.level != level || static_cast<int>(c.grids.size()) != ngrids) {
    return false;
  }
  for (int i = 0; i < ngrids; ++i) {
    if (c.grids[static_cast<std::size_t>(i)] != grids[i]) {
      return false;
    }
  }
  for (int i = 0; i < ngrids; ++i) {
    per_grid_word_off_out[i] = c.word_offs[static_cast<std::size_t>(i)];
  }
  d_bits_out = c.bits_buf.as<const std::uint32_t>();
  return true;
}

// ============================================================================
// 1. AdvanceRankParticlesLevel
// ============================================================================

// Purpose:
//   Advances all non-deleted store-backed particles on `level` across the rank's SoA slab
//   in one flat CPU OpenMP or GPU kernel, replacing per-grid `UpdateParticlePositions` loops.
//
// Governing Equations & Discretization:
//   Second-order symplectic kick-drift-kick (leapfrog) centered at `t + 0.5*dt` using
//   `a(t + 0.5*dt)` and `dadt(t + 0.5*dt)` when `ComovingCoordinates` is enabled:
//   `coef = 0.5 * (dadt / a) * half_dt`, `coef1 = 1 - coef`, `coef2 = 1 / (1 + coef)`,
//   `pos_coef = dt / a`, `half_dt = 0.5 * dt`.
//
// Algorithm Steps:
//   Step 1: Validate eligibility (non-tracer, non-ProblemType 23/29, store-backed slices,
//           non-negative dt, no active particles) and build per-grid `AdvGridParamPOD`.
//   Step 2: Check whether every local level particle shares identical KDK coefficients.
//   Step 3: Transition level particle SoA (`kReadWrite`) and optional accel (`kReadOnly`)
//           slabs to the executing host or device space.
//   Step 4: Dispatch flat 1D `parallel_for_1d` over `[lvl_begin, lvl_end)` using scalarized
//           uniform parameters or a staged `AdvGridParamPOD` descriptor table.
//
// MPI / OpenMP / GPU Residency & Invariants:
//   Local rank-only operation (no MPI collectives). Returns `false` to trigger per-grid
//   fallback when any grid violates preconditions; leaves particle counts/masses unchanged.
bool AdvanceRankParticlesLevel(HierarchyEntry *Grids[], int NumberOfGrids, int level) {
  if (TracerParticleOn || ProblemType == 23 || ProblemType == 29 || level < 0 ||
      level >= MAX_DEPTH_OF_HIERARCHY) {
    return false;
  }
  if (NumberOfGrids <= 0 || Grids == nullptr) {
    return true;
  }

  auto &store = RankParticleStore::instance();
  if (!store.is_initialized()) {
    return false;
  }

  const int g_first = RankParticleKernelsAccess::level_first_grid(store, level);
  const int g_end = RankParticleKernelsAccess::level_end_grid(store, level);
  const int num_lvl_grids = g_end - g_first;
  const int lvl_begin = RankParticleKernelsAccess::level_begin(store, level);
  const int lvl_end = RankParticleKernelsAccess::level_end(store, level);
  const int n_lvl = lvl_end - lvl_begin;

  enzo::ScratchScope scratch;
  AdvGridParamPOD *gparams =
      scratch.alloc_zeroed<AdvGridParamPOD>(static_cast<std::size_t>(std::max(num_lvl_grids, 1)));

  int counted_particles = 0;
  bool any_has_accel = false;
  bool uniform_valid = false;
  bool all_uniform = true;
  AdvGridParamPOD uniform_prm{};
  bool have_cosmo = false;
  FLOAT cached_cosmo_t = FLOAT(0.0), cached_a = FLOAT(1.0), cached_dadt = FLOAT(0.0);

  // Step 1: Collect per-grid KDK parameters and validate store-backed slice bindings.
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    if (Grids[g1] == nullptr || Grids[g1]->GridData == nullptr) {
      continue;
    }
    grid *g = Grids[g1]->GridData;
    if (g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    const Real dt = g->ReturnTimeStep();
    if (dt < Real(0) || g->ReturnNumberOfActiveParticles() > 0) {
      return false;
    }
    const int np = g->ReturnNumberOfParticles();
    if (np <= 0) {
      continue;
    }
    if (!g->IsStoreBackedParticleSlice() || g->GetStoreGridLevel() != level) {
      return false;
    }
    const int gidx = g->GetParticleStoreLocalGridIdx();
    if (gidx < g_first || gidx >= g_end) {
      return false;
    }
    // Verify store-backed velocity and optional acceleration pointers across all axes.
    const int rank = g->GetGridRank();
    for (int d = 0; d < rank; ++d) {
      if (g->GetParticleVelocityHost(d) == NULL) {
        ENZO_FAIL("AdvanceRankParticlesLevel: No ParticleVelocity present.");
      }
    }
    const bool has_accel = (g->GetParticleAccelerationHost(0) != NULL);
    if (has_accel) {
      if (!g->IsStoreBackedParticleAccelSlice()) {
        return false;
      }
      for (int d = 0; d < rank; ++d) {
        if (g->GetParticleAccelerationHost(d) == NULL) {
          ENZO_FAIL("AdvanceRankParticlesLevel: No ParticleAcceleration present.");
        }
      }
      any_has_accel = true;
    }
    // Mark star-bearing grids dirty; compute centered comoving drag factors at t + 0.5*dt.
    if (g->ReturnNumberOfStars() > 0) {
      g->MarkStarParticlesDirty();
    }

    const Real half_dt = Real(0.5) * dt;
    FLOAT a = FLOAT(1.0), dadt = FLOAT(0.0);
    if (ComovingCoordinates) {
      const FLOAT t_eval = g->ReturnTime() + half_dt;
      if (have_cosmo && t_eval == cached_cosmo_t) {
        a = cached_a;
        dadt = cached_dadt;
      } else {
        if (CosmologyComputeExpansionFactor(t_eval, &a, &dadt) == FAIL) {
          ENZO_FAIL("AdvanceRankParticlesLevel: Error in CosmologyComputeExpansionFactors.");
        }
        cached_cosmo_t = t_eval;
        cached_a = a;
        cached_dadt = dadt;
        have_cosmo = true;
      }
    }
    AdvGridParamPOD prm{};
    prm.half_dt = half_dt;
    prm.pos_coef = static_cast<Real>(dt / a);
    prm.has_accel = has_accel ? 1u : 0u;
    prm.comoving = (ComovingCoordinates != 0) ? 1u : 0u;
    prm.valid = 1u;
    if (ComovingCoordinates) {
      const FLOAT coef = FLOAT(0.5) * dadt / a * half_dt;
      prm.coef1 = FLOAT(1.0) - coef;
      prm.coef2 = FLOAT(1.0) / (FLOAT(1.0) + coef);
    } else {
      prm.coef1 = FLOAT(1.0);
      prm.coef2 = FLOAT(1.0);
    }

    gparams[gidx - g_first] = prm;
    counted_particles += np;

    // Detect whether any local particle-bearing grid differs in dt, accel, or cosmology.
    if (!uniform_valid) {
      uniform_prm = prm;
      uniform_valid = true;
    } else if (prm.half_dt != uniform_prm.half_dt || prm.pos_coef != uniform_prm.pos_coef ||
               prm.coef1 != uniform_prm.coef1 || prm.coef2 != uniform_prm.coef2 ||
               prm.has_accel != uniform_prm.has_accel || prm.comoving != uniform_prm.comoving) {
      all_uniform = false;
    }
  }

  if (counted_particles == 0 && n_lvl == 0) {
    return true;
  }
  if (counted_particles != n_lvl) {
    all_uniform = false;
  }

  // Step 2 & Step 3: Finalize uniformity check and establish host/device SoA residency.
  const int ndim = store.rank_ndim();
  const bool use_gpu = enzo::target::gpu_active();
  if (use_gpu) {
    store.require_level_on_device(level, enzo::target::AccessMode::kReadWrite);
    if (any_has_accel) {
      store.require_accel_level_on_device(level, enzo::target::AccessMode::kReadOnly);
    }
  } else {
    store.require_level_on_host(level, enzo::target::AccessMode::kReadWrite);
    if (any_has_accel) {
      store.require_accel_level_on_host(level, enzo::target::AccessMode::kReadOnly);
    }
  }

  RankParticleSoAView sv = use_gpu ? store.device_view() : store.host_view();
  Coord *px = sv.pos[0];
  Coord *py = (ndim > 1) ? sv.pos[1] : nullptr;
  Coord *pz = (ndim > 2) ? sv.pos[2] : nullptr;
  Real *vx = sv.vel[0];
  Real *vy = (ndim > 1) ? sv.vel[1] : nullptr;
  Real *vz = (ndim > 2) ? sv.vel[2] : nullptr;
  const Real *ax = any_has_accel ? sv.acc[0] : nullptr;
  const Real *ay = (any_has_accel && ndim > 1) ? sv.acc[1] : nullptr;
  const Real *az = (any_has_accel && ndim > 2) ? sv.acc[2] : nullptr;
  const int *ptype = sv.type;
  const int *pgidx = sv.local_grid_idx;

  // Step 4: Launch flat 1D KDK kernel; uniform path scalarizes coefficients into registers.
  enzo::exec::ExecPolicy pol;
  pol.allow_gpu = use_gpu;
  pol.min_parallel_work = 1024;

  if (all_uniform && uniform_valid) {
    const bool has_acc = (uniform_prm.has_accel != 0);
    const bool comov = (uniform_prm.comoving != 0);
    const Real hdt = uniform_prm.half_dt;
    const Real pcoef = uniform_prm.pos_coef;
    const FLOAT c1 = uniform_prm.coef1;
    const FLOAT c2 = uniform_prm.coef2;
#if defined(ENZO_GPU_GRAPHS)
    if (use_gpu && enzo::sbc::runtime::try_launch_part_adv_uniform_direct(
                       px, py, pz, vx, vy, vz, ax, ay, az, ptype, lvl_begin, n_lvl, ndim,
                       kDeletedParticleType, has_acc, comov, hdt, pcoef, c1, c2)) {
      return true;
    }
#endif
    enzo::exec::parallel_for_1d(n_lvl, pol, [=](int i) {
      const int p = lvl_begin + i;
      if (ptype[p] == kDeletedParticleType) {
        return;
      }
      advance_particle_kdk_nd(px, py, pz, vx, vy, vz, ax, ay, az, p, ndim, has_acc, comov, hdt,
                              pcoef, c1, c2);
    });
  } else {
    // Heterogeneous path: upload per-grid AdvGridParamPOD table via StagingPack on GPU.
    enzo::staging::StagingPack pack;
    const AdvGridParamPOD *gp_ptr = gparams;
    if (use_gpu) {
      const std::size_t gp_cnt = static_cast<std::size_t>(std::max(num_lvl_grids, 1));
      const auto s_gp = pack.reserve<AdvGridParamPOD>(gp_cnt);
      pack.allocate();
      pack.copy_in(s_gp, gparams, gp_cnt);
      gp_ptr = pack.device_ptr(s_gp);
#if defined(ENZO_GPU_GRAPHS)
      if (enzo::sbc::runtime::try_launch_part_adv_hetero_direct(
              pack.device_base(), pack.host_base(), pack.total_bytes(), px, py, pz, vx, vy, vz, ax,
              ay, az, ptype, pgidx, gp_ptr, lvl_begin, n_lvl, g_first, num_lvl_grids, ndim,
              kDeletedParticleType)) {
        return true;
      }
#endif
      pack.upload(level, enzo::target::FieldGroupIndex::kParticles);
    }
    enzo::exec::parallel_for_1d(n_lvl, pol, [=](int i) {
      const int p = lvl_begin + i;
      if (ptype[p] == kDeletedParticleType) {
        return;
      }
      const int rel = pgidx[p] - g_first;
      if (rel < 0 || rel >= num_lvl_grids) {
        return;
      }
      const AdvGridParamPOD gp = gp_ptr[rel];
      if (!gp.valid) {
        return;
      }
      advance_particle_kdk_nd(px, py, pz, vx, vy, vz, ax, ay, az, p, ndim, gp.has_accel != 0,
                              gp.comoving != 0, gp.half_dt, gp.pos_coef, gp.coef1, gp.coef2);
    });
  }
  return true;
}

// ============================================================================
// 2. DepositRankParticlesToLevel
// ============================================================================

// Purpose:
//   Deposits particle mass from `level` and all descendant subgrids into each target grid's
//   `GravitatingMassFieldParticles` (GMFP) across `[StartGrid, EndGrid)` at `EvaluateTime`
//   (or `t + 0.5*dt` when negative), using one flat rank-slice kernel per level.
//
// Governing Equations & Units:
//   CIC (or NGP when `NGP_DEPOSIT` and `cell_size > 1.5 * cloud_size`) deposit via
//   `enzo::cic::deposit_particle_nd`. Source-to-target cell-volume scaling uses
//   `mass_factor = prod_d (src_dx_d / tg_dx_d)`. Drift uses
//   `drift_coef = (time_mid - src_time) / a(src_time + 0.5 * |time_diff|)`. Remote ancestor
//   sub-boxes span truncated integer cell indices `[src_le/dx - 2, src_re/dx + 3]`.
//
// Algorithm Steps:
//   Step 1: Run globally identical eligibility checks (parallel on 1 rank, serial on MPI)
//           to detect standalone non-store grids and cross-rank child->ancestor edges.
//   Step 2: Auto-ingest into `RankParticleStore` only when uninitialized or on root-level
//           (`level == 0 && StartGrid == 0`) standalone re-ingest.
//   Step 3: Initialize GMFP metadata on all target grids (including remote proxies) and
//           allocate/batch-zero owned GMFP slabs.
//   Step 4: Build `DepSourceGridDescPOD` descriptors binding owned GMFPs directly or
//           allocating a contiguous sub-box send-patch slab for remote ancestors.
//   Step 5: Execute one flat 1D deposit kernel over `[p_begin, p_end)` (atomic on GPU/OMP).
//   Step 6: Under MPI with cross-rank descendants, copy device patches to host, encode
//           non-zero patches sparsely when smaller than dense, exchange via a single
//           `SparseExchangeNBX`, and accumulate into target GMFPs.
//
// MPI / OpenMP / GPU Residency & Invariants:
//   Eligibility and `any_cross_rank_descendant` collective gates must match across ranks.
//   Returns `false` to fall back if active particles exist or smooth radius exceeds cell size.
bool DepositRankParticlesToLevel(HierarchyEntry *Grids[], int StartGrid, int EndGrid, int level,
                                 FLOAT EvaluateTime) {
  if (Grids == nullptr || EndGrid <= StartGrid || level < 0 || level >= MAX_DEPTH_OF_HIERARCHY) {
    return false;
  }
  // Globally identical eligibility checks across all MPI ranks (Learned Review Rule #10).
  if (EnabledActiveParticlesCount > 0) {
    return false;
  }

  [[maybe_unused]] bool any_cross_rank_descendant = false;
  bool any_local_standalone = false;
  const int n_targets = EndGrid - StartGrid;

  int single_owner = -1;
  if (NumberOfProcessors > 1 && n_targets > 0 && n_targets <= 256 && Grids[StartGrid] != nullptr &&
      Grids[StartGrid]->GridData != nullptr) {
    const int cand = Grids[StartGrid]->GridData->ReturnProcessorNumber();
    if (cand >= 0 && cand < NumberOfProcessors) {
      bool all_same = true;
      std::vector<HierarchyEntry *> stk;
      for (int g1 = StartGrid; g1 < EndGrid && all_same; ++g1) {
        HierarchyEntry *he = Grids[g1];
        if (he == nullptr || he->GridData == nullptr ||
            he->GridData->ReturnProcessorNumber() != cand) {
          all_same = false;
          break;
        }
        for (HierarchyEntry *ch = he->NextGridNextLevel; ch != nullptr;
             ch = ch->NextGridThisLevel) {
          stk.push_back(ch);
        }
        while (!stk.empty()) {
          HierarchyEntry *cur = stk.back();
          stk.pop_back();
          if (cur == nullptr || cur->GridData == nullptr ||
              cur->GridData->ReturnProcessorNumber() != cand) {
            all_same = false;
            break;
          }
          for (HierarchyEntry *ch = cur->NextGridNextLevel; ch != nullptr;
               ch = ch->NextGridThisLevel) {
            stk.push_back(ch);
          }
        }
      }
      if (all_same) {
        single_owner = cand;
      }
    }
  }
  if (single_owner >= 0 && MyProcessorNumber != single_owner) {
    return true;
  }

  auto &store_fast = RankParticleStore::instance();
  const bool use_gpu_fast = enzo::target::gpu_active();
  const bool can_cache = ((NumberOfProcessors == 1 || single_owner == MyProcessorNumber) &&
                          use_gpu_fast && store_fast.is_initialized() && n_targets > 0);
  const int cache_dev = use_gpu_fast ? enzo::target::target_device() : -1;
  const std::uint64_t cur_hier_epoch = GetHierarchySiblingEpoch();
  const std::uint64_t cur_layout_epoch = store_fast.grid_topology_epoch();
  const int fast_g_first =
      can_cache ? RankParticleKernelsAccess::level_first_grid(store_fast, level) : 0;
  const int fast_g_total = can_cache ? store_fast.num_local_grids() : 0;
  const std::uint64_t cur_cache_gen = enzo::device_pool::level_epoch_cache_generation(level);
  const int active_slots = enzo::device_pool::vram_cache_max_slots(kDepPartCacheSlots);
  int cache_slot = -1;
  if (can_cache && Grids[StartGrid] != nullptr && Grids[StartGrid]->GridData != nullptr) {
    ensure_dep_part_evictor_registered();
    const grid *fg = Grids[StartGrid]->GridData;
    const std::uint64_t fg_id = fg->GetGridInstanceID();
    std::uint64_t oldest = ~std::uint64_t(0);
    int evict = 0;
    for (int si = 0; si < active_slots; ++si) {
      const DepPartLevelCache &cand = g_dep_part_cache[si];
      if (!cand.valid ||
          cand.cache_gen != enzo::device_pool::level_epoch_cache_generation(cand.level)) {
        evict = si;
        oldest = 0;
      } else if (cand.last_use < oldest) {
        oldest = cand.last_use;
        evict = si;
      }
      if (cand.valid && cand.dev == cache_dev && cand.cache_gen == cur_cache_gen &&
          cand.level == level && cand.start_grid == StartGrid && cand.end_grid == EndGrid &&
          cand.first_grid == fg && cand.first_grid_id == fg_id &&
          cand.hier_epoch == cur_hier_epoch && cand.layout_epoch == cur_layout_epoch &&
          cand.g_first == fast_g_first && cand.g_total == fast_g_total &&
          cand.dep_mode == ParticleSubgridDepositMode &&
          cand.smooth_radius == DepositPositionsParticleSmoothRadius) {
        cache_slot = si;
        break;
      }
    }
    if (cache_slot < 0) {
      cache_slot = evict;
    }
    DepPartLevelCache &c = g_dep_part_cache[cache_slot];
    if (c.valid && c.dev == cache_dev && c.cache_gen == cur_cache_gen && c.level == level &&
        c.start_grid == StartGrid && c.end_grid == EndGrid && c.first_grid == fg &&
        c.first_grid_id == fg_id && c.hier_epoch == cur_hier_epoch &&
        c.layout_epoch == cur_layout_epoch && c.g_first == fast_g_first &&
        c.g_total == fast_g_total && c.dep_mode == ParticleSubgridDepositMode &&
        c.smooth_radius == DepositPositionsParticleSmoothRadius) {
      bool hit = true;
      for (int i = 0; i < n_targets; ++i) {
        HierarchyEntry *he = Grids[StartGrid + i];
        grid *tg = (he != nullptr) ? he->GridData : nullptr;
        const std::size_t iu = static_cast<std::size_t>(i);
        if (tg == nullptr || tg != c.tg_grids[iu] || tg->GetGridInstanceID() != c.tg_grid_ids[iu] ||
            tg->ReturnProcessorNumber() != MyProcessorNumber ||
            tg->ReturnGravitatingMassFieldParticlesCellSize() <= FLOAT(0.0) ||
            tg->GetDeviceGravitatingMassFieldParticles() != c.d_gmfp[iu]) {
          hit = false;
          break;
        }
      }
      if (hit) {
        enzo::device_pool::ScopedCacheSlotPin dep_part_pin(c.in_use);
        c.last_use = ++g_dep_part_lru;
        for (int i = 0; i < n_targets; ++i) {
          Grids[StartGrid + i]->GridData->RequireOnDevice(
              enzo::target::kGravMassParticles, enzo::target::AccessMode::kWriteOverwrite);
        }
        const int p_begin = RankParticleKernelsAccess::level_begin(store_fast, level);
        const int p_end = store_fast.num_particles();
        const int n_dep_particles = std::max(0, p_end - p_begin);
        const int num_src_grids = std::max(0, fast_g_total - fast_g_first);
        const bool will_dep = (n_dep_particles > 0 && num_src_grids > 0 && c.d_sd_slab != nullptr);
        const bool zero_async =
            launch_zero_gmfp_dev(c.d_zd, c.d_ztoffs, c.n_zero_descs, c.zero_total_tiles, !will_dep);
        if (will_dep) {
          bool any_changed = false;
          for (const DepActiveSrcEntry &e : c.active_entries) {
            const FLOAT time_mid = (EvaluateTime < FLOAT(0))
                                       ? (e.tg->ReturnTime() + FLOAT(0.5) * e.tg->ReturnTimeStep())
                                       : EvaluateTime;
            const Real dc = compute_dep_drift_coef(e.src->ReturnTime(), time_mid);
            DepSourceGridDescPOD &dst = c.h_descs[static_cast<std::size_t>(e.rel)];
            if (dst.dp.drift_coef != dc) {
              dst.dp.drift_coef = dc;
              any_changed = true;
            }
          }
          launch_dep_rank_particles_gpu(
              store_fast, level, p_begin, n_dep_particles, fast_g_first, num_src_grids,
              static_cast<const DepSourceGridDescPOD *>(c.d_sd_slab),
              any_changed ? c.d_sd_slab : nullptr, any_changed ? c.h_descs.data() : nullptr,
              any_changed ? c.sd_slab_bytes : 0u, zero_async);
        }
        return true;
      }
    }
  }

  // Step 1a: Parallel eligibility scan across disjoint target subtrees (single- and multi-rank).
  if (n_targets >= 2) {
    int invalid_grid = 0;
    int local_standalone_flag = 0;
    int xrank_desc_flag = 0;
#ifdef _OPENMP
#pragma omp parallel if (n_targets >= 2)
#endif
    {
      std::vector<HierarchyEntry *> t_stack;
      t_stack.reserve(128);
      int t_invalid = 0;
      int t_standalone = 0;
      int t_xrank = 0;
#ifdef _OPENMP
      const int chunk = (n_targets < 64) ? 1 : 16;
#pragma omp for schedule(dynamic, chunk)
#endif
      for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
        if (t_invalid != 0) {
          continue;
        }
        if (Grids[g1] == nullptr || Grids[g1]->GridData == nullptr) {
          t_invalid = 1;
          continue;
        }
        grid *tg = Grids[g1]->GridData;
        const int rank = tg->GetGridRank();
        if (rank < 1 || rank > 3) {
          t_invalid = 1;
          continue;
        }
        const FLOAT tg_cw0 = tg->GetCellWidthSafe(0);
        if (tg_cw0 <= FLOAT(0) ||
            DepositPositionsParticleSmoothRadius > static_cast<Real>(tg_cw0)) {
          t_invalid = 1;
          continue;
        }
        // Flag standalone particle slices and walk descendants for non-store grids.
        const int tg_proc = tg->ReturnProcessorNumber();
        if (tg_proc == MyProcessorNumber && tg->ReturnNumberOfParticles() > 0 &&
            !tg->IsStoreBackedParticleSlice()) {
          t_standalone = 1;
        }
        t_stack.clear();
        if (Grids[g1]->NextGridNextLevel != nullptr) {
          t_stack.push_back(Grids[g1]->NextGridNextLevel);
        }
        while (!t_stack.empty()) {
          HierarchyEntry *cur = t_stack.back();
          t_stack.pop_back();
          if (cur == nullptr || cur->GridData == nullptr) {
            continue;
          }
          grid *cg = cur->GridData;
          if (cg->ReturnProcessorNumber() != tg_proc) {
            t_xrank = 1;
          }
          if (cg->ReturnProcessorNumber() == MyProcessorNumber &&
              cg->ReturnNumberOfParticles() > 0 && !cg->IsStoreBackedParticleSlice()) {
            t_standalone = 1;
          }
          if (cur->NextGridThisLevel != nullptr) {
            t_stack.push_back(cur->NextGridThisLevel);
          }
          if (cur->NextGridNextLevel != nullptr) {
            t_stack.push_back(cur->NextGridNextLevel);
          }
        }
      }
      // Merge thread-local eligibility flags once under a critical guard.
      if (t_invalid != 0 || t_standalone != 0 || t_xrank != 0) {
#ifdef _OPENMP
#pragma omp critical(dep_rank_part_elig)
#endif
        {
          if (t_invalid != 0) {
            invalid_grid = 1;
          }
          if (t_standalone != 0) {
            local_standalone_flag = 1;
          }
          if (t_xrank != 0) {
            xrank_desc_flag = 1;
          }
        }
      }
    }
    if (invalid_grid != 0) {
      return false;
    }
    any_local_standalone = (local_standalone_flag != 0);
    any_cross_rank_descendant = (xrank_desc_flag != 0);
  } else {
    // Step 1b: Serial eligibility scan for single-target invocations tracking cross-rank subtrees.
    std::vector<HierarchyEntry *> stack;
    stack.reserve(128);
    for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
      if (Grids[g1] == nullptr || Grids[g1]->GridData == nullptr) {
        return false;
      }
      grid *tg = Grids[g1]->GridData;
      const int rank = tg->GetGridRank();
      if (rank < 1 || rank > 3) {
        return false;
      }
      const FLOAT tg_cw0 = tg->GetCellWidthSafe(0);
      if (tg_cw0 <= FLOAT(0) || DepositPositionsParticleSmoothRadius > static_cast<Real>(tg_cw0)) {
        return false;
      }
      const int tg_proc = tg->ReturnProcessorNumber();
      if (tg_proc == MyProcessorNumber && tg->ReturnNumberOfParticles() > 0 &&
          !tg->IsStoreBackedParticleSlice()) {
        any_local_standalone = true;
      }

      stack.clear();
      if (Grids[g1]->NextGridNextLevel != nullptr) {
        stack.push_back(Grids[g1]->NextGridNextLevel);
      }
      while (!stack.empty()) {
        HierarchyEntry *cur = stack.back();
        stack.pop_back();
        if (cur == nullptr || cur->GridData == nullptr) {
          continue;
        }
        grid *cg = cur->GridData;
        // Record cross-rank child->ancestor edges to gate the collective MPI exchange.
        if (cg->ReturnProcessorNumber() != tg_proc) {
          any_cross_rank_descendant = true;
        }
        if (cg->ReturnProcessorNumber() == MyProcessorNumber && cg->ReturnNumberOfParticles() > 0 &&
            !cg->IsStoreBackedParticleSlice()) {
          any_local_standalone = true;
        }
        if (cur->NextGridThisLevel != nullptr) {
          stack.push_back(cur->NextGridThisLevel);
        }
        if (cur->NextGridNextLevel != nullptr) {
          stack.push_back(cur->NextGridNextLevel);
        }
      }
    }
  }

  auto &store = RankParticleStore::instance();
  if (!store.is_initialized() || any_local_standalone) {
    // Only auto-ingest when RankParticleStore is uninitialized (or full root-level re-ingest from
    // StartGrid == 0 && level == 0, e.g. unit tests constructing stack HierarchyEntry trees).
    // Never overwrite suffix levels when a partial [StartGrid, EndGrid) subset contains a
    // standalone grid alongside an already-populated store.
    if (store.is_initialized() && any_local_standalone && (level > 0 || StartGrid > 0)) {
      return false;
    }
    std::vector<std::vector<HierarchyEntry *>> by_lvl(MAX_DEPTH_OF_HIERARCHY);
    for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
      collect_subtree_levels(Grids[g1], level, by_lvl);
    }
    // Step 2: Flatten level-grouped entries into temporary LevelHierarchyEntry links.
    std::vector<LevelHierarchyEntry> nodes;
    std::size_t total_nodes = 0;
    for (const auto &v : by_lvl) {
      total_nodes += v.size();
    }
    nodes.resize(total_nodes);
    LevelHierarchyEntry *tmp_larr[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
    std::size_t cur_n = 0;
    for (int l = level; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      LevelHierarchyEntry *prev = nullptr;
      for (HierarchyEntry *he : by_lvl[static_cast<std::size_t>(l)]) {
        LevelHierarchyEntry &le = nodes[cur_n++];
        le.GridData = he->GridData;
        le.GridHierarchyEntry = he;
        le.NextGridThisLevel = nullptr;
        if (prev != nullptr) {
          prev->NextGridThisLevel = &le;
        } else {
          tmp_larr[l] = &le;
        }
        prev = &le;
      }
    }
    const int ndim = Grids[StartGrid]->GridData->GetGridRank();
    store.initialize(ndim, NumberOfParticleAttributes);
    store.ingest_hierarchy(tmp_larr, level);
  }

  const bool use_gpu = enzo::target::gpu_active();

  // Initialize GMFP metadata on ALL target grids (including remote proxy grids so
  // CopyOverlappingMassField never sees FLOAT_UNDEFINED), and allocate/zero owned GMFP slabs.
  {
    enzo::device_pool::ScopedBatchZero batch_zero_gmfp;
    for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
      grid *tg = Grids[g1]->GridData;
      if (tg->InitializeGravitatingMassFieldParticles(RefineBy) == FAIL) {
        ENZO_FAIL("DepositRankParticlesToLevel: InitializeGravitatingMassFieldParticles failed.");
      }
      if (tg->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      const int gmf_size = tg->ReturnGravitatingMassFieldParticlesDimension(0) *
                           tg->ReturnGravitatingMassFieldParticlesDimension(1) *
                           tg->ReturnGravitatingMassFieldParticlesDimension(2);
      tg->EnsureGravMassParticlesSlab(gmf_size, false);
      if (use_gpu) {
        tg->RequireOnDevice(enzo::target::kGravMassParticles,
                            enzo::target::AccessMode::kWriteOverwrite);
        enzo::device_pool::zero_device_slab(tg->GetDeviceGravitatingMassFieldParticles(),
                                            static_cast<std::size_t>(gmf_size) * sizeof(Real));
      } else {
        enzo::device_pool::zero_host_slab_numa(tg->GetGravitatingMassFieldParticlesHost(),
                                               static_cast<std::size_t>(gmf_size));
      }
    }
    batch_zero_gmfp.flush();
  }

  // Step 4: Allocate per-source-grid descriptors and metadata for cross-rank patches.
  const int g_first = RankParticleKernelsAccess::level_first_grid(store, level);
  const int g_total = store.num_local_grids();
  const int num_src_grids = std::max(0, g_total - g_first);
  const int p_begin = RankParticleKernelsAccess::level_begin(store, level);
  const int p_end = store.num_particles();
  const int n_dep_particles = std::max(0, p_end - p_begin);

  struct RemoteSendPatchMeta {
    int rel_src_gidx;
    int target_grid_idx;
    int dest_proc;
    int off[3];
    int dim[3];
    std::size_t elem_off;
    std::size_t elems;
  };
  std::vector<RemoteSendPatchMeta> send_patches;
  std::size_t total_send_patch_elems = 0;

  enzo::ScratchScope scratch;
  const int src_alloc_n = std::max(num_src_grids, 1);
  DepSourceGridDescPOD *src_descs =
      scratch.alloc<DepSourceGridDescPOD>(static_cast<std::size_t>(src_alloc_n));
  for (int i = 0; i < src_alloc_n; ++i) {
    src_descs[i] = DepSourceGridDescPOD{};
    src_descs[i].d_field = nullptr;
  }

  // Build target-scaled mass factor, time-centered drift, and CIC/NGP deposit parameters.
  auto make_src_dp = [&](grid *src, grid *tg, FLOAT time_mid, const int dep_dim[3],
                         const FLOAT dep_left[3]) -> enzo::cic::DepositParams {
    const int rank = src->GetGridRank();
    const FLOAT cell_size = tg->GetCellWidthSafe(0);
    const FLOAT cloud_size =
        (ParticleSubgridDepositMode == CIC_DEPOSIT) ? cell_size : src->GetCellWidthSafe(0);
    Real mass_factor = Real(1.0);
    if (src != tg) {
      for (int d = 0; d < rank; ++d) {
        const FLOAT tg_cw = tg->GetCellWidthSafe(d);
        if (tg_cw > FLOAT(0)) {
          mass_factor *= static_cast<Real>(src->GetCellWidthSafe(d) / tg_cw);
        }
      }
    }
    const Real drift_coef = compute_dep_drift_coef(src->ReturnTime(), time_mid);
    const bool use_ngp =
        (ParticleSubgridDepositMode == NGP_DEPOSIT && cell_size > FLOAT(1.5) * cloud_size);
    return enzo::cic::make_deposit_params(rank, dep_dim, dep_left, cell_size, cloud_size,
                                          drift_coef, mass_factor, false, Real(0.0), use_ngp);
  };

  // Bind owned GMFP slab directly or reserve a ghost-padded remote sub-box patch.
  auto register_source_grid = [&](grid *src, grid *tg, int tg_arr_idx, FLOAT time_mid) {
    if (src->ReturnProcessorNumber() != MyProcessorNumber || src->ReturnNumberOfParticles() <= 0 ||
        !src->IsStoreBackedParticleSlice()) {
      return;
    }
    const int sgidx = src->GetParticleStoreLocalGridIdx();
    const int rel = sgidx - g_first;
    if (rel < 0 || rel >= num_src_grids) {
      return;
    }
    const int rank = src->GetGridRank();
    if (tg->ReturnProcessorNumber() == MyProcessorNumber) {
      int gmf_dim[3] = {tg->ReturnGravitatingMassFieldParticlesDimension(0),
                        tg->ReturnGravitatingMassFieldParticlesDimension(1),
                        tg->ReturnGravitatingMassFieldParticlesDimension(2)};
      FLOAT gmf_left[3] = {tg->ReturnGravitatingMassFieldParticlesLeftEdge(0),
                           tg->ReturnGravitatingMassFieldParticlesLeftEdge(1),
                           tg->ReturnGravitatingMassFieldParticlesLeftEdge(2)};
      src_descs[rel].d_field = use_gpu ? tg->GetDeviceGravitatingMassFieldParticles()
                                       : tg->GetGravitatingMassFieldParticlesHost();
      src_descs[rel].dp = make_src_dp(src, tg, time_mid, gmf_dim, gmf_left);
    } else {
      // Remote ancestor: pad sub-box with ghost cells using truncated index minus 2.
      const FLOAT cell_size = tg->GetCellWidthSafe(0);
      int sub_dim[3] = {1, 1, 1};
      int sub_off[3] = {0, 0, 0};
      FLOAT sub_left[3] = {FLOAT(0), FLOAT(0), FLOAT(0)};
      int src_rank = 0;
      int src_dims[MAX_DIMENSION] = {1, 1, 1};
      FLOAT src_le[MAX_DIMENSION] = {FLOAT(0), FLOAT(0), FLOAT(0)};
      FLOAT src_re[MAX_DIMENSION] = {FLOAT(0), FLOAT(0), FLOAT(0)};
      src->ReturnGridInfo(&src_rank, src_dims, src_le, src_re);
      std::size_t elems = 1;
      for (int d = 0; d < rank; ++d) {
        sub_left[d] =
            static_cast<FLOAT>((static_cast<std::int64_t>(src_le[d] / cell_size) - 2)) * cell_size;
        sub_off[d] = enzo::nint<int>(
            (sub_left[d] - tg->ReturnGravitatingMassFieldParticlesLeftEdge(d)) / cell_size);
        if (sub_off[d] < 0) {
          ENZO_VFAIL("DepositRankParticlesToLevel: negative sub-box Offset[{}] = {}\n", d,
                     sub_off[d]);
        }
        sub_dim[d] = static_cast<int>((src_re[d] - sub_left[d]) / cell_size) + 3;
        elems *= static_cast<std::size_t>(sub_dim[d]);
      }
      RemoteSendPatchMeta pm{};
      pm.rel_src_gidx = rel;
      pm.target_grid_idx = tg_arr_idx;
      pm.dest_proc = tg->ReturnProcessorNumber();
      for (int d = 0; d < 3; ++d) {
        pm.off[d] = sub_off[d];
        pm.dim[d] = sub_dim[d];
      }
      pm.elem_off = total_send_patch_elems;
      pm.elems = elems;
      total_send_patch_elems += elems;
      send_patches.push_back(pm);
      src_descs[rel].d_field = nullptr;  // Bound below once patch slab is allocated.
      src_descs[rel].dp = make_src_dp(src, tg, time_mid, sub_dim, sub_left);
    }
  };

  if ((NumberOfProcessors == 1 || !any_cross_rank_descendant) && n_targets >= 2) {
    /* Fast path when no descendant crosses MPI ranks: all local sources deposit directly
       into their local target grid (no send_patches), and same-level subtrees are disjoint,
       so src_descs[rel] writes are race-free across target grids. */
    enzo_omp::ParallelExceptionGuard reg_exc;
#ifdef _OPENMP
#pragma omp parallel if (n_targets >= 2)
#endif
    {
      std::vector<HierarchyEntry *> t_stack;
      t_stack.reserve(128);
#ifdef _OPENMP
      const int chunk = (n_targets < 64) ? 1 : 16;
#pragma omp for schedule(dynamic, chunk)
#endif
      for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
        // Guard OpenMP worker exceptions; same-level subtrees have disjoint source indices.
        reg_exc.run([&]() -> int {
          if (reg_exc.failed()) {
            return SUCCESS;
          }
          grid *tg = Grids[g1]->GridData;
          const FLOAT time_mid = (EvaluateTime < FLOAT(0))
                                     ? (tg->ReturnTime() + FLOAT(0.5) * tg->ReturnTimeStep())
                                     : EvaluateTime;
          register_source_grid(tg, tg, g1, time_mid);
          t_stack.clear();
          if (Grids[g1]->NextGridNextLevel != nullptr) {
            t_stack.push_back(Grids[g1]->NextGridNextLevel);
          }
          while (!t_stack.empty()) {
            HierarchyEntry *cur = t_stack.back();
            t_stack.pop_back();
            if (cur == nullptr || cur->GridData == nullptr) {
              continue;
            }
            register_source_grid(cur->GridData, tg, g1, time_mid);
            if (cur->NextGridThisLevel != nullptr) {
              t_stack.push_back(cur->NextGridThisLevel);
            }
            if (cur->NextGridNextLevel != nullptr) {
              t_stack.push_back(cur->NextGridNextLevel);
            }
          }
          return SUCCESS;
        });
      }
    }
    reg_exc.check_or_rethrow();
  } else {
    // Multi-rank / single-target path: serially register local and cross-rank sub-boxes.
    std::vector<HierarchyEntry *> stack;
    stack.reserve(128);
    for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
      grid *tg = Grids[g1]->GridData;
      const FLOAT time_mid = (EvaluateTime < FLOAT(0))
                                 ? (tg->ReturnTime() + FLOAT(0.5) * tg->ReturnTimeStep())
                                 : EvaluateTime;
      register_source_grid(tg, tg, g1, time_mid);
      stack.clear();
      if (Grids[g1]->NextGridNextLevel != nullptr) {
        stack.push_back(Grids[g1]->NextGridNextLevel);
      }
      while (!stack.empty()) {
        HierarchyEntry *cur = stack.back();
        stack.pop_back();
        if (cur == nullptr || cur->GridData == nullptr) {
          continue;
        }
        register_source_grid(cur->GridData, tg, g1, time_mid);
        if (cur->NextGridThisLevel != nullptr) {
          stack.push_back(cur->NextGridThisLevel);
        }
        if (cur->NextGridNextLevel != nullptr) {
          stack.push_back(cur->NextGridNextLevel);
        }
      }
    }
  }

  // Allocate zeroed send-patch slab and bind deferred remote source descriptor pointers.
  Real *d_send_patch_slab = nullptr;
  Real *h_send_patch_slab = nullptr;
  const std::size_t send_patch_bytes = total_send_patch_elems * sizeof(Real);
  if (total_send_patch_elems > 0) {
    h_send_patch_slab = scratch.alloc_zeroed<Real>(total_send_patch_elems);
    if (use_gpu) {
      d_send_patch_slab =
          static_cast<Real *>(enzo::device_pool::alloc_device_slab(send_patch_bytes));
      enzo::device_pool::zero_device_slab(d_send_patch_slab, send_patch_bytes);
      for (const RemoteSendPatchMeta &pm : send_patches) {
        src_descs[pm.rel_src_gidx].d_field = d_send_patch_slab + pm.elem_off;
      }
    } else {
      for (const RemoteSendPatchMeta &pm : send_patches) {
        src_descs[pm.rel_src_gidx].d_field = h_send_patch_slab + pm.elem_off;
      }
    }
  }

  // Single flat rank-slice deposit kernel over [p_begin, p_end) (covers BOTH local & cross-rank!).
  const std::size_t dep_cache_budget =
      enzo::device_pool::vram_cache_budget_bytes(0.02, std::size_t(64) * 1024u * 1024u);
  const bool store_in_cache =
      (can_cache && cache_slot >= 0 && dep_cache_budget > 0u && !any_local_standalone &&
       !any_cross_rank_descendant && total_send_patch_elems == 0 &&
       store.grid_topology_epoch() == cur_layout_epoch);
  if (store_in_cache) {
    DepPartLevelCache &c = g_dep_part_cache[cache_slot];
    enzo::device_pool::ScopedCacheSlotPin dep_part_pin(c.in_use);
    if (c.d_zero_slab != nullptr) {
      enzo::device_pool::free_device_slab(c.d_zero_slab, c.zero_slab_bytes);
      c.d_zero_slab = nullptr;
      c.zero_slab_bytes = 0;
    }
    if (c.d_sd_slab != nullptr) {
      enzo::device_pool::free_device_slab(c.d_sd_slab, c.sd_slab_bytes);
      c.d_sd_slab = nullptr;
      c.sd_slab_bytes = 0;
    }
    c.valid = true;
    c.dev = cache_dev;
    c.level = level;
    c.start_grid = StartGrid;
    c.end_grid = EndGrid;
    c.cache_gen = cur_cache_gen;
    c.first_grid = Grids[StartGrid]->GridData;
    c.first_grid_id = Grids[StartGrid]->GridData->GetGridInstanceID();
    c.hier_epoch = cur_hier_epoch;
    c.layout_epoch = cur_layout_epoch;
    c.g_first = g_first;
    c.g_total = g_total;
    c.dep_mode = ParticleSubgridDepositMode;
    c.smooth_radius = DepositPositionsParticleSmoothRadius;
    c.last_use = ++g_dep_part_lru;

    // Build and upload persistent VRAM zeroing descriptor table for this level's GMFPs.
    std::vector<ZeroGmfpDescPOD> h_zd;
    std::vector<std::int32_t> h_ztoffs;
    h_zd.reserve(static_cast<std::size_t>(n_targets));
    h_ztoffs.reserve(static_cast<std::size_t>(n_targets) + 1u);
    h_ztoffs.push_back(0);
    c.tg_grids.resize(static_cast<std::size_t>(n_targets));
    c.tg_grid_ids.resize(static_cast<std::size_t>(n_targets));
    c.d_gmfp.resize(static_cast<std::size_t>(n_targets));
    for (int i = 0; i < n_targets; ++i) {
      grid *tg = Grids[StartGrid + i]->GridData;
      const int gmf_size = tg->ReturnGravitatingMassFieldParticlesDimension(0) *
                           tg->ReturnGravitatingMassFieldParticlesDimension(1) *
                           tg->ReturnGravitatingMassFieldParticlesDimension(2);
      Real *dp = tg->GetDeviceGravitatingMassFieldParticles();
      c.tg_grids[static_cast<std::size_t>(i)] = tg;
      c.tg_grid_ids[static_cast<std::size_t>(i)] = tg->GetGridInstanceID();
      c.d_gmfp[static_cast<std::size_t>(i)] = dp;
      if (dp != nullptr && gmf_size > 0) {
        h_zd.push_back(ZeroGmfpDescPOD{dp, gmf_size});
        enzo::batch::append_tile_offset(h_ztoffs, static_cast<std::int32_t>(gmf_size));
      }
    }
    c.n_zero_descs = static_cast<std::int32_t>(h_zd.size());
    c.zero_total_tiles = h_ztoffs.back();
    c.d_zd = nullptr;
    c.d_ztoffs = nullptr;
    if (c.n_zero_descs > 0 && c.zero_total_tiles > 0) {
      enzo::staging::StagingPack zpack;
      const auto s_zd = zpack.reserve(h_zd);
      const auto s_zt = zpack.reserve(h_ztoffs);
      zpack.allocate();
      zpack.copy_in(s_zd, h_zd);
      zpack.copy_in(s_zt, h_ztoffs);
      const std::size_t zbytes = zpack.total_bytes();
      void *d_zraw = enzo::device_pool::alloc_device_slab(zbytes);
      zpack.upload_to(d_zraw, level, enzo::target::FieldGroupIndex::kCount);
      auto *zb = static_cast<char *>(d_zraw);
      c.d_zero_slab = d_zraw;
      c.zero_slab_bytes = zbytes;
      c.d_zd = reinterpret_cast<const ZeroGmfpDescPOD *>(zb + s_zd.offset);
      c.d_ztoffs = reinterpret_cast<const std::int32_t *>(zb + s_zt.offset);
    }

    // Build compact active-source mapping (rel -> (src*, tg*)) and persist d_sd_slab.
    c.active_entries.clear();
    c.h_descs.assign(src_descs, src_descs + static_cast<std::size_t>(num_src_grids));
    if (num_src_grids > 0) {
      const auto &loc_grids = RankParticleKernelsAccess::local_grids(store);
      std::unordered_map<const Real *, grid *> gmfp_to_tg;
      gmfp_to_tg.reserve(static_cast<std::size_t>(n_targets) * 2u);
      for (int i = 0; i < n_targets; ++i) {
        gmfp_to_tg[c.d_gmfp[static_cast<std::size_t>(i)]] = c.tg_grids[static_cast<std::size_t>(i)];
      }
      c.active_entries.reserve(static_cast<std::size_t>(num_src_grids));
      for (int rel = 0; rel < num_src_grids; ++rel) {
        const Real *df = c.h_descs[static_cast<std::size_t>(rel)].d_field;
        if (df == nullptr) {
          continue;
        }
        auto it = gmfp_to_tg.find(df);
        const int sgidx = g_first + rel;
        if (it != gmfp_to_tg.end() && sgidx >= 0 && sgidx < static_cast<int>(loc_grids.size()) &&
            loc_grids[static_cast<std::size_t>(sgidx)] != nullptr) {
          c.active_entries.push_back(
              DepActiveSrcEntry{rel, loc_grids[static_cast<std::size_t>(sgidx)], it->second});
        }
      }
      const std::size_t sd_bytes =
          static_cast<std::size_t>(num_src_grids) * sizeof(DepSourceGridDescPOD);
      void *d_sd_raw = enzo::device_pool::alloc_device_slab(sd_bytes);
      if (enzo::target::unified_memory_compiled()) {
        std::memcpy(d_sd_raw, c.h_descs.data(), sd_bytes);
      } else {
        enzo::device_pool::memcpy_h2d(d_sd_raw, c.h_descs.data(), sd_bytes, level,
                                      enzo::target::FieldGroupIndex::kGravMassParticles);
      }
      c.d_sd_slab = d_sd_raw;
      c.sd_slab_bytes = sd_bytes;
    }

    if (n_dep_particles > 0 && num_src_grids > 0 && c.d_sd_slab != nullptr) {
      launch_dep_rank_particles_gpu(store, level, p_begin, n_dep_particles, g_first, num_src_grids,
                                    static_cast<const DepSourceGridDescPOD *>(c.d_sd_slab));
    }
    return true;
  }

  if (n_dep_particles > 0 && num_src_grids > 0) {
    const int ndim = store.rank_ndim();
    if (use_gpu) {
      const std::size_t sd_cnt = static_cast<std::size_t>(num_src_grids);
      enzo::staging::StagingPack pack;
      const auto s_sd = pack.reserve<DepSourceGridDescPOD>(sd_cnt);
      pack.allocate();
      pack.copy_in(s_sd, src_descs, sd_cnt);
      launch_dep_rank_particles_gpu(store, level, p_begin, n_dep_particles, g_first, num_src_grids,
                                    pack.device_ptr(s_sd), pack.device_base(), pack.host_base(),
                                    pack.total_bytes(), false);
    } else {
      // Step 5b: Host flat rank-slice deposit (OpenMP atomic when >= 1024 particles).
      store.require_on_host(level, enzo::target::AccessMode::kReadOnly);
      RankParticleSoAView hv = store.host_view();
      const Coord *px = hv.pos[0];
      const Coord *py = (ndim > 1) ? hv.pos[1] : nullptr;
      const Coord *pz = (ndim > 2) ? hv.pos[2] : nullptr;
      const Real *vx = hv.vel[0];
      const Real *vy = (ndim > 1) ? hv.vel[1] : nullptr;
      const Real *vz = (ndim > 2) ? hv.vel[2] : nullptr;
      const Real *pm = hv.mass;
      const int *ptype = hv.type;
      const int *pgidx = hv.local_grid_idx;
      const int max_t = enzo_omp::max_threads();
      if (max_t > 1 && n_dep_particles >= 1024) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int i = 0; i < n_dep_particles; ++i) {
          const int p = p_begin + i;
          if (ptype[p] == kDeletedParticleType) {
            continue;
          }
          const int rel = pgidx[p] - g_first;
          if (rel < 0 || rel >= num_src_grids || src_descs[rel].d_field == nullptr) {
            continue;
          }
          const Coord py_v = (py != nullptr) ? py[p] : Coord(0);
          const Coord pz_v = (pz != nullptr) ? pz[p] : Coord(0);
          const Real vx_v = (vx != nullptr) ? vx[p] : Real(0);
          const Real vy_v = (vy != nullptr) ? vy[p] : Real(0);
          const Real vz_v = (vz != nullptr) ? vz[p] : Real(0);
          enzo::cic::deposit_particle_nd<true>(px[p], py_v, pz_v, vx_v, vy_v, vz_v, pm[p],
                                               src_descs[rel].dp, src_descs[rel].d_field);
        }
      } else {
        // Single-thread host path disables atomics for lower store overhead.
        for (int i = 0; i < n_dep_particles; ++i) {
          const int p = p_begin + i;
          if (ptype[p] == kDeletedParticleType) {
            continue;
          }
          const int rel = pgidx[p] - g_first;
          if (rel < 0 || rel >= num_src_grids || src_descs[rel].d_field == nullptr) {
            continue;
          }
          const Coord py_v = (py != nullptr) ? py[p] : Coord(0);
          const Coord pz_v = (pz != nullptr) ? pz[p] : Coord(0);
          const Real vx_v = (vx != nullptr) ? vx[p] : Real(0);
          const Real vy_v = (vy != nullptr) ? vy[p] : Real(0);
          const Real vz_v = (vz != nullptr) ? vz[p] : Real(0);
          enzo::cic::deposit_particle_nd<false>(px[p], py_v, pz_v, vx_v, vy_v, vz_v, pm[p],
                                                src_descs[rel].dp, src_descs[rel].d_field);
        }
      }
    }
  }

  // Transfer device remote send-patch slab back to host for MPI packing.
  if (use_gpu && d_send_patch_slab != nullptr) {
    enzo::device_pool::memcpy_d2h(h_send_patch_slab, d_send_patch_slab, send_patch_bytes, level,
                                  enzo::target::FieldGroupIndex::kGravMassParticles);
    enzo::device_pool::free_device_slab(d_send_patch_slab, send_patch_bytes);
    d_send_patch_slab = nullptr;
  }

#ifdef USE_MPI
  // Globally identical MPI collective gate: enters SparseExchangeNBX iff the hierarchy has
  // at least one cross-rank child->ancestor pair on this level (0 MPI calls when >99% local!).
  if (any_cross_rank_descendant && NumberOfProcessors > 1) {
    struct PatchWireHeader {
      std::int32_t target_grid_idx;
      std::int32_t off[3];
      std::int32_t dim[3];
      std::int32_t nnz;  // -1 => dense sub-box payload; >= 0 => sparse (int32 idx, Real val)
    };
    struct SparseCellEntry {
      std::int32_t idx;
      Real val;
    };

    std::map<int, std::vector<std::uint8_t>> peer_sends;
    for (const RemoteSendPatchMeta &pm : send_patches) {
      const Real *patch = h_send_patch_slab + pm.elem_off;
      std::size_t nnz = 0;
      for (std::size_t e = 0; e < pm.elems; ++e) {
        if (patch[e] != Real(0)) {
          ++nnz;
        }
      }
      if (nnz == 0) {
        continue;
      }
      // Choose sparse (idx, val) wire encoding whenever smaller than dense sub-box payload.
      std::vector<std::uint8_t> &buf = peer_sends[pm.dest_proc];
      const bool use_sparse = (nnz * sizeof(SparseCellEntry) < pm.elems * sizeof(Real));
      PatchWireHeader hdr{};
      hdr.target_grid_idx = static_cast<std::int32_t>(pm.target_grid_idx);
      for (int d = 0; d < 3; ++d) {
        hdr.off[d] = static_cast<std::int32_t>(pm.off[d]);
        hdr.dim[d] = static_cast<std::int32_t>(pm.dim[d]);
      }
      hdr.nnz = use_sparse ? static_cast<std::int32_t>(nnz) : -1;

      const std::size_t old_sz = buf.size();
      const std::size_t payload_bytes =
          use_sparse ? (nnz * sizeof(SparseCellEntry)) : (pm.elems * sizeof(Real));
      buf.resize(old_sz + sizeof(PatchWireHeader) + payload_bytes);
      std::memcpy(buf.data() + old_sz, &hdr, sizeof(PatchWireHeader));
      std::uint8_t *dst_pay = buf.data() + old_sz + sizeof(PatchWireHeader);
      if (use_sparse) {
        std::size_t w = 0;
        for (std::size_t e = 0; e < pm.elems; ++e) {
          if (patch[e] != Real(0)) {
            SparseCellEntry ent{static_cast<std::int32_t>(e), patch[e]};
            std::memcpy(dst_pay + w * sizeof(SparseCellEntry), &ent, sizeof(SparseCellEntry));
            ++w;
          }
        }
      } else {
        std::memcpy(dst_pay, patch, payload_bytes);
      }
    }

    // Collect received patches on host and accumulate (with single H2D upload per touched grid on GPU).
    std::unordered_map<grid *, std::vector<SparseCellEntry>> gpu_accum_by_grid;
    enzo::mpi::SparseExchangeNBX<std::uint8_t>(
        peer_sends, enzo::mpi::Tag::kDepositParticleMass, MPI_COMM_WORLD,
        [&](int /*src_rank*/, const std::uint8_t *data, std::size_t nbytes) {
          std::size_t cur = 0;
          while (cur + sizeof(PatchWireHeader) <= nbytes) {
            PatchWireHeader hdr{};
            std::memcpy(&hdr, data + cur, sizeof(PatchWireHeader));
            cur += sizeof(PatchWireHeader);
            if (hdr.target_grid_idx < StartGrid || hdr.target_grid_idx >= EndGrid) {
              break;
            }
            grid *tg = Grids[hdr.target_grid_idx]->GridData;
            const int td0 = tg->ReturnGravitatingMassFieldParticlesDimension(0);
            const int td1 = tg->ReturnGravitatingMassFieldParticlesDimension(1);
            const int td2 = tg->ReturnGravitatingMassFieldParticlesDimension(2);
            const int sd0 = hdr.dim[0];
            const int sd1 = hdr.dim[1];
            const int sd2 = hdr.dim[2];
            if (sd0 <= 0 || sd1 <= 0 || sd2 <= 0 || hdr.off[0] < 0 || hdr.off[1] < 0 ||
                hdr.off[2] < 0 || hdr.off[0] + sd0 > td0 || hdr.off[1] + sd1 > td1 ||
                hdr.off[2] + sd2 > td2) {
              break;
            }
            // Decode sparse (idx, val) patch entries and bounds-check against target GMFP.
            const int td_total = td0 * td1 * td2;
            const int plane = sd0 * sd1;
            const std::size_t elems = static_cast<std::size_t>(sd0) *
                                      static_cast<std::size_t>(sd1) * static_cast<std::size_t>(sd2);
            if (hdr.nnz >= 0) {
              const std::size_t pay = static_cast<std::size_t>(hdr.nnz) * sizeof(SparseCellEntry);
              if (cur + pay > nbytes) {
                break;
              }
              Real *h_dst = use_gpu ? nullptr : tg->GetGravitatingMassFieldParticlesHost();
              auto *gvec = use_gpu ? &gpu_accum_by_grid[tg] : nullptr;
              for (std::int32_t idx = 0; idx < hdr.nnz; ++idx) {
                SparseCellEntry ent{};
                std::memcpy(&ent,
                            data + cur + static_cast<std::size_t>(idx) * sizeof(SparseCellEntry),
                            sizeof(SparseCellEntry));
                if (ent.idx < 0 || static_cast<std::size_t>(ent.idx) >= elems) {
                  continue;
                }
                const int k = ent.idx / plane;
                const int rem = ent.idx - k * plane;
                const int j = rem / sd0;
                const int i = rem - j * sd0;
                const int tidx =
                    ((k + hdr.off[2]) * td1 + (j + hdr.off[1])) * td0 + (i + hdr.off[0]);
                if (tidx < 0 || tidx >= td_total) {
                  continue;
                }
                if (use_gpu) {
                  gvec->push_back({tidx, ent.val});
                } else if (h_dst != nullptr) {
                  h_dst[tidx] += ent.val;
                }
              }
              cur += pay;
            } else {
              // Decode dense sub-box payload, skipping zero entries before accumulation.
              const std::size_t pay = elems * sizeof(Real);
              if (cur + pay > nbytes) {
                break;
              }
              Real *h_dst = use_gpu ? nullptr : tg->GetGravitatingMassFieldParticlesHost();
              auto *gvec = use_gpu ? &gpu_accum_by_grid[tg] : nullptr;
              for (std::size_t e = 0; e < elems; ++e) {
                Real v = Real(0);
                std::memcpy(&v, data + cur + e * sizeof(Real), sizeof(Real));
                if (v == Real(0)) {
                  continue;
                }
                const int ei = static_cast<int>(e);
                const int k = ei / plane;
                const int rem = ei - k * plane;
                const int j = rem / sd0;
                const int i = rem - j * sd0;
                const int tidx =
                    ((k + hdr.off[2]) * td1 + (j + hdr.off[1])) * td0 + (i + hdr.off[0]);
                if (tidx < 0 || tidx >= td_total) {
                  continue;
                }
                if (use_gpu) {
                  gvec->push_back({tidx, v});
                } else if (h_dst != nullptr) {
                  h_dst[tidx] += v;
                }
              }
              cur += pay;
            }
          }
        });

    // Batch all accumulated remote entries across all touched GPU grids into one staging
    // upload and one atomic scatter launch (native CUDA when available).
    if (use_gpu && !gpu_accum_by_grid.empty()) {
      std::size_t total_ents = 0;
      for (const auto &kv : gpu_accum_by_grid) {
        total_ents += kv.second.size();
      }
      if (total_ents > 0) {
        std::vector<enzo::part_dev::SparseScatterEntryPOD> flat_ents;
        flat_ents.reserve(total_ents);
        for (const auto &kv : gpu_accum_by_grid) {
          Real *d_dst = kv.first->GetDeviceGravitatingMassFieldParticles();
          if (d_dst == nullptr || kv.second.empty()) {
            continue;
          }
          for (const SparseCellEntry &e : kv.second) {
            flat_ents.push_back(enzo::part_dev::SparseScatterEntryPOD{d_dst, e.val, e.idx, 0});
          }
        }
        if (!flat_ents.empty()) {
          enzo::staging::StagingPack pack;
          const auto s_e = pack.reserve<enzo::part_dev::SparseScatterEntryPOD>(flat_ents);
          pack.allocate();
          pack.copy_in(s_e, flat_ents);
          const auto *d_e = pack.device_ptr(s_e);
          const int n_ent = static_cast<int>(flat_ents.size());
          bool direct_ok = false;
#if defined(ENZO_GPU_GRAPHS)
          direct_ok = enzo::sbc::runtime::try_launch_part_sparse_scatter_direct(
              pack.device_base(), pack.host_base(), pack.total_bytes(), d_e, n_ent,
              /*do_sync=*/false);
#endif
          if (!direct_ok) {
            pack.upload(level, enzo::target::FieldGroupIndex::kGravMassParticles);
            enzo::exec::ExecPolicy pol;
            pol.allow_gpu = true;
            enzo::exec::parallel_for_1d(n_ent, pol, [=](int idx) {
              enzo::part_dev::part_sparse_scatter_item(d_e, n_ent, idx);
            });
          }
        }
      }
    }
  }
#endif

  return true;
}

// ============================================================================
// 3. InterpolateRankParticleAccelerationsLevel
// ============================================================================

// Returns whether `InterpolateRankParticleAccelerationsLevel` can run on `Grids` for `level`.
// Supports optional `ComputePotential` particle potential interpolation (slot `rank`).
// Rejects `ProblemType == 29`, non-normal `DiffType`, active particles, non-store-backed slices,
// non-positive GMFP cell widths, missing particle velocities, or missing PotentialField.
bool CanInterpolateRankParticleAccelerationsLevel(grid *const *Grids, int NumberOfGrids, int level,
                                                  int DiffType) {
  if (Grids == nullptr || NumberOfGrids <= 0 || level < 0 || level >= MAX_DEPTH_OF_HIERARCHY) {
    return false;
  }
  if (ProblemType == 29 || DiffType != DIFFERENCE_TYPE_NORMAL) {
    return false;
  }
  auto &store = RankParticleStore::instance();
  if (!store.is_initialized()) {
    return false;
  }
  const bool want_pot = (ComputePotential != 0);
  const int store_ndim = store.rank_ndim();
  const int g_first = RankParticleKernelsAccess::level_first_grid(store, level);
  const int g_end = RankParticleKernelsAccess::level_end_grid(store, level);
  for (int gi = 0; gi < NumberOfGrids; ++gi) {
    grid *g = Grids[gi];
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    if (g->ReturnNumberOfActiveParticles() > 0) {
      return false;
    }
    // Require store-backed particle slices, positive GMFP cell width, and velocities.
    const int np = g->ReturnNumberOfParticles();
    if (np <= 0) {
      continue;
    }
    const int rank = g->GetGridRank();
    if (rank < 1 || rank > 3 || !g->IsStoreBackedParticleSlice() ||
        g->GetStoreGridLevel() != level) {
      return false;
    }
    const int gidx = g->GetParticleStoreLocalGridIdx();
    if (gidx < g_first || gidx >= g_end || g->ReturnGravitatingMassFieldCellSize() <= FLOAT(0)) {
      return false;
    }
    for (int d = 0; d < rank; ++d) {
      if (g->GetParticleVelocityHost(d) == NULL) {
        return false;
      }
    }
    if (want_pot) {
      if (rank != store_ndim || store_ndim >= 4 ||
          (g->GetPotentialFieldHost() == nullptr && g->GetDevicePotentialField() == nullptr)) {
        return false;
      }
      for (int d = 0; d < rank; ++d) {
        if (g->ReturnGravitatingMassFieldDimension(d) <= 0) {
          return false;
        }
      }
    }
  }
  return true;
}

// Purpose:
//   Interpolates grid `AccelerationField` components to all non-deleted store-backed
//   particles on `level` via a single flat CPU OpenMP or GPU CIC gather kernel.
//
// Governing Discretization & Units:
//   CIC gather evaluated at `pos + half_coef * vel`, with
//   `half_coef = (0.5 * dt) / a(t + 0.5 * |0.5 * dt|)` and `inv_dx = 1 / GMFP_cell_size`.
//   Uses `enzo::cic::gather_cic_3d_vec3` in 3D and clamped bilinear/linear gather in 2D/1D.
//
// Algorithm Steps:
//   Step 1: Verify `CanInterpolateRankParticleAccelerationsLevel` and `AccelerationField`
//           presence on all local particle-bearing grids (early-clearing if none).
//   Step 2: Ensure accel capacity and use `kWriteOverwrite` when covering all `n_lvl`
//           particles to avoid unnecessary H2D transfers.
//   Step 3: Reallocate particle accel slices, cache `a_half` across matching `(time, dt)`
//           grids, ensure `kAccel` `kReadOnly` residency, and build `AccGatherGridDescPOD`.
//   Step 4: Execute flat 1D CIC gather over `[lvl_begin, lvl_end)` on GPU (via `StagingPack`)
//           or CPU OpenMP, then mark acceleration level dirty on the executing space.
//
// MPI / OpenMP / GPU Residency & Invariants:
//   Local rank-only operation (no MPI collectives). Returns `false` if any precondition fails.
bool InterpolateRankParticleAccelerationsLevel(grid *const *Grids, int NumberOfGrids, int level,
                                               int DiffType, bool do_sync,
                                               bool *used_direct_stream_out) {
  if (used_direct_stream_out != nullptr) {
    *used_direct_stream_out = false;
  }
  if (!CanInterpolateRankParticleAccelerationsLevel(Grids, NumberOfGrids, level, DiffType)) {
    return false;
  }

  auto &store = RankParticleStore::instance();
  const int g_first = RankParticleKernelsAccess::level_first_grid(store, level);
  const int g_end = RankParticleKernelsAccess::level_end_grid(store, level);
  const int num_lvl_grids = g_end - g_first;
  const int lvl_begin = RankParticleKernelsAccess::level_begin(store, level);
  const int lvl_end = RankParticleKernelsAccess::level_end(store, level);
  const int n_lvl = lvl_end - lvl_begin;
  const bool use_gpu = enzo::target::gpu_active();

  // Verify AccelerationField pointers are allocated on every particle-bearing local grid.
  int counted_particles = 0;
  for (int gi = 0; gi < NumberOfGrids; ++gi) {
    grid *g = Grids[gi];
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    const int np = g->ReturnNumberOfParticles();
    if (np <= 0) {
      continue;
    }
    const int rank = g->GetGridRank();
    for (int d = 0; d < rank; ++d) {
      if (g->GetAccelerationFieldHost(d) == NULL) {
        return false;
      }
    }
    counted_particles += np;
  }

  if (counted_particles == 0) {
    for (int gi = 0; gi < NumberOfGrids; ++gi) {
      grid *g = Grids[gi];
      if (g != nullptr && g->ReturnProcessorNumber() == MyProcessorNumber) {
        g->DeleteParticleAcceleration();
      }
    }
    return true;
  }
  if (num_lvl_grids <= 0) {
    return true;
  }

  // Ensure store-backed ParticleAcceleration slabs exist and transition level residency
  // with kWriteOverwrite (0 B H2D transfer!) when all level particles are covered.
  const bool want_pot = (ComputePotential != 0);
  store.ensure_accel_capacity(/*include_pot=*/want_pot, use_gpu);
  if (counted_particles == n_lvl) {
    if (use_gpu) {
      store.require_accel_level_on_device(level, enzo::target::AccessMode::kWriteOverwrite);
    } else {
      store.require_accel_level_on_host(level, enzo::target::AccessMode::kWriteOverwrite);
    }
  } else {
    if (use_gpu) {
      store.require_accel_level_on_device(level, enzo::target::AccessMode::kReadWrite);
    } else {
      store.require_accel_level_on_host(level, enzo::target::AccessMode::kReadWrite);
    }
  }

  enzo::ScratchScope scratch;
  AccGatherGridDescPOD *gdescs =
      scratch.alloc_zeroed<AccGatherGridDescPOD>(static_cast<std::size_t>(num_lvl_grids));
  PotGatherGridDescPOD *pdescs =
      want_pot ? scratch.alloc_zeroed<PotGatherGridDescPOD>(static_cast<std::size_t>(num_lvl_grids))
               : nullptr;

  bool have_exp = false;
  FLOAT exp_time = FLOAT(0);
  Real exp_dt = Real(0);
  FLOAT a_half = FLOAT(1);

  for (int gi = 0; gi < NumberOfGrids; ++gi) {
    grid *g = Grids[gi];
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    const int np = g->ReturnNumberOfParticles();
    g->DeleteParticleAcceleration();
    if (np <= 0) {
      continue;
    }
    g->AllocateParticleAccelSlab(np, /*include_pot=*/want_pot, /*zero_init=*/false);

    const FLOAT gtime = g->ReturnTime();
    const Real gdt = g->ReturnTimeStep();
    if (!have_exp || gtime != exp_time || gdt != exp_dt) {
      a_half = FLOAT(1);
      FLOAT dadt = FLOAT(0);
      if (ComovingCoordinates) {
        if (CosmologyComputeExpansionFactor(gtime + Real(0.5) * std::fabs(Real(0.5) * gdt), &a_half,
                                            &dadt) == FAIL) {
          ENZO_FAIL("InterpolateRankParticleAccelerationsLevel: expansion factor failed.");
        }
      }
      exp_time = gtime;
      exp_dt = gdt;
      have_exp = true;
    }

    // Ensure grid acceleration (and optional potential) residency and populate descriptors.
    const int rank = g->GetGridRank();
    if (use_gpu) {
      g->RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
      if (want_pot) {
        g->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
      }
    } else {
      g->RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
      if (want_pot) {
        g->RequireOnHost(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
      }
    }

    const int rel = g->GetParticleStoreLocalGridIdx() - g_first;
    AccGatherGridDescPOD &gd = gdescs[rel];
    gd.ax_f = use_gpu ? g->GetDeviceAccelerationField(0) : g->GetAccelerationFieldHost(0);
    gd.ay_f = (rank > 1)
                  ? (use_gpu ? g->GetDeviceAccelerationField(1) : g->GetAccelerationFieldHost(1))
                  : nullptr;
    gd.az_f = (rank > 2)
                  ? (use_gpu ? g->GetDeviceAccelerationField(2) : g->GetAccelerationFieldHost(2))
                  : nullptr;
    gd.le0 = g->GetCellLeftEdgeOrigin(0);
    gd.le1 = (rank > 1) ? g->GetCellLeftEdgeOrigin(1) : FLOAT(0);
    gd.le2 = (rank > 2) ? g->GetCellLeftEdgeOrigin(2) : FLOAT(0);
    gd.inv_dx = FLOAT(1.0) / g->ReturnGravitatingMassFieldCellSize();
    gd.half_coef = static_cast<Real>((Real(0.5) * gdt) / a_half);
    gd.dim0 = g->GetGridDimension(0);
    gd.dim1 = (rank > 1) ? g->GetGridDimension(1) : 1;
    gd.dim2 = (rank > 2) ? g->GetGridDimension(2) : 1;
    gd.rank = rank;
    gd.valid = 1;

    if (want_pot && pdescs != nullptr) {
      PotGatherGridDescPOD &pd = pdescs[rel];
      pd.pot_f = use_gpu ? g->GetDevicePotentialField() : g->GetPotentialFieldHost();
      pd.ple0 = g->ReturnGravitatingMassFieldLeftEdge(0);
      pd.ple1 = (rank > 1) ? g->ReturnGravitatingMassFieldLeftEdge(1) : FLOAT(0);
      pd.ple2 = (rank > 2) ? g->ReturnGravitatingMassFieldLeftEdge(2) : FLOAT(0);
      pd.pdim0 = g->ReturnGravitatingMassFieldDimension(0);
      pd.pdim1 = (rank > 1) ? g->ReturnGravitatingMassFieldDimension(1) : 1;
      pd.pdim2 = (rank > 2) ? g->ReturnGravitatingMassFieldDimension(2) : 1;
      pd.valid = (pd.pot_f != nullptr) ? 1 : 0;
    }
  }

  // Step 4a: Stage descriptors and run GPU flat 1D CIC acceleration gather kernel.
  const int ndim = store.rank_ndim();
  if (use_gpu) {
    store.require_level_on_device(level, enzo::target::AccessMode::kReadOnly);
    RankParticleSoAView dv = store.device_view();
    const Coord *px = dv.pos[0];
    const Coord *py = (ndim > 1) ? dv.pos[1] : nullptr;
    const Coord *pz = (ndim > 2) ? dv.pos[2] : nullptr;
    const Real *vx = dv.vel[0];
    const Real *vy = (ndim > 1) ? dv.vel[1] : nullptr;
    const Real *vz = (ndim > 2) ? dv.vel[2] : nullptr;
    Real *pax = dv.acc[0];
    Real *pay = (ndim > 1) ? dv.acc[1] : nullptr;
    Real *paz = (ndim > 2) ? dv.acc[2] : nullptr;
    Real *ppot = (want_pot && ndim >= 1 && ndim < 4) ? dv.acc[ndim] : nullptr;
    const int *ptype = dv.type;
    const int *pgidx = dv.local_grid_idx;

#if defined(ENZO_GPU_GRAPHS)
    if (!want_pot && enzo::sbc::runtime::try_launch_part_acc_gather_direct(
                         gdescs, num_lvl_grids, px, py, pz, vx, vy, vz, pax, pay, paz, ptype, pgidx,
                         lvl_begin, n_lvl, g_first, kDeletedParticleType, do_sync)) {
      if (used_direct_stream_out != nullptr) {
        *used_direct_stream_out = true;
      }
      store.mark_accel_level_device_dirty(level);
      return true;
    }
    enzo::sbc::runtime::sync_direct_stream();
#else
    (void)do_sync;
#endif

    const std::size_t gd_cnt = static_cast<std::size_t>(num_lvl_grids);
    enzo::staging::StagingPack pack;
    const auto s_gd = pack.reserve<AccGatherGridDescPOD>(gd_cnt);
    const auto s_pd = pack.reserve<PotGatherGridDescPOD>(want_pot ? gd_cnt : std::size_t(0));
    pack.allocate();
    pack.copy_in(s_gd, gdescs, gd_cnt);
    if (want_pot && pdescs != nullptr) {
      pack.copy_in(s_pd, pdescs, gd_cnt);
    }
    pack.upload(level, enzo::target::FieldGroupIndex::kParticleAccel);
    const AccGatherGridDescPOD *d_gd = pack.device_ptr(s_gd);
    const PotGatherGridDescPOD *d_pd = want_pot ? pack.device_ptr(s_pd) : nullptr;

    // Skip deleted particles and out-of-range grid slots inside the device gather kernel.
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;
    enzo::exec::parallel_for_1d(n_lvl, pol, [=](int i) {
      const int p = lvl_begin + i;
      if (ptype[p] == kDeletedParticleType) {
        return;
      }
      const int rel = pgidx[p] - g_first;
      if (rel < 0 || rel >= num_lvl_grids) {
        return;
      }
      const AccGatherGridDescPOD gd = d_gd[rel];
      if (!gd.valid) {
        return;
      }
      const Coord py_v = (py != nullptr) ? py[p] : Coord(0);
      const Coord pz_v = (pz != nullptr) ? pz[p] : Coord(0);
      const Real vy_v = (vy != nullptr) ? vy[p] : Real(0);
      const Real vz_v = (vz != nullptr) ? vz[p] : Real(0);
      gather_cic_nd_vec(px[p], py_v, pz_v, vx[p], vy_v, vz_v, gd, pax, pay, paz, p);
      if (d_pd != nullptr && ppot != nullptr) {
        const PotGatherGridDescPOD pd = d_pd[rel];
        if (pd.valid && pd.pot_f != nullptr) {
          ppot[p] = gather_cic_nd_scalar(px[p], py_v, pz_v, vx[p], vy_v, vz_v, gd.half_coef,
                                         gd.inv_dx, gd.rank, pd);
        }
      }
    });
    store.mark_accel_level_device_dirty(level);
    return true;
  }

  // CPU OpenMP rank-slice execution.
  store.require_level_on_host(level, enzo::target::AccessMode::kReadOnly);
  RankParticleSoAView hv = store.host_view();
  const Coord *px = hv.pos[0];
  const Coord *py = (ndim > 1) ? hv.pos[1] : nullptr;
  const Coord *pz = (ndim > 2) ? hv.pos[2] : nullptr;
  const Real *vx = hv.vel[0];
  const Real *vy = (ndim > 1) ? hv.vel[1] : nullptr;
  const Real *vz = (ndim > 2) ? hv.vel[2] : nullptr;
  Real *pax = hv.acc[0];
  Real *pay = (ndim > 1) ? hv.acc[1] : nullptr;
  Real *paz = (ndim > 2) ? hv.acc[2] : nullptr;
  Real *ppot = (want_pot && ndim >= 1 && ndim < 4) ? hv.acc[ndim] : nullptr;
  const int *ptype = hv.type;
  const int *pgidx = hv.local_grid_idx;
  [[maybe_unused]] const int max_t = enzo_omp::max_threads();

  // Step 4b: Dispatch CPU OpenMP gather over [lvl_begin, lvl_end) and mark host dirty.
#ifdef _OPENMP
#pragma omp parallel for if (n_lvl >= 1024 && max_t > 1) schedule(static)
#endif
  for (int i = 0; i < n_lvl; ++i) {
    const int p = lvl_begin + i;
    if (ptype[p] == kDeletedParticleType) {
      continue;
    }
    const int rel = pgidx[p] - g_first;
    if (rel < 0 || rel >= num_lvl_grids || !gdescs[rel].valid) {
      continue;
    }
    const Coord py_v = (py != nullptr) ? py[p] : Coord(0);
    const Coord pz_v = (pz != nullptr) ? pz[p] : Coord(0);
    const Real vy_v = (vy != nullptr) ? vy[p] : Real(0);
    const Real vz_v = (vz != nullptr) ? vz[p] : Real(0);
    gather_cic_nd_vec(px[p], py_v, pz_v, vx[p], vy_v, vz_v, gdescs[rel], pax, pay, paz, p);
    if (pdescs != nullptr && ppot != nullptr && pdescs[rel].valid && pdescs[rel].pot_f != nullptr) {
      ppot[p] = gather_cic_nd_scalar(px[p], py_v, pz_v, vx[p], vy_v, vz_v, gdescs[rel].half_coef,
                                     gdescs[rel].inv_dx, gdescs[rel].rank, pdescs[rel]);
    }
  }
  store.mark_accel_level_host_dirty(level);
  return true;
}

// ============================================================================
// 4. DepositRankParticleFlaggingLevel
// ============================================================================

// Purpose:
//   Populates particle-mass (Method 4) and must-refine (Method 8) AMR flagging fields across
//   `LevelArray[level]`, invalidating any prior `RankDevicePMFFCache` at entry.
//
// Governing Discretization & Thresholds:
//   Method 4 deposits particle mass with cubic volume scaling `mass_factor = prod_d dx_d`,
//   capping each particle contribution at `max_pmass = 0.99999 * thresh4`, where
//   `thresh4 = MinimumMassForRefinement[m] * RefineBy^(level * exponent[m])`.
//   Path A packs `d_pmff > thresh4` into a 1-bit-per-cell persistent GPU `uint32_t` bitmask
//   for `FindSubgridsLevelDevice`; Path B writes full host `ParticleMassFlaggingField` arrays.
//
// Algorithm Steps:
//   Step 1: Release prior bitmask cache, run globally identical eligibility checks, and
//           ingest `LevelArray` if `RankParticleStore` is uninitialized or has standalone grids.
//   Step 2 (Path A): When local-only on discrete-memory GPU with compatible flags/geometry,
//           deposit into a pooled transient slab and threshold into 32-cell bitmask words.
//   Step 3 (Path B): Clear owned PMFFs, allocate scratch PMFFs for non-empty remote proxies,
//           and run GPU-only Method 4 or host Method 8 (`cic_flag_nd`) + Method 4 (+ optional
//           AND mask at `MustRefineParticlesRefineToLevel`).
//   Step 4 (Path B MPI): When `!AllLocal && NumberOfProcessors > 1`, exchange non-zero remote
//           proxy PMFF contributions sparsely or densely via one `SparseExchangeNBX` pass.
//
// MPI / OpenMP / GPU Residency & Invariants:
//   Eligibility and Path B MPI collective gates must match across ranks. Returns `false` if
//   active particles are enabled or any grid fails rank/cell-width/smooth-radius checks.
bool DepositRankParticleFlaggingLevel(LevelHierarchyEntry *LevelArray[], int level,
                                      int ParticleMassMethod, int MustRefineMethod, bool AllLocal) {
  ReleaseRankPMFFBitmask();
  if (LevelArray == nullptr || level < 0 || level >= MAX_DEPTH_OF_HIERARCHY ||
      LevelArray[level] == nullptr) {
    return false;
  }

  // Globally identical eligibility checks across all MPI ranks (Learned Review Rule #10).
  if (EnabledActiveParticlesCount > 0) {
    return false;
  }

  static thread_local std::vector<grid *> all_level_grids;
  all_level_grids.clear();
  bool any_local_standalone = false;

  for (LevelHierarchyEntry *le = LevelArray[level]; le != nullptr; le = le->NextGridThisLevel) {
    grid *g = le->GridData;
    if (g == nullptr) {
      return false;
    }
    const int rank = g->GetGridRank();
    if (rank < 1 || rank > 3) {
      return false;
    }
    const FLOAT cw0 = g->GetCellWidthSafe(0);
    if (cw0 <= FLOAT(0) || DepositPositionsParticleSmoothRadius > static_cast<Real>(cw0)) {
      return false;
    }
    if (g->ReturnProcessorNumber() == MyProcessorNumber && g->ReturnNumberOfParticles() > 0 &&
        !g->IsStoreBackedParticleSlice()) {
      any_local_standalone = true;
    }
    all_level_grids.push_back(g);
  }

  // Ensure RankParticleStore covers this level before inspecting slice offsets.
  auto &store = RankParticleStore::instance();
  if (!store.is_initialized() || any_local_standalone) {
    const int ndim = all_level_grids.empty() ? 3 : all_level_grids[0]->GetGridRank();
    store.initialize(ndim, NumberOfParticleAttributes);
    store.ingest_hierarchy(LevelArray, level);
  }

  const int g_first = RankParticleKernelsAccess::level_first_grid(store, level);
  const int g_end = RankParticleKernelsAccess::level_end_grid(store, level);
  const int num_store_lvl_grids = std::max(0, g_end - g_first);
  const int lvl_begin = RankParticleKernelsAccess::level_begin(store, level);
  const int lvl_end = RankParticleKernelsAccess::level_end(store, level);
  const int n_lvl = std::max(0, lvl_end - lvl_begin);
  const auto &store_grids = RankParticleKernelsAccess::local_grids(store);
  const auto &store_goffs = RankParticleKernelsAccess::grid_offsets(store);

  const int eff_pmethod = (ParticleMassMethod >= 0) ? ParticleMassMethod : 0;
  const Real thresh4 = static_cast<Real>(
      MinimumMassForRefinement[eff_pmethod] *
      enzo::pow(RefineBy, level * MinimumMassForRefinementLevelExponent[eff_pmethod]));
  const Real max_pmass = Real(0.99999) * thresh4;

  // ---- Fast Path A: 1-bit-per-cell GPU DevicePMFFLevelCache for FindSubgridsLevelDevice ----
  bool try_gpu_bitmask =
      (AllLocal || NumberOfProcessors == 1) && enzo::target::gpu_active() &&
      !enzo::target::unified_memory_compiled() && ParticleMassMethod >= 0 &&
      !(MustRefineMethod >= 0 && level <= MustRefineParticlesRefineToLevel) &&
      !(level < MustRefineParticlesRefineToLevel && MustRefineParticlesCreateParticles > 0);
  if (try_gpu_bitmask) {
    if (MultiRefineRegionGeometry[0] >= 0 || ProblemType == 60 || ProblemType == 61 ||
        ProblemType == 7 || ProblemType == 28 || ProblemType == 31 || EOSType != 0 ||
        (HydroMethod == MHD_Li && EOSType == 3) || GadgetEquilibriumCooling || CRModel ||
        HydroMethod == Zeus_Hydro || enzo::hydro::is_mhd(HydroMethod) || NumberOfBufferZones < 0) {
      try_gpu_bitmask = false;
    }
    for (int m = 0; m < MAX_FLAGGING_METHODS && try_gpu_bitmask; ++m) {
      const int cm = CellFlaggingMethod[m];
      if (cm != INT_UNDEFINED && cm != 0 && cm != 2 && cm != 4 && cm != 6 && cm != 8) {
        try_gpu_bitmask = false;
      }
    }
  }

  // Check per-grid 3D cubic geometry, baryon fields, and ghost padding across ALL level
  // grids (replicated metadata) so Path A eligibility is globally rank-symmetric without
  // an MPI collective (safe when AllLocal=true is invoked standalone on a single rank).
  static thread_local std::vector<grid *> owned_grids;
  owned_grids.clear();
  if (try_gpu_bitmask) {
    owned_grids.reserve(all_level_grids.size());
    for (grid *g : all_level_grids) {
      if (g->GetGridRank() != 3 || g->ReturnNumberOfBaryonFields() <= 0) {
        try_gpu_bitmask = false;
        break;
      }
      const FLOAT cw0 = g->GetCellWidthSafe(0);
      if (cw0 <= FLOAT(0) || g->GetCellWidthSafe(1) != cw0 || g->GetCellWidthSafe(2) != cw0 ||
          DepositPositionsParticleSmoothRadius >= static_cast<Real>(cw0)) {
        try_gpu_bitmask = false;
        break;
      }
      if (g->ReturnProcessorNumber() == MyProcessorNumber) {
        owned_grids.push_back(g);
      }
    }
  }

  // Step 2 (Path A): Reset persistent bitmask cache metadata for owned grids.
  if (try_gpu_bitmask) {
    RankDevicePMFFCache &cache = get_rank_pmff_cache();
    const int nloc = static_cast<int>(owned_grids.size());
    cache.level = level;
    cache.grids = owned_grids;
    cache.word_offs.assign(static_cast<std::size_t>(nloc), -1);

    for (grid *g : owned_grids) {
      g->DeleteParticleMassFlaggingField();
    }

    if (n_lvl == 0 || num_store_lvl_grids == 0) {
      cache.valid = true;
      return true;
    }

    static thread_local std::vector<PmffRankGridDescPOD> h_descs;
    static thread_local std::vector<std::size_t> pmff_off_elems;
    static thread_local std::vector<std::size_t> bit_off_words;
    static thread_local std::vector<enzo::batch::BatchTile> h_wtiles;
    h_descs.assign(static_cast<std::size_t>(num_store_lvl_grids), PmffRankGridDescPOD{});
    pmff_off_elems.assign(static_cast<std::size_t>(num_store_lvl_grids), 0);
    bit_off_words.assign(static_cast<std::size_t>(num_store_lvl_grids), 0);
    h_wtiles.clear();
    std::size_t total_pmff_elems = 0;
    std::size_t total_bit_words = 0;

    // Pack DepositParams and 32-cell bitmask word tile worklists per non-empty grid.
    for (int gi = 0; gi < nloc; ++gi) {
      grid *g = owned_grids[static_cast<std::size_t>(gi)];
      if (g->ReturnNumberOfParticles() <= 0 || !g->IsStoreBackedParticleSlice()) {
        continue;
      }
      const int rel = g->GetParticleStoreLocalGridIdx() - g_first;
      if (rel < 0 || rel >= num_store_lvl_grids) {
        continue;
      }
      const int dims[3] = {g->GetGridDimension(0), g->GetGridDimension(1), g->GetGridDimension(2)};
      const int gsize = dims[0] * dims[1] * dims[2];
      const int nwords = (gsize + 31) >> 5;
      const FLOAT cw = g->GetCellWidthSafe(0);
      const Real mass_factor = static_cast<Real>(cw * cw * cw);
      const FLOAT left[3] = {g->GetCellLeftEdgeOrigin(0), g->GetCellLeftEdgeOrigin(1),
                             g->GetCellLeftEdgeOrigin(2)};

      PmffRankGridDescPOD &gd = h_descs[static_cast<std::size_t>(rel)];
      gd.d_pmff = nullptr;
      gd.d_bits = nullptr;
      gd.dp = enzo::cic::make_deposit_params(3, dims, left, cw, cw, Real(0.0), mass_factor,
                                             max_pmass > Real(0.0), max_pmass, false);
      gd.gsize = gsize;
      gd.nwords = nwords;
      gd.orig_loc_idx = gi;
      gd.valid = 1;

      pmff_off_elems[static_cast<std::size_t>(rel)] = total_pmff_elems;
      bit_off_words[static_cast<std::size_t>(rel)] = total_bit_words;
      total_pmff_elems += static_cast<std::size_t>(gsize);
      total_bit_words += static_cast<std::size_t>(nwords);
      enzo::batch::append_batch_tiles(h_wtiles, static_cast<std::int32_t>(rel),
                                      static_cast<std::int32_t>(nwords));
    }

    // Allocate pooled transient PMFF slab and resize persistent device bitmask buffer.
    if (total_pmff_elems == 0) {
      cache.valid = true;
      return true;
    }

    store.require_level_on_device(level, enzo::target::AccessMode::kReadOnly);
    RankParticleSoAView dv = store.device_view();
    const Coord *px = dv.pos[0];
    const Coord *py = dv.pos[1];
    const Coord *pz = dv.pos[2];
    const Real *pm = dv.mass;
    const int *ptype = dv.type;
    const int *pgidx = dv.local_grid_idx;

    const std::size_t pmff_bytes = total_pmff_elems * sizeof(Real);
    const std::size_t bits_bytes = total_bit_words * sizeof(std::uint32_t);
    auto *d_pmff_base = static_cast<Real *>(enzo::device_pool::alloc_device_slab(pmff_bytes));
    auto *d_bits_base = static_cast<std::uint32_t *>(cache.bits_buf.ensure_bytes(bits_bytes));

    for (int rel = 0; rel < num_store_lvl_grids; ++rel) {
      PmffRankGridDescPOD &gd = h_descs[static_cast<std::size_t>(rel)];
      if (gd.valid) {
        gd.d_pmff = d_pmff_base + pmff_off_elems[static_cast<std::size_t>(rel)];
        gd.d_bits = d_bits_base + bit_off_words[static_cast<std::size_t>(rel)];
      }
    }

    // Stage grid descriptors, word tiles, and per-grid non-zero hit flags to device.
    // When Method 2 or Method 6 also runs (and flagging is not restricted to MRP),
    // FindSubgridsLevelDevice runs Kernel 1 on every grid regardless of whether a grid's
    // PMFF bitmask is all zero. Enqueueing memset+H2D+dep+thresh asynchronously on the
    // graph stream without a blocking D2H(d_any) sync eliminates the host gap between
    // pmff_thresh_bits and rh_flag_k1 while overlapping BuildLevelFlaggingAndNestingPlan
    // and FindSubgrids host descriptor assembly with GPU PMFF execution.
    bool has_non_m4_flag = false;
    bool particle_refinement_only = true;
    for (int m = 0; m < MAX_FLAGGING_METHODS; ++m) {
      const int cm = CellFlaggingMethod[m];
      if (cm == INT_UNDEFINED) {
        continue;
      }
      particle_refinement_only &= (cm == 4 || cm == 8);
      if (cm == 2 || cm == 6) {
        has_non_m4_flag = true;
      }
    }
    const bool restrict_to_mrp = (level == MustRefineParticlesRefineToLevel) &&
                                 (MustRefineParticlesCreateParticles > 0) &&
                                 (!particle_refinement_only);
    const bool allow_non_m4 =
        (level >= MustRefineParticlesRefineToLevel || MustRefineParticlesCreateParticles == 0);
    const bool allow_async_pmff = has_non_m4_flag && allow_non_m4 && !restrict_to_mrp;

    auto pack_ptr = std::make_unique<enzo::staging::StagingPack>();
    enzo::staging::StagingPack &pack = *pack_ptr;
    const auto s_descs = pack.reserve(h_descs);
    const auto s_wt = pack.reserve(h_wtiles);
    const auto s_any = pack.reserve<std::int32_t>(h_descs.size());
    pack.allocate();
    pack.copy_in(s_descs, h_descs);
    pack.copy_in(s_wt, h_wtiles);
    pack.zero_in(s_any);

    const PmffRankGridDescPOD *d_descs = pack.device_ptr(s_descs);
    const enzo::batch::BatchTile *d_wt = pack.device_ptr(s_wt);
    std::int32_t *d_any = pack.device_ptr(s_any);

    bool launched_direct_pmff = false;
#if defined(ENZO_GPU_GRAPHS)
    static_assert(sizeof(enzo::part_dev::StarFilterTilePOD) == sizeof(enzo::batch::BatchTile),
                  "StarFilterTilePOD size mismatch with BatchTile");
    static_assert(offsetof(enzo::part_dev::StarFilterTilePOD, item_idx) ==
                          offsetof(enzo::batch::BatchTile, item_idx) &&
                      offsetof(enzo::part_dev::StarFilterTilePOD, elem_start) ==
                          offsetof(enzo::batch::BatchTile, elem_start),
                  "StarFilterTilePOD layout mismatch with BatchTile");
    if (allow_async_pmff &&
        enzo::sbc::runtime::try_launch_rh_pmff_flag_direct(
            d_pmff_base, pmff_bytes, pack.device_base(), pack.host_base(), pack.total_bytes(), px,
            py, pz, pm, ptype, pgidx, d_descs,
            reinterpret_cast<const enzo::part_dev::StarFilterTilePOD *>(d_wt), h_wtiles.size(),
            d_any, /*h_any_out=*/nullptr, h_descs.size(), lvl_begin, n_lvl, g_first,
            num_store_lvl_grids, kDeletedParticleType, thresh4, /*do_sync=*/false)) {
      for (int rel = 0; rel < num_store_lvl_grids; ++rel) {
        if (h_descs[static_cast<std::size_t>(rel)].valid) {
          const int gi = h_descs[static_cast<std::size_t>(rel)].orig_loc_idx;
          cache.word_offs[static_cast<std::size_t>(gi)] =
              static_cast<std::int64_t>(bit_off_words[static_cast<std::size_t>(rel)]);
        }
      }
      cache.async_pmff_slab = d_pmff_base;
      cache.async_pmff_bytes = pmff_bytes;
      cache.async_pack = std::move(pack_ptr);
      cache.async_pending = true;
      cache.used_words = total_bit_words;
      cache.valid = true;
      return true;
    }
    launched_direct_pmff = enzo::sbc::runtime::try_launch_rh_pmff_flag_direct(
        d_pmff_base, pmff_bytes, pack.device_base(), pack.host_base(), pack.total_bytes(), px, py,
        pz, pm, ptype, pgidx, d_descs,
        reinterpret_cast<const enzo::part_dev::StarFilterTilePOD *>(d_wt), h_wtiles.size(), d_any,
        pack.host_ptr(s_any), h_descs.size(), lvl_begin, n_lvl, g_first, num_store_lvl_grids,
        kDeletedParticleType, thresh4, /*do_sync=*/true);
#else
    (void)allow_async_pmff;
#endif

    if (!launched_direct_pmff) {
      enzo::device_pool::zero_device_slab(d_pmff_base, pmff_bytes);
      pack.upload(level, enzo::target::FieldGroupIndex::kCount);

      // Kernel 1: 1 flat rank-slice CIC deposit over [lvl_begin, lvl_end).
      enzo::exec::ExecPolicy pol;
      pol.allow_gpu = true;
      enzo::exec::parallel_for_1d(n_lvl, pol, [=](int i) {
        enzo::part_dev::pmff_dep_rank_item(i, lvl_begin, g_first, num_store_lvl_grids,
                                           kDeletedParticleType, px, py, pz, pm, ptype, pgidx,
                                           d_descs);
      });

      // Kernel 2: Threshold d_pmff_base > thresh4 into 1-bit-per-cell words.
      enzo::batch::for_each_tiled_batch<256>(
          d_wt, h_wtiles.size(),
          [d_descs, d_any, thresh4](std::int32_t rel_idx, std::int32_t widx_i32) noexcept {
            enzo::part_dev::pmff_thresh_bits_item(d_descs, d_any, thresh4, rel_idx, widx_i32);
          });

      // Download per-grid hit flags.
      pack.download_slice(s_any, level, enzo::target::FieldGroupIndex::kCount);
    }
    const std::int32_t *h_any = pack.host_ptr(s_any);
    enzo::device_pool::free_device_slab(d_pmff_base, pmff_bytes);

    bool any_grid_hit = false;
    for (int rel = 0; rel < num_store_lvl_grids; ++rel) {
      if (h_any[rel] != 0 && h_descs[static_cast<std::size_t>(rel)].valid) {
        const int gi = h_descs[static_cast<std::size_t>(rel)].orig_loc_idx;
        cache.word_offs[static_cast<std::size_t>(gi)] =
            static_cast<std::int64_t>(bit_off_words[static_cast<std::size_t>(rel)]);
        any_grid_hit = true;
      }
    }
    if (!any_grid_hit) {
      cache.bits_buf.release();
      cache.used_words = 0;
    } else {
      cache.used_words = total_bit_words;
    }
    cache.valid = true;
    return true;
  }

  // ---- Path B: Full Rank-Slice Method 8 + Method 4 + !AllLocal SparseExchangeNBX ----
  std::unordered_map<const grid *, int> grid_to_level_ord;
  grid_to_level_ord.reserve(all_level_grids.size());
  for (int ord = 0; ord < static_cast<int>(all_level_grids.size()); ++ord) {
    grid_to_level_ord.emplace(all_level_grids[static_cast<std::size_t>(ord)], ord);
  }
  for (grid *g : all_level_grids) {
    if (g->ReturnProcessorNumber() == MyProcessorNumber) {
      g->ClearParticleMassFlaggingField();
    }
  }

  const bool do_method8 = (MustRefineMethod >= 0 && level <= MustRefineParticlesRefineToLevel);
  const bool do_method4 = (ParticleMassMethod >= 0 && (level >= MustRefineParticlesRefineToLevel ||
                                                       MustRefineParticlesCreateParticles == 0));
  const bool and_flag = (do_method4 && level == MustRefineParticlesRefineToLevel &&
                         MustRefineParticlesCreateParticles > 0);

  enzo::ScratchScope scratch;
  struct FlagTargetSlot {
    grid *g = nullptr;
    Real *pmff = nullptr;
    int *mrp_flag = nullptr;
    int level_ord = -1;
    int gsize = 0;
    int dims[3] = {1, 1, 1};
    FLOAT left[3] = {FLOAT(0), FLOAT(0), FLOAT(0)};
    FLOAT cw0 = FLOAT(1);
    enzo::cic::DepositParams dp{};
  };

  // Allocate per-grid target slots; remote proxies receive zeroed scratch PMFF buffers.
  FlagTargetSlot *slots =
      scratch.alloc<FlagTargetSlot>(static_cast<std::size_t>(std::max(num_store_lvl_grids, 1)));
  for (int rel = 0; rel < num_store_lvl_grids; ++rel) {
    slots[rel] = FlagTargetSlot{};
  }

  for (int rel = 0; rel < num_store_lvl_grids; ++rel) {
    const int sgidx = g_first + rel;
    grid *g = store_grids[static_cast<std::size_t>(sgidx)];
    if (g == nullptr) {
      continue;
    }
    auto oit = grid_to_level_ord.find(g);
    if (oit == grid_to_level_ord.end()) {
      continue;
    }
    const int cnt = store_goffs[static_cast<std::size_t>(sgidx + 1)] -
                    store_goffs[static_cast<std::size_t>(sgidx)];
    const bool is_owned = (g->ReturnProcessorNumber() == MyProcessorNumber);
    if (!is_owned && cnt <= 0) {
      continue;
    }
    // Compute cell-volume mass factor and cap single-particle weight below threshold.
    const int rank = g->GetGridRank();
    FlagTargetSlot &sl = slots[rel];
    sl.g = g;
    sl.level_ord = oit->second;
    sl.gsize = 1;
    Real mass_factor = Real(1.0);
    for (int d = 0; d < 3; ++d) {
      sl.dims[d] = (d < rank) ? g->GetGridDimension(d) : 1;
      sl.gsize *= sl.dims[d];
      sl.left[d] = (d < rank) ? g->GetCellLeftEdgeOrigin(d) : FLOAT(0);
      if (d < rank) {
        mass_factor *= static_cast<Real>(g->GetCellWidthSafe(d));
      }
    }
    sl.cw0 = g->GetCellWidthSafe(0);
    sl.pmff = is_owned ? g->GetParticleMassFlaggingFieldHost()
                       : scratch.alloc_zeroed<Real>(static_cast<std::size_t>(sl.gsize));
    const bool clamp = (max_pmass > Real(0) && mass_factor != Real(1.0));
    sl.dp = enzo::cic::make_deposit_params(rank, sl.dims, sl.left, sl.cw0, sl.cw0, Real(0.0),
                                           mass_factor, clamp, max_pmass, false);
  }

  // Step 3 (Path B): Dispatch GPU-only Method 4 fast deposit when Method 8 is inactive.
  if (n_lvl > 0 && num_store_lvl_grids > 0) {
    const bool use_gpu_m4 = (!do_method8 && do_method4 && enzo::target::gpu_active() &&
                             !enzo::target::unified_memory_compiled());
    if (use_gpu_m4) {
      std::vector<PmffRankGridDescPOD> h_descs(static_cast<std::size_t>(num_store_lvl_grids));
      std::vector<std::size_t> pmff_off(static_cast<std::size_t>(num_store_lvl_grids), 0);
      std::size_t total_elems = 0;
      for (int rel = 0; rel < num_store_lvl_grids; ++rel) {
        const FlagTargetSlot &sl = slots[rel];
        PmffRankGridDescPOD &gd = h_descs[static_cast<std::size_t>(rel)];
        gd = PmffRankGridDescPOD{};
        if (sl.g == nullptr || sl.pmff == nullptr || sl.gsize <= 0) {
          continue;
        }
        gd.valid = 1;
        gd.gsize = sl.gsize;
        gd.dp = sl.dp;
        pmff_off[static_cast<std::size_t>(rel)] = total_elems;
        total_elems +=
            enzo::target::align_up_elements(static_cast<std::size_t>(sl.gsize), sizeof(Real));
      }
      if (total_elems > 0) {
        // Allocate 128B-aligned contiguous device PMFF slab and upload grid descriptors.
        store.require_level_on_device(level, enzo::target::AccessMode::kReadOnly);
        RankParticleSoAView dv = store.device_view();
        const Coord *px = dv.pos[0];
        const Coord *py = dv.pos[1];
        const Coord *pz = dv.pos[2];
        const Real *pm = dv.mass;
        const int *ptype = dv.type;
        const int *pgidx = dv.local_grid_idx;
        const int ndim = store.rank_ndim();

        const std::size_t pmff_bytes = total_elems * sizeof(Real);
        auto *d_pmff_base = static_cast<Real *>(enzo::device_pool::alloc_device_slab(pmff_bytes));
        enzo::device_pool::zero_device_slab(d_pmff_base, pmff_bytes);
        for (int rel = 0; rel < num_store_lvl_grids; ++rel) {
          if (h_descs[static_cast<std::size_t>(rel)].valid) {
            h_descs[static_cast<std::size_t>(rel)].d_pmff =
                d_pmff_base + pmff_off[static_cast<std::size_t>(rel)];
          }
        }
        enzo::staging::StagingPack pack;
        const auto s_descs = pack.reserve(h_descs);
        pack.allocate();
        pack.copy_in(s_descs, h_descs);
        pack.upload(level, enzo::target::FieldGroupIndex::kCount);
        const PmffRankGridDescPOD *d_descs = pack.device_ptr(s_descs);

        // Run flat GPU atomic CIC deposit over level particles and copy PMFF slab to host.
        enzo::exec::ExecPolicy pol;
        pol.allow_gpu = true;
        enzo::exec::parallel_for_1d(n_lvl, pol, [=](int i) {
          const int p = lvl_begin + i;
          if (ptype[p] == kDeletedParticleType) {
            return;
          }
          const int rel = pgidx[p] - g_first;
          if (rel < 0 || rel >= num_store_lvl_grids) {
            return;
          }
          const PmffRankGridDescPOD gd = d_descs[rel];
          if (!gd.valid || gd.d_pmff == nullptr) {
            return;
          }
          const Coord py_v = (ndim > 1 && py != nullptr) ? py[p] : Coord(0);
          const Coord pz_v = (ndim > 2 && pz != nullptr) ? pz[p] : Coord(0);
          enzo::cic::deposit_particle_nd<true>(px[p], py_v, pz_v, Real(0.0), Real(0.0), Real(0.0),
                                               pm[p], gd.dp, gd.d_pmff);
        });
        Real *h_pmff_base = scratch.alloc<Real>(total_elems);
        enzo::device_pool::memcpy_d2h(h_pmff_base, d_pmff_base, pmff_bytes, level,
                                      enzo::target::FieldGroupIndex::kFlagging);
        enzo::device_pool::free_device_slab(d_pmff_base, pmff_bytes);
        for (int rel = 0; rel < num_store_lvl_grids; ++rel) {
          const FlagTargetSlot &sl = slots[rel];
          if (sl.g != nullptr && sl.pmff != nullptr && sl.gsize > 0 &&
              h_descs[static_cast<std::size_t>(rel)].valid) {
            std::memcpy(sl.pmff, h_pmff_base + pmff_off[static_cast<std::size_t>(rel)],
                        static_cast<std::size_t>(sl.gsize) * sizeof(Real));
          }
        }
      }
    } else {
      store.require_level_on_host(level, enzo::target::AccessMode::kReadOnly);
      RankParticleSoAView hv = store.host_view();
      const int ndim = store.rank_ndim();

      // Method 8: Must-refine particle flagging across each non-empty store slice.
      if (do_method8) {
        const int buf_sz = (ProblemType == 106 || ProblemType == 107) ? 16 : 1;
        const bool keep_flag_field = (level == MustRefineParticlesRefineToLevel);
        const int finest_nested_lvl = enzo::mrp::finest_nested_ic_level(
            StaticRefineRegionLevel, MAX_STATIC_REGIONS, CosmologySimulationNumberOfInitialGrids,
            MustRefineParticlesRefineToLevel);
        const Real finest_dm_thresh = enzo::mrp::must_refine_dm_mass_threshold(
            ProblemType, MustRefineParticlesCreateParticles, level, finest_nested_lvl, ndim,
            RefineBy, OmegaDarkMatterNow, OmegaMatterNow);
        const bool has_antirule = (MustRefineParticlesCreateParticles == 4);
        const Real mrp_mass = (ProblemType == 28) ? Real(0.0) : (Real(1.001) * thresh4);
        const bool write_pmff_mrp = !(
            ProblemType == 30 &&
            (MustRefineParticlesCreateParticles == 3 || MustRefineParticlesCreateParticles == 4) &&
            level == MustRefineParticlesRefineToLevel);

        for (int rel = 0; rel < num_store_lvl_grids; ++rel) {
          FlagTargetSlot &sl = slots[rel];
          if (sl.g == nullptr || sl.pmff == nullptr) {
            continue;
          }
          const int sgidx = g_first + rel;
          const int sb = store_goffs[static_cast<std::size_t>(sgidx)];
          const int se = store_goffs[static_cast<std::size_t>(sgidx + 1)];
          const int cnt = se - sb;
          const bool is_owned = (sl.g->ReturnProcessorNumber() == MyProcessorNumber);
          if ((is_owned && keep_flag_field) || cnt > 0) {
            sl.mrp_flag = scratch.alloc_zeroed<int>(static_cast<std::size_t>(sl.gsize));
          }
          if (cnt <= 0 || sl.mrp_flag == nullptr) {
            continue;
          }

          // Classify particles against must-refine rules and optional create-mode 4 anti-rule.
          int *is_mrp = scratch.alloc<int>(static_cast<std::size_t>(cnt));
          int *is_anti = has_antirule ? scratch.alloc<int>(static_cast<std::size_t>(cnt)) : nullptr;
          for (int i = 0; i < cnt; ++i) {
            const int s = sb + i;
            const int pt = hv.type[s];
            if (pt == kDeletedParticleType) {
              is_mrp[i] = 0;
              if (has_antirule) {
                is_anti[i] = 0;
              }
              continue;
            }
            const Real m = hv.mass[s];
            const bool orig_p =
                (hv.num_attrs > 0 && hv.attr[0] != nullptr) ? (hv.attr[0][s] <= Real(0.0)) : true;
            const bool rule0 = enzo::mrp::is_must_refine_rule0(pt, m, orig_p, finest_dm_thresh);
            const bool rule1 = (m > MustRefineParticlesMinimumMass);
            is_mrp[i] = (rule0 && rule1) ? 1 : 0;
            if (has_antirule) {
              is_anti[i] = (!rule0) ? 1 : 0;
            }
          }

          // Stamp CIC must-refine flags, subtract anti-rule cells, and fill PMFF values.
          const Coord *pos_ptrs[3] = {
              hv.pos[0] + sb, (ndim > 1 && hv.pos[1] != nullptr) ? (hv.pos[1] + sb) : nullptr,
              (ndim > 2 && hv.pos[2] != nullptr) ? (hv.pos[2] + sb) : nullptr};
          enzo::cic::cic_flag_nd(is_mrp, pos_ptrs, sl.g->GetGridRank(), cnt, sl.mrp_flag, sl.left,
                                 sl.dims, sl.cw0, buf_sz);

          if (has_antirule) {
            int *anti_field = scratch.alloc_zeroed<int>(static_cast<std::size_t>(sl.gsize));
            enzo::cic::cic_flag_nd(is_anti, pos_ptrs, sl.g->GetGridRank(), cnt, anti_field, sl.left,
                                   sl.dims, sl.cw0, buf_sz);
            for (int c = 0; c < sl.gsize; ++c) {
              if (anti_field[c] != 0) {
                sl.mrp_flag[c] = 0;
              }
            }
          }

          if (write_pmff_mrp) {
            for (int c = 0; c < sl.gsize; ++c) {
              if (sl.mrp_flag[c] != 0) {
                sl.pmff[c] = mrp_mass;
              }
            }
          }
        }
      }

      // Method 4: Single flat rank-slice CIC mass deposit across [lvl_begin, lvl_end).
      if (do_method4) {
        const Coord *px = hv.pos[0];
        const Coord *py = (ndim > 1) ? hv.pos[1] : nullptr;
        const Coord *pz = (ndim > 2) ? hv.pos[2] : nullptr;
        const Real *pm = hv.mass;
        const int *ptype = hv.type;
        const int *pgidx = hv.local_grid_idx;
        const int max_t = enzo_omp::max_threads();

        if (max_t > 1 && n_lvl >= 1024) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
          for (int i = 0; i < n_lvl; ++i) {
            const int p = lvl_begin + i;
            if (ptype[p] == kDeletedParticleType) {
              continue;
            }
            const int rel = pgidx[p] - g_first;
            if (rel < 0 || rel >= num_store_lvl_grids || slots[rel].pmff == nullptr) {
              continue;
            }
            const Coord py_v = (py != nullptr) ? py[p] : Coord(0);
            const Coord pz_v = (pz != nullptr) ? pz[p] : Coord(0);
            enzo::cic::deposit_particle_nd<true>(px[p], py_v, pz_v, Real(0.0), Real(0.0), Real(0.0),
                                                 pm[p], slots[rel].dp, slots[rel].pmff);
          }
        } else {
          // Serial host Method 4 deposit avoids atomic overhead below OpenMP threshold.
          for (int i = 0; i < n_lvl; ++i) {
            const int p = lvl_begin + i;
            if (ptype[p] == kDeletedParticleType) {
              continue;
            }
            const int rel = pgidx[p] - g_first;
            if (rel < 0 || rel >= num_store_lvl_grids || slots[rel].pmff == nullptr) {
              continue;
            }
            const Coord py_v = (py != nullptr) ? py[p] : Coord(0);
            const Coord pz_v = (pz != nullptr) ? pz[p] : Coord(0);
            enzo::cic::deposit_particle_nd<false>(px[p], py_v, pz_v, Real(0.0), Real(0.0),
                                                  Real(0.0), pm[p], slots[rel].dp, slots[rel].pmff);
          }
        }

        // At the must-refine target level, mask Method 4 PMFF with Method 8 flag cells.
        if (and_flag) {
          for (int rel = 0; rel < num_store_lvl_grids; ++rel) {
            FlagTargetSlot &sl = slots[rel];
            if (sl.pmff != nullptr && sl.mrp_flag != nullptr) {
              for (int c = 0; c < sl.gsize; ++c) {
                if (sl.mrp_flag[c] == 0) {
                  sl.pmff[c] = Real(0.0);
                }
              }
            }
          }
        }
      }
    }
  }

#ifdef USE_MPI
  // Globally identical MPI collective gate: when !AllLocal && NumberOfProcessors > 1, exchange
  // sparse non-zero remote proxy flagging contributions in ONE single SparseExchangeNBX pass!
  if (!AllLocal && NumberOfProcessors > 1) {
    struct PmFlagWireHeader {
      std::int32_t level_ord;
      std::int32_t gsize;
      std::int32_t nnz;  // -1 => dense Real[gsize]; >= 0 => sparse (int32 idx, Real val)
      std::int32_t pad;
    };
    struct SparsePmEntry {
      std::int32_t idx;
      Real val;
    };

    std::map<int, std::vector<std::uint8_t>> peer_sends;
    for (int rel = 0; rel < num_store_lvl_grids; ++rel) {
      const FlagTargetSlot &sl = slots[rel];
      if (sl.g == nullptr || sl.pmff == nullptr ||
          sl.g->ReturnProcessorNumber() == MyProcessorNumber) {
        continue;
      }
      std::int32_t nnz = 0;
      for (int c = 0; c < sl.gsize; ++c) {
        if (sl.pmff[c] != Real(0)) {
          ++nnz;
        }
      }
      if (nnz == 0) {
        continue;
      }
      // Encode remote proxy PMFF contributions sparsely when smaller than dense payload.
      const bool use_sparse = (static_cast<std::size_t>(nnz) * sizeof(SparsePmEntry) <
                               static_cast<std::size_t>(sl.gsize) * sizeof(Real));
      PmFlagWireHeader hdr{sl.level_ord, sl.gsize, use_sparse ? nnz : -1, 0};
      std::vector<std::uint8_t> &buf = peer_sends[sl.g->ReturnProcessorNumber()];
      const std::size_t old_sz = buf.size();
      const std::size_t pay_bytes = use_sparse
                                        ? (static_cast<std::size_t>(nnz) * sizeof(SparsePmEntry))
                                        : (static_cast<std::size_t>(sl.gsize) * sizeof(Real));
      buf.resize(old_sz + sizeof(PmFlagWireHeader) + pay_bytes);
      std::memcpy(buf.data() + old_sz, &hdr, sizeof(PmFlagWireHeader));
      std::uint8_t *dst = buf.data() + old_sz + sizeof(PmFlagWireHeader);
      if (use_sparse) {
        std::size_t w = 0;
        for (int c = 0; c < sl.gsize; ++c) {
          if (sl.pmff[c] != Real(0)) {
            SparsePmEntry ent{c, sl.pmff[c]};
            std::memcpy(dst + w * sizeof(SparsePmEntry), &ent, sizeof(SparsePmEntry));
            ++w;
          }
        }
      } else {
        std::memcpy(dst, sl.pmff, pay_bytes);
      }
    }

    // Step 4 (Path B MPI): Exchange and add remote proxy PMFF patches via SparseExchangeNBX.
    const int n_all_grids = static_cast<int>(all_level_grids.size());
    enzo::mpi::SparseExchangeNBX<std::uint8_t>(
        peer_sends, enzo::mpi::Tag::kDepositPmFlagNbx, MPI_COMM_WORLD,
        [&](int /*src_rank*/, const std::uint8_t *data, std::size_t nbytes) {
          std::size_t cur = 0;
          while (cur + sizeof(PmFlagWireHeader) <= nbytes) {
            PmFlagWireHeader hdr{};
            std::memcpy(&hdr, data + cur, sizeof(PmFlagWireHeader));
            cur += sizeof(PmFlagWireHeader);
            if (hdr.level_ord < 0 || hdr.level_ord >= n_all_grids || hdr.gsize <= 0) {
              break;
            }
            grid *tg = all_level_grids[static_cast<std::size_t>(hdr.level_ord)];
            Real *dst_pmff = tg->GetParticleMassFlaggingFieldHost();
            if (hdr.nnz >= 0) {
              const std::size_t pay = static_cast<std::size_t>(hdr.nnz) * sizeof(SparsePmEntry);
              if (cur + pay > nbytes) {
                break;
              }
              if (dst_pmff != nullptr) {
                for (std::int32_t i = 0; i < hdr.nnz; ++i) {
                  SparsePmEntry ent{};
                  std::memcpy(&ent,
                              data + cur + static_cast<std::size_t>(i) * sizeof(SparsePmEntry),
                              sizeof(SparsePmEntry));
                  if (ent.idx >= 0 && ent.idx < hdr.gsize) {
                    dst_pmff[ent.idx] += ent.val;
                  }
                }
              }
              cur += pay;
            } else {
              // Decode dense Real[gsize] payload and accumulate into owned grid PMFF.
              const std::size_t pay = static_cast<std::size_t>(hdr.gsize) * sizeof(Real);
              if (cur + pay > nbytes) {
                break;
              }
              if (dst_pmff != nullptr) {
                for (std::int32_t c = 0; c < hdr.gsize; ++c) {
                  Real v = Real(0);
                  std::memcpy(&v, data + cur + static_cast<std::size_t>(c) * sizeof(Real),
                              sizeof(Real));
                  dst_pmff[c] += v;
                }
              }
              cur += pay;
            }
          }
        });
  }
#endif

  return true;
}

namespace {

// Resolves the PMFF marker mass for must-refine zones using `ParticleMassMethod`, else
// `MustRefineMethod`, else the first Method-4 slot (or 0). Returns `0` for `ProblemType == 28`,
// otherwise `1.001 * base_min_mass * RefineBy^(level * exponent)` (defaulting base <= 0 to 1).
Real ResolveMustRefineFlagMass(int level, int ParticleMassMethod, int MustRefineMethod) noexcept {
  int ref_method = (ParticleMassMethod != INT_UNDEFINED && ParticleMassMethod >= 0)
                       ? ParticleMassMethod
                       : MustRefineMethod;
  if (ref_method < 0 || ref_method >= MAX_FLAGGING_METHODS) {
    ref_method = 0;
    for (int m = 0; m < MAX_FLAGGING_METHODS; ++m) {
      if (CellFlaggingMethod[m] == 4) {
        ref_method = m;
        break;
      }
    }
  }
  Real base_min_mass = MinimumMassForRefinement[ref_method];
  if (!(base_min_mass > Real(0))) {
    base_min_mass = Real(1.0);
  }
  return (ProblemType == 28)
             ? Real(0)
             : (Real(1.001) * base_min_mass *
                enzo::pow(RefineBy, level * MinimumMassForRefinementLevelExponent[ref_method]));
}

// Populates 3-component domain widths `dom_w` and periodicity flags `per` for axes `[0, ndim)`
// from global domain edges and boundary conditions (unused axes default to width 1, non-per).
void QueryDomainPeriodicity(int ndim, Coord dom_w[3], bool per[3]) noexcept {
  for (int d = 0; d < 3; ++d) {
    dom_w[d] = Coord(1);
    per[d] = false;
  }
  for (int d = 0; d < ndim && d < 3; ++d) {
    dom_w[d] = DomainRightEdge[d] - DomainLeftEdge[d];
    per[d] =
        (DomainRightEdge[d] > DomainLeftEdge[d]) &&
        (DomainLeftBoundaryCondition[d] == periodic || DomainRightBoundaryCondition[d] == periodic);
  }
}

// Purpose:
//   OR-stamps active refinement zones directly into `RankDevicePMFFCache`'s 1-bit-per-cell
//   device bitmask without pulling PMFF arrays back to the host.
//
// Governing Geometry:
//   Evaluates `cell_matches_refinement_zone_dev` per cell: L_inf cubes clipped to active
//   indices with radius `z.radius`, and L2 spheres over ghost cells with `z.radius + dx[0]`,
//   both using periodic minimum-image distances.
//
// Algorithm Steps:
//   Step 1: Query `HierarchyAABBIndex` to bin positive-radius zones onto owned cached grids.
//   Step 2: Grow `cache.bits_buf` via temporary D2D copy if newly hit grids exceed capacity,
//           and zero-initialize appended word ranges.
//   Step 3: Build `ZoneStampGridDescPOD`, flattened zone list, and 32-cell `BatchTile`
//           worklist, uploading all three in one `StagingPack`.
//   Step 4: Run `for_each_tiled_batch<256>` on device to OR matching zone bits per word.
//
// MPI / OpenMP / GPU Residency & Invariants:
//   Local rank-only device update. Each `(desc_idx, widx)` tile uniquely owns one `uint32_t`
//   word, so `gd.d_bits[widx] |= add_mask` requires no atomics.
void StampRefinementZonesIntoDevicePMFFBitmask(RankDevicePMFFCache &cache,
                                               const HierarchyAABBIndex &aabb, int level,
                                               const std::vector<RefinementZonePOD> &rank_zones) {
  const int nloc = static_cast<int>(cache.grids.size());
  if (nloc <= 0 || rank_zones.empty()) {
    return;
  }
  cache.finish_async();
  const auto &lvl_leaves = aabb.level_leaves(level);
  if (lvl_leaves.empty()) {
    return;
  }

  std::unordered_map<const grid *, int> grid_to_gi;
  grid_to_gi.reserve(static_cast<std::size_t>(nloc));
  for (int gi = 0; gi < nloc; ++gi) {
    grid_to_gi.emplace(cache.grids[static_cast<std::size_t>(gi)], gi);
  }

  // Step 1: Bin each positive-radius zone onto overlapping owned cached grids via AABB.
  std::vector<std::vector<RefinementZonePOD>> per_grid_zones(static_cast<std::size_t>(nloc));
  std::vector<int> hit_leaves;
  for (const RefinementZonePOD &z : rank_zones) {
    if (!(z.radius > Coord(0))) {
      continue;
    }
    aabb.query_overlapping_grids(level, z.pos, z.radius, z.include_ghost_reach != 0U, hit_leaves);
    for (int li : hit_leaves) {
      const auto &lf = lvl_leaves[static_cast<std::size_t>(li)];
      if (lf.owner_proc != MyProcessorNumber || lf.grid_ptr == nullptr) {
        continue;
      }
      const auto it = grid_to_gi.find(lf.grid_ptr);
      if (it != grid_to_gi.end()) {
        per_grid_zones[static_cast<std::size_t>(it->second)].push_back(z);
      }
    }
  }

  std::vector<int> hit_gis;
  std::size_t extra_words = 0;
  for (int gi = 0; gi < nloc; ++gi) {
    if (per_grid_zones[static_cast<std::size_t>(gi)].empty()) {
      continue;
    }
    hit_gis.push_back(gi);
    if (cache.word_offs[static_cast<std::size_t>(gi)] < 0) {
      grid *g = cache.grids[static_cast<std::size_t>(gi)];
      const int gsize = g->GetGridDimension(0) * g->GetGridDimension(1) * g->GetGridDimension(2);
      extra_words += static_cast<std::size_t>((gsize + 31) >> 5);
    }
  }
  if (hit_gis.empty()) {
    return;
  }

  // Step 2: Grow persistent bitmask buffer for newly hit grids and zero new words.
  if (extra_words > 0) {
    const std::size_t old_words = cache.used_words;
    const std::size_t new_words = old_words + extra_words;
    const std::size_t old_bytes = old_words * sizeof(std::uint32_t);
    const std::size_t new_bytes = new_words * sizeof(std::uint32_t);
    if (old_bytes > 0 && !cache.bits_buf.empty() &&
        enzo::staging::align128(new_bytes) > cache.bits_buf.capacity()) {
      void *tmp = enzo::device_pool::alloc_device_slab(old_bytes);
      enzo::device_pool::memcpy_d2d(tmp, cache.bits_buf.raw(), old_bytes);
      cache.bits_buf.ensure_bytes(new_bytes);
      enzo::device_pool::memcpy_d2d(cache.bits_buf.raw(), tmp, old_bytes);
      enzo::device_pool::free_device_slab(tmp, old_bytes);
    } else {
      cache.bits_buf.ensure_bytes(new_bytes);
    }
    enzo::device_pool::zero_device_slab(cache.bits_buf.as<std::uint32_t>() + old_words,
                                        extra_words * sizeof(std::uint32_t));
    std::size_t cursor = old_words;
    for (int gi : hit_gis) {
      if (cache.word_offs[static_cast<std::size_t>(gi)] < 0) {
        grid *g = cache.grids[static_cast<std::size_t>(gi)];
        const int gsize = g->GetGridDimension(0) * g->GetGridDimension(1) * g->GetGridDimension(2);
        cache.word_offs[static_cast<std::size_t>(gi)] = static_cast<std::int64_t>(cursor);
        cursor += static_cast<std::size_t>((gsize + 31) >> 5);
      }
    }
    cache.used_words = new_words;
  }

  // Step 3: Build per-grid descriptors, flat zone list, and 32-cell word tile worklist.
  Coord dom_w[3] = {};
  bool per[3] = {};
  const int ndim = std::clamp(aabb.rank_ndim(), 1, 3);
  QueryDomainPeriodicity(ndim, dom_w, per);

  std::uint32_t *d_bits_base = cache.bits_buf.as<std::uint32_t>();
  std::vector<ZoneStampGridDescPOD> h_descs;
  std::vector<RefinementZonePOD> h_flat_zones;
  std::vector<enzo::batch::BatchTile> h_wtiles;
  h_descs.reserve(hit_gis.size());

  for (std::size_t hi = 0; hi < hit_gis.size(); ++hi) {
    const int gi = hit_gis[hi];
    grid *g = cache.grids[static_cast<std::size_t>(gi)];
    const auto &zlist = per_grid_zones[static_cast<std::size_t>(gi)];

    // Populate grid bounds, periodic domain widths, and zone slice range per hit grid.
    ZoneStampGridDescPOD gd{};
    gd.d_bits = d_bits_base + cache.word_offs[static_cast<std::size_t>(gi)];
    gd.ndim = std::clamp(g->GetGridRank(), 1, 3);
    gd.gsize = 1;
    for (int d = 0; d < 3; ++d) {
      gd.dims[d] = (d < gd.ndim) ? g->GetGridDimension(d) : 1;
      gd.gsize *= gd.dims[d];
      gd.origin_left[d] = (d < gd.ndim) ? g->GetCellLeftEdgeOrigin(d) : Coord(0);
      gd.dx[d] = (d < gd.ndim) ? g->GetCellWidthSafe(d) : Coord(1);
      gd.start_idx[d] = (d < gd.ndim) ? g->GetGridStartIndex(d) : 0;
      gd.end_idx[d] = (d < gd.ndim) ? g->GetGridEndIndex(d) : 0;
      gd.dom_w[d] = dom_w[d];
      gd.per[d] = per[d] ? 1U : 0U;
    }
    gd.nwords = (gd.gsize + 31) >> 5;
    gd.zone_beg = static_cast<int>(h_flat_zones.size());
    h_flat_zones.insert(h_flat_zones.end(), zlist.begin(), zlist.end());
    gd.zone_end = static_cast<int>(h_flat_zones.size());
    gd.valid = 1U;

    h_descs.push_back(gd);
    enzo::batch::append_batch_tiles(h_wtiles, static_cast<std::int32_t>(hi),
                                    static_cast<std::int32_t>(gd.nwords));
  }

  // Upload descriptors, flat zones, and tile worklist in one StagingPack transfer.
  enzo::staging::StagingPack pack;
  const auto s_descs = pack.reserve(h_descs);
  const auto s_zones = pack.reserve(h_flat_zones);
  const auto s_wt = pack.reserve(h_wtiles);
  pack.allocate();
  pack.copy_in(s_descs, h_descs);
  pack.copy_in(s_zones, h_flat_zones);
  pack.copy_in(s_wt, h_wtiles);
  pack.upload(level, enzo::target::FieldGroupIndex::kCount);

  const ZoneStampGridDescPOD *d_descs = pack.device_ptr(s_descs);
  const RefinementZonePOD *d_zones = pack.device_ptr(s_zones);
  const enzo::batch::BatchTile *d_wt = pack.device_ptr(s_wt);

  // Step 4: Each tile uniquely owns one uint32_t word, so bitmask OR needs no atomics.
  enzo::batch::for_each_tiled_batch<256>(
      d_wt, h_wtiles.size(),
      [d_descs, d_zones](std::int32_t desc_idx, std::int32_t widx_i32) noexcept {
        const ZoneStampGridDescPOD gd = d_descs[desc_idx];
        const int widx = static_cast<int>(widx_i32);
        if (gd.valid == 0U || gd.d_bits == nullptr || widx >= gd.nwords) {
          return;
        }
        const int c0 = widx << 5;
        const int rem = gd.gsize - c0;
        const int cnt = (rem < 32) ? rem : 32;
        std::uint32_t add_mask = 0u;
        for (int b = 0; b < cnt; ++b) {
          const int cidx = c0 + b;
          for (int zi = gd.zone_beg; zi < gd.zone_end; ++zi) {
            if (cell_matches_refinement_zone_dev(cidx, gd, d_zones[zi])) {
              add_mask |= (1u << b);
              break;
            }
          }
        }
        if (add_mask != 0u) {
          gd.d_bits[widx] |= add_mask;
        }
      });
}

}  // namespace

// Stamps a single `RefinementZonePOD` onto owned host grid `g`'s `ParticleMassFlaggingField`,
// lazily allocating via `ClearParticleMassFlaggingField` when `allocate_pmff_if_missing` is
// true (otherwise failing with `ENZO_FAIL`). Applies periodic AABB pre-culling; L2 spheres
// span ghost cells with `r_eff = radius + dx[0]`, while L_inf cubes clip to active indices.
// Updates PMFF additively or via max with `ResolveMustRefineFlagMass`.
int DepositLocalGridRefinementZoneHost(grid &g, int level, const RefinementZonePOD &zone,
                                       int ParticleMassMethod, int MustRefineMethod, bool additive,
                                       bool allocate_pmff_if_missing) {
  if (g.ReturnProcessorNumber() != MyProcessorNumber || !(zone.radius > Coord(0))) {
    return SUCCESS;
  }

  const int ndim = std::clamp(g.GetGridRank(), 1, 3);
  // Query domain periodicity and test periodic AABB overlap before scanning cells.
  Coord dom_w[3] = {};
  bool per[3] = {};
  QueryDomainPeriodicity(ndim, dom_w, per);

  int dims[3] = {1, 1, 1};
  int lo[3] = {0, 0, 0};
  int hi[3] = {0, 0, 0};
  Coord origin_left[3] = {Coord(0), Coord(0), Coord(0)};
  Coord dx[3] = {Coord(1), Coord(1), Coord(1)};
  const bool is_sphere = (zone.shape == static_cast<std::uint8_t>(RefinementZoneShape::kSphereL2));

  for (int d = 0; d < ndim; ++d) {
    dims[d] = g.GetGridDimension(d);
    origin_left[d] = g.GetCellLeftEdgeOrigin(d);
    dx[d] = g.GetCellWidthSafe(d);
    lo[d] = is_sphere ? 0 : g.GetGridStartIndex(d);
    hi[d] = is_sphere ? (dims[d] - 1) : g.GetGridEndIndex(d);

    const Coord box_lo = origin_left[d] + static_cast<Coord>(lo[d]) * dx[d];
    const Coord box_hi = origin_left[d] + static_cast<Coord>(hi[d] + 1) * dx[d];
    const Coord reach = is_sphere ? (zone.radius + dx[0]) : zone.radius;
    const Coord box_mid = Coord(0.5) * (box_lo + box_hi);
    const Coord box_hw = Coord(0.5) * (box_hi - box_lo);
    if (min_image_abs_dist_dev(box_mid, zone.pos[d], dom_w[d], per[d]) > box_hw + reach) {
      return SUCCESS;
    }
  }

  // Ensure host PMFF exists unless caller forbids lazy allocation.
  if (g.GetParticleMassFlaggingFieldHost() == nullptr) {
    if (!allocate_pmff_if_missing) {
      ENZO_FAIL("Particle Mass Flagging Field is undefined!");
    }
    g.ClearParticleMassFlaggingField();
  }
  Real *pmff = g.GetParticleMassFlaggingFieldHost();
  if (pmff == nullptr) {
    return SUCCESS;
  }

  const Real mrp_mass = ResolveMustRefineFlagMass(level, ParticleMassMethod, MustRefineMethod);
  const Coord r_eff = is_sphere ? (zone.radius + dx[0]) : zone.radius;
  const Coord rad2 = r_eff * r_eff;

  for (int k = lo[2]; k <= hi[2]; ++k) {
    Coord dz = Coord(0);
    if (ndim > 2) {
      const Coord cz = origin_left[2] + (static_cast<Coord>(k) + Coord(0.5)) * dx[2];
      dz = min_image_abs_dist_dev(cz, zone.pos[2], dom_w[2], per[2]);
      if (dz > r_eff) {
        continue;
      }
    }
    const Coord dz2 = dz * dz;
    // Sweep clipped region (or ghost-padded sphere) with periodic min-image distances.
    for (int j = lo[1]; j <= hi[1]; ++j) {
      Coord dy = Coord(0);
      if (ndim > 1) {
        const Coord cy = origin_left[1] + (static_cast<Coord>(j) + Coord(0.5)) * dx[1];
        dy = min_image_abs_dist_dev(cy, zone.pos[1], dom_w[1], per[1]);
        if (dy > r_eff) {
          continue;
        }
      }
      const Coord dyz2 = dz2 + dy * dy;
      if (is_sphere && dyz2 > rad2) {
        continue;
      }
      const int row_base = (k * dims[1] + j) * dims[0];
      for (int i = lo[0]; i <= hi[0]; ++i) {
        const Coord cx = origin_left[0] + (static_cast<Coord>(i) + Coord(0.5)) * dx[0];
        const Coord dx_c = min_image_abs_dist_dev(cx, zone.pos[0], dom_w[0], per[0]);
        const bool inside = is_sphere ? ((dyz2 + dx_c * dx_c) <= rad2) : (dx_c <= r_eff);
        if (inside) {
          const int idx = row_base + i;
          if (additive) {
            pmff[idx] += mrp_mass;
          } else if (pmff[idx] < mrp_mass) {
            pmff[idx] = mrp_mass;
          }
        }
      }
    }
  }
  return SUCCESS;
}

// Collects whether any rank carries refinement zones (`MPI_Allreduce` MAX), builds/reuses
// `HierarchyAABBIndex` on `level`, routes positive-radius zones to local hits and deduplicated
// peer send lists, and exchanges remote zones via `SparseExchangeNBXCollect`. Deposits hits
// directly into `RankDevicePMFFCache` when valid for `level`, or onto host PMFF arrays via
// `DepositLocalGridRefinementZoneHost`.
int ExchangeAndDepositRefinementZones(LevelHierarchyEntry *LevelArray[], int level,
                                      const std::vector<RefinementZonePOD> &local_zones,
                                      int nbx_tag, int ParticleMassMethod, int MustRefineMethod,
                                      bool additive, bool allocate_pmff_if_missing) {
  if (LevelArray == nullptr || level < 0 || level >= MaximumRefinementLevel ||
      LevelArray[level] == nullptr) {
    return SUCCESS;
  }

  int loc_any = local_zones.empty() ? 0 : 1;
  int glb_any = loc_any;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_any, &glb_any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  if (glb_any == 0) {
    return SUCCESS;
  }

  auto &aabb = HierarchyAABBIndex::instance();
  aabb.ensure_built(LevelArray, level, level);
  const auto &lvl_leaves = aabb.level_leaves(level);
  if (lvl_leaves.empty()) {
    return SUCCESS;
  }

  // Query AABB leaf ownership to partition zones into local hits and peer send lists.
  std::vector<RefinementZonePOD> rank_zones;
  rank_zones.reserve(local_zones.size() + 8);
  std::map<int, std::vector<RefinementZonePOD>> peer_sends;
  std::vector<int> hit_leaves;
  std::vector<int> remote_ranks;

  for (const RefinementZonePOD &z : local_zones) {
    if (!(z.radius > Coord(0))) {
      continue;
    }
    aabb.query_overlapping_grids(level, z.pos, z.radius, z.include_ghost_reach != 0U, hit_leaves);
    bool hits_local = false;
    remote_ranks.clear();
    for (int li : hit_leaves) {
      const int owner = lvl_leaves[static_cast<std::size_t>(li)].owner_proc;
      if (owner == MyProcessorNumber) {
        hits_local = true;
      } else if (owner >= 0 && owner < NumberOfProcessors) {
        remote_ranks.push_back(owner);
      }
    }
    if (hits_local) {
      rank_zones.push_back(z);
    }
    if (!remote_ranks.empty()) {
      std::sort(remote_ranks.begin(), remote_ranks.end());
      remote_ranks.erase(std::unique(remote_ranks.begin(), remote_ranks.end()), remote_ranks.end());
      for (int dst : remote_ranks) {
        peer_sends[dst].push_back(z);
      }
    }
  }

  // Exchange remote zones via NBX and route hits to device bitmask or host PMFF.
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    enzo::mpi::SparseExchangeNBXCollect<RefinementZonePOD>(peer_sends, nbx_tag, MPI_COMM_WORLD,
                                                           rank_zones);
  }
#else
  (void)nbx_tag;
#endif

  if (rank_zones.empty()) {
    return SUCCESS;
  }

  RankDevicePMFFCache &cache = get_rank_pmff_cache();
  if (cache.valid && cache.level == level) {
    StampRefinementZonesIntoDevicePMFFBitmask(cache, aabb, level, rank_zones);
    return SUCCESS;
  }

  for (const RefinementZonePOD &z : rank_zones) {
    aabb.query_overlapping_grids(level, z.pos, z.radius, z.include_ghost_reach != 0U, hit_leaves);
    for (int li : hit_leaves) {
      const auto &lf = lvl_leaves[static_cast<std::size_t>(li)];
      if (lf.owner_proc == MyProcessorNumber && lf.grid_ptr != nullptr) {
        if (DepositLocalGridRefinementZoneHost(*lf.grid_ptr, level, z, ParticleMassMethod,
                                               MustRefineMethod, additive,
                                               allocate_pmff_if_missing) == FAIL) {
          return FAIL;
        }
      }
    }
  }
  return SUCCESS;
}

// ============================================================================
// 5. ComputeRankParticleCflTimestepLevel
// ============================================================================

// Purpose:
//   Computes the local rank's particle Courant timestep minimum across all non-deleted
//   store-backed particles on `level` using one flat CPU OpenMP or GPU min-reduction.
//
// Governing Equation:
//   `out_dt_particles = ParticleCourantSafetyNumber * min_{p,d} (dc_d / max(|v_d|, tiny_v))`
//   where `dc_d = dx_d * a_exp` are proper cell widths matching peculiar velocities `v_d`.
//
// Algorithm Steps:
//   Step 1: Validate store initialization and build `CflGridWidthPOD` per local grid while
//           tracking whether cell widths are uniform across all particle-bearing grids.
//   Step 2: Early-return `huge_number` for empty levels or null velocity, and transition
//           level particle SoA to `kReadOnly` residency on device or host.
//   Step 3: Execute `parallel_reduce_min<Real>` over `[lvl_begin, lvl_end)` (skipping
//           `kDeletedParticleType`) with scalarized uniform widths or staged width table.
//   Step 4: Scale finite minimum by `ParticleCourantSafetyNumber` into `out_dt_particles`.
//
// MPI / OpenMP / GPU Residency & Invariants:
//   Local rank-only reduction (caller performs MPI_Allreduce). Returns `false` to fall back
//   if any local particle-bearing grid is not store-backed on `level`.
bool ComputeRankParticleCflTimestepLevel(HierarchyEntry *Grids[], int NumberOfGrids, int level,
                                         FLOAT a_exp, Real &out_dt_particles,
                                         [[maybe_unused]] Real *out_merged_mesh_dt,
                                         [[maybe_unused]] bool *merged_mesh_done) {
  const Real huge_v = static_cast<Real>(huge_number);
  out_dt_particles = huge_v;
  if (merged_mesh_done != nullptr) {
    *merged_mesh_done = false;
  }
  if (Grids == nullptr || NumberOfGrids <= 0 || level < 0 || level >= MAX_DEPTH_OF_HIERARCHY) {
    return false;
  }

  auto &store = RankParticleStore::instance();
  if (!store.is_initialized()) {
    return false;
  }

  const int g_first = RankParticleKernelsAccess::level_first_grid(store, level);
  const int g_end = RankParticleKernelsAccess::level_end_grid(store, level);
  const int num_lvl_grids = g_end - g_first;
  const int lvl_begin = RankParticleKernelsAccess::level_begin(store, level);
  const int lvl_end = RankParticleKernelsAccess::level_end(store, level);
  const int n_lvl = lvl_end - lvl_begin;

  enzo::ScratchScope scratch;
  CflGridWidthPOD *gwidths =
      scratch.alloc_zeroed<CflGridWidthPOD>(static_cast<std::size_t>(std::max(num_lvl_grids, 1)));

  int counted_particles = 0;
  bool uniform_valid = false;
  bool all_uniform = true;
  CflGridWidthPOD uniform_w{};

  // Step 1: Collect proper cell widths (dx * a_exp) per local particle-bearing grid.
  for (int g = 0; g < NumberOfGrids; ++g) {
    if (Grids[g] == nullptr || Grids[g]->GridData == nullptr) {
      continue;
    }
    grid *gd = Grids[g]->GridData;
    if (gd->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    const int np = gd->ReturnNumberOfParticles();
    if (np <= 0) {
      continue;
    }
    if (!gd->IsStoreBackedParticleSlice() || gd->GetStoreGridLevel() != level) {
      return false;
    }
    const int gidx = gd->GetParticleStoreLocalGridIdx();
    if (gidx < g_first || gidx >= g_end) {
      return false;
    }
    const int rank = gd->GetGridRank();
    CflGridWidthPOD w{};
    w.dc0 = static_cast<Real>(gd->GetCellWidthSafe(0) * a_exp);
    w.dc1 = (rank > 1) ? static_cast<Real>(gd->GetCellWidthSafe(1) * a_exp) : Real(1.0);
    w.dc2 = (rank > 2) ? static_cast<Real>(gd->GetCellWidthSafe(2) * a_exp) : Real(1.0);
    w.valid = 1;
    gwidths[gidx - g_first] = w;
    counted_particles += np;

    // Track whether all local particle-bearing grids share identical proper cell widths.
    if (!uniform_valid) {
      uniform_w = w;
      uniform_valid = true;
    } else if (w.dc0 != uniform_w.dc0 || w.dc1 != uniform_w.dc1 || w.dc2 != uniform_w.dc2) {
      all_uniform = false;
    }
  }

  // Step 2: Handle empty levels and transition particle SoA to read-only residency.
  if (counted_particles == 0 || n_lvl <= 0) {
    out_dt_particles = huge_v;
    return true;
  }
  if (counted_particles != n_lvl) {
    all_uniform = false;
  }

  const int ndim = store.rank_ndim();
  const Real tiny_v = static_cast<Real>(tiny_number);
  const bool use_gpu = enzo::target::gpu_active();
  if (use_gpu) {
    store.require_level_on_device(level, enzo::target::AccessMode::kReadOnly);
  } else {
    store.require_level_on_host(level, enzo::target::AccessMode::kReadOnly);
  }

  RankParticleSoAView sv = use_gpu ? store.device_view() : store.host_view();
  const Real *vx = sv.vel[0];
  const Real *vy = (ndim > 1) ? sv.vel[1] : nullptr;
  const Real *vz = (ndim > 2) ? sv.vel[2] : nullptr;
  const int *ptype = sv.type;
  const int *pgidx = sv.local_grid_idx;
  if (vx == nullptr) {
    return true;
  }

  // Step 3: Reduce minimum cell-crossing dt across [lvl_begin, lvl_end), skipping deleted.
  enzo::exec::ExecPolicy pol;
  pol.allow_gpu = use_gpu;
  pol.min_parallel_work = 1024;

  Real dtp = huge_v;
  if (all_uniform && uniform_valid) {
    const Real dc0 = uniform_w.dc0;
    const Real dc1 = uniform_w.dc1;
    const Real dc2 = uniform_w.dc2;
    bool launched_direct = false;
#if defined(ENZO_GPU_GRAPHS)
    if (use_gpu) {
      Real *merge_ptr = (out_merged_mesh_dt != nullptr && merged_mesh_done != nullptr)
                            ? out_merged_mesh_dt
                            : nullptr;
      launched_direct = enzo::sbc::runtime::try_launch_cfl_part_uniform_min_direct(
          vx, vy, vz, ptype, lvl_begin, n_lvl, ndim, kDeletedParticleType, dc0, dc1, dc2, tiny_v,
          huge_v, dtp, merge_ptr);
      if (launched_direct && merge_ptr != nullptr) {
        *merged_mesh_done = true;
      }
    }
#endif
    if (!launched_direct) {
      dtp = enzo::exec::parallel_reduce_min<Real>(n_lvl, huge_v, pol, [=](int i) -> Real {
        const int p = lvl_begin + i;
        if (ptype[p] == kDeletedParticleType) {
          return huge_v;
        }
        const Real vy_v = (ndim > 1 && vy != nullptr) ? vy[p] : Real(0);
        const Real vz_v = (ndim > 2 && vz != nullptr) ? vz[p] : Real(0);
        return particle_cfl_cell_dt(vx[p], vy_v, vz_v, ndim, dc0, dc1, dc2, tiny_v);
      });
    }
  } else {
    // Heterogeneous path: stage CflGridWidthPOD table on device when cell widths differ.
    enzo::staging::StagingPack pack;
    const CflGridWidthPOD *gw_ptr = gwidths;
    if (use_gpu) {
      const std::size_t gw_cnt = static_cast<std::size_t>(std::max(num_lvl_grids, 1));
      const auto s_gw = pack.reserve<CflGridWidthPOD>(gw_cnt);
      pack.allocate();
      pack.copy_in(s_gw, gwidths, gw_cnt);
      pack.upload(level, enzo::target::FieldGroupIndex::kParticles);
      gw_ptr = pack.device_ptr(s_gw);
    }
    dtp = enzo::exec::parallel_reduce_min<Real>(n_lvl, huge_v, pol, [=](int i) -> Real {
      const int p = lvl_begin + i;
      if (ptype[p] == kDeletedParticleType) {
        return huge_v;
      }
      const int rel = pgidx[p] - g_first;
      if (rel < 0 || rel >= num_lvl_grids) {
        return huge_v;
      }
      const CflGridWidthPOD w = gw_ptr[rel];
      if (!w.valid) {
        return huge_v;
      }
      const Real vy_v = (ndim > 1 && vy != nullptr) ? vy[p] : Real(0);
      const Real vz_v = (ndim > 2 && vz != nullptr) ? vz[p] : Real(0);
      return particle_cfl_cell_dt(vx[p], vy_v, vz_v, ndim, w.dc0, w.dc1, w.dc2, tiny_v);
    });
  }

  if (dtp < huge_v) {
    dtp *= ParticleCourantSafetyNumber;
  }
  out_dt_particles = dtp;
  return true;
}

}  // namespace enzo::particles

namespace enzo::graph {

bool get_cached_dep_part_level([[maybe_unused]] int level, [[maybe_unused]] int num_grids,
                               [[maybe_unused]] const grid *first_grid, DepPartCacheSnap &out,
                               [[maybe_unused]] HierarchyEntry *const *grids) noexcept {
  out = DepPartCacheSnap{};
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (level < 0 || num_grids <= 0 || first_grid == nullptr) {
    return false;
  }
  auto &store = enzo::particles::RankParticleStore::instance();
  if (!store.is_initialized()) {
    return false;
  }
  const int dev = enzo::target::target_device();
  const std::uint64_t cur_gen = enzo::device_pool::level_epoch_cache_generation(level);
  const std::uint64_t fg_id = first_grid->GetGridInstanceID();
  const std::uint64_t h_ep = GetHierarchySiblingEpoch();
  const std::uint64_t l_ep = store.grid_topology_epoch();
  const int active_slots =
      enzo::device_pool::vram_cache_max_slots(enzo::particles::kDepPartCacheSlots);
  auto check_gmfp = [&](const enzo::particles::DepPartLevelCache &c) noexcept -> bool {
    if (static_cast<int>(c.tg_grids.size()) != num_grids ||
        static_cast<int>(c.d_gmfp.size()) != num_grids) {
      return false;
    }
    for (int gi = 0; gi < num_grids; ++gi) {
      grid *g = c.tg_grids[static_cast<std::size_t>(gi)];
      if (g == nullptr || g->GetGridInstanceID() != c.tg_grid_ids[static_cast<std::size_t>(gi)] ||
          !g->GetDeviceState().is_device_valid(enzo::target::FieldGroupIndex::kGravMassParticles) ||
          g->GetDeviceGravitatingMassFieldParticles() != c.d_gmfp[static_cast<std::size_t>(gi)]) {
        return false;
      }
    }
    return true;
  };
  auto fill_out = [&](const enzo::particles::DepPartLevelCache &c) noexcept {
    const int p_beg = enzo::particles::RankParticleKernelsAccess::level_begin(store, level);
    const int p_end = store.num_particles();
    out.valid = true;
    out.d_zd = c.d_zd;
    out.d_ztoffs = c.d_ztoffs;
    out.n_zero_descs = c.n_zero_descs;
    out.zero_total_tiles = c.zero_total_tiles;
    out.d_sd = static_cast<enzo::part_dev::DepSourceGridDescPOD *>(c.d_sd_slab);
    out.g_first = c.g_first;
    out.num_src_grids = std::max(0, c.g_total - c.g_first);
    out.p_begin = p_beg;
    out.n_dep_particles = std::max(0, p_end - p_beg);
  };

  int stale_slot = -1;
  for (int si = 0; si < active_slots; ++si) {
    const auto &c = enzo::particles::g_dep_part_cache[si];
    if (c.valid && c.dev == dev && c.cache_gen == cur_gen && c.level == level &&
        c.start_grid == 0 && c.end_grid == num_grids && c.first_grid == first_grid &&
        c.first_grid_id == fg_id && c.dep_mode == ParticleSubgridDepositMode &&
        c.smooth_radius == DepositPositionsParticleSmoothRadius) {
      if (c.hier_epoch == h_ep && c.layout_epoch == l_ep) {
        if (!check_gmfp(c)) {
          continue;
        }
        fill_out(c);
        return true;
      }
      if (stale_slot < 0 && grids != nullptr) {
        stale_slot = si;
      }
    }
  }

  // Lightweight live refresh when `level` itself did NOT rebuild (GMFP slabs & zeroing
  // descriptors are intact), and only a finer child level (> level) rebuilt.
  if (stale_slot >= 0 && grids != nullptr && EnabledActiveParticlesCount == 0) {
    auto &c = enzo::particles::g_dep_part_cache[stale_slot];
    if (check_gmfp(c)) {
      const int g_first =
          enzo::particles::RankParticleKernelsAccess::level_first_grid(store, level);
      const int g_total = store.num_local_grids();
      const int num_src_grids = std::max(0, g_total - g_first);
      std::vector<enzo::part_dev::DepSourceGridDescPOD> h_new(
          static_cast<std::size_t>(std::max(num_src_grids, 1)));
      for (auto &sd : h_new) {
        sd.d_field = nullptr;
      }
      std::vector<enzo::particles::DepActiveSrcEntry> new_act;
      new_act.reserve(static_cast<std::size_t>(num_src_grids));
      bool refresh_ok = true;
      std::vector<HierarchyEntry *> stack;
      stack.reserve(128);
      auto reg_src = [&](grid *src, grid *tg) noexcept {
        if (src == nullptr || src->ReturnProcessorNumber() != MyProcessorNumber) {
          return;
        }
        if (src->ReturnNumberOfParticles() > 0 && !src->IsStoreBackedParticleSlice()) {
          refresh_ok = false;
          return;
        }
        if (!src->IsStoreBackedParticleSlice()) {
          return;
        }
        const int sgidx = src->GetParticleStoreLocalGridIdx();
        const int rel = sgidx - g_first;
        if (rel < 0 || rel >= num_src_grids) {
          return;
        }
        const int rank = src->GetGridRank();
        const FLOAT cell_size = tg->GetCellWidthSafe(0);
        if (cell_size <= FLOAT(0) ||
            DepositPositionsParticleSmoothRadius > static_cast<Real>(cell_size)) {
          refresh_ok = false;
          return;
        }
        const FLOAT cloud_size =
            (ParticleSubgridDepositMode == CIC_DEPOSIT) ? cell_size : src->GetCellWidthSafe(0);
        Real mass_factor = Real(1.0);
        if (src != tg) {
          for (int d = 0; d < rank; ++d) {
            const FLOAT tg_cw = tg->GetCellWidthSafe(d);
            if (tg_cw > FLOAT(0)) {
              mass_factor *= static_cast<Real>(src->GetCellWidthSafe(d) / tg_cw);
            }
          }
        }
        const int gmf_dim[3] = {tg->ReturnGravitatingMassFieldParticlesDimension(0),
                                tg->ReturnGravitatingMassFieldParticlesDimension(1),
                                tg->ReturnGravitatingMassFieldParticlesDimension(2)};
        const FLOAT gmf_left[3] = {tg->ReturnGravitatingMassFieldParticlesLeftEdge(0),
                                   tg->ReturnGravitatingMassFieldParticlesLeftEdge(1),
                                   tg->ReturnGravitatingMassFieldParticlesLeftEdge(2)};
        const bool use_ngp =
            (ParticleSubgridDepositMode == NGP_DEPOSIT && cell_size > FLOAT(1.5) * cloud_size);
        h_new[static_cast<std::size_t>(rel)].d_field = tg->GetDeviceGravitatingMassFieldParticles();
        h_new[static_cast<std::size_t>(rel)].dp =
            enzo::cic::make_deposit_params(rank, gmf_dim, gmf_left, cell_size, cloud_size,
                                           Real(0.0), mass_factor, false, Real(0.0), use_ngp);
        new_act.push_back(enzo::particles::DepActiveSrcEntry{rel, src, tg});
      };
      for (int g1 = 0; refresh_ok && g1 < num_grids; ++g1) {
        if (grids[g1] == nullptr || grids[g1]->GridData == nullptr ||
            grids[g1]->GridData != c.tg_grids[static_cast<std::size_t>(g1)]) {
          refresh_ok = false;
          break;
        }
        grid *tg = grids[g1]->GridData;
        reg_src(tg, tg);
        stack.clear();
        if (grids[g1]->NextGridNextLevel != nullptr) {
          stack.push_back(grids[g1]->NextGridNextLevel);
        }
        while (refresh_ok && !stack.empty()) {
          HierarchyEntry *cur = stack.back();
          stack.pop_back();
          if (cur == nullptr || cur->GridData == nullptr) {
            continue;
          }
          reg_src(cur->GridData, tg);
          if (cur->NextGridThisLevel != nullptr) {
            stack.push_back(cur->NextGridThisLevel);
          }
          if (cur->NextGridNextLevel != nullptr) {
            stack.push_back(cur->NextGridNextLevel);
          }
        }
      }
      if (refresh_ok) {
        const std::size_t sd_bytes =
            static_cast<std::size_t>(num_src_grids) * sizeof(enzo::part_dev::DepSourceGridDescPOD);
        if (sd_bytes > 0u) {
          if (c.d_sd_slab == nullptr || c.sd_slab_bytes < sd_bytes) {
            if (c.d_sd_slab != nullptr) {
              enzo::device_pool::free_device_slab(c.d_sd_slab, c.sd_slab_bytes);
              c.d_sd_slab = nullptr;
              c.sd_slab_bytes = 0;
            }
            c.d_sd_slab = enzo::device_pool::alloc_device_slab(sd_bytes);
            if (c.d_sd_slab == nullptr) {
              return false;
            }
            c.sd_slab_bytes = sd_bytes;
          }
          c.h_descs.assign(h_new.begin(), h_new.begin() + num_src_grids);
          GpuGraphBackend *be = active_backend();
          if (enzo::target::unified_memory_compiled()) {
            std::memcpy(c.d_sd_slab, c.h_descs.data(), sd_bytes);
          } else if (be == nullptr || !be->is_available() ||
                     !be->memcpy_h2d_async(c.d_sd_slab, c.h_descs.data(), sd_bytes)) {
            enzo::device_pool::memcpy_h2d(c.d_sd_slab, c.h_descs.data(), sd_bytes, level,
                                          enzo::target::FieldGroupIndex::kGravMassParticles);
          }
        } else {
          c.h_descs.clear();
        }
        c.active_entries = std::move(new_act);
        c.hier_epoch = h_ep;
        c.layout_epoch = l_ep;
        c.g_first = g_first;
        c.g_total = g_total;
        c.last_use = ++enzo::particles::g_dep_part_lru;
        fill_out(c);
        return true;
      }
    }
  }
  return false;
#endif
}

}  // namespace enzo::graph
