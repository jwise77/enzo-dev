/***********************************************************************
/
/  LEVEL-WIDE MONTE CARLO TRACER ADVECTION & SUBCYCLED AMR BOUNDARIES
/
/  PURPOSE:
/    Executes per-level Monte Carlo tracer advection (CPU OpenMP and
/    OpenMP target GPU offload), intra-level sibling & periodic/outflow
/    /reflecting boundary handoff, and subcycled coarse-fine AMR
/    inflow/outflow transfers via HierarchyAABBIndex + SparseExchangeNBX.
/
************************************************************************/

#include "preincludes.h"

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <map>
#include <utility>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "EnzoDevicePool.h"
#include "EnzoExec.h"
#include "EnzoFormat.h"
#include "EnzoMpiTags.h"
#include "EnzoOpenMP.h"
#include "EnzoScratchPool.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "mctp/MCTracerKernels.h"
#include "mctp/RankMCTracerStore.h"
#include "mpi/EnzoMpiSparseNBX.h"
#include "particles/HierarchyAABBIndex.h"

namespace enzo::mctp {

namespace {

// Extracts padded/active grid dimensions and code-unit box bounds/cell widths from `g`,
// normalizing unused axes `>= gm.rank` to singleton unit spans. Host-only read.
MCAdvectGridGeomPOD make_advect_geom(grid *g, Coord left_out[3], Coord right_out[3],
                                     Coord dx_out[3]) {
  MCAdvectGridGeomPOD gm{};
  int dims_raw[MAX_DIMENSION] = {1, 1, 1};
  Coord l_raw[MAX_DIMENSION] = {Coord(0), Coord(0), Coord(0)};
  Coord r_raw[MAX_DIMENSION] = {Coord(1), Coord(1), Coord(1)};
  g->ReturnGridInfo(&gm.rank, dims_raw, l_raw, r_raw);
  gm.total_size = 1;
  for (int d = 0; d < 3; ++d) {
    if (d < gm.rank) {
      gm.dims[d] = dims_raw[d];
      gm.start[d] = g->GetGridStartIndex(d);
      gm.end[d] = g->GetGridEndIndex(d);
      const int act = gm.end[d] - gm.start[d] + 1;
      left_out[d] = l_raw[d];
      right_out[d] = r_raw[d];
      dx_out[d] = (act > 0) ? ((r_raw[d] - l_raw[d]) / static_cast<Coord>(act)) : Coord(1);
    } else {
      gm.dims[d] = 1;
      gm.start[d] = 0;
      gm.end[d] = 0;
      left_out[d] = Coord(0);
      right_out[d] = Coord(1);
      dx_out[d] = Coord(1);
    }
    gm.total_size *= gm.dims[d];
  }
  return gm;
}

// Inverts a flat `(k * ny + j) * nx + i` padded grid cell index into `(i, j, k)`.
inline void unpack_ijk(const MCAdvectGridGeomPOD &gm, int cell, int &i, int &j, int &k) noexcept {
  const int nx = gm.dims[0];
  const int ny = gm.dims[1];
  const int q = cell / nx;
  i = cell - q * nx;
  k = q / ny;
  j = q - k * ny;
}

inline int pack_ijk(const MCAdvectGridGeomPOD &gm, int i, int j, int k) noexcept {
  return (k * gm.dims[1] + j) * gm.dims[0] + i;
}

// Computes code-unit cell-center coordinates `out[0..2]` for padded indices `(i, j, k)`.
inline void cell_center(const MCAdvectGridGeomPOD &gm, const Coord left[3], const Coord dx[3],
                        int i, int j, int k, Coord out[3]) noexcept {
  const int ijk[3] = {i, j, k};
  for (int d = 0; d < 3; ++d) {
    out[d] = (d < gm.rank)
                 ? (left[d] +
                    (static_cast<Coord>(ijk[d] - gm.start[d]) + static_cast<Coord>(0.5)) * dx[d])
                 : Coord(0);
  }
}

// Maps code-unit position `pos` to the nearest clamped active-region flat cell index on `gm`.
inline int resolve_active_cell(const MCAdvectGridGeomPOD &gm, const Coord left[3],
                               const Coord dx[3], const Coord pos[3]) noexcept {
  int ijk[3] = {0, 0, 0};
  for (int d = 0; d < gm.rank && d < 3; ++d) {
    const int act = gm.end[d] - gm.start[d] + 1;
    int ai = static_cast<int>(std::floor(static_cast<double>((pos[d] - left[d]) / dx[d])));
    ai = std::clamp(ai, 0, std::max(0, act - 1));
    ijk[d] = gm.start[d] + ai;
  }
  return pack_ijk(gm, ijk[0], ijk[1], ijk[2]);
}

// Wraps `pt` across periodic domain boundaries into `wrapped_pt_out` [code length] and tests
// containment against `HierarchyAABBIndex` leaves on `level`. Sets `leaf_idx_out` to the
// matching leaf index (or -1 if uncovered). Reuses `cand_scratch` to avoid heap allocations.
bool point_covered_on_level(const enzo::particles::HierarchyAABBIndex &aabb, int level,
                            const Coord pt[3], int &leaf_idx_out, Coord wrapped_pt_out[3],
                            const TopGridData *meta, std::vector<int> &cand_scratch) {
  for (int d = 0; d < 3; ++d) {
    wrapped_pt_out[d] = pt[d];
  }
  const int ndim = (meta != nullptr) ? meta->TopGridRank : aabb.rank_ndim();
  for (int d = 0; d < ndim && d < 3; ++d) {
    const Coord dom_w = DomainRightEdge[d] - DomainLeftEdge[d];
    const bool is_per = (meta != nullptr && meta->LeftFaceBoundaryCondition[d] == periodic &&
                         meta->RightFaceBoundaryCondition[d] == periodic);
    if (is_per && dom_w > Coord(0)) {
      while (wrapped_pt_out[d] < DomainLeftEdge[d]) {
        wrapped_pt_out[d] += dom_w;
      }
      while (wrapped_pt_out[d] >= DomainRightEdge[d]) {
        wrapped_pt_out[d] -= dom_w;
      }
    }
  }

  leaf_idx_out = -1;
  if (level < 0 || level >= MAX_DEPTH_OF_HIERARCHY || aabb.num_grids_on_level(level) <= 0) {
    return false;
  }
  cand_scratch.clear();
  const Coord r_eps = static_cast<Coord>(1.0e-6) * aabb.level_cell_width(level);
  aabb.query_overlapping_grids(level, wrapped_pt_out, r_eps, /*include_ghost_reach=*/false,
                               cand_scratch);
  if (cand_scratch.empty()) {
    return false;
  }
  const auto &leaves = aabb.level_leaves(level);
  for (int li : cand_scratch) {
    const auto &lf = leaves[static_cast<std::size_t>(li)];
    bool inside = true;
    for (int d = 0; d < ndim && d < 3; ++d) {
      if (wrapped_pt_out[d] < lf.left_edge[d] || wrapped_pt_out[d] >= lf.right_edge[d]) {
        inside = false;
        break;
      }
    }
    if (inside) {
      leaf_idx_out = li;
      return true;
    }
  }
  return false;
}

// Marks coarse cells covered by `level + 1` (`under_mask[c] = 1`) and coarse-fine faces
// (`cf_face_mask[c]` bit `2*d + side` = 1 when neighbor in direction `(d, side)` is covered
// by `level + 1`).
void build_coarse_fine_masks(const MCAdvectGridGeomPOD &gm, const Coord left[3], const Coord dx[3],
                             int level, const TopGridData *meta,
                             const enzo::particles::HierarchyAABBIndex &aabb,
                             std::uint8_t *under_mask, std::uint8_t *cf_face_mask) {
  std::memset(under_mask, 0, static_cast<std::size_t>(gm.total_size));
  std::memset(cf_face_mask, 0, static_cast<std::size_t>(gm.total_size));
  if (level + 1 >= MAX_DEPTH_OF_HIERARCHY || aabb.num_grids_on_level(level + 1) <= 0) {
    return;
  }

  // First mark all cells (including 1st ghost ring!) of `gm` whose center lies inside any
  // level + 1 subgrid, handling periodic wraps and cross-grid SUBlings uniformly.
  std::vector<int> cand_scratch;
  const int i_lo = std::max(0, gm.start[0] - 1);
  const int i_hi = std::min(gm.dims[0] - 1, gm.end[0] + 1);
  const int j_lo = (gm.rank >= 2) ? std::max(0, gm.start[1] - 1) : 0;
  const int j_hi = (gm.rank >= 2) ? std::min(gm.dims[1] - 1, gm.end[1] + 1) : 0;
  const int k_lo = (gm.rank >= 3) ? std::max(0, gm.start[2] - 1) : 0;
  const int k_hi = (gm.rank >= 3) ? std::min(gm.dims[2] - 1, gm.end[2] + 1) : 0;

  for (int k = k_lo; k <= k_hi; ++k) {
    for (int j = j_lo; j <= j_hi; ++j) {
      for (int i = i_lo; i <= i_hi; ++i) {
        Coord pt[3], wpt[3];
        cell_center(gm, left, dx, i, j, k, pt);
        int dummy_li = -1;
        if (point_covered_on_level(aabb, level + 1, pt, dummy_li, wpt, meta, cand_scratch)) {
          under_mask[pack_ijk(gm, i, j, k)] = 1u;
        }
      }
    }
  }

  // Encode 6-bit coarse-fine face mask (`2*d + side`) for uncovered active cells bordering
  // any level + 1 neighbor; cells already covered by level + 1 receive `0x3Fu`.
  const int strides[3] = {1, gm.dims[0], gm.dims[0] * gm.dims[1]};
  for (int k = gm.start[2]; k <= gm.end[2]; ++k) {
    for (int j = gm.start[1]; j <= gm.end[1]; ++j) {
      for (int i = gm.start[0]; i <= gm.end[0]; ++i) {
        const int c = pack_ijk(gm, i, j, k);
        if (under_mask[c] != 0u) {
          cf_face_mask[c] = 0x3Fu;
          continue;
        }
        std::uint8_t bits = 0u;
        for (int d = 0; d < gm.rank && d < 3; ++d) {
          if (gm.end[d] <= gm.start[d]) {
            continue;
          }
          if (under_mask[c - strides[d]] != 0u) {
            bits = static_cast<std::uint8_t>(bits | (1u << (2 * d)));
          }
          if (under_mask[c + strides[d]] != 0u) {
            bits = static_cast<std::uint8_t>(bits | (1u << (2 * d + 1)));
          }
        }
        cf_face_mask[c] = bits;
      }
    }
  }
}

// Advances `kGasCell` tracers on one grid via `mctp_advect_cell_jump` using counter-based PRNG
// `(seed, uid, cycle, level)`, skipping tracers already exchanged or staged from finer levels.
// Uses OpenMP target GPU offload (`device_pool` slabs, `thread_limit(256)`) when `gpu_active()`
// and `n >= 2048` with valid device pointers; otherwise runs host OpenMP (`n >= 1024`) or serial.
void advect_grid_tracers_single_source(const MCAdvectGridGeomPOD &gm, GridMCTracerBucket &b,
                                       std::uint64_t seed, int cycle, int level,
                                       const Real *h_old_dens, const Real *h_mf0, const Real *h_mf1,
                                       const Real *h_mf2, const std::uint8_t *h_cf_mask,
                                       [[maybe_unused]] const Real *d_old_dens,
                                       [[maybe_unused]] const Real *d_mf0,
                                       [[maybe_unused]] const Real *d_mf1,
                                       [[maybe_unused]] const Real *d_mf2) {
  const std::size_t n = b.size();
  if (n == 0) {
    return;
  }

  std::int32_t *cells = b.cell_idx.data();
  const PINT *uids = b.unique_id.data();
  std::int32_t *exch_cnt = b.exchange_count.data();
  const std::uint8_t *ctype = b.carrier_type.data();
  std::uint8_t *flgs = b.flags.data();

  // GPU offload path: stage SoA arrays in `device_pool` slabs for grids with >= 2048 tracers.
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active() && n >= 2048 && d_old_dens != nullptr) {
    const int dev = enzo::target::target_device();
    const std::size_t gsz = static_cast<std::size_t>(gm.total_size);
    std::uint8_t *d_cf = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(gsz));
    enzo::device_pool::memcpy_h2d(d_cf, h_cf_mask, gsz, level);

    const std::size_t bytes_i32 = n * sizeof(std::int32_t);
    const std::size_t bytes_u8 = n * sizeof(std::uint8_t);
    const std::size_t bytes_uid = n * sizeof(PINT);
    std::int32_t *d_cells =
        static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(bytes_i32));
    std::int32_t *d_exch =
        static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(bytes_i32));
    PINT *d_uids = static_cast<PINT *>(enzo::device_pool::alloc_device_slab(bytes_uid));
    std::uint8_t *d_ct =
        static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(bytes_u8));
    std::uint8_t *d_fl =
        static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(bytes_u8));

    enzo::device_pool::memcpy_h2d(d_cells, cells, bytes_i32, level);
    enzo::device_pool::memcpy_h2d(d_exch, exch_cnt, bytes_i32, level);
    enzo::device_pool::memcpy_h2d(d_uids, uids, bytes_uid, level);
    enzo::device_pool::memcpy_h2d(d_ct, ctype, bytes_u8, level);
    enzo::device_pool::memcpy_h2d(d_fl, flgs, bytes_u8, level);

    // Launch single-source jump kernel per tracer; update cell, count, and exchange bit in place.
    enzo::exec::detail::invoke_pre_omp_offload_hook();
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_old_dens, d_mf0, d_mf1, d_mf2, d_cf, d_cells, d_exch, d_uids, d_ct, d_fl)
    for (std::size_t t = 0; t < n; ++t) {
      if (d_ct[t] != static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
        continue;
      }
      if ((d_fl[t] & (kMCFlagExchangedThisStep | kMCFlagStagedFromFiner)) != 0u) {
        continue;
      }
      const MCAdvectJumpResult jr = mctp_advect_cell_jump(
          gm, d_cells[t], d_uids[t], seed, cycle, level, d_old_dens, d_mf0, d_mf1, d_mf2, d_cf);
      if (jr.moved != 0u) {
        d_cells[t] = jr.new_cell;
        d_exch[t] += 1;
        d_fl[t] = static_cast<std::uint8_t>(d_fl[t] | kMCFlagExchangedThisStep);
      }
    }

    // Pull mutated SoA arrays back to host and release device slabs in reverse LIFO order.
    enzo::device_pool::memcpy_d2h(cells, d_cells, bytes_i32, level);
    enzo::device_pool::memcpy_d2h(exch_cnt, d_exch, bytes_i32, level);
    enzo::device_pool::memcpy_d2h(flgs, d_fl, bytes_u8, level);

    enzo::device_pool::free_device_slab(d_fl, bytes_u8);
    enzo::device_pool::free_device_slab(d_ct, bytes_u8);
    enzo::device_pool::free_device_slab(d_uids, bytes_uid);
    enzo::device_pool::free_device_slab(d_exch, bytes_i32);
    enzo::device_pool::free_device_slab(d_cells, bytes_i32);
    enzo::device_pool::free_device_slab(d_cf, gsz);
    return;
  }
#endif

  // Host OpenMP/serial path executes the identical single-source `mctp_advect_cell_jump` kernel.
#ifdef _OPENMP
  const bool run_omp = (!omp_in_parallel()) && (omp_get_max_threads() > 1) && (n >= 1024);
#pragma omp parallel for if (run_omp) schedule(static)
#endif
  for (std::size_t t = 0; t < n; ++t) {
    if (ctype[t] != static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
      continue;
    }
    if ((flgs[t] & (kMCFlagExchangedThisStep | kMCFlagStagedFromFiner)) != 0u) {
      continue;
    }
    const MCAdvectJumpResult jr = mctp_advect_cell_jump(gm, cells[t], uids[t], seed, cycle, level,
                                                        h_old_dens, h_mf0, h_mf1, h_mf2, h_cf_mask);
    if (jr.moved != 0u) {
      cells[t] = jr.new_cell;
      exch_cnt[t] += 1;
      flgs[t] = static_cast<std::uint8_t>(flgs[t] | kMCFlagExchangedThisStep);
    }
  }
}

}  // namespace

// Executes level-wide Monte Carlo tracer advection (Genel et al. 2013), sibling and
// fine-to-coarse boundary handoffs, and subcycled coarse-to-fine inflow transfers on `level`.
//
// Governing Discretization:
// - Intra-grid 6-face jumps consume `OldBaryonField[DensNum]` and directional mass fluxes
//   `h_mf[d]` [code density delta]; coarse-fine masked faces are skipped so covered faces are
//   advanced exclusively on the fine level.
// - Post-coarse-pass remaining mass `M_tilde_C = max(0, rem_rho * cell_vol)` [code mass] tracks
//   unmasked coarse mass available for subcycled fine inflow pulls of `delta_mass = drho_in * dV`.
//   Coarse tracers transfer probabilistically against `max(sum_dm, rem_m)` so outflows never
//   overdraw the coarse cell mass budget.
//
// Algorithm Steps:
//   Step 1: Build `HierarchyAABBIndex` over `[level-1, level+1]` and gather level/parent grids.
//   Step 2: Build CF masks, capture `coarse_remaining_mass`, advect locally, classify ghost
//           exits (escape, reflect, sibling, or level-1 staging), and scan fine inflow faces.
//   Step 3: Exchange sibling and fine-to-coarse exits via `SparseExchangeNBXCollect`.
//   Step 4: Exchange `CoarseInflowRequestPOD`, sort deterministically, sample coarse tracers via
//           `kMCStreamCoarseInflow`, return replies via NBX, and sync remote grid counts.
//
// MPI / OpenMP / GPU Residency & Invariants:
// - `OldBaryons` and fluxes are read on host (mirrored to device only for `n >= 2048` GPU offload).
// - Per-grid masks use thread-local `enzo::ScratchScope`.
// - Sorting inflow requests by `(coarse_grid, coarse_cell, fine_grid, fine_cell)` keeps draws
//   deterministic across MPI rank decompositions.
int AdvectLevelMCTracers(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
                         [[maybe_unused]] ExternalBoundary *Exterior, int level, int cycle) {
  auto &store = RankMCTracerStore::instance();
  if (!store.is_active() || LevelArray == nullptr || LevelArray[level] == nullptr) {
    return SUCCESS;
  }

  // Step 1: Ensure AABB covers adjacent levels and collect level / parent grid pointer lists.
  auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
  const int min_aabb_lvl = std::max(0, level - 1);
  const int max_aabb_lvl = std::min(MAX_DEPTH_OF_HIERARCHY - 1, level + 1);
  aabb.ensure_built(LevelArray, min_aabb_lvl, max_aabb_lvl);

  const bool has_finer = (level + 1 < MAX_DEPTH_OF_HIERARCHY && LevelArray[level + 1] != nullptr);
  const std::uint64_t seed64 = static_cast<std::uint64_t>(MCTracerParams.RandomSeed);
  const int num_attrs = store.num_attrs();

  std::vector<grid *> level_grids;
  for (LevelHierarchyEntry *tmp = LevelArray[level]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
    level_grids.push_back(tmp->GridData);
  }
  std::vector<grid *> parent_level_grids;
  if (level > 0) {
    for (LevelHierarchyEntry *tmp = LevelArray[level - 1]; tmp != nullptr;
         tmp = tmp->NextGridThisLevel) {
      parent_level_grids.push_back(tmp->GridData);
    }
  }

  std::map<int, std::vector<MCTracerWirePOD>> boundary_sends;
  std::vector<MCTracerWirePOD> boundary_local;
  std::map<int, std::vector<CoarseInflowRequestPOD>> inflow_req_sends;
  std::vector<CoarseInflowRequestPOD> inflow_req_local;
  std::vector<int> cand_scratch;

  // -------------------------------------------------------------------------
  // Step 2 (Phase 1): Intra-grid 6-face advection + coarse remaining-mass capture +
  //                   ghost-zone exit classification + fine uncovered outer-face inflow scan.
  // -------------------------------------------------------------------------
  for (std::size_t g_ord = 0; g_ord < level_grids.size(); ++g_ord) {
    grid *g = level_grids[g_ord];
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber ||
        g->ReturnNumberOfBaryonFields() == 0) {
      continue;
    }

    Coord g_left[3], g_right[3], g_dx[3];
    const MCAdvectGridGeomPOD gm = make_advect_geom(g, g_left, g_right, g_dx);
    double cell_vol = 1.0;
    for (int d = 0; d < gm.rank && d < 3; ++d) {
      cell_vol *= static_cast<double>(g_dx[d]);
    }

    int DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
    if (g->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
      return FAIL;
    }

    // Ensure OldBaryonField[DensNum] and directional mass fluxes are available on host
    // (and on device when GPU target path is used).
    g->RequireOnHost(enzo::target::kOldBaryons, enzo::target::AccessMode::kReadOnly);
    const Real *h_old_dens = g->AccessOldBaryonField(DensNum);
    const Real *h_mf[3] = {
        (gm.rank >= 1) ? store.require_grid_mass_flux_on_host(g, 0) : nullptr,
        (gm.rank >= 2) ? store.require_grid_mass_flux_on_host(g, 1) : nullptr,
        (gm.rank >= 3) ? store.require_grid_mass_flux_on_host(g, 2) : nullptr,
    };
    if (h_old_dens == nullptr) {
      continue;
    }

    enzo::ScratchScope mask_scratch;
    std::uint8_t *under_mask =
        mask_scratch.alloc<std::uint8_t>(static_cast<std::size_t>(gm.total_size));
    std::uint8_t *cf_face_mask =
        mask_scratch.alloc<std::uint8_t>(static_cast<std::size_t>(gm.total_size));
    build_coarse_fine_masks(gm, g_left, g_dx, level, MetaData, aabb, under_mask, cf_face_mask);

    GridMCTracerBucket &bucket = store.get_or_create_bucket(g);

    // Record post-coarse-pass remaining mass M_tilde_C [code mass] for subcycled fine inflow pulls.
    if (has_finer) {
      bucket.coarse_remaining_mass.assign(static_cast<std::size_t>(gm.total_size),
                                          static_cast<Real>(0));
      const int strides[3] = {1, gm.dims[0], gm.dims[0] * gm.dims[1]};
      for (int k = gm.start[2]; k <= gm.end[2]; ++k) {
        for (int j = gm.start[1]; j <= gm.end[1]; ++j) {
          for (int i = gm.start[0]; i <= gm.end[0]; ++i) {
            const int c = pack_ijk(gm, i, j, k);
            if (under_mask[c] != 0u) {
              continue;
            }
            const std::uint8_t cfb = cf_face_mask[c];
            Real rem_rho = h_old_dens[c];
            for (int d = 0; d < gm.rank && d < 3; ++d) {
              if (gm.end[d] <= gm.start[d] || h_mf[d] == nullptr) {
                continue;
              }
              if ((cfb & static_cast<std::uint8_t>(1u << (2 * d))) == 0u &&
                  h_mf[d][c] < static_cast<Real>(0)) {
                rem_rho += h_mf[d][c];
              }
              if ((cfb & static_cast<std::uint8_t>(1u << (2 * d + 1))) == 0u &&
                  h_mf[d][c + strides[d]] > static_cast<Real>(0)) {
                rem_rho -= h_mf[d][c + strides[d]];
              }
            }
            bucket.coarse_remaining_mass[static_cast<std::size_t>(c)] =
                static_cast<Real>(std::max(0.0, static_cast<double>(rem_rho) * cell_vol));
          }
        }
      }
    } else {
      bucket.coarse_remaining_mass.clear();
    }

    // Mirror old density and mass fluxes to device only above the GPU launch threshold.
    if (!bucket.empty()) {
      const Real *d_old_dens = nullptr;
      const Real *d_mf[3] = {nullptr, nullptr, nullptr};
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
      if (enzo::target::gpu_active() && bucket.size() >= 2048) {
        g->RequireOnDevice(enzo::target::kOldBaryons, enzo::target::AccessMode::kReadOnly);
        const Real *d_ob_slab = g->GetDeviceOldBaryonSlab();
        if (d_ob_slab != nullptr) {
          d_old_dens = d_ob_slab + static_cast<std::size_t>(DensNum) *
                                       static_cast<std::size_t>(g->GetOldBaryonFieldStride());
          for (int d = 0; d < gm.rank && d < 3; ++d) {
            d_mf[d] = store.require_grid_mass_flux_on_device(g, d);
          }
        }
      }
#endif
      advect_grid_tracers_single_source(gm, bucket, seed64, cycle, level, h_old_dens, h_mf[0],
                                        h_mf[1], h_mf[2], cf_face_mask, d_old_dens, d_mf[0],
                                        d_mf[1], d_mf[2]);

      // Update active cell-center positions and route any ghost-zone exits.
      std::size_t idx = 0;
      while (idx < bucket.size()) {
        if (bucket.carrier_type[idx] != static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
          ++idx;
          continue;
        }
        const int c = bucket.cell_idx[idx];
        int ci = 0, cj = 0, ck = 0;
        unpack_ijk(gm, c, ci, cj, ck);
        const bool in_active = (ci >= gm.start[0] && ci <= gm.end[0]) &&
                               (gm.rank < 2 || (cj >= gm.start[1] && cj <= gm.end[1])) &&
                               (gm.rank < 3 || (ck >= gm.start[2] && ck <= gm.end[2]));
        if (in_active) {
          Coord cpos[3];
          cell_center(gm, g_left, g_dx, ci, cj, ck, cpos);
          for (int d = 0; d < 3; ++d) {
            bucket.pos[d][idx] = cpos[d];
          }
          ++idx;
          continue;
        }

        // Tracer jumped into a ghost cell: classify destination (sibling, domain BC, or level-1).
        Coord ghost_pos[3], wrapped_pos[3];
        cell_center(gm, g_left, g_dx, ci, cj, ck, ghost_pos);

        // Check non-periodic domain exterior exit first.
        bool domain_escaped = false;
        bool domain_reflected = false;
        int refl_ijk[3] = {ci, cj, ck};
        for (int d = 0; d < gm.rank && d < 3; ++d) {
          if (ghost_pos[d] < DomainLeftEdge[d]) {
            const boundary_type bc =
                (MetaData != nullptr) ? MetaData->LeftFaceBoundaryCondition[d] : periodic;
            if (bc == reflecting) {
              refl_ijk[d] = gm.start[d];
              domain_reflected = true;
            } else if (bc != periodic) {
              domain_escaped = true;
            }
          } else if (ghost_pos[d] >= DomainRightEdge[d]) {
            const boundary_type bc =
                (MetaData != nullptr) ? MetaData->RightFaceBoundaryCondition[d] : periodic;
            if (bc == reflecting) {
              refl_ijk[d] = gm.end[d];
              domain_reflected = true;
            } else if (bc != periodic) {
              domain_escaped = true;
            }
          }
        }

        // Retire escaped tracers at open boundaries or reflect into the boundary active cell.
        if (domain_escaped) {
          bucket.erase_swap(idx, num_attrs);
          store.add_escaped(1);
          continue;
        }
        if (domain_reflected) {
          const int rc = pack_ijk(gm, refl_ijk[0], refl_ijk[1], refl_ijk[2]);
          bucket.cell_idx[idx] = rc;
          Coord rpos[3];
          cell_center(gm, g_left, g_dx, refl_ijk[0], refl_ijk[1], refl_ijk[2], rpos);
          for (int d = 0; d < 3; ++d) {
            bucket.pos[d][idx] = rpos[d];
          }
          ++idx;
          continue;
        }

        // Look up periodic-wrapped sibling on `level` and queue wire transfer if covered.
        int sib_li = -1;
        if (point_covered_on_level(aabb, level, ghost_pos, sib_li, wrapped_pos, MetaData,
                                   cand_scratch)) {
          const auto &slf = aabb.level_leaves(level)[static_cast<std::size_t>(sib_li)];
          MCTracerWirePOD w = bucket.extract_wire(idx, num_attrs);
          for (int d = 0; d < 3; ++d) {
            w.pos[d] = wrapped_pos[d];
          }
          w.dst_level = level;
          w.dst_grid_order_idx = slf.level_order_idx;
          w.dst_cell_idx = -1;
          w.old_level = static_cast<std::int16_t>(level);
          w.flags = static_cast<std::uint8_t>(w.flags | kMCFlagExchangedThisStep);
          if (slf.owner_proc == MyProcessorNumber) {
            boundary_local.push_back(w);
          } else {
            boundary_sends[slf.owner_proc].push_back(w);
          }
          bucket.erase_swap(idx, num_attrs);
          continue;
        }

        // Uncovered fine ghost cell on level > 0 -> coarse leaf cell on level - 1!
        if (level > 0) {
          int par_li = -1;
          if (point_covered_on_level(aabb, level - 1, ghost_pos, par_li, wrapped_pos, MetaData,
                                     cand_scratch)) {
            const auto &plf = aabb.level_leaves(level - 1)[static_cast<std::size_t>(par_li)];
            MCTracerWirePOD w = bucket.extract_wire(idx, num_attrs);
            for (int d = 0; d < 3; ++d) {
              w.pos[d] = wrapped_pos[d];
            }
            w.dst_level = level - 1;
            w.dst_grid_order_idx = plf.level_order_idx;
            w.dst_cell_idx = -1;
            w.old_level = static_cast<std::int16_t>(level - 1);
            w.flags = static_cast<std::uint8_t>(kMCFlagStagedFromFiner);
            if (plf.owner_proc == MyProcessorNumber) {
              boundary_local.push_back(w);
            } else {
              boundary_sends[plf.owner_proc].push_back(w);
            }
            bucket.erase_swap(idx, num_attrs);
            continue;
          }
        }

        // Defensive clamp if numerical boundary tolerance hit no sibling.
        const int clamped = resolve_active_cell(gm, g_left, g_dx, ghost_pos);
        bucket.cell_idx[idx] = clamped;
        int fi = 0, fj = 0, fk = 0;
        unpack_ijk(gm, clamped, fi, fj, fk);
        Coord fpos[3];
        cell_center(gm, g_left, g_dx, fi, fj, fk, fpos);
        for (int d = 0; d < 3; ++d) {
          bucket.pos[d][idx] = fpos[d];
        }
        ++idx;
      }
    }

    // Subcycled Coarse -> Fine inflow scan on uncovered outer faces of `level > 0` grids.
    if (level > 0) {
      const auto &par_leaves = aabb.level_leaves(level - 1);
      for (int d = 0; d < gm.rank && d < 3; ++d) {
        if (gm.end[d] <= gm.start[d] || h_mf[d] == nullptr) {
          continue;
        }
        const int t1 = (d + 1) % 3;
        const int t2 = (d + 2) % 3;
        const int s_t1 = (t1 < gm.rank) ? gm.start[t1] : 0;
        const int e_t1 = (t1 < gm.rank) ? gm.end[t1] : 0;
        const int s_t2 = (t2 < gm.rank) ? gm.start[t2] : 0;
        const int e_t2 = (t2 < gm.rank) ? gm.end[t2] : 0;

        for (int side = 0; side < 2; ++side) {
          const int act_coord = (side == 0) ? gm.start[d] : gm.end[d];
          const int gh_coord = (side == 0) ? (gm.start[d] - 1) : (gm.end[d] + 1);
          const int face_coord = (side == 0) ? gm.start[d] : (gm.end[d] + 1);

          for (int c2 = s_t2; c2 <= e_t2; ++c2) {
            for (int c1 = s_t1; c1 <= e_t1; ++c1) {
              int f_ijk[3] = {0, 0, 0};
              f_ijk[d] = face_coord;
              f_ijk[t1] = c1;
              f_ijk[t2] = c2;
              const Real df_val = h_mf[d][pack_ijk(gm, f_ijk[0], f_ijk[1], f_ijk[2])];
              // Inflow into fine grid across left face (df > 0) or right face (df < 0).
              const Real drho_in = (side == 0) ? df_val : (-df_val);
              if (!(drho_in > static_cast<Real>(0))) {
                continue;
              }

              int gh_ijk[3] = {0, 0, 0};
              gh_ijk[d] = gh_coord;
              gh_ijk[t1] = c1;
              gh_ijk[t2] = c2;
              Coord gh_pos[3], w_gh_pos[3];
              cell_center(gm, g_left, g_dx, gh_ijk[0], gh_ijk[1], gh_ijk[2], gh_pos);

              // Skip if exterior to non-periodic domain.
              bool outside_nonper = false;
              for (int a = 0; a < gm.rank && a < 3; ++a) {
                if (gh_pos[a] < DomainLeftEdge[a] &&
                    (MetaData == nullptr || MetaData->LeftFaceBoundaryCondition[a] != periodic)) {
                  outside_nonper = true;
                } else if (gh_pos[a] >= DomainRightEdge[a] &&
                           (MetaData == nullptr ||
                            MetaData->RightFaceBoundaryCondition[a] != periodic)) {
                  outside_nonper = true;
                }
              }
              if (outside_nonper) {
                continue;
              }

              // Skip if covered by another level sibling grid (fine-fine interface).
              int sib_li = -1;
              if (point_covered_on_level(aabb, level, gh_pos, sib_li, w_gh_pos, MetaData,
                                         cand_scratch)) {
                continue;
              }

              // Genuine coarse-fine interface: locate coarse cell C on level - 1.
              int par_li = -1;
              if (!point_covered_on_level(aabb, level - 1, gh_pos, par_li, w_gh_pos, MetaData,
                                          cand_scratch)) {
                continue;
              }
              const auto &plf = par_leaves[static_cast<std::size_t>(par_li)];
              int pc_ijk[3] = {0, 0, 0};
              for (int a = 0; a < gm.rank && a < 3; ++a) {
                const int p_act = plf.end_index[a] - plf.start_index[a] + 1;
                int pai = static_cast<int>(
                    std::floor(static_cast<double>((w_gh_pos[a] - plf.left_edge[a]) / plf.dx[a])));
                pai = std::clamp(pai, 0, std::max(0, p_act - 1));
                pc_ijk[a] = plf.start_index[a] + pai;
              }
              const int p_cidx = (pc_ijk[2] * plf.dims[1] + pc_ijk[1]) * plf.dims[0] + pc_ijk[0];

              int act_ijk[3] = {0, 0, 0};
              act_ijk[d] = act_coord;
              act_ijk[t1] = c1;
              act_ijk[t2] = c2;
              const int f_cidx = pack_ijk(gm, act_ijk[0], act_ijk[1], act_ijk[2]);

              // Emit coarse-to-fine inflow mass request in code mass units (`drho_in * cell_vol`).
              CoarseInflowRequestPOD req{};
              req.coarse_grid_order_idx = plf.level_order_idx;
              req.coarse_cell_idx = p_cidx;
              req.fine_rank = MyProcessorNumber;
              req.fine_grid_order_idx = static_cast<std::int32_t>(g_ord);
              req.fine_cell_idx = f_cidx;
              req.fine_level = level;
              cell_center(gm, g_left, g_dx, act_ijk[0], act_ijk[1], act_ijk[2],
                          req.fine_cell_center);
              req.delta_mass = static_cast<Real>(static_cast<double>(drho_in) * cell_vol);

              if (plf.owner_proc == MyProcessorNumber) {
                inflow_req_local.push_back(req);
              } else {
                inflow_req_sends[plf.owner_proc].push_back(req);
              }
            }
          }
        }
      }
    }
  }

  // -------------------------------------------------------------------------
  // Step 3 (Phase 2): Deliver sibling & fine->coarse boundary exits via SparseExchangeNBX.
  // -------------------------------------------------------------------------
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    enzo::mpi::SparseExchangeNBXCollect<MCTracerWirePOD>(
        boundary_sends, enzo::mpi::Tag::kShareMCTracersNbx, MPI_COMM_WORLD, boundary_local);
  }
#endif

  for (MCTracerWirePOD &w : boundary_local) {
    grid *dg = (w.dst_level == level)
                   ? level_grids[static_cast<std::size_t>(w.dst_grid_order_idx)]
                   : parent_level_grids[static_cast<std::size_t>(w.dst_grid_order_idx)];
    Coord d_left[3], d_right[3], d_dx[3];
    const MCAdvectGridGeomPOD dgm = make_advect_geom(dg, d_left, d_right, d_dx);
    w.dst_cell_idx = resolve_active_cell(dgm, d_left, d_dx, w.pos);
    int fi = 0, fj = 0, fk = 0;
    unpack_ijk(dgm, w.dst_cell_idx, fi, fj, fk);
    cell_center(dgm, d_left, d_dx, fi, fj, fk, w.pos);
    store.get_or_create_bucket(dg).append_wire(w, num_attrs);
  }

  // -------------------------------------------------------------------------
  // Step 4 (Phase 3): Subcycled Coarse -> Fine inflow draws against coarse_remaining_mass.
  // -------------------------------------------------------------------------
  if (level > 0) {
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      enzo::mpi::SparseExchangeNBXCollect<CoarseInflowRequestPOD>(
          inflow_req_sends, enzo::mpi::Tag::kMCTracerCoarseInflowReqNbx, MPI_COMM_WORLD,
          inflow_req_local);
    }
#endif

    std::map<int, std::vector<MCTracerWirePOD>> inflow_rep_sends;
    std::vector<MCTracerWirePOD> inflow_rep_local;

    if (!inflow_req_local.empty()) {
      // Group requests deterministically by (coarse_grid_order_idx, coarse_cell_idx,
      // fine_grid_order_idx, fine_cell_idx).
      std::sort(inflow_req_local.begin(), inflow_req_local.end(),
                [](const CoarseInflowRequestPOD &a, const CoarseInflowRequestPOD &b) {
                  if (a.coarse_grid_order_idx != b.coarse_grid_order_idx) {
                    return a.coarse_grid_order_idx < b.coarse_grid_order_idx;
                  }
                  if (a.coarse_cell_idx != b.coarse_cell_idx) {
                    return a.coarse_cell_idx < b.coarse_cell_idx;
                  }
                  if (a.fine_grid_order_idx != b.fine_grid_order_idx) {
                    return a.fine_grid_order_idx < b.fine_grid_order_idx;
                  }
                  return a.fine_cell_idx < b.fine_cell_idx;
                });

      std::size_t g_beg = 0;
      while (g_beg < inflow_req_local.size()) {
        const int cg_ord = inflow_req_local[g_beg].coarse_grid_order_idx;
        std::size_t g_end = g_beg + 1;
        while (g_end < inflow_req_local.size() &&
               inflow_req_local[g_end].coarse_grid_order_idx == cg_ord) {
          ++g_end;
        }
        grid *cg = parent_level_grids[static_cast<std::size_t>(cg_ord)];
        GridMCTracerBucket *cb = store.find_bucket(cg);
        if (cb != nullptr && !cb->coarse_remaining_mass.empty()) {
          // Map unique coarse cells requested on `cg` to compact group IDs.
          struct CellReqGroup {
            int coarse_cell;
            std::size_t req_begin;
            std::size_t req_end;
            Real sum_dm;
            Real denom;
          };
          std::vector<CellReqGroup> groups;
          std::unordered_map<int, std::size_t> cell_to_grp;
          std::size_t c_beg = g_beg;
          while (c_beg < g_end) {
            const int cc = inflow_req_local[c_beg].coarse_cell_idx;
            std::size_t c_end = c_beg + 1;
            Real dm_sum = inflow_req_local[c_beg].delta_mass;
            while (c_end < g_end && inflow_req_local[c_end].coarse_cell_idx == cc) {
              dm_sum += inflow_req_local[c_end].delta_mass;
              ++c_end;
            }
            // Cap remaining cell mass after reserving total requested inflow across fine faces.
            const Real rem_m =
                (cc >= 0 && static_cast<std::size_t>(cc) < cb->coarse_remaining_mass.size())
                    ? cb->coarse_remaining_mass[static_cast<std::size_t>(cc)]
                    : static_cast<Real>(0);
            if (rem_m > static_cast<Real>(0) && dm_sum > static_cast<Real>(0)) {
              CellReqGroup grp{};
              grp.coarse_cell = cc;
              grp.req_begin = c_beg;
              grp.req_end = c_end;
              grp.sum_dm = dm_sum;
              grp.denom = (dm_sum > rem_m) ? dm_sum : rem_m;
              cell_to_grp[cc] = groups.size();
              groups.push_back(grp);
              cb->coarse_remaining_mass[static_cast<std::size_t>(cc)] =
                  (rem_m > dm_sum) ? (rem_m - dm_sum) : static_cast<Real>(0);
            }
            c_beg = c_end;
          }

          // Draw eligible coarse tracers via `u * max(sum_dm, rem_m)` on `kMCStreamCoarseInflow`.
          if (!groups.empty() && !cb->empty()) {
            std::size_t tidx = 0;
            while (tidx < cb->size()) {
              if (cb->carrier_type[tidx] !=
                      static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell) ||
                  (cb->flags[tidx] & (kMCFlagExchangedThisStep | kMCFlagStagedFromFiner)) != 0u) {
                ++tidx;
                continue;
              }
              auto it = cell_to_grp.find(cb->cell_idx[tidx]);
              if (it == cell_to_grp.end()) {
                ++tidx;
                continue;
              }
              const CellReqGroup &grp = groups[it->second];
              const Real u =
                  mctp_uniform01(seed64, cb->unique_id[tidx], cycle, level, kMCStreamCoarseInflow);
              const Real thresh = u * grp.denom;
              if (thresh >= grp.sum_dm) {
                ++tidx;
                continue;
              }
              Real accum = static_cast<Real>(0);
              std::size_t picked = grp.req_end - 1;
              for (std::size_t r = grp.req_begin; r < grp.req_end; ++r) {
                accum += inflow_req_local[r].delta_mass;
                if (thresh < accum) {
                  picked = r;
                  break;
                }
              }
              // Build wire reply for chosen fine cell, bump exchange count, and swap-erase.
              const CoarseInflowRequestPOD &creq = inflow_req_local[picked];
              MCTracerWirePOD w = cb->extract_wire(tidx, num_attrs);
              for (int d = 0; d < 3; ++d) {
                w.pos[d] = creq.fine_cell_center[d];
              }
              w.exchange_count += 1;
              w.dst_level = creq.fine_level;
              w.dst_grid_order_idx = creq.fine_grid_order_idx;
              w.dst_cell_idx = creq.fine_cell_idx;
              w.old_level = static_cast<std::int16_t>(creq.fine_level);
              w.flags = kMCFlagExchangedThisStep;
              if (creq.fine_rank == MyProcessorNumber) {
                inflow_rep_local.push_back(w);
              } else {
                inflow_rep_sends[creq.fine_rank].push_back(w);
              }
              cb->erase_swap(tidx, num_attrs);
            }
          }
        }
        g_beg = g_end;
      }
    }

    // Collect remote coarse-to-fine inflow replies via NBX and append to fine buckets.
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      enzo::mpi::SparseExchangeNBXCollect<MCTracerWirePOD>(
          inflow_rep_sends, enzo::mpi::Tag::kMCTracerCoarseInflowRepNbx, MPI_COMM_WORLD,
          inflow_rep_local);
    }
#endif

    for (const MCTracerWirePOD &w : inflow_rep_local) {
      grid *fg = level_grids[static_cast<std::size_t>(w.dst_grid_order_idx)];
      store.get_or_create_bucket(fg).append_wire(w, num_attrs);
    }
  }

  return store.sync_remote_grid_counts(LevelArray, std::max(0, level - 1));
}

// Clears temporary `coarse_remaining_mass` buffers and per-step exchange/staging flags on all
// local grids of `level`, then updates thermodynamic history attributes and synchronizes remote
// tracer counts across MPI ranks.
int FinalizeLevelMCTracers(LevelHierarchyEntry *LevelArray[], int level) {
  auto &store = RankMCTracerStore::instance();
  if (!store.is_active() || LevelArray == nullptr || LevelArray[level] == nullptr) {
    return SUCCESS;
  }

  for (LevelHierarchyEntry *tmp = LevelArray[level]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
    grid *g = tmp->GridData;
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    GridMCTracerBucket *b = store.find_bucket(g);
    if (b == nullptr) {
      continue;
    }
    b->coarse_remaining_mass.clear();
    for (std::uint8_t &fl : b->flags) {
      fl = static_cast<std::uint8_t>(fl & ~(kMCFlagExchangedThisStep | kMCFlagStagedFromFiner));
    }
  }

  if (store.update_level_thermodynamic_history(LevelArray, level) == FAIL) {
    return FAIL;
  }
  return store.sync_remote_grid_counts(LevelArray, level);
}

}  // namespace enzo::mctp
