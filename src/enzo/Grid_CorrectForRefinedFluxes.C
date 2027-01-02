/***********************************************************************
/
/  GRID CLASS (CORRECT SOLUTION GIVEN ORIGINAL AND REFINED FLUXES)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Robert Harkness
/  date:       January, 2003
/        Include extra fields beyond Metallicity!
/  modified2:  David Collins & Rick Wagner
/  date:       May, 2005
/        Include flux correction for outside grids.
/              Re-instated CorrectBoundaryFlux code.
/  modified2: David Collins, 2005
/              Updated algebra so Cosmological Expansion is also
/              conservative.  This fix also came with fixes to euler.src and
/              Grid_GetProjectedBoundaryFluxes.C, so make sure you get those.
/
/  PURPOSE:    Ensures conservation of stuff.
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// Given both the original and refined fluxes for a subgrid in the current
//   grid, correct the solution in the cells just outside the solution to
//   reflect the new fluxes (which are determined from the solution of
//   the subgrid).
//   Note that if the subgrid is on the boundary of the current grid, we
//     do not correct the values but instead replace the boundary fluxes
//     for the current time step (BoundaryFluxesThisTimeStep).
//   Also note that subgrids sharing a face with This Grid, but not proper subgrids,
//   also need to be taken into account.

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <stdio.h>
#include <algorithm>
#include <cstring>
#include <cstdint>
#include <unordered_map>
#include <utility>
#include <vector>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoEOS.h"
#include "EnzoExec.h"
#include "EnzoLevelPipeline.h"
#include "EnzoOpenMP.h"
#include "EnzoMpiTags.h"
#include "EnzoTarget.h"
#include "graph/UfgDeviceKernels.h"
#include "graph/HfLevelCacheSnapshots.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/SbcGraphRuntime.h"
#endif
#include "LevelAdjacencyCache.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiGpuIpcP2P.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"

/* function prototypes */

int MakeFieldConservative(field_type field);

namespace {

using enzo::ufg::eval_ufg_potential_work_delta;
using enzo::ufg::FluxCorrectMeta;
using enzo::ufg::sync_ufg_dual_energy_cell;
using enzo::ufg::ufg_pack_flux_item;
using enzo::ufg::ufg_project_flux;
using enzo::ufg::UfgBfTask;
using enzo::ufg::UfgCellTask;
using enzo::ufg::UfgFluxPackTask;
using enzo::ufg::UfgWaveScalarParams;

struct UfgPotInfo {
  const Real *d_pot = nullptr;
  int pdim[3] = {1, 1, 1};
  int poff[3] = {0, 0, 0};
};

// Queries parent PotentialField residency and GMF index mapping for Mullen+21 coarse-face
// gravitational potential-work refluxing (RK + SelfGravity + RadiativeCooling == 0 only).
inline UfgPotInfo query_ufg_potential(grid *parent, bool on_device) {
  UfgPotInfo info{};
  if (parent == nullptr ||
      !(enzo::hydro::is_rk(HydroMethod) ||
        enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method)) ||
      HighOrderParams.conservative_grav_energy == 0 || SelfGravity == 0 || RadiativeCooling != 0 ||
      parent->ReturnGravitatingMassFieldCellSize() <= FLOAT(0.0)) {
    return info;
  }
  const bool has_pot =
      (parent->GetPotentialFieldHost() != nullptr || parent->GetDevicePotentialField() != nullptr);
  if (!has_pot) {
    return info;
  }
  const int rank = parent->GetGridRank();
  for (int d = 0; d < rank; ++d) {
    info.pdim[d] = parent->ReturnGravitatingMassFieldDimension(d);
    info.poff[d] = enzo::nint(
        (parent->GetCellLeftEdgeOrigin(d) - parent->ReturnGravitatingMassFieldLeftEdge(d)) /
        parent->GetCellWidth(d, 0));
    if (info.pdim[d] <= 0 || parent->GetGridStartIndex(d) + info.poff[d] - 1 < 0 ||
        parent->GetGridEndIndex(d) + info.poff[d] + 1 >= info.pdim[d]) {
      return UfgPotInfo{};
    }
  }
  if (on_device) {
    parent->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
    info.d_pot = parent->GetDevicePotentialField();
  } else {
    if (enzo::target::gpu_active()) {
      parent->RequireOnHost(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
    }
    info.d_pot = parent->GetPotentialFieldHost();
  }
  return info;
}

// Computes left/right boundary-flux global index extents for `child` without
// requiring `child->BoundaryFluxes` to be allocated on non-owning ranks.
inline void compute_child_flux_global_indices(grid *child, int rank,
                                              std::int64_t lstart[MAX_DIMENSION][MAX_DIMENSION],
                                              std::int64_t lend[MAX_DIMENSION][MAX_DIMENSION],
                                              std::int64_t rstart[MAX_DIMENSION][MAX_DIMENSION],
                                              std::int64_t rend[MAX_DIMENSION][MAX_DIMENSION]) {
  for (int dim = 0; dim < rank; ++dim) {
    const std::int64_t s = enzo::nint<std::int64_t>(
        (child->GetGridLeftEdge(dim) - DomainLeftEdge[dim]) / child->GetCellWidth(dim, 0));
    const std::int64_t e =
        enzo::max(enzo::nint<std::int64_t>((child->GetGridRightEdge(dim) - DomainLeftEdge[dim]) /
                                           child->GetCellWidth(dim, 0)) -
                      1,
                  s);
    for (int j = 0; j < rank; ++j) {
      lstart[j][dim] = s;
      lend[j][dim] = e;
      rstart[j][dim] = s;
      rend[j][dim] = e;
    }
    lend[dim][dim] = lstart[dim][dim];
    rstart[dim][dim] = rend[dim][dim];
  }
}

// Associative LRU persistent VRAM epoch cache for rank-local UFG refluxing: skips host
// pair geometry, 12-bucket conflict-free wave scheduling, and prefix-offset building across
// substeps (and skips H2D completely whenever pooled flux slab addresses repeat).
struct UfgFluxLevelCache {
  bool valid = false;
  bool in_use = false;
  int dev = -1;
  int level = -1;
  int ref_rank = 0;
  int ref_nbf = 0;
  int hydro_method = 0;
  int rad_cool = 0;
  int flux_corr = 0;
  int corr_pbf = 0;
  int ref_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  std::uint64_t cache_gen = 0;
  std::uint64_t child_cache_gen = 0;
  std::uint64_t child_sib_ep = 0;
  std::uint64_t lru_tick = 0;
  void *d_slab = nullptr;
  std::size_t slab_bytes = 0;
  std::size_t off_meta = 0;
  std::size_t off_bft = 0;
  std::size_t off_bfo = 0;
  std::size_t off_ct = 0;
  std::size_t off_co = 0;
  std::int32_t total_bf_tiles = 0;
  std::int64_t total_cell_tiles = 0;
  std::vector<grid *> parents;
  std::vector<std::uint64_t> parent_ids;
  std::vector<int> parent_dims;
  std::vector<FLOAT> parent_le;
  std::vector<grid *> pair_parents;
  std::vector<grid *> pair_children;
  std::vector<std::uint64_t> pair_parent_ids;
  std::vector<std::uint64_t> pair_child_ids;
  std::vector<int> pair_child_dims;
  std::vector<FLOAT> pair_child_le;
  std::vector<std::uint8_t> pair_is_subling;
  std::vector<UfgBfTask> h_bf_tasks;
  std::vector<int> bf_pair_idx;
  std::vector<UfgCellTask> h_cell_tasks;
  std::vector<int> cell_pair_idx;
  std::vector<int> wave_t_beg;
  std::vector<int> wave_t_end;
  std::vector<std::size_t> wave_off_beg;
  std::vector<std::int32_t> wave_tiles;
};

constexpr int kUfgCacheSlots = 32;
static UfgFluxLevelCache g_ufg_cache[kUfgCacheSlots];
static std::uint64_t g_ufg_lru_clock = 0;
static bool g_ufg_evictor_registered = false;

void ensure_ufg_cache_evictor_registered() {
  if (!g_ufg_evictor_registered) {
    g_ufg_evictor_registered = true;
    enzo::device_pool::register_vram_cache_evictor([]() noexcept {
      for (int k = 0; k < kUfgCacheSlots; ++k) {
        UfgFluxLevelCache &c = g_ufg_cache[k];
        if (c.in_use) {
          continue;
        }
        if (c.d_slab != nullptr) {
          enzo::device_pool::free_device_slab(c.d_slab, c.slab_bytes);
          c.d_slab = nullptr;
          c.slab_bytes = 0;
        }
        c.valid = false;
      }
    });
    enzo::device_pool::register_vram_cache_level_evictor([](int min_level) noexcept {
      for (int k = 0; k < kUfgCacheSlots; ++k) {
        UfgFluxLevelCache &c = g_ufg_cache[k];
        if (c.in_use) {
          continue;
        }
        if (c.level >= min_level || c.level + 1 >= min_level || c.level < 0) {
          if (c.d_slab != nullptr) {
            enzo::device_pool::free_device_slab(c.d_slab, c.slab_bytes);
            c.d_slab = nullptr;
            c.slab_bytes = 0;
          }
          c.valid = false;
        }
      }
    });
  }
}

struct UfgPairEntry {
  grid *parent = nullptr;
  grid *child = nullptr;
  fluxes *child_flux = nullptr;
  fluxes *init_flux = nullptr;
  fluxes *bf_flux = nullptr;
  const Real *remote_flux_dev = nullptr;
  std::size_t remote_dim_off[MAX_DIMENSION] = {0, 0, 0};
  std::size_t remote_face[MAX_DIMENSION] = {0, 0, 0};
  int remote_pdims[MAX_DIMENSION][3] = {{1, 1, 1}, {1, 1, 1}, {1, 1, 1}};
  int parent_idx = 0;
  bool is_subling = false;
};

// Purpose & pipeline role:
//   Shared GPU execution engine for level-batched conservative AMR refluxing,
//   invoked both for rank-local pairs (UpdateFromFinerGridsFluxLevelDevice) and
//   pre-downsampled cross-rank pairs (UpdateFromFinerGridsFluxLevelDeviceAllRanks).
//
// Physics & Discretization (Berger & Colella 1989):
//   Projects local child BoundaryFluxes on the fly via ufg_project_flux (or reads
//   pre-downsampled remote_flux_dev slabs with rx=ry=rz=1, dArea=1) and applies
//   sgn * (init_v - ref_v), with sgn = +1 when (side == 0) != is_subling and
//   ref_side swapped (1 - side) for SUBlings. Matches single-grid field ordering,
//   conservative rho0/rho1 scaling, FluxCorrection == 1 mass-fraction scaling,
//   min_color flooring, 0..fi positivity rollback, and DualEnergyFormalism restore.
//
// Algorithm steps (matching inline markers):
//   Step 1: Ensure device residency for touched parents and flux slabs.
//   Step 2: Build one shared FluxCorrectMeta table from EnzoChemicalRegistry.
//   Step 3: Construct UfgBfTask boundary-flux tasks and 12 bucketed UfgCellTask
//           lists ((is_subling ? 6 : 0) + dim * 2 + side) with 3D target boxes.
//   Step 4: Coalesce disjoint per-parent boxes into minimal race-free GPU waves
//           (or keep O(N) 12-bucket order when max_ct_per_parent > 128) and build
//           kUfgTile = 64 tile prefix offsets.
//   Step 5: Upload via StagingPack, run boundary-flux replacement and wave-ordered
//           cell refluxing kernels, and mark RT/H2I fields dirty under TRANSFER.
//
// Residency & invariants:
//   All touched parent grids and init_flux/bf_flux slabs reside on the calling
//   rank (no MPI collectives). Overlapping parent target boxes are placed in
//   strictly increasing waves matching canonical bucket order 0..11.
bool execute_ufg_flux_pairs_device(const std::vector<UfgPairEntry> &pairs,
                                   const std::vector<grid *> &touched_parents, int ref_rank,
                                   int ref_nbf, const int ref_ft[MAX_NUMBER_OF_BARYON_FIELDS],
                                   int DensNum, int GENum, int Vel1Num, int Vel2Num, int Vel3Num,
                                   int TENum, int B1Num, int B2Num, int B3Num,
                                   TopGridData *MetaData, int level = 0) {
  if (pairs.empty() || ref_nbf <= 0) {
    return true;
  }

  // Step 1: Ensure device residency for parents, optional potentials, and flux slabs.
  static thread_local std::vector<UfgPotInfo> parent_pots;
  parent_pots.resize(touched_parents.size());
  const UfgPotInfo *const parent_pots_ptr = parent_pots.data();
  for (std::size_t pi = 0; pi < touched_parents.size(); ++pi) {
    touched_parents[pi]->RequireOnDevice(enzo::target::kBaryons,
                                         enzo::target::AccessMode::kReadWrite);
    parent_pots[pi] = query_ufg_potential(touched_parents[pi], true);
  }
  bool all_local_pairs = true;
  for (const UfgPairEntry &pe : pairs) {
    if (pe.remote_flux_dev == nullptr) {
      if (pe.child_flux == nullptr) {
        return false;
      }
      RequireFluxesOnDevice(pe.child_flux, ref_rank, ref_nbf, enzo::target::AccessMode::kReadOnly);
      if (pe.child_flux->FluxDeviceSlab == nullptr) {
        return false;
      }
    } else {
      all_local_pairs = false;
    }
    RequireFluxesOnDevice(pe.init_flux, ref_rank, ref_nbf, enzo::target::AccessMode::kReadOnly);
    if (pe.bf_flux != nullptr) {
      RequireFluxesOnDevice(pe.bf_flux, ref_rank, ref_nbf, enzo::target::AccessMode::kReadWrite);
    }
    if (pe.init_flux->FluxDeviceSlab == nullptr) {
      return false;
    }
  }

  // Single-source GPU launcher for Pass 0 (BF) + race-free cell waves (shared by cache & miss).
  constexpr std::int32_t kUfgTile = 64;
  auto launch_ufg_gpu_passes =
      [&](const FluxCorrectMeta *d_meta, const UfgBfTask *d_bft, const std::int32_t *d_bfo,
          const UfgCellTask *d_ct, const std::int32_t *d_co, std::size_t n_bf_tasks,
          std::int32_t total_bf_tiles, std::size_t n_waves, const std::vector<int> &wave_t_beg,
          const std::vector<int> &wave_t_end, const std::vector<std::size_t> &wave_off_beg,
          const std::vector<std::int32_t> &wave_tiles) {
        UfgWaveScalarParams sp{};
        sp.dual_e = (DualEnergyFormalism == TRUE) ? 1 : 0;
        sp.use_mhd = (enzo::hydro::is_mhd(HydroMethod) != 0) ? 1 : 0;
        sp.rank = ref_rank;
        sp.dens_f = DensNum;
        sp.ge_f = GENum;
        sp.te_f = TENum;
        sp.v1_f = Vel1Num;
        sp.v2_f = Vel2Num;
        sp.v3_f = Vel3Num;
        sp.b1_f = B1Num;
        sp.b2_f = B2Num;
        sp.b3_f = B3Num;
        sp.tiny_v = static_cast<Real>(tiny_number);
        sp.min_col = enzo::chem::passive_scalar_floor(sp.tiny_v);
        sp.de_eta1 = static_cast<Real>(DualEnergyFormalismEta1);
        sp.eos_p = touched_parents.empty()
                       ? enzo::eos::make_params_at_time(EOSType, FLOAT(0.0))
                       : enzo::eos::make_params_at_time(EOSType, touched_parents[0]->ReturnTime());

#if defined(ENZO_GPU_GRAPHS)
        if (enzo::sbc::runtime::try_launch_ufg_flux_direct(
                d_meta, d_bft, d_bfo, d_ct, d_co, n_bf_tasks, total_bf_tiles, n_waves,
                wave_t_beg.empty() ? nullptr : wave_t_beg.data(),
                wave_t_end.empty() ? nullptr : wave_t_end.data(),
                wave_off_beg.empty() ? nullptr : wave_off_beg.data(),
                wave_tiles.empty() ? nullptr : wave_tiles.data(), sp)) {
          return;
        }
#endif

        // Pass 0: Replace parent BoundaryFluxesThisTimeStep on coincident parent boundaries.
        if (total_bf_tiles > 0) {
          enzo::batch::for_each_tile_offsets_batch<kUfgTile>(
              d_bfo, n_bf_tasks, total_bf_tiles, [=](std::int32_t ti, std::int32_t fpos) {
                enzo::ufg::ufg_bf_pass_item(d_meta, d_bft, ti, fpos);
              });
        }

        // Execute each race-free wave sequentially via kUfgTile = 64 tiled batch dispatch.
        for (std::size_t w = 0; w < n_waves; ++w) {
          const std::int32_t ntiles = wave_tiles[w];
          if (ntiles <= 0) {
            continue;
          }
          const std::size_t n_seg = static_cast<std::size_t>(wave_t_end[w] - wave_t_beg[w]);
          const std::int32_t *d_co_b = d_co + wave_off_beg[w];
          const UfgCellTask *d_ct_b = d_ct + wave_t_beg[w];
          enzo::batch::for_each_tile_offsets_batch<kUfgTile>(
              d_co_b, n_seg, ntiles, [=](std::int32_t ti, std::int32_t fpos) {
                enzo::ufg::ufg_cell_wave_item(d_meta, d_ct_b, ti, fpos, sp);
              });
        }
      };

  ensure_ufg_cache_evictor_registered();

  const int dev = enzo::target::target_device();
  const std::uint64_t cur_cache_gen = enzo::device_pool::level_epoch_cache_generation(level);
  const std::uint64_t cur_child_gen =
      (level + 1 < MAX_DEPTH_OF_HIERARCHY)
          ? enzo::device_pool::level_epoch_cache_generation(level + 1)
          : 0u;
  const std::uint64_t cur_child_sib =
      (level + 1 < MAX_DEPTH_OF_HIERARCHY) ? GetLevelSiblingEpoch(level + 1) : 0u;
  const int active_slots = enzo::device_pool::vram_cache_max_slots(kUfgCacheSlots);
  const bool cache_eligible = all_local_pairs && !pairs.empty() && !touched_parents.empty();
  if (cache_eligible) {
    const std::size_t npairs = pairs.size();
    const std::size_t nparents = touched_parents.size();
    grid *const first_p = pairs[0].parent;
    grid *const first_c = pairs[0].child;
    const std::uint64_t first_p_id = first_p->GetGridInstanceID();
    const std::uint64_t first_c_id = first_c->GetGridInstanceID();
    int hit_slot = -1;
    for (int k = 0; k < active_slots; ++k) {
      const UfgFluxLevelCache &cand = g_ufg_cache[k];
      if (cand.valid && cand.dev == dev && cand.level == level && cand.cache_gen == cur_cache_gen &&
          cand.pair_parents.size() == npairs && cand.parents.size() == nparents &&
          cand.ref_rank == ref_rank && cand.ref_nbf == ref_nbf &&
          cand.hydro_method == HydroMethod && cand.rad_cool == RadiativeCooling &&
          cand.flux_corr == FluxCorrection && cand.corr_pbf == CorrectParentBoundaryFlux &&
          cand.pair_parents[0] == first_p && cand.pair_children[0] == first_c &&
          cand.pair_parent_ids[0] == first_p_id && cand.pair_child_ids[0] == first_c_id) {
        hit_slot = k;
        break;
      }
    }
    if (hit_slot >= 0) {
      UfgFluxLevelCache &c = g_ufg_cache[hit_slot];
      enzo::device_pool::ScopedCacheSlotPin ufg_pin(c.in_use);
      bool topo_hit =
          c.valid && (c.d_slab != nullptr) &&
          (std::memcmp(c.ref_ft, ref_ft, static_cast<std::size_t>(ref_nbf) * sizeof(int)) == 0);
      if (topo_hit) {
        int topo_ok = 1;
#ifdef _OPENMP
#pragma omp parallel for if (nparents >= 512u) schedule(static) reduction(& : topo_ok)
#endif
        for (std::size_t pi = 0; pi < nparents; ++pi) {
          if (!topo_ok) {
            continue;
          }
          grid *p = touched_parents[pi];
          if (p != c.parents[pi] || p->GetGridInstanceID() != c.parent_ids[pi] ||
              p->GetGridDimension(0) != c.parent_dims[pi * 3u + 0u] ||
              p->GetGridDimension(1) != c.parent_dims[pi * 3u + 1u] ||
              p->GetGridDimension(2) != c.parent_dims[pi * 3u + 2u] ||
              p->GetGridLeftEdge(0) != c.parent_le[pi * 3u + 0u] ||
              p->GetGridLeftEdge(1) != c.parent_le[pi * 3u + 1u] ||
              p->GetGridLeftEdge(2) != c.parent_le[pi * 3u + 2u]) {
            topo_ok = 0;
          }
        }
        topo_hit = (topo_ok != 0);
      }
      if (topo_hit) {
        int topo_ok = 1;
#ifdef _OPENMP
#pragma omp parallel for if (npairs >= 512u) schedule(static) reduction(& : topo_ok)
#endif
        for (std::size_t i = 0; i < npairs; ++i) {
          if (!topo_ok) {
            continue;
          }
          const UfgPairEntry &pe = pairs[i];
          if (pe.parent != c.pair_parents[i] || pe.child != c.pair_children[i] ||
              pe.parent->GetGridInstanceID() != c.pair_parent_ids[i] ||
              pe.child->GetGridInstanceID() != c.pair_child_ids[i] ||
              static_cast<std::uint8_t>(pe.is_subling ? 1 : 0) != c.pair_is_subling[i] ||
              pe.child->GetGridDimension(0) != c.pair_child_dims[i * 3u + 0u] ||
              pe.child->GetGridDimension(1) != c.pair_child_dims[i * 3u + 1u] ||
              pe.child->GetGridDimension(2) != c.pair_child_dims[i * 3u + 2u] ||
              pe.child->GetGridLeftEdge(0) != c.pair_child_le[i * 3u + 0u] ||
              pe.child->GetGridLeftEdge(1) != c.pair_child_le[i * 3u + 1u] ||
              pe.child->GetGridLeftEdge(2) != c.pair_child_le[i * 3u + 2u]) {
            topo_ok = 0;
          }
        }
        topo_hit = (topo_ok != 0);
      }
      if (topo_hit) {
        c.lru_tick = ++g_ufg_lru_clock;
        if (c.total_bf_tiles > 0 || c.total_cell_tiles > 0) {
          int bf_dirty_cnt = 0;
          const std::size_t n_bf_hit = c.h_bf_tasks.size();
#ifdef _OPENMP
#pragma omp parallel for if (n_bf_hit >= 512u) schedule(static) reduction(| : bf_dirty_cnt)
#endif
          for (std::size_t k = 0; k < n_bf_hit; ++k) {
            UfgBfTask &bt = c.h_bf_tasks[k];
            const UfgPairEntry &pe = pairs[static_cast<std::size_t>(c.bf_pair_idx[k])];
            Real *new_bf = (pe.bf_flux != nullptr) ? pe.bf_flux->FluxDeviceSlab : nullptr;
            const Real *new_cf = pe.child_flux->FluxDeviceSlab;
            if (bt.d_bf != new_bf || bt.d_child_flux != new_cf) {
              bt.d_bf = new_bf;
              bt.d_child_flux = new_cf;
              bf_dirty_cnt = 1;
            }
          }
          const bool bf_dirty = (bf_dirty_cnt != 0);
          int ct_dirty_cnt = 0;
          const std::size_t n_ct_hit = c.h_cell_tasks.size();
#ifdef _OPENMP
#pragma omp parallel for if (n_ct_hit >= 512u) schedule(static) reduction(| : ct_dirty_cnt)
#endif
          for (std::size_t k = 0; k < n_ct_hit; ++k) {
            UfgCellTask &ct = c.h_cell_tasks[k];
            const UfgPairEntry &pe = pairs[static_cast<std::size_t>(c.cell_pair_idx[k])];
            Real *new_slab = pe.parent->GetDeviceBaryonSlab();
            const Real *new_init = pe.init_flux->FluxDeviceSlab;
            const Real *new_cf = pe.child_flux->FluxDeviceSlab;
            const UfgPotInfo &pinfo = parent_pots_ptr[static_cast<std::size_t>(pe.parent_idx)];
            if (ct.d_slab != new_slab || ct.d_init != new_init || ct.d_child_flux != new_cf ||
                ct.d_pot != pinfo.d_pot || ct.pdim0 != pinfo.pdim[0] || ct.pdim1 != pinfo.pdim[1] ||
                ct.pdim2 != pinfo.pdim[2] || ct.poff0 != pinfo.poff[0] ||
                ct.poff1 != pinfo.poff[1] || ct.poff2 != pinfo.poff[2]) {
              ct.d_slab = new_slab;
              ct.d_init = new_init;
              ct.d_child_flux = new_cf;
              ct.d_pot = pinfo.d_pot;
              ct.pdim0 = pinfo.pdim[0];
              ct.pdim1 = pinfo.pdim[1];
              ct.pdim2 = pinfo.pdim[2];
              ct.poff0 = pinfo.poff[0];
              ct.poff1 = pinfo.poff[1];
              ct.poff2 = pinfo.poff[2];
              ct_dirty_cnt = 1;
            }
          }
          const bool ct_dirty = (ct_dirty_cnt != 0);
          auto *base = static_cast<char *>(c.d_slab);
          bool bf_uploaded_async = false;
          bool ct_uploaded_async = false;
#if defined(ENZO_GPU_GRAPHS)
          if (enzo::graph::graphs_enabled()) {
            if (bf_dirty && !c.h_bf_tasks.empty()) {
              bf_uploaded_async = enzo::sbc::runtime::try_upload_staging_async(
                  base + c.off_bft, c.h_bf_tasks.data(), c.h_bf_tasks.size() * sizeof(UfgBfTask));
            }
            if (ct_dirty && !c.h_cell_tasks.empty()) {
              ct_uploaded_async = enzo::sbc::runtime::try_upload_staging_async(
                  base + c.off_ct, c.h_cell_tasks.data(),
                  c.h_cell_tasks.size() * sizeof(UfgCellTask));
            }
          }
#endif
          if ((bf_dirty && !bf_uploaded_async && !c.h_bf_tasks.empty()) ||
              (ct_dirty && !ct_uploaded_async && !c.h_cell_tasks.empty())) {
            enzo::device_pool::ScopedBatchH2D ufg_upd_h2d;
            if (bf_dirty && !bf_uploaded_async && !c.h_bf_tasks.empty()) {
              const std::size_t bytes = c.h_bf_tasks.size() * sizeof(UfgBfTask);
              if (enzo::target::unified_memory_compiled()) {
                std::memcpy(base + c.off_bft, c.h_bf_tasks.data(), bytes);
              } else {
                enzo::device_pool::memcpy_h2d(base + c.off_bft, c.h_bf_tasks.data(), bytes, level,
                                              enzo::target::FieldGroupIndex::kCount);
              }
            }
            if (ct_dirty && !ct_uploaded_async && !c.h_cell_tasks.empty()) {
              const std::size_t bytes = c.h_cell_tasks.size() * sizeof(UfgCellTask);
              if (enzo::target::unified_memory_compiled()) {
                std::memcpy(base + c.off_ct, c.h_cell_tasks.data(), bytes);
              } else {
                enzo::device_pool::memcpy_h2d(base + c.off_ct, c.h_cell_tasks.data(), bytes, level,
                                              enzo::target::FieldGroupIndex::kCount);
              }
            }
          }
          launch_ufg_gpu_passes(reinterpret_cast<const FluxCorrectMeta *>(base + c.off_meta),
                                reinterpret_cast<const UfgBfTask *>(base + c.off_bft),
                                reinterpret_cast<const std::int32_t *>(base + c.off_bfo),
                                reinterpret_cast<const UfgCellTask *>(base + c.off_ct),
                                reinterpret_cast<const std::int32_t *>(base + c.off_co),
                                c.h_bf_tasks.size(), c.total_bf_tiles, c.wave_tiles.size(),
                                c.wave_t_beg, c.wave_t_end, c.wave_off_beg, c.wave_tiles);
        }
#ifdef TRANSFER
        for (grid *parent : touched_parents) {
          parent->MarkRTFieldsDirty();
          parent->MarkKdissH2IDirty();
        }
#endif
        return true;
      }
    }
  }

  // Step 2: Build shared FluxCorrectMeta using EnzoChemicalRegistry classification.
  FluxCorrectMeta h_meta{};
  h_meta.nfields = ref_nbf;
  std::vector<int> fieldNumberList;
  fieldNumberList.reserve(static_cast<std::size_t>(ref_nbf));
  if (ref_ft[DensNum] == Density) {
    fieldNumberList.push_back(DensNum);
  }
  if (RadiativeCooling == 0) {
    if (ref_ft[TENum] == TotalEnergy) {
      fieldNumberList.push_back(TENum);
    }
    if (ref_ft[GENum] == InternalEnergy) {
      fieldNumberList.push_back(GENum);
    }
  }
  if (FluxCorrection == 2) {
    for (int f = 0; f < ref_nbf; ++f) {
      if (enzo::chem::is_passive_mass_scalar(ref_ft[f])) {
        fieldNumberList.push_back(f);
      }
    }
  }
  // Append remaining advected hydro/MHD fields after Density, uncooled energy,
  // and FluxCorrection == 2 species, then populate device-friendly bitmasks.
  for (int f = 0; f < ref_nbf; ++f) {
    if (FieldTypeNoInterpolate(ref_ft[f]) == FALSE && ref_ft[f] != Density &&
        ref_ft[f] != TotalEnergy && ref_ft[f] != InternalEnergy && ref_ft[f] < ElectronDensity &&
        ref_ft[f] != DrivingField1 && ref_ft[f] != DrivingField2 && ref_ft[f] != DrivingField3 &&
        ref_ft[f] != GravPotential && ref_ft[f] != DebugField) {
      fieldNumberList.push_back(f);
    }
  }
  h_meta.nlist = static_cast<int>(fieldNumberList.size());
  for (int fi = 0; fi < h_meta.nlist; ++fi) {
    const int fld = fieldNumberList[static_cast<std::size_t>(fi)];
    h_meta.list[fi] = fld;
    h_meta.is_color_density[fi] =
        (FieldTypeIsDensity(ref_ft[fld]) == TRUE && ref_ft[fld] != Density) ? 1 : 0;
    h_meta.is_pos_check[fi] =
        (ref_ft[fld] == Density || ref_ft[fld] == TotalEnergy || ref_ft[fld] == InternalEnergy) ? 1
                                                                                                : 0;
  }
  for (int f = 0; f < ref_nbf; ++f) {
    h_meta.is_cons_scale[f] =
        (HydroMethod != Zeus_Hydro &&
         (RadiativeCooling == 0 || (ref_ft[f] != TotalEnergy && ref_ft[f] != InternalEnergy)) &&
         MakeFieldConservative(ref_ft[f]))
            ? 1
            : 0;
    h_meta.is_species_scale[f] =
        (FluxCorrection == 1 && enzo::chem::is_passive_mass_scalar(ref_ft[f]) &&
         FieldTypeNoInterpolate(ref_ft[f]) == FALSE && FieldTypeIsRadiation(ref_ft[f]) == FALSE)
            ? 1
            : 0;
  }

  // Step 3: Collect boundary-flux tasks and 12 race-free baryon-correction buckets.
  struct UfgBox3D {
    int x0, x1, y0, y1, z0, z1;
  };
  struct UfgCellEntry {
    UfgCellTask task;
    UfgBox3D box;
    int parent_idx;
    int pair_idx;
  };
  std::vector<UfgBfTask> h_bf_tasks;
  std::vector<int> h_bf_pair_idx;
  std::vector<UfgCellEntry> h_buckets[12];
  h_bf_tasks.reserve(pairs.size() * 2u);
  h_bf_pair_idx.reserve(pairs.size() * 2u);
  for (int b = 0; b < 12; ++b) {
    h_buckets[b].reserve(pairs.size());
  }

  // Convert each parent-child or parent-SUBling pair into axis-aligned GPU tasks
  // in parallel across host OpenMP threads and merge deterministically in pair order.
  const std::size_t npairs_s3 = pairs.size();
  int flux_mismatch_err = 0;
  auto process_pair = [&](std::size_t pair_i, std::vector<UfgBfTask> &out_bf,
                          std::vector<int> &out_bf_idx, std::vector<UfgCellEntry> out_bkt[12]) {
    const UfgPairEntry &pe = pairs[pair_i];
    grid *parent = pe.parent;
    grid *child = pe.child;
    fluxes *InitialFluxes = pe.init_flux;
    fluxes *BoundaryFluxesThisTimeStep = pe.bf_flux;
    const bool is_subling = pe.is_subling;
    const bool is_remote = (pe.remote_flux_dev != nullptr);

    int rf[MAX_DIMENSION] = {1, 1, 1};
    parent->ComputeRefinementFactors(child, rf);
    for (int i = ref_rank; i < MAX_DIMENSION; ++i) {
      rf[i] = 1;
    }
    const int total_ref = rf[0] * rf[1] * rf[2];
    const Real dArea = is_remote ? Real(1.0) : (Real(1.0) / static_cast<Real>(total_ref));

    std::int64_t g_lstart[MAX_DIMENSION][MAX_DIMENSION] = {};
    std::int64_t g_lend[MAX_DIMENSION][MAX_DIMENSION] = {};
    std::int64_t g_rstart[MAX_DIMENSION][MAX_DIMENSION] = {};
    std::int64_t g_rend[MAX_DIMENSION][MAX_DIMENSION] = {};
    if (is_remote) {
      compute_child_flux_global_indices(child, ref_rank, g_lstart, g_lend, g_rstart, g_rend);
    }

    // For each active axis, map child flux bounds to parent resolution and validate.
    for (int dim = 0; dim < ref_rank; ++dim) {
      if (parent->GetGridDimension(dim) <= 1 || child->GetGridDimension(dim) <= 1) {
        continue;
      }

      int src_dims[3] = {1, 1, 1};
      std::int64_t ref_lstart[3] = {0, 0, 0}, ref_lend[3] = {0, 0, 0};
      std::int64_t ref_rstart[3] = {0, 0, 0}, ref_rend[3] = {0, 0, 0};
      for (int i = 0; i < ref_rank; ++i) {
        const std::int64_t ls =
            is_remote ? g_lstart[dim][i] : pe.child_flux->LeftFluxStartGlobalIndex[dim][i];
        const std::int64_t le =
            is_remote ? g_lend[dim][i] : pe.child_flux->LeftFluxEndGlobalIndex[dim][i];
        const std::int64_t rs =
            is_remote ? g_rstart[dim][i] : pe.child_flux->RightFluxStartGlobalIndex[dim][i];
        const std::int64_t re =
            is_remote ? g_rend[dim][i] : pe.child_flux->RightFluxEndGlobalIndex[dim][i];
        src_dims[i] = is_remote ? pe.remote_pdims[dim][i] : static_cast<int>(le - ls + 1);
        ref_lstart[i] = ls / rf[i];
        ref_lend[i] = le / rf[i];
        ref_rstart[i] = rs / rf[i];
        ref_rend[i] = re / rf[i];
      }

      if (!is_subling) {
        for (int j = 0; j < ref_rank; ++j) {
          if (InitialFluxes->LeftFluxStartGlobalIndex[dim][j] != ref_lstart[j] ||
              InitialFluxes->LeftFluxEndGlobalIndex[dim][j] != ref_lend[j]) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            flux_mismatch_err = 1;
            return;
          }
        }
      }

      bool corr_left_b = true;
      bool corr_right_b = true;
      int ref_off[3] = {0, 0, 0};
      int init_off[3] = {0, 0, 0};

      // For external SUBlings, shift refined faces across the interface (with
      // periodic wrap-around) to determine which parent faces abut this neighbor.
      if (is_subling) {
        const std::int64_t GlobalDim = enzo::nint<std::int64_t>(
            (DomainRightEdge[dim] - DomainLeftEdge[dim]) / parent->GetCellWidth(dim, 0));
        if (ref_lstart[dim] == 0 && MetaData->LeftFaceBoundaryCondition[dim] == periodic) {
          ref_lstart[dim] = GlobalDim - 1;
          ref_lend[dim] = GlobalDim - 1;
        } else {
          ref_lstart[dim]--;
          ref_lend[dim]--;
        }
        if (ref_rstart[dim] == GlobalDim - 1 &&
            MetaData->RightFaceBoundaryCondition[dim] == periodic) {
          ref_rstart[dim] = 0;
          ref_rend[dim] = 0;
        } else {
          ref_rstart[dim]++;
          ref_rend[dim]++;
        }
        corr_right_b = (InitialFluxes->RightFluxStartGlobalIndex[dim][dim] == ref_lstart[dim]);
        corr_left_b = (InitialFluxes->LeftFluxStartGlobalIndex[dim][dim] == ref_rstart[dim]);
        for (int i = 0; i < ref_rank; ++i) {
          ref_off[i] = static_cast<int>(enzo::max<std::int64_t>(
              InitialFluxes->LeftFluxStartGlobalIndex[dim][i] - ref_lstart[i], 0));
        }
        ref_lstart[dim] = 0;
        ref_off[dim] = 0;
      }

      if (!corr_left_b && !corr_right_b) {
        continue;
      }

      // Convert global overlap indices into parent-local Start/End/Offset bounds
      // and route faces lying on the parent grid boundary to BoundaryFluxesThisTimeStep.
      int Start[3] = {0, 0, 0};
      int End[3] = {0, 0, 0};
      for (int i = 0; i < ref_rank; ++i) {
        const std::int64_t grid_off = enzo::nint<std::int64_t>(
            (parent->GetCellLeftEdge(i, 0) - DomainLeftEdge[i]) / parent->GetCellWidth(i, 0));
        Start[i] = static_cast<int>(
            enzo::max(InitialFluxes->LeftFluxStartGlobalIndex[dim][i], ref_lstart[i]) - grid_off);
        End[i] = static_cast<int>(
            enzo::min(InitialFluxes->LeftFluxEndGlobalIndex[dim][i], ref_lend[i]) - grid_off);
      }
      Start[dim] = enzo::max(Start[dim] - 1, 0);
      End[dim] = Start[dim];

      int Dim[3] = {End[0] - Start[0] + 1, End[1] - Start[1] + 1, End[2] - Start[2] + 1};
      int Offset = static_cast<int>(InitialFluxes->RightFluxStartGlobalIndex[dim][dim] -
                                    InitialFluxes->LeftFluxStartGlobalIndex[dim][dim] + 2);
      Offset = enzo::min(Offset, parent->GetGridDimension(dim) - 1);

      if (is_subling) {
        Offset -= 2;
        Start[dim]++;
        End[dim]++;
        for (int i = 0; i < ref_rank; ++i) {
          if (i != dim) {
            Dim[i] = parent->GetGridEndIndex(i) - parent->GetGridStartIndex(i) + 1;
            init_off[i] = static_cast<int>(enzo::max<std::int64_t>(
                ref_lstart[i] - InitialFluxes->LeftFluxStartGlobalIndex[dim][i], 0));
          } else {
            Dim[i] = 1;
            init_off[i] = 0;
          }
        }
      }

      // Redirect corrections falling on the parent's outer active boundary into
      // BoundaryFluxesThisTimeStep instead of mutating ghost cells.
      bool corr_left_bf = false;
      bool corr_right_bf = false;
      if (Start[dim] == parent->GetGridStartIndex(dim) - 1) {
        corr_left_bf = true;
        corr_left_b = false;
      }
      if (Start[dim] + Offset == parent->GetGridEndIndex(dim) + 1) {
        corr_right_bf = true;
        corr_right_b = false;
      }

      const int nx = End[0] - Start[0] + 1;
      const int ny = End[1] - Start[1] + 1;
      const int nz = End[2] - Start[2] + 1;
      if (nx <= 0 || ny <= 0 || nz <= 0) {
        continue;
      }

      // Determine child-flux projection strides (1 for pre-downsampled remote slabs)
      // and emit BoundaryFluxesThisTimeStep replacement tasks for parent-boundary faces.
      const int rx = is_remote ? 1 : ((dim == 0) ? 1 : rf[0]);
      const int ry = is_remote ? 1 : ((dim == 1) ? 1 : rf[1]);
      const int rz = is_remote ? 1 : ((dim == 2) ? 1 : rf[2]);
      const Real *d_cflux = is_remote ? pe.remote_flux_dev : pe.child_flux->FluxDeviceSlab;
      const std::size_t src_dim_off =
          is_remote ? pe.remote_dim_off[dim] : pe.child_flux->FluxDimOffset[dim];
      const std::size_t src_face = is_remote
                                       ? pe.remote_face[dim]
                                       : static_cast<std::size_t>(pe.child_flux->FluxFaceSize[dim]);
      const int src_nf = is_remote ? ref_nbf : pe.child_flux->FluxNumFields;

      if ((corr_left_bf || corr_right_bf) && CorrectParentBoundaryFlux &&
          BoundaryFluxesThisTimeStep != nullptr &&
          BoundaryFluxesThisTimeStep->FluxDeviceSlab != nullptr && h_meta.nlist > 0) {
        int gfs[3] = {parent->GetGridStartIndex(0), parent->GetGridStartIndex(1),
                      parent->GetGridStartIndex(2)};
        int gfd[3] = {parent->GetGridEndIndex(0) - parent->GetGridStartIndex(0) + 1,
                      parent->GetGridEndIndex(1) - parent->GetGridStartIndex(1) + 1,
                      parent->GetGridEndIndex(2) - parent->GetGridStartIndex(2) + 1};
        gfs[dim] = Start[dim];
        gfd[dim] = 1;
        auto push_bf = [&](int side) {
          UfgBfTask bt{};
          bt.d_bf = BoundaryFluxesThisTimeStep->FluxDeviceSlab;
          bt.d_child_flux = d_cflux;
          bt.bf_dim_off = BoundaryFluxesThisTimeStep->FluxDimOffset[dim];
          bt.bf_face = static_cast<std::size_t>(BoundaryFluxesThisTimeStep->FluxFaceSize[dim]);
          bt.src_dim_off = src_dim_off;
          bt.src_face = src_face;
          bt.bf_nf = BoundaryFluxesThisTimeStep->FluxNumFields;
          bt.src_nf = src_nf;
          bt.d0 = src_dims[0];
          bt.d1 = src_dims[1];
          // Pack projection strides, face extents, and parent boundary-slab offsets.
          bt.rx = rx;
          bt.ry = ry;
          bt.rz = rz;
          bt.nx = nx;
          bt.ny = ny;
          bt.nz = nz;
          bt.s0 = Start[0];
          bt.s1 = Start[1];
          bt.s2 = Start[2];
          bt.gfs0 = gfs[0];
          bt.gfs1 = gfs[1];
          bt.gfs2 = gfs[2];
          bt.gfd0 = gfd[0];
          bt.gfd1 = gfd[1];
          bt.side = side;
          bt.dArea = dArea;
          out_bf.push_back(bt);
          out_bf_idx.push_back(static_cast<int>(pair_i));
        };
        if (corr_left_bf) {
          push_bf(0);
        }
        if (corr_right_bf) {
          push_bf(1);
        }
      }

      // Emit interior cell-refluxing tasks with inclusive 3D target boxes into 12
      // canonical buckets ((is_subling ? 6 : 0) + dim * 2 + side) for wave coalescing.
      if (corr_left_b || corr_right_b) {
        int cell_offset = Offset;
        for (int i = 0; i < dim; ++i) {
          cell_offset *= parent->GetGridDimension(i);
        }
        auto push_cell = [&](int side) {
          UfgCellTask ct{};
          ct.d_slab = parent->GetDeviceBaryonSlab();
          ct.d_init = InitialFluxes->FluxDeviceSlab;
          ct.d_child_flux = d_cflux;
          ct.fstride = static_cast<std::size_t>(parent->GetBaryonFieldStride());
          ct.init_dim_off = InitialFluxes->FluxDimOffset[dim];
          ct.init_face = static_cast<std::size_t>(InitialFluxes->FluxFaceSize[dim]);
          ct.src_dim_off = src_dim_off;
          ct.src_face = src_face;
          ct.init_nf = InitialFluxes->FluxNumFields;
          ct.src_nf = src_nf;
          ct.gd0 = parent->GetGridDimension(0);
          ct.gd1 = parent->GetGridDimension(1);
          ct.s0 = Start[0];
          ct.s1 = Start[1];
          ct.s2 = Start[2];
          ct.cell_offset = cell_offset;
          ct.nx = nx;
          ct.ny = ny;
          ct.nz = nz;
          ct.dim0 = Dim[0];
          ct.dim1 = Dim[1];
          // Pack initial/refined face offsets, child projection strides, and
          // compute the inclusive 3D parent cell box for race-free wave scheduling.
          ct.ioff0 = init_off[0];
          ct.ioff1 = init_off[1];
          ct.ioff2 = init_off[2];
          ct.roff0 = ref_off[0];
          ct.roff1 = ref_off[1];
          ct.roff2 = ref_off[2];
          ct.d0 = src_dims[0];
          ct.d1 = src_dims[1];
          ct.rx = rx;
          ct.ry = ry;
          ct.rz = rz;
          ct.side = side;
          ct.is_subling = is_subling ? 1 : 0;
          const UfgPotInfo &pinfo = parent_pots_ptr[static_cast<std::size_t>(pe.parent_idx)];
          ct.d_pot = pinfo.d_pot;
          ct.dim = dim;
          ct.off = Offset;
          ct.pdim0 = pinfo.pdim[0];
          ct.pdim1 = pinfo.pdim[1];
          ct.pdim2 = pinfo.pdim[2];
          ct.poff0 = pinfo.poff[0];
          ct.poff1 = pinfo.poff[1];
          ct.poff2 = pinfo.poff[2];
          ct.dArea = dArea;
          const int sx = Start[0] + ((side == 1 && dim == 0) ? Offset : 0);
          const int sy = Start[1] + ((side == 1 && dim == 1) ? Offset : 0);
          const int sz = Start[2] + ((side == 1 && dim == 2) ? Offset : 0);
          const UfgBox3D box{sx, sx + nx - 1, sy, sy + ny - 1, sz, sz + nz - 1};
          const int b = (is_subling ? 6 : 0) + dim * 2 + side;
          out_bkt[b].push_back(UfgCellEntry{ct, box, pe.parent_idx, static_cast<int>(pair_i)});
        };
        if (corr_left_b) {
          push_cell(0);
        }
        if (corr_right_b) {
          push_cell(1);
        }
      }
    }
  };

#ifdef _OPENMP
  const int n_ufg_thr = (npairs_s3 >= 128u) ? enzo_omp::max_threads() : 1;
#else
  const int n_ufg_thr = 1;
#endif
  if (n_ufg_thr <= 1) {
    for (std::size_t pair_i = 0; pair_i < npairs_s3; ++pair_i) {
      process_pair(pair_i, h_bf_tasks, h_bf_pair_idx, h_buckets);
    }
  } else {
    struct ThrUfgOut {
      std::vector<UfgBfTask> bf;
      std::vector<int> bf_idx;
      std::vector<UfgCellEntry> bkt[12];
    };
    std::vector<ThrUfgOut> t_outs(static_cast<std::size_t>(n_ufg_thr));
#ifdef _OPENMP
#pragma omp parallel num_threads(n_ufg_thr)
#endif
    {
#ifdef _OPENMP
      const int tid = omp_get_thread_num();
      const int nth = omp_get_num_threads();
#else
      const int tid = 0;
      const int nth = 1;
#endif
      const std::size_t beg =
          (npairs_s3 * static_cast<std::size_t>(tid)) / static_cast<std::size_t>(nth);
      const std::size_t end =
          (npairs_s3 * static_cast<std::size_t>(tid + 1)) / static_cast<std::size_t>(nth);
      ThrUfgOut &to = t_outs[static_cast<std::size_t>(tid)];
      for (std::size_t pair_i = beg; pair_i < end; ++pair_i) {
        process_pair(pair_i, to.bf, to.bf_idx, to.bkt);
      }
    }
    for (int t = 0; t < n_ufg_thr; ++t) {
      ThrUfgOut &to = t_outs[static_cast<std::size_t>(t)];
      h_bf_tasks.insert(h_bf_tasks.end(), to.bf.begin(), to.bf.end());
      h_bf_pair_idx.insert(h_bf_pair_idx.end(), to.bf_idx.begin(), to.bf_idx.end());
      for (int b = 0; b < 12; ++b) {
        h_buckets[b].insert(h_buckets[b].end(), to.bkt[b].begin(), to.bkt[b].end());
      }
    }
  }
  if (flux_mismatch_err != 0) {
    ENZO_FAIL("InitialFluxes & RefinedFluxes are different (GPU UFG batch).\n");
  }

  // Step 4: Coalesce disjoint 3D target boxes into minimal order-preserving GPU waves.
  std::size_t total_ct = 0;
  std::size_t max_ct_per_parent = 0;
  const std::size_t n_touched_parents = touched_parents.size();
  {
    std::vector<std::size_t> parent_counts(n_touched_parents, 0u);
    for (int b = 0; b < 12; ++b) {
      total_ct += h_buckets[b].size();
      for (const UfgCellEntry &ent : h_buckets[b]) {
        const std::size_t c = ++parent_counts[static_cast<std::size_t>(ent.parent_idx)];
        if (c > max_ct_per_parent) {
          max_ct_per_parent = c;
        }
      }
    }
  }
  // Coalesce disjoint per-parent 3D boxes into minimal order-preserving waves when
  // per-parent task counts are modest (<= 128); otherwise keep O(N) 12-bucket order.
  std::vector<std::vector<std::pair<UfgCellTask, int>>> h_waves;
  if (max_ct_per_parent <= 128u) {
    std::vector<std::vector<std::pair<int, UfgBox3D>>> parent_placed(n_touched_parents);
    for (int b = 0; b < 12; ++b) {
      for (const UfgCellEntry &ent : h_buckets[b]) {
        auto &placed = parent_placed[static_cast<std::size_t>(ent.parent_idx)];
        int max_conflict_w = -1;
        for (const auto &pw : placed) {
          if (pw.first <= max_conflict_w) {
            continue;
          }
          const UfgBox3D &ob = pw.second;
          if (!(ent.box.x1 < ob.x0 || ob.x1 < ent.box.x0 || ent.box.y1 < ob.y0 ||
                ob.y1 < ent.box.y0 || ent.box.z1 < ob.z0 || ob.z1 < ent.box.z0)) {
            max_conflict_w = pw.first;
          }
        }
        const int w = max_conflict_w + 1;
        if (static_cast<std::size_t>(w) >= h_waves.size()) {
          h_waves.resize(static_cast<std::size_t>(w + 1));
        }
        h_waves[static_cast<std::size_t>(w)].emplace_back(ent.task, ent.pair_idx);
        placed.emplace_back(w, ent.box);
      }
    }
  } else {
    h_waves.reserve(12);
    for (int b = 0; b < 12; ++b) {
      if (h_buckets[b].empty()) {
        continue;
      }
      h_waves.emplace_back();
      auto &wv = h_waves.back();
      wv.reserve(h_buckets[b].size());
      for (const UfgCellEntry &ent : h_buckets[b]) {
        wv.emplace_back(ent.task, ent.pair_idx);
      }
    }
  }

  // Flatten wave tasks into contiguous buffers and build kUfgTile = 64 prefix offsets.
  const std::size_t n_waves = h_waves.size();
  std::vector<UfgCellTask> h_cell_tasks;
  std::vector<int> h_cell_pair_idx;
  h_cell_tasks.reserve(total_ct);
  h_cell_pair_idx.reserve(total_ct);
  std::vector<std::int32_t> h_cell_toffs;
  h_cell_toffs.reserve(total_ct + n_waves);

  std::vector<int> wave_t_beg(n_waves, 0);
  std::vector<int> wave_t_end(n_waves, 0);
  std::vector<std::size_t> wave_off_beg(n_waves, 0);
  std::vector<std::int32_t> wave_tiles(n_waves, 0);
  std::int64_t total_cell_tiles = 0;
  for (std::size_t w = 0; w < n_waves; ++w) {
    wave_t_beg[w] = static_cast<int>(h_cell_tasks.size());
    wave_off_beg[w] = h_cell_toffs.size();
    std::int32_t b_tiles = 0;
    h_cell_toffs.push_back(0);
    for (const auto &ct_p : h_waves[w]) {
      const UfgCellTask &ct = ct_p.first;
      h_cell_tasks.push_back(ct);
      h_cell_pair_idx.push_back(ct_p.second);
      const std::int32_t nwork = ct.nx * ct.ny * ct.nz;
      b_tiles += (nwork + kUfgTile - 1) / kUfgTile;
      h_cell_toffs.push_back(b_tiles);
    }
    wave_t_end[w] = static_cast<int>(h_cell_tasks.size());
    wave_tiles[w] = b_tiles;
    total_cell_tiles += b_tiles;
  }

  std::vector<std::int32_t> h_bf_toffs;
  h_bf_toffs.reserve(h_bf_tasks.size() + 1u);
  h_bf_toffs.push_back(0);
  std::int32_t total_bf_tiles = 0;
  for (const UfgBfTask &bt : h_bf_tasks) {
    const std::int32_t nwork = bt.nx * bt.ny * bt.nz;
    total_bf_tiles += (nwork + kUfgTile - 1) / kUfgTile;
    h_bf_toffs.push_back(total_bf_tiles);
  }

  if (total_bf_tiles == 0 && total_cell_tiles == 0) {
#ifdef TRANSFER
    for (grid *parent : touched_parents) {
      parent->MarkRTFieldsDirty();
      parent->MarkKdissH2IDirty();
    }
#endif
    return true;
  }

  // Step 5: Upload descriptors in one StagingPack (persisting in LRU VRAM cache when eligible).
  enzo::staging::StagingPack pack;
  const auto s_meta = pack.reserve<FluxCorrectMeta>(1);
  const auto s_bft = pack.reserve<UfgBfTask>(h_bf_tasks);
  const auto s_bfo = pack.reserve<std::int32_t>(h_bf_toffs);
  const auto s_ct = pack.reserve<UfgCellTask>(h_cell_tasks);
  const auto s_co = pack.reserve<std::int32_t>(h_cell_toffs);
  pack.allocate();
  pack.copy_in_scalar(s_meta, h_meta);
  pack.copy_in(s_bft, h_bf_tasks);
  pack.copy_in(s_bfo, h_bf_toffs);
  pack.copy_in(s_ct, h_cell_tasks);
  pack.copy_in(s_co, h_cell_toffs);

  const std::size_t ufg_budget =
      enzo::device_pool::vram_cache_budget_bytes(0.02, std::size_t(64) * 1024u * 1024u);
  const bool store_cache = cache_eligible && ufg_budget > 0u && (pack.total_bytes() <= ufg_budget);
  bool launched_from_cache = false;
  if (store_cache) {
    int slot = -1;
    for (int k = 0; k < active_slots; ++k) {
      if (!g_ufg_cache[k].in_use &&
          (!g_ufg_cache[k].valid ||
           g_ufg_cache[k].cache_gen !=
               enzo::device_pool::level_epoch_cache_generation(g_ufg_cache[k].level))) {
        slot = k;
        break;
      }
    }
    if (slot < 0) {
      for (int k = 0; k < active_slots; ++k) {
        if (g_ufg_cache[k].in_use) {
          continue;
        }
        if (slot < 0 || g_ufg_cache[k].lru_tick < g_ufg_cache[slot].lru_tick) {
          slot = k;
        }
      }
    }
    if (slot >= 0) {
      UfgFluxLevelCache &c = g_ufg_cache[slot];
      enzo::device_pool::ScopedCacheSlotPin ufg_pin(c.in_use);
      if (c.d_slab != nullptr) {
        enzo::device_pool::free_device_slab(c.d_slab, c.slab_bytes);
        c.d_slab = nullptr;
        c.slab_bytes = 0;
        c.valid = false;
      }
      const std::size_t total_b = pack.total_bytes();
      void *d_mem = enzo::device_pool::alloc_device_slab(total_b);
      if (d_mem != nullptr) {
        pack.upload_to(d_mem, level, enzo::target::FieldGroupIndex::kCount);
        c.valid = true;
        c.dev = dev;
        c.level = level;
        c.ref_rank = ref_rank;
        c.ref_nbf = ref_nbf;
        c.hydro_method = HydroMethod;
        c.rad_cool = RadiativeCooling;
        c.flux_corr = FluxCorrection;
        c.corr_pbf = CorrectParentBoundaryFlux;
        std::memcpy(c.ref_ft, ref_ft, static_cast<std::size_t>(ref_nbf) * sizeof(int));
        c.cache_gen = cur_cache_gen;
        c.child_cache_gen = cur_child_gen;
        c.child_sib_ep = cur_child_sib;
        c.lru_tick = ++g_ufg_lru_clock;
        c.d_slab = d_mem;
        c.slab_bytes = total_b;
        c.off_meta = s_meta.offset;
        c.off_bft = s_bft.offset;
        c.off_bfo = s_bfo.offset;
        c.off_ct = s_ct.offset;
        c.off_co = s_co.offset;
        c.total_bf_tiles = total_bf_tiles;
        c.total_cell_tiles = total_cell_tiles;
        c.parents = touched_parents;
        c.parent_ids.resize(touched_parents.size());
        c.parent_dims.resize(touched_parents.size() * 3u);
        c.parent_le.resize(touched_parents.size() * 3u);
        for (std::size_t pi = 0; pi < touched_parents.size(); ++pi) {
          c.parent_ids[pi] = touched_parents[pi]->GetGridInstanceID();
          c.parent_dims[pi * 3u + 0u] = touched_parents[pi]->GetGridDimension(0);
          c.parent_dims[pi * 3u + 1u] = touched_parents[pi]->GetGridDimension(1);
          c.parent_dims[pi * 3u + 2u] = touched_parents[pi]->GetGridDimension(2);
          c.parent_le[pi * 3u + 0u] = touched_parents[pi]->GetGridLeftEdge(0);
          c.parent_le[pi * 3u + 1u] = touched_parents[pi]->GetGridLeftEdge(1);
          c.parent_le[pi * 3u + 2u] = touched_parents[pi]->GetGridLeftEdge(2);
        }
        c.pair_parents.resize(pairs.size());
        c.pair_children.resize(pairs.size());
        c.pair_parent_ids.resize(pairs.size());
        c.pair_child_ids.resize(pairs.size());
        c.pair_child_dims.resize(pairs.size() * 3u);
        c.pair_child_le.resize(pairs.size() * 3u);
        c.pair_is_subling.resize(pairs.size());
        for (std::size_t i = 0; i < pairs.size(); ++i) {
          c.pair_parents[i] = pairs[i].parent;
          c.pair_children[i] = pairs[i].child;
          c.pair_parent_ids[i] = pairs[i].parent->GetGridInstanceID();
          c.pair_child_ids[i] = pairs[i].child->GetGridInstanceID();
          c.pair_child_dims[i * 3u + 0u] = pairs[i].child->GetGridDimension(0);
          c.pair_child_dims[i * 3u + 1u] = pairs[i].child->GetGridDimension(1);
          c.pair_child_dims[i * 3u + 2u] = pairs[i].child->GetGridDimension(2);
          c.pair_child_le[i * 3u + 0u] = pairs[i].child->GetGridLeftEdge(0);
          c.pair_child_le[i * 3u + 1u] = pairs[i].child->GetGridLeftEdge(1);
          c.pair_child_le[i * 3u + 2u] = pairs[i].child->GetGridLeftEdge(2);
          c.pair_is_subling[i] = pairs[i].is_subling ? 1u : 0u;
        }
        c.h_bf_tasks = std::move(h_bf_tasks);
        c.bf_pair_idx = std::move(h_bf_pair_idx);
        c.h_cell_tasks = std::move(h_cell_tasks);
        c.cell_pair_idx = std::move(h_cell_pair_idx);
        c.wave_t_beg = std::move(wave_t_beg);
        c.wave_t_end = std::move(wave_t_end);
        c.wave_off_beg = std::move(wave_off_beg);
        c.wave_tiles = std::move(wave_tiles);

        auto *base = static_cast<char *>(d_mem);
        launch_ufg_gpu_passes(reinterpret_cast<const FluxCorrectMeta *>(base + c.off_meta),
                              reinterpret_cast<const UfgBfTask *>(base + c.off_bft),
                              reinterpret_cast<const std::int32_t *>(base + c.off_bfo),
                              reinterpret_cast<const UfgCellTask *>(base + c.off_ct),
                              reinterpret_cast<const std::int32_t *>(base + c.off_co),
                              c.h_bf_tasks.size(), c.total_bf_tiles, c.wave_tiles.size(),
                              c.wave_t_beg, c.wave_t_end, c.wave_off_beg, c.wave_tiles);
        launched_from_cache = true;
      }
    }
  }
  if (!launched_from_cache) {
    pack.upload(level, enzo::target::FieldGroupIndex::kCount);
    launch_ufg_gpu_passes(pack.device_ptr(s_meta), pack.device_ptr(s_bft), pack.device_ptr(s_bfo),
                          pack.device_ptr(s_ct), pack.device_ptr(s_co), h_bf_tasks.size(),
                          total_bf_tiles, n_waves, wave_t_beg, wave_t_end, wave_off_beg,
                          wave_tiles);
  }

#ifdef TRANSFER
  for (grid *parent : touched_parents) {
    parent->MarkRTFieldsDirty();
    parent->MarkKdissH2IDirty();
  }
#endif
  return true;
}

}  // namespace

// Purpose: Enforce conservative AMR refluxing on this grid using the difference between
// coarse-grid InitialFluxes and child/neighbor RefinedFluxes, replacing parent
// BoundaryFluxesThisTimeStep on faces that coincide with this grid's active boundary.
// Called from UpdateFromFinerGrids after finer grids finish advancing.
//
// Physics & Discretization (Berger & Colella 1989):
//   Across each active axis dim, left exterior cells add +(F_init - F_ref) and right cells
//   add -(F_init - F_ref). When SUBlingGrid == TRUE, InitialFluxes belongs to this grid and
//   RefinedFluxes belongs to the adjacent sibling, so signs reverse and left/right refined
//   faces swap. In cylindrical coordinates, radial faces (dim = 0) scale by r_face / r_c,
//   axial faces (dim = 1) stay unweighted, and azimuthal faces (dim = 2) scale by r_c.
//   Non-ZEUS primitive fields (excluding energy when RadiativeCooling != 0) are multiplied
//   by pre-correction density rho0 to reflux in conserved form and divided by post-correction
//   rho1 afterward. With FluxCorrection == 1, passive mass scalars divide by rho0 beforehand
//   and multiply by rho1 afterward to preserve mass fractions; FluxCorrection == 2 refluxes
//   species directly. Fluxes are area- and timestep-integrated in code units.
//
// Algorithm:
//   Step 1: Skip non-local or non-hydro grids, establish device/host residency, and locate
//           conserved, velocity, and MHD field indices.
//   Step 2: Loop over active axes, validate face bounds, wrap SUBling periodic indices, and
//           route parent-boundary faces to BoundaryFluxesThisTimeStep.
//   Step 3: Order Density, uncooled TotalEnergy/InternalEnergy, and optional species ahead
//           of remaining advected fields so positivity rollbacks stay order-independent.
//   Step 4: Apply pre-scaling, flux deltas, min_color flooring, positivity rollbacks,
//           inverse scaling, DualEnergyFormalism consistency, and species rescaling via
//           either the Cartesian GPU kernel or the CPU Cartesian/cylindrical loops.
//   Step 5: Free legacy non-slab RefinedFluxes arrays and mark RT/H2I fields dirty.
//
// Residency & Invariants:
//   Executes strictly on the owning rank (ProcessorNumber == MyProcessorNumber) with no MPI
//   collectives. GPU execution requires gpu_active() and Cartesian geometry; non-Cartesian
//   GPU builds stage baryons back to host. On the GPU path, rollback restores cell values
//   without mutating the read-only RefinedFluxes device slab.
int grid::CorrectForRefinedFluxes(fluxes *InitialFluxes, fluxes *RefinedFluxes,
                                  fluxes *BoundaryFluxesThisTimeStep, int SUBlingGrid,
                                  TopGridData *MetaData) {
  // Step 1: Return early for non-local/non-hydro grids; prepare residency and field IDs below.

  if (ProcessorNumber != MyProcessorNumber || !enzo::hydro::is_active(HydroMethod))
    return SUCCESS;

  // declarations

  int i1, i2, i, j, k, dim, field, ffield, index;
  int FieldIndex, FluxIndex, GridFluxIndex, Offset, RefinedFluxIndex;
  int End[MAX_DIMENSION], Start[MAX_DIMENSION];

  //Dimensions of Initial and Refined fluxes.  ("Dim" should be "InitialDim")
  int Dim[MAX_DIMENSION], RefinedDim[MAX_DIMENSION] = {0, 0, 0};

  //Dimension and Start Index for the ParentGrid (this grid) boundary flux.
  int GridFluxDim[MAX_DIMENSION], GridFluxStartIndex[MAX_DIMENSION];

  // Used for calculating position in the RefinedFlux and InitialFlux data structure.
  int RefinedOffset[MAX_DIMENSION] = {0, 0, 0}, InitialOffset[MAX_DIMENSION] = {0, 0, 0};

  //Internal flags: Correct the BaryonField
  int CorrectLeftBaryonField, CorrectRightBaryonField;
  //For correction of the Parent Grid (this grid) boundary flux.
  int CorrectLeftBoundaryFlux, CorrectRightBoundaryFlux;
  Real CorrectionAmountLeft = 0.0, CorrectionAmountRight = 0.0;
  // Floor for colour fields, the same as min_color in euler.F
  const Real min_color = enzo::chem::passive_scalar_floor(static_cast<Real>(tiny_number));

  std::int64_t GlobalDim;

  /* If there are no fields, don't do anything. */

  if (NumberOfBaryonFields > 0) {
    const bool use_gpu_flux = (enzo::target::gpu_active() && Coordinate == Cartesian);
    if (use_gpu_flux) {
      this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      RequireFluxesOnDevice(InitialFluxes, GridRank, NumberOfBaryonFields,
                            enzo::target::AccessMode::kReadOnly);
      RequireFluxesOnDevice(RefinedFluxes, GridRank, NumberOfBaryonFields,
                            enzo::target::AccessMode::kReadOnly);
      if (BoundaryFluxesThisTimeStep != NULL) {
        RequireFluxesOnDevice(BoundaryFluxesThisTimeStep, GridRank, NumberOfBaryonFields,
                              enzo::target::AccessMode::kReadWrite);
      }
    } else {
      if (enzo::target::gpu_active()) {
        this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      }
      RequireFluxesOnHost(InitialFluxes, enzo::target::AccessMode::kReadOnly);
      RequireFluxesOnHost(RefinedFluxes, enzo::target::AccessMode::kReadOnly);
      if (BoundaryFluxesThisTimeStep != NULL) {
        RequireFluxesOnHost(BoundaryFluxesThisTimeStep, enzo::target::AccessMode::kReadWrite);
      }
    }
    /* Find fields: density, total energy, velocity1-3. */

    int DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num, B3Num;
    if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                         B2Num, B3Num) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifyPhysicalQuantities.");
    }

    //dcc kludge:  Just remove a(t)? 09/06/05
    /* If using comoving coordinates, compute a(t) because we'll need it
       to multiply against the CellWidth. */

    //  DC revision September 16th 2005
    //    FLOAT a = 1, dadt;
    //    if (ComovingCoordinates)
    //      if (CosmologyComputeExpansionFactor(Time, &a, &dadt) == FAIL) {
    //        ENZO_FAIL("Error in CosmologyComputeExpansionFactors.\n");
    //      }

    // Step 2: Loop over active axes, validate face extents, wrap SUBling indices, and
    // route parent-boundary faces to BoundaryFluxesThisTimeStep.

    for (dim = 0; dim < GridRank; dim++) {
      if (GridDimension[dim] > 1) {
        /* Check that the dims of InitialFluxes & RefinedFluxes are the same */

        /* don't do this for SUBlings */
        if (SUBlingGrid == FALSE) {
          for (j = 0; j < GridRank; j++)
            if ((InitialFluxes->LeftFluxStartGlobalIndex[dim][j] !=
                 RefinedFluxes->LeftFluxStartGlobalIndex[dim][j]) ||
                (InitialFluxes->LeftFluxEndGlobalIndex[dim][j] !=
                 RefinedFluxes->LeftFluxEndGlobalIndex[dim][j])) {
              ENZO_FAIL("InitialFluxes & RefinedFluxes are different.\n");
            }
          /* Error check Fluxes to make sure they all exist.
             With lazy FluxHostSlab allocation on GPU, device-only flux slabs
             leave LeftFluxes/RightFluxes NULL while FluxDeviceSlab holds the
             authoritative data. */
          if (use_gpu_flux) {
            if (InitialFluxes->FluxDeviceSlab == nullptr ||
                RefinedFluxes->FluxDeviceSlab == nullptr ||
                InitialFluxes->FluxNumFields < NumberOfBaryonFields ||
                RefinedFluxes->FluxNumFields < NumberOfBaryonFields) {
              enzo::print(stderr, "Some Flux data is not present.\n");
              return FAIL;
            }
          } else {
            for (field = 0; field < NumberOfBaryonFields; field++)
              if ((InitialFluxes->LeftFluxes[field][dim] == NULL) ||
                  (RefinedFluxes->LeftFluxes[field][dim] == NULL) ||
                  (InitialFluxes->RightFluxes[field][dim] == NULL) ||
                  (RefinedFluxes->RightFluxes[field][dim] == NULL)) {
                enzo::print(stderr, "Some Flux data is not present.\n");
                return FAIL;
              }
          }
        }

        //by default, we want to correct the flux.
        CorrectLeftBaryonField = CorrectRightBaryonField = TRUE;
        if (SUBlingGrid == TRUE) {
          /* calculate Global dimensions on this level */
          GlobalDim = enzo::nint<std::int64_t>((DomainRightEdge[dim] - DomainLeftEdge[dim]) /
                                               CellWidth[dim][0]);

          /* get the dims of the refined fluxes to calculate
       array indices */

          for (i = 0; i < MAX_DIMENSION; i++) {
            RefinedDim[i] = RefinedFluxes->LeftFluxEndGlobalIndex[dim][i] -
                            RefinedFluxes->LeftFluxStartGlobalIndex[dim][i] + 1;
          }

          /* check if SUBling left or right edge lies on
       Domain boundary, and if so, modulo the indices,
       otherwise, bump the indices to match the initial flux's.
    */

          if (RefinedFluxes->LeftFluxStartGlobalIndex[dim][dim] == 0 &&
              MetaData->LeftFaceBoundaryCondition[dim] == periodic) {
            RefinedFluxes->LeftFluxStartGlobalIndex[dim][dim] = GlobalDim - 1;
            RefinedFluxes->LeftFluxEndGlobalIndex[dim][dim] = GlobalDim - 1;
          } else {
            RefinedFluxes->LeftFluxStartGlobalIndex[dim][dim]--;
            RefinedFluxes->LeftFluxEndGlobalIndex[dim][dim]--;
          }

          if (RefinedFluxes->RightFluxStartGlobalIndex[dim][dim] == GlobalDim - 1 &&
              MetaData->RightFaceBoundaryCondition[dim] == periodic) {
            RefinedFluxes->RightFluxStartGlobalIndex[dim][dim] = 0;
            RefinedFluxes->RightFluxEndGlobalIndex[dim][dim] = 0;
          } else {
            RefinedFluxes->RightFluxStartGlobalIndex[dim][dim]++;
            RefinedFluxes->RightFluxEndGlobalIndex[dim][dim]++;
          }

          /* check to see if we're doing this dimension at all.
       only the dimension of contact needs to be checked,
       since SUBling grids can only have contact along a
       single axis. any corrections to this statement
       earns a beer */

          //note these are integers, so comparing them directly is ok.
          //Also note that here we don't do the complete check for SUBling-ness.
          //More logic is necessary for any two arbitrary grids, but it's been done
          //already in populating the SUBling list.  Here, all we need
          //to do is determine which face needs the correction, as we already know one exists.

          if (InitialFluxes->RightFluxStartGlobalIndex[dim][dim] ==
              RefinedFluxes->LeftFluxStartGlobalIndex[dim][dim]) {
            CorrectRightBaryonField = TRUE;
          } else {
            CorrectRightBaryonField = FALSE;
          }

          if (InitialFluxes->LeftFluxStartGlobalIndex[dim][dim] ==
              RefinedFluxes->RightFluxStartGlobalIndex[dim][dim]) {
            CorrectLeftBaryonField = TRUE;
          } else {
            CorrectLeftBaryonField = FALSE;
          }

          for (i = 0; i < MAX_DIMENSION; i++) {
            /* calculate the offset, so the index of the refined fluxes can
         be determined from the grid's index */
            RefinedOffset[i] = enzo::max(InitialFluxes->LeftFluxStartGlobalIndex[dim][i] -
                                             RefinedFluxes->LeftFluxStartGlobalIndex[dim][i],
                                         0);
          }

          RefinedFluxes->LeftFluxStartGlobalIndex[dim][dim] = 0;
          RefinedOffset[dim] = 0;

        }  //Subling == TRUE

        if (CorrectLeftBaryonField || CorrectRightBaryonField) {
          /* Compute Start and end indicies of flux region (with respect to
       the current grid's flux region). */

          for (i = 0; i < MAX_DIMENSION; i++) {
            Start[i] = 0;
            End[i] = 0;
          }

          /* start index = subgrid flux left edge global index -
       grid far left edge global index
       end index = subgrid flux right edge -
       grid far left edge global index. */

          /* modified to account for different dimensions to the
       initial and refined fluxes */

          for (i = 0; i < GridRank; i++) {
            Start[i] = enzo::max(InitialFluxes->LeftFluxStartGlobalIndex[dim][i],
                                 RefinedFluxes->LeftFluxStartGlobalIndex[dim][i]) -
                       enzo::nint<std::int64_t>((CellLeftEdge[i][0] - DomainLeftEdge[i]) /
                                                CellWidth[i][0]);
            End[i] = enzo::min(InitialFluxes->LeftFluxEndGlobalIndex[dim][i],
                               RefinedFluxes->LeftFluxEndGlobalIndex[dim][i]) -
                     enzo::nint<std::int64_t>((CellLeftEdge[i][0] - DomainLeftEdge[i]) /
                                              CellWidth[i][0]);

            if (Start[i] < 0 || End[i] > GridDimension[i]) {
              enzo::print(stderr, "Start/End[{}] = {}/{}\n", dim, Start[i], End[i]);
              enzo::print(stderr, "{} {} {}\n", enzo::full_prec(CellLeftEdge[i][0]),
                          enzo::full_prec(CellWidth[i][0]),
                          InitialFluxes->LeftFluxStartGlobalIndex[dim][i]);
              ENZO_FAIL("Error in FluxFix_Grid_CorrectForRefinedFluxes!\n");
            }
          }

          /* Correct vector to point at cells just outside the left face.
       Start[dim] and End[dim] should be the same because the
       layer to be corrected is but one cell thick. */

          Start[dim] = enzo::max(Start[dim] - 1, 0);
          End[dim] = Start[dim];

          /* Compute Dimensions of InitialFluxes */

          for (i = 0; i < MAX_DIMENSION; i++)
            Dim[i] = End[i] - Start[i] + 1;

          /* Compute Offset (in baryon field) for right side of face.
       The +2 is there because we want to correct the cells just the
       right face.*/

          Offset = InitialFluxes->RightFluxStartGlobalIndex[dim][dim] -
                   InitialFluxes->LeftFluxStartGlobalIndex[dim][dim] + 2;
          Offset = enzo::min(Offset, GridDimension[dim] - 1);  // this isn't needed (?)

          //For SUBling grids, alter Offset, Start, and End to reflect that we're
          //adjusting the INNER edge of the grid if the SUBgrid is outside of it.

          if (SUBlingGrid) {
            Offset -= 2;
            Start[dim]++;
            End[dim]++;

            //Also correct Dim, the size of the Initial Flux: it comes from This Grid,
            //not the Subgrid.

            for (i = 0; i < GridRank; i++)
              if (i != dim) {
                Dim[i] = GridEndIndex[i] - GridStartIndex[i] + 1;
                InitialOffset[i] = enzo::max(RefinedFluxes->LeftFluxStartGlobalIndex[dim][i] -
                                                 InitialFluxes->LeftFluxStartGlobalIndex[dim][i],
                                             0);
              } else {
                Dim[i] = 1;
                InitialOffset[i] = 0;
              }
          }

          /* Check to see if we should correct BoundaryFluxesThisTimeStep
       instead of the fields themselves. */

          CorrectLeftBoundaryFlux = FALSE;
          CorrectRightBoundaryFlux = FALSE;

          if (Start[dim] == GridStartIndex[dim] - 1) {
            CorrectLeftBoundaryFlux = TRUE;
            CorrectLeftBaryonField = FALSE;
          }
          if (Start[dim] + Offset == GridEndIndex[dim] + 1) {
            CorrectRightBoundaryFlux = TRUE;
            CorrectRightBaryonField = FALSE;
          }

          /* Set GridFluxStartIndex to the starting position of the flux
       plane (i.e. exclude grid boundary zones), except for the direction
       of the flux is set such that GridStartIndex[dim] - Start[dim] = 0 */

          for (i = 0; i < MAX_DIMENSION; i++) {
            GridFluxStartIndex[i] = GridStartIndex[i];
            GridFluxDim[i] = GridEndIndex[i] - GridStartIndex[i] + 1;
          }

          GridFluxStartIndex[dim] = Start[dim];
          GridFluxDim[dim] = 1;

          /* Turn Offset (in dim direction) to Offset (in field array) */

          const int coord_offset = Offset;
          for (i = 0; i < dim; i++)
            Offset *= GridDimension[i];

          // Step 3: Build an ordered field list for applying flux corrections.
          std::vector<int> fieldNumberList;

          // Add density, total energy, then internal energy to the field list
          // first.  If we do not process those fields first, then the result
          // could become dependent on the order of the fields in BaryonField
          // if any of the three initial fields are less than or equal to zero.
          // NB: If a field does not exist, e.g. InternalEnergy, then the XXNum
          // value is equal to 0, which is the same value for the field at
          // BaryonField[0].  Therefore, we cannot use a >= 0 condition to check
          // if the field exists.  Instead, we check that FieldType[XXNum] is the
          // expected field type.
          if (FieldType[DensNum] == Density) {
            fieldNumberList.push_back(DensNum);
          }
          if (RadiativeCooling == 0) {
            if (FieldType[TENum] == TotalEnergy) {
              fieldNumberList.push_back(TENum);
            }
            if (FieldType[GENum] == InternalEnergy) {
              fieldNumberList.push_back(GENum);
            }
          }
          // When FluxCorrection is set to 2, species will be directly corrected
          // like density, total energy, and internal energy
          if (FluxCorrection == 2) {
            for (field = 0; field < NumberOfBaryonFields; field++) {
              if (enzo::chem::is_passive_mass_scalar(FieldType[field])) {
                fieldNumberList.push_back(field);
              }
            }
          }

          // Step 4 (GPU path): Append remaining advected fields, excluding non-interpolated,
          // conserved, passive-scalar, chemistry (>= ElectronDensity), and diagnostic fields.
          if (use_gpu_flux) {
            for (field = 0; field < NumberOfBaryonFields; field++) {
              if (FieldTypeNoInterpolate(FieldType[field]) == FALSE &&
                  FieldType[field] != Density && FieldType[field] != TotalEnergy &&
                  FieldType[field] != InternalEnergy &&
                  !enzo::chem::is_passive_mass_scalar(FieldType[field]) &&
                  FieldType[field] < ElectronDensity && FieldType[field] != DrivingField1 &&
                  FieldType[field] != DrivingField2 && FieldType[field] != DrivingField3 &&
                  FieldType[field] != GravPotential && FieldType[field] != DebugField) {
                fieldNumberList.push_back(field);
              }
            }

            // Pack flat integer masks into FluxCorrectMeta so the target kernel avoids
            // host field-type helpers and pointer indirections.
            FluxCorrectMeta h_meta{};
            h_meta.nfields = NumberOfBaryonFields;
            h_meta.nlist = static_cast<int>(fieldNumberList.size());
            for (int fi = 0; fi < h_meta.nlist; ++fi) {
              const int fld = fieldNumberList[static_cast<std::size_t>(fi)];
              h_meta.list[fi] = fld;
              h_meta.is_color_density[fi] =
                  (FieldTypeIsDensity(FieldType[fld]) == TRUE && FieldType[fld] != Density) ? 1 : 0;
              h_meta.is_pos_check[fi] =
                  (FieldType[fld] == Density || FieldType[fld] == TotalEnergy ||
                   FieldType[fld] == InternalEnergy)
                      ? 1
                      : 0;
            }
            for (int f = 0; f < NumberOfBaryonFields; ++f) {
              h_meta.is_cons_scale[f] =
                  (HydroMethod != Zeus_Hydro &&
                   (RadiativeCooling == 0 ||
                    (FieldType[f] != TotalEnergy && FieldType[f] != InternalEnergy)) &&
                   MakeFieldConservative(FieldType[f]))
                      ? 1
                      : 0;
              h_meta.is_species_scale[f] =
                  (FluxCorrection == 1 && enzo::chem::is_passive_mass_scalar(FieldType[f]) &&
                   FieldTypeNoInterpolate(FieldType[f]) == FALSE &&
                   FieldTypeIsRadiation(FieldType[f]) == FALSE)
                      ? 1
                      : 0;
            }

            // Compute flattened face counts and stage FluxCorrectMeta onto the device pool
            // when unified memory is disabled.
            const int nx = End[0] - Start[0] + 1;
            const int ny = End[1] - Start[1] + 1;
            const int nz = End[2] - Start[2] + 1;
            const int nface = nx * ny * nz;
            const int nplane = nx * ny;

            FluxCorrectMeta *d_meta = nullptr;
            if (enzo::target::unified_memory_compiled()) {
              d_meta = &h_meta;
            } else {
              d_meta = static_cast<FluxCorrectMeta *>(
                  enzo::device_pool::alloc_device_slab(sizeof(FluxCorrectMeta)));
              enzo::device_pool::memcpy_h2d(d_meta, &h_meta, sizeof(FluxCorrectMeta), 0,
                                            enzo::target::FieldGroupIndex::kCount);
            }

            const Real *d_init = InitialFluxes->FluxDeviceSlab;
            const Real *d_ref = RefinedFluxes->FluxDeviceSlab;
            const std::size_t init_dim_off = InitialFluxes->FluxDimOffset[dim];
            const std::size_t init_face =
                static_cast<std::size_t>(InitialFluxes->FluxFaceSize[dim]);
            const int init_nf = InitialFluxes->FluxNumFields;
            const std::size_t ref_dim_off = RefinedFluxes->FluxDimOffset[dim];
            const std::size_t ref_face = static_cast<std::size_t>(RefinedFluxes->FluxFaceSize[dim]);
            const int ref_nf = RefinedFluxes->FluxNumFields;

            // Scalarize slab strides and offsets before launch to avoid capturing host
            // arrays or `this` inside the GPU target lambda.
            const int dim0 = Dim[0];
            const int dim1 = Dim[1];
            const int rdim0 = RefinedDim[0];
            const int rdim1 = RefinedDim[1];
            const int ioff0 = InitialOffset[0];
            const int ioff1 = InitialOffset[1];
            const int ioff2 = InitialOffset[2];
            const int roff0 = RefinedOffset[0];
            const int roff1 = RefinedOffset[1];
            const int roff2 = RefinedOffset[2];
            const bool is_subling = (SUBlingGrid != FALSE);

            const int dim_idx = dim;
            const UfgPotInfo pinfo = query_ufg_potential(this, true);
            const Real *d_pot = pinfo.d_pot;
            const int pdim0 = pinfo.pdim[0], pdim1 = pinfo.pdim[1], pdim2 = pinfo.pdim[2];
            const int poff0 = pinfo.poff[0], poff1 = pinfo.poff[1], poff2 = pinfo.poff[2];
            enzo::exec::ExecPolicy pol;
            pol.allow_gpu = true;

            /* Update device BoundaryFluxesThisTimeStep directly when touching parent boundary. */
            if ((CorrectLeftBoundaryFlux || CorrectRightBoundaryFlux) &&
                CorrectParentBoundaryFlux && BoundaryFluxesThisTimeStep != NULL &&
                BoundaryFluxesThisTimeStep->FluxDeviceSlab != nullptr && d_ref != nullptr &&
                h_meta.nlist > 0 && nface > 0) {
              Real *d_bf = BoundaryFluxesThisTimeStep->FluxDeviceSlab;
              const std::size_t bf_dim_off = BoundaryFluxesThisTimeStep->FluxDimOffset[dim];
              const std::size_t bf_face =
                  static_cast<std::size_t>(BoundaryFluxesThisTimeStep->FluxFaceSize[dim]);
              const int bf_nf = BoundaryFluxesThisTimeStep->FluxNumFields;
              const int s0 = Start[0];
              const int s1 = Start[1];
              const int s2 = Start[2];
              const int gfs0 = GridFluxStartIndex[0];
              const int gfs1 = GridFluxStartIndex[1];
              const int gfs2 = GridFluxStartIndex[2];
              const int gfd0 = GridFluxDim[0];
              const int gfd1 = GridFluxDim[1];
              const bool do_lbf = (CorrectLeftBoundaryFlux != 0);
              const bool do_rbf = (CorrectRightBoundaryFlux != 0);
              const int nlist = h_meta.nlist;
              const int nbf_work = nlist * nface;
              // Map tid -> (fi, kk, jj, ii) between refined slab (ioff/dim) and parent
              // boundary slab (gfs/gfd) using linear face indexing.
              enzo::exec::parallel_for_1d(nbf_work, pol, [=](int tid) {
                const int fi = tid / nface;
                const int fpos = tid - fi * nface;
                const int kk = fpos / nplane;
                const int rem = fpos - kk * nplane;
                const int jj = rem / nx;
                const int ii = rem - jj * nx;
                const int fld = d_meta->list[fi];
                const std::size_t fidx = static_cast<std::size_t>(
                    ((kk + ioff2) * dim1 + (jj + ioff1)) * dim0 + (ii + ioff0));
                const std::size_t gfidx = static_cast<std::size_t>(
                    (s0 + ii - gfs0) + (s1 + jj - gfs1) * gfd0 + (s2 + kk - gfs2) * gfd1 * gfd0);
                if (do_lbf) {
                  d_bf[bf_dim_off + static_cast<std::size_t>(fld) * bf_face + gfidx] =
                      d_ref[ref_dim_off + static_cast<std::size_t>(fld) * ref_face + fidx];
                }
                if (do_rbf) {
                  d_bf[bf_dim_off + static_cast<std::size_t>(bf_nf + fld) * bf_face + gfidx] =
                      d_ref[ref_dim_off + static_cast<std::size_t>(ref_nf + fld) * ref_face + fidx];
                }
              });
            }

            // Scalarize grid metadata and field indices so the cell kernel captures only
            // device slab pointers and POD values.
            if ((CorrectLeftBaryonField || CorrectRightBaryonField) && d_init != nullptr &&
                d_ref != nullptr && nface > 0) {
              Real *d_slab = this->GetDeviceBaryonSlab();
              const int fstride = this->GetBaryonFieldStride();
              const int gd0 = GridDimension[0];
              const int gd1 = GridDimension[1];
              const int s0 = Start[0];
              const int s1 = Start[1];
              const int s2 = Start[2];
              const int off = Offset;
              const int coord_off = coord_offset;
              const bool do_left = (CorrectLeftBaryonField != 0);
              const bool do_right = (CorrectRightBaryonField != 0);
              const bool dual_e = (DualEnergyFormalism == TRUE);
              const bool use_mhd = (enzo::hydro::is_mhd(HydroMethod) != 0);
              const int rank = GridRank;
              const int dens_f = DensNum;
              const int ge_f = GENum;
              const int te_f = TENum;
              const int v1_f = Vel1Num;
              const int v2_f = Vel2Num;
              const int v3_f = Vel3Num;
              const int b1_f = B1Num;
              const int b2_f = B2Num;
              const int b3_f = B3Num;
              const Real tiny_v = static_cast<Real>(tiny_number);
              const Real min_col = min_color;
              const Real de_eta1 = static_cast<Real>(DualEnergyFormalismEta1);
              const enzo::eos::Params eos_p =
                  enzo::eos::make_params_at_time(EOSType, this->ReturnTime());

              // Assign one thread per left/right face cell pair (idx_l, idx_r) so distinct
              // threads never race on the same BaryonField cell.
              enzo::exec::parallel_for_1d(nface, pol, [=](int fpos) {
                const int kk = fpos / nplane;
                const int rem = fpos - kk * nplane;
                const int jj = rem / nx;
                const int ii = rem - jj * nx;
                const std::size_t idx_l =
                    (static_cast<std::size_t>(s2 + kk) * static_cast<std::size_t>(gd1) +
                     static_cast<std::size_t>(s1 + jj)) *
                        static_cast<std::size_t>(gd0) +
                    static_cast<std::size_t>(s0 + ii);
                const std::size_t idx_r = idx_l + static_cast<std::size_t>(off);

                const std::size_t fidx = static_cast<std::size_t>(
                    ((kk + ioff2) * dim1 + (jj + ioff1)) * dim0 + (ii + ioff0));
                const std::size_t rfidx =
                    is_subling ? static_cast<std::size_t>(
                                     ((kk + roff2) * rdim1 + (jj + roff1)) * rdim0 + (ii + roff0))
                               : fidx;

                // Snapshot pre-correction densities; scale conserved fields by rho0 and
                // FluxCorrection == 1 passive scalars to mass fractions before refluxing.
                const int nf_tot = d_meta->nfields;
                const int nlist = d_meta->nlist;
                const Real rho_l0 = d_slab[static_cast<std::size_t>(dens_f) * fstride + idx_l];
                const Real rho_r0 = d_slab[static_cast<std::size_t>(dens_f) * fstride + idx_r];

                for (int f = 0; f < nf_tot; ++f) {
                  Real *fp = d_slab + static_cast<std::size_t>(f) * fstride;
                  if (d_meta->is_cons_scale[f]) {
                    if (do_left)
                      fp[idx_l] *= rho_l0;
                    if (do_right)
                      fp[idx_r] *= rho_r0;
                  }
                  if (d_meta->is_species_scale[f]) {
                    if (do_left)
                      fp[idx_l] /= rho_l0;
                    if (do_right)
                      fp[idx_r] /= rho_r0;
                  }
                }

                // Apply flux deltas: SUBling flips sign and swaps ref_l/ref_r because
                // InitialFluxes belongs to this grid rather than the neighbor.
                const int sub_i = is_subling ? 1 : 0;
                Real wgrav_l = Real(0.0), wgrav_r = Real(0.0);
                if (d_pot != nullptr) {
                  const Real il_d =
                      d_init[init_dim_off + static_cast<std::size_t>(dens_f) * init_face + fidx];
                  const Real ir_d =
                      d_init[init_dim_off + static_cast<std::size_t>(init_nf + dens_f) * init_face +
                             fidx];
                  const Real rl_d =
                      d_ref[ref_dim_off + static_cast<std::size_t>(dens_f) * ref_face + rfidx];
                  const Real rr_d =
                      d_ref[ref_dim_off + static_cast<std::size_t>(ref_nf + dens_f) * ref_face +
                            rfidx];
                  const Real dl_d = !is_subling ? (il_d - rl_d) : -(il_d - rr_d);
                  const Real dr_d = !is_subling ? -(ir_d - rr_d) : (ir_d - rl_d);
                  if (do_left) {
                    wgrav_l = eval_ufg_potential_work_delta(d_pot, pdim0, pdim1, pdim2, poff0,
                                                            poff1, poff2, s0 + ii, s1 + jj, s2 + kk,
                                                            dim_idx, 0, sub_i, dl_d);
                  }
                  if (do_right) {
                    wgrav_r = eval_ufg_potential_work_delta(
                        d_pot, pdim0, pdim1, pdim2, poff0, poff1, poff2,
                        s0 + ii + ((dim_idx == 0) ? coord_off : 0),
                        s1 + jj + ((dim_idx == 1) ? coord_off : 0),
                        s2 + kk + ((dim_idx == 2) ? coord_off : 0), dim_idx, 1, sub_i, dr_d);
                  }
                }
                // Compute per-field deltas (adding Mullen+21 TE work) on left/right cells.
                bool undo_left = false;
                bool undo_right = false;
                for (int fi = 0; fi < nlist; ++fi) {
                  const int fld = d_meta->list[fi];
                  Real *fp = d_slab + static_cast<std::size_t>(fld) * fstride;
                  const Real init_l =
                      d_init[init_dim_off + static_cast<std::size_t>(fld) * init_face + fidx];
                  const Real init_r =
                      d_init[init_dim_off + static_cast<std::size_t>(init_nf + fld) * init_face +
                             fidx];
                  const Real ref_l =
                      d_ref[ref_dim_off + static_cast<std::size_t>(fld) * ref_face + rfidx];
                  const Real ref_r =
                      d_ref[ref_dim_off + static_cast<std::size_t>(ref_nf + fld) * ref_face +
                            rfidx];
                  const Real dl = (!is_subling ? (init_l - ref_l) : -(init_l - ref_r)) +
                                  ((fld == te_f) ? wgrav_l : Real(0.0));
                  const Real dr = (!is_subling ? -(init_r - ref_r) : (init_r - ref_l)) +
                                  ((fld == te_f) ? wgrav_r : Real(0.0));

                  // Floor color densities individually to min_col; on non-positive gas density
                  // or energy, roll back applied fields 0..fi and latch undo_left.
                  if (do_left && !undo_left) {
                    fp[idx_l] += dl;
                    if (d_meta->is_color_density[fi] && fp[idx_l] <= Real(0.0)) {
                      fp[idx_l] = min_col;
                    } else if (d_meta->is_pos_check[fi] && fp[idx_l] <= Real(0.0)) {
                      for (int u = 0; u <= fi; ++u) {
                        const int ufld = d_meta->list[u];
                        const Real u_il = d_init[init_dim_off +
                                                 static_cast<std::size_t>(ufld) * init_face + fidx];
                        const Real u_rl =
                            d_ref[ref_dim_off + static_cast<std::size_t>(ufld) * ref_face + rfidx];
                        const Real u_rr =
                            d_ref[ref_dim_off + static_cast<std::size_t>(ref_nf + ufld) * ref_face +
                                  rfidx];
                        const Real u_dl = (!is_subling ? (u_il - u_rl) : -(u_il - u_rr)) +
                                          ((ufld == te_f) ? wgrav_l : Real(0.0));
                        d_slab[static_cast<std::size_t>(ufld) * fstride + idx_l] -= u_dl;
                      }
                      undo_left = true;
                    }
                  }
                  // Mirror update and 0..fi rollback on idx_r using init_r and u_dr.
                  if (do_right && !undo_right) {
                    fp[idx_r] += dr;
                    if (d_meta->is_color_density[fi] && fp[idx_r] <= Real(0.0)) {
                      fp[idx_r] = min_col;
                    } else if (d_meta->is_pos_check[fi] && fp[idx_r] <= Real(0.0)) {
                      for (int u = 0; u <= fi; ++u) {
                        const int ufld = d_meta->list[u];
                        const Real u_ir =
                            d_init[init_dim_off +
                                   static_cast<std::size_t>(init_nf + ufld) * init_face + fidx];
                        const Real u_rl =
                            d_ref[ref_dim_off + static_cast<std::size_t>(ufld) * ref_face + rfidx];
                        const Real u_rr =
                            d_ref[ref_dim_off + static_cast<std::size_t>(ref_nf + ufld) * ref_face +
                                  rfidx];
                        const Real u_dr = (!is_subling ? -(u_ir - u_rr) : (u_ir - u_rl)) +
                                          ((ufld == te_f) ? wgrav_r : Real(0.0));
                        d_slab[static_cast<std::size_t>(ufld) * fstride + idx_r] -= u_dr;
                      }
                      undo_right = true;
                    }
                  }
                }

                // Convert conserved fields back from density-weighted form using updated
                // densities rho_l1/rho_r1 (unchanged for rolled-back cell sides).
                const Real rho_l1 = d_slab[static_cast<std::size_t>(dens_f) * fstride + idx_l];
                const Real rho_r1 = d_slab[static_cast<std::size_t>(dens_f) * fstride + idx_r];

                for (int f = 0; f < nf_tot; ++f) {
                  Real *fp = d_slab + static_cast<std::size_t>(f) * fstride;
                  if (d_meta->is_cons_scale[f]) {
                    if (do_left)
                      fp[idx_l] /= rho_l1;
                    if (do_right)
                      fp[idx_r] /= rho_r1;
                  }
                }

                // Enforce GasEnergy >= tiny_v and synchronize TotalEnergy under DualEnergyFormalism
                // (preserving Mullen+21 TE + wgrav in non-hypersonic cells via eta1 when d_pot != null).
                if (dual_e) {
                  for (int side = 0; side < 2; ++side) {
                    if ((side == 0 && !do_left) || (side == 1 && !do_right)) {
                      continue;
                    }
                    const std::size_t cidx = (side == 0) ? idx_l : idx_r;
                    const Real rho_c = (side == 0) ? rho_l1 : rho_r1;
                    const Real vx = d_slab[static_cast<std::size_t>(v1_f) * fstride + cidx];
                    const Real vy = (rank > 1)
                                        ? d_slab[static_cast<std::size_t>(v2_f) * fstride + cidx]
                                        : Real(0.0);
                    const Real vz = (rank > 2)
                                        ? d_slab[static_cast<std::size_t>(v3_f) * fstride + cidx]
                                        : Real(0.0);
                    const Real bx = use_mhd
                                        ? d_slab[static_cast<std::size_t>(b1_f) * fstride + cidx]
                                        : Real(0.0);
                    const Real by = use_mhd
                                        ? d_slab[static_cast<std::size_t>(b2_f) * fstride + cidx]
                                        : Real(0.0);
                    const Real bz = use_mhd
                                        ? d_slab[static_cast<std::size_t>(b3_f) * fstride + cidx]
                                        : Real(0.0);
                    sync_ufg_dual_energy_cell(
                        d_slab[static_cast<std::size_t>(te_f) * fstride + cidx],
                        d_slab[static_cast<std::size_t>(ge_f) * fstride + cidx], rho_c, vx, vy, vz,
                        bx, by, bz, rank, use_mhd, d_pot != nullptr, tiny_v, de_eta1, eos_p);
                  }
                }

                // Rescale FluxCorrection == 1 passive scalars back to partial densities.
                for (int f = 0; f < nf_tot; ++f) {
                  if (d_meta->is_species_scale[f]) {
                    Real *fp = d_slab + static_cast<std::size_t>(f) * fstride;
                    if (do_left)
                      fp[idx_l] *= rho_l1;
                    if (do_right)
                      fp[idx_r] *= rho_r1;
                  }
                }
              });
            }

            if (!enzo::target::unified_memory_compiled()) {
              enzo::device_pool::free_device_slab(d_meta, sizeof(FluxCorrectMeta));
            }
            // Step 4 (CPU path): Pre-scale, reflux Cartesian/cylindrical faces, and restore
            // conservative, dual-energy, and species fields.
          } else {
            for (field = 0; field < NumberOfBaryonFields; field++) {
              // Multiply faces by density to get conserved quantities
              // (only multiply fields which we are going to correct)
              if (HydroMethod != Zeus_Hydro &&
                  (RadiativeCooling == 0 ||
                   (FieldType[field] != TotalEnergy && FieldType[field] != InternalEnergy)) &&
                  MakeFieldConservative(FieldType[field])) {
                for (k = Start[2]; k <= End[2]; k++) {
                  for (j = Start[1]; j <= End[1]; j++) {
                    index = (k * GridDimension[1] + j) * GridDimension[0] + Start[0];
                    for (i = Start[0]; i <= End[0]; i++, index++) {
                      BaryonField[field][index] *= BaryonField[DensNum][index];
                      BaryonField[field][index + Offset] *= BaryonField[DensNum][index + Offset];
                    }
                  }
                }
              }

              // Divide species by densities so that at the end we can multiply
              // them by the new density (species are not otherwise modified --
              // see the next comment).  This ensures that the species are changed
              // to keep the same fractional density.
              if (FluxCorrection == 1) {  // Skip this routine when FluxCorrection = 2
                if (enzo::chem::is_passive_mass_scalar(FieldType[field]) &&
                    FieldTypeNoInterpolate(FieldType[field]) == FALSE &&
                    FieldTypeIsRadiation(FieldType[field]) == FALSE) {
                  for (k = Start[2]; k <= End[2]; k++) {
                    for (j = Start[1]; j <= End[1]; j++) {
                      index = (k * GridDimension[1] + j) * GridDimension[0] + Start[0];
                      for (i = Start[0]; i <= End[0]; i++, index++) {
                        BaryonField[field][index] /= BaryonField[DensNum][index];
                        BaryonField[field][index + Offset] /= BaryonField[DensNum][index + Offset];
                      }
                    }
                  }
                }
              }

              if (FieldTypeNoInterpolate(FieldType[field]) == FALSE
                  // Density, total energy, and internal energy were already
                  // added above.
                  && FieldType[field] != Density && FieldType[field] != TotalEnergy &&
                  FieldType[field] != InternalEnergy && FieldType[field] < ElectronDensity &&
                  FieldType[field] != DrivingField1 && FieldType[field] != DrivingField2 &&
                  FieldType[field] != DrivingField3 && FieldType[field] != GravPotential &&
                  FieldType[field] != DebugField) {
                fieldNumberList.push_back(field);
              }
            }

            /* Correct face for difference between refined and initial fluxes.
       (Don't do this for energy if radiative cooling is on because it's
       no longer conserved.  Similarly, don't do it for the species
       because they are not individually conserved either -- in fact,
       this could be done for the conserved quantities like charge,
       total number density summed over ionization, etc.) */

            const UfgPotInfo pinfo_cpu =
                (Coordinate == Cartesian) ? query_ufg_potential(this, false) : UfgPotInfo{};
            if (Coordinate == Cartesian) {
              const int sub_i = (SUBlingGrid != FALSE) ? 1 : 0;
              auto cpu_wgrav = [&](int ci, int cj, int ck, int side, int f_idx,
                                   int rf_idx) -> Real {
                if (pinfo_cpu.d_pot == nullptr) {
                  return Real(0.0);
                }
                Real d_dens = Real(0.0);
                if (side == 0) {
                  d_dens = (SUBlingGrid == FALSE)
                               ? (InitialFluxes->LeftFluxes[DensNum][dim][f_idx] -
                                  RefinedFluxes->LeftFluxes[DensNum][dim][f_idx])
                               : -(InitialFluxes->LeftFluxes[DensNum][dim][f_idx] -
                                   RefinedFluxes->RightFluxes[DensNum][dim][rf_idx]);
                } else {
                  d_dens = (SUBlingGrid == FALSE)
                               ? -(InitialFluxes->RightFluxes[DensNum][dim][f_idx] -
                                   RefinedFluxes->RightFluxes[DensNum][dim][f_idx])
                               : (InitialFluxes->RightFluxes[DensNum][dim][f_idx] -
                                  RefinedFluxes->LeftFluxes[DensNum][dim][rf_idx]);
                }
                return eval_ufg_potential_work_delta(
                    pinfo_cpu.d_pot, pinfo_cpu.pdim[0], pinfo_cpu.pdim[1], pinfo_cpu.pdim[2],
                    pinfo_cpu.poff[0], pinfo_cpu.poff[1], pinfo_cpu.poff[2], ci, cj, ck, dim, side,
                    sub_i, d_dens);
              };
              for (size_t index = 0; index < fieldNumberList.size(); ++index) {
                field = fieldNumberList[index];
                for (k = Start[2]; k <= End[2]; k++) {
                  for (j = Start[1]; j <= End[1]; j++) {
                    for (i = Start[0]; i <= End[0]; i++) {
                      /* Compute indexes. */

                      FieldIndex = (k * GridDimension[1] + j) * GridDimension[0] + i;
                      FluxIndex = ((k - Start[2] + InitialOffset[2]) * Dim[1] +
                                   (j - Start[1] + InitialOffset[1])) *
                                      Dim[0] +
                                  (i - Start[0] + InitialOffset[0]);

                      if (SUBlingGrid) {
                        RefinedFluxIndex = ((k - Start[2] + RefinedOffset[2]) * RefinedDim[1] +
                                            (j - Start[1] + RefinedOffset[1])) *
                                               RefinedDim[0] +
                                           (i - Start[0] + RefinedOffset[0]);

                      } else {
                        RefinedFluxIndex = FluxIndex;
                      }

                      GridFluxIndex = (i - GridFluxStartIndex[0]) +
                                      (j - GridFluxStartIndex[1]) * GridFluxDim[0] +
                                      (k - GridFluxStartIndex[2]) * GridFluxDim[1] * GridFluxDim[0];

                      if (CorrectLeftBoundaryFlux && CorrectParentBoundaryFlux) {
                        BoundaryFluxesThisTimeStep->LeftFluxes[field][dim][GridFluxIndex] =
                            RefinedFluxes->LeftFluxes[field][dim][FluxIndex];
                      }

                      // Apply left-cell flux correction (with optional Mullen+21 TE work).
                      const Real wgrav_l = (field == TENum && CorrectLeftBaryonField)
                                               ? cpu_wgrav(i, j, k, 0, FluxIndex, RefinedFluxIndex)
                                               : Real(0.0);
                      if (CorrectLeftBaryonField) {
                        if (SUBlingGrid == FALSE) {
                          CorrectionAmountLeft = InitialFluxes->LeftFluxes[field][dim][FluxIndex] -
                                                 RefinedFluxes->LeftFluxes[field][dim][FluxIndex] +
                                                 wgrav_l;
                          BaryonField[field][FieldIndex] += CorrectionAmountLeft;
                        } else {
                          CorrectionAmountLeft =
                              -(InitialFluxes->LeftFluxes[field][dim][FluxIndex] -
                                RefinedFluxes->RightFluxes[field][dim][RefinedFluxIndex]) +
                              wgrav_l;
                          BaryonField[field][FieldIndex] += CorrectionAmountLeft;
                        }
                      }

                      if (CorrectRightBoundaryFlux && CorrectParentBoundaryFlux) {
                        BoundaryFluxesThisTimeStep->RightFluxes[field][dim][GridFluxIndex] =
                            RefinedFluxes->RightFluxes[field][dim][FluxIndex];
                      }

                      const Real wgrav_r = (field == TENum && CorrectRightBaryonField)
                                               ? cpu_wgrav(i + ((dim == 0) ? coord_offset : 0),
                                                           j + ((dim == 1) ? coord_offset : 0),
                                                           k + ((dim == 2) ? coord_offset : 0), 1,
                                                           FluxIndex, RefinedFluxIndex)
                                               : Real(0.0);
                      /* Apply right-cell flux correction (swapping sides for SUBling faces). */
                      if (CorrectRightBaryonField) {
                        if (SUBlingGrid == FALSE) {
                          CorrectionAmountRight =
                              -(InitialFluxes->RightFluxes[field][dim][FluxIndex] -
                                RefinedFluxes->RightFluxes[field][dim][FluxIndex]) +
                              wgrav_r;
                          BaryonField[field][FieldIndex + Offset] += CorrectionAmountRight;
                        } else {
                          CorrectionAmountRight =
                              InitialFluxes->RightFluxes[field][dim][FluxIndex] -
                              RefinedFluxes->LeftFluxes[field][dim][RefinedFluxIndex] + wgrav_r;
                          BaryonField[field][FieldIndex + Offset] += CorrectionAmountRight;
                        }
                      }

                      /* Floor non-positive colour densities individually without rolling back
                         gas, metal, and momentum corrections. */
                      if (FieldTypeIsDensity(FieldType[field]) == TRUE &&
                          FieldType[field] != Density) {
                        if (CorrectLeftBaryonField && BaryonField[field][FieldIndex] <= 0)
                          BaryonField[field][FieldIndex] = min_color;
                        /* Roll back right-cell updates (including Mullen+21 TE work) if <= 0. */
                        if (CorrectRightBaryonField && BaryonField[field][FieldIndex + Offset] <= 0)
                          BaryonField[field][FieldIndex + Offset] = min_color;
                      } else if (FieldType[field] == Density || FieldType[field] == TotalEnergy ||
                                 FieldType[field] == InternalEnergy) {
                        /* Roll back left-cell updates (including Mullen+21 TE work) if <= 0. */
                        if (CorrectLeftBaryonField && BaryonField[field][FieldIndex] <= 0) {
                          const Real undo_w_l =
                              (pinfo_cpu.d_pot != nullptr)
                                  ? cpu_wgrav(i, j, k, 0, FluxIndex, RefinedFluxIndex)
                                  : Real(0.0);
                          if (SUBlingGrid == FALSE) {
                            if (debug)
                              enzo::print(
                                  "P({}) -- CFRFl warn: {:e} {:e} {:e} {:e} {} {} {} {} [{}]\n",
                                  MyProcessorNumber, BaryonField[field][FieldIndex],
                                  InitialFluxes->LeftFluxes[field][dim][FluxIndex],
                                  RefinedFluxes->LeftFluxes[field][dim][FluxIndex],
                                  CorrectionAmountLeft, i, j, k, dim, field);
                            for (size_t undoIndex = 0; undoIndex < fieldNumberList.size();
                                 ++undoIndex) {
                              ffield = fieldNumberList[undoIndex];
                              if (undoIndex <= index) {
                                BaryonField[ffield][FieldIndex] -=
                                    (InitialFluxes->LeftFluxes[ffield][dim][FluxIndex] -
                                     RefinedFluxes->LeftFluxes[ffield][dim][FluxIndex] +
                                     ((ffield == TENum) ? undo_w_l : Real(0.0)));
                              }
                              RefinedFluxes->LeftFluxes[ffield][dim][FluxIndex] =
                                  InitialFluxes->LeftFluxes[ffield][dim][FluxIndex];
                            }
                            // SUBling left-cell rollback swaps Left/Right refined flux sides.
                          } else {
                            if (debug)
                              enzo::print(
                                  "P({}) -- CFRFlS warn: {:e} {:e} {:e} {:e} {} {} {} {} [{}]\n",
                                  MyProcessorNumber, BaryonField[field][FieldIndex],
                                  InitialFluxes->LeftFluxes[field][dim][FluxIndex],
                                  RefinedFluxes->RightFluxes[field][dim][RefinedFluxIndex],
                                  CorrectionAmountLeft, i, j, k, dim, field);
                            for (size_t undoIndex = 0; undoIndex < fieldNumberList.size();
                                 ++undoIndex) {
                              ffield = fieldNumberList[undoIndex];
                              if (undoIndex <= index) {
                                BaryonField[ffield][FieldIndex] -=
                                    -(InitialFluxes->LeftFluxes[ffield][dim][FluxIndex] -
                                      RefinedFluxes->RightFluxes[ffield][dim][RefinedFluxIndex]) +
                                    ((ffield == TENum) ? undo_w_l : Real(0.0));
                              }
                              RefinedFluxes->RightFluxes[ffield][dim][RefinedFluxIndex] =
                                  InitialFluxes->LeftFluxes[ffield][dim][FluxIndex];
                            }
                          }
                        }

                        /* Roll back right-cell updates (including Mullen+21 TE work) if <= 0. */
                        if (CorrectRightBaryonField &&
                            BaryonField[field][FieldIndex + Offset] <= 0) {
                          const Real undo_w_r = (pinfo_cpu.d_pot != nullptr)
                                                    ? cpu_wgrav(i + ((dim == 0) ? coord_offset : 0),
                                                                j + ((dim == 1) ? coord_offset : 0),
                                                                k + ((dim == 2) ? coord_offset : 0),
                                                                1, FluxIndex, RefinedFluxIndex)
                                                    : Real(0.0);
                          if (SUBlingGrid == FALSE) {
                            if (debug)
                              enzo::print(
                                  "P({}) -- CFRFr warn: {:e} {:e} {:e} {:e} {} {} {} {} [{}]\n",
                                  MyProcessorNumber, BaryonField[field][FieldIndex],
                                  InitialFluxes->RightFluxes[field][dim][FluxIndex],
                                  RefinedFluxes->RightFluxes[field][dim][FluxIndex],
                                  CorrectionAmountRight, i, j, k, dim, field);
                            for (size_t undoIndex = 0; undoIndex < fieldNumberList.size();
                                 ++undoIndex) {
                              ffield = fieldNumberList[undoIndex];
                              if (undoIndex <= index) {
                                BaryonField[ffield][FieldIndex + Offset] -=
                                    -(InitialFluxes->RightFluxes[ffield][dim][FluxIndex] -
                                      RefinedFluxes->RightFluxes[ffield][dim][FluxIndex]) +
                                    ((ffield == TENum) ? undo_w_r : Real(0.0));
                              }
                              RefinedFluxes->RightFluxes[ffield][dim][FluxIndex] =
                                  InitialFluxes->RightFluxes[ffield][dim][FluxIndex];
                            }
                            // SUBling right-cell rollback swaps Left/Right refined flux sides.
                          } else {
                            if (debug)
                              enzo::print(
                                  "P({}) -- CFRFrS warn: {:e} {:e} {:e} {:e} {} {} {} {} [{}]\n",
                                  MyProcessorNumber, BaryonField[field][FieldIndex],
                                  InitialFluxes->LeftFluxes[field][dim][FluxIndex],
                                  RefinedFluxes->RightFluxes[field][dim][RefinedFluxIndex],
                                  CorrectionAmountRight, i, j, k, dim, field);
                            for (size_t undoIndex = 0; undoIndex < fieldNumberList.size();
                                 ++undoIndex) {
                              ffield = fieldNumberList[undoIndex];
                              if (undoIndex <= index) {
                                BaryonField[ffield][FieldIndex + Offset] -=
                                    (InitialFluxes->RightFluxes[ffield][dim][FluxIndex] -
                                     RefinedFluxes->LeftFluxes[ffield][dim][RefinedFluxIndex] +
                                     ((ffield == TENum) ? undo_w_r : Real(0.0)));
                              }
                              RefinedFluxes->LeftFluxes[ffield][dim][RefinedFluxIndex] =
                                  InitialFluxes->RightFluxes[ffield][dim][FluxIndex];
                            }
                          }
                        }
                      }
                    }  // for (i = Start[0]; i <= End[0]; i++)
                  }  // for (j = Start[1]; j <= End[1]; j++)
                }  // for (k = Start[2]; k <= End[2]; k++)
              }  // for (size_t index = 0; index < fieldNumberList.size(); ++index)
            }

            if (Coordinate == Cylindrical) {
              FLOAT xr, xl, xc, geofacr, geofacl;
              for (size_t index = 0; index < fieldNumberList.size(); ++index) {
                field = fieldNumberList[index];
                for (k = Start[2]; k <= End[2]; k++) {
                  for (j = Start[1]; j <= End[1]; j++) {
                    for (i = Start[0]; i <= End[0]; i++) {
                      /* Compute indexes. */
                      FieldIndex = (k * GridDimension[1] + j) * GridDimension[0] + i;
                      FluxIndex =
                          ((k - Start[2]) * Dim[1] + (j - Start[1])) * Dim[0] + (i - Start[0]);
                      GridFluxIndex = (i - GridFluxStartIndex[0]) +
                                      (j - GridFluxStartIndex[1]) * GridFluxDim[0] +
                                      (k - GridFluxStartIndex[2]) * GridFluxDim[1] * GridFluxDim[0];
                      if (dim == 0) {
                        /* Left side */
                        xr = CellLeftEdge[0][i] + CellWidth[0][i];
                        xc = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
                        geofacr = xr / xc;
                        BaryonField[field][FieldIndex] +=
                            (InitialFluxes->LeftFluxes[field][dim][FluxIndex] -
                             RefinedFluxes->LeftFluxes[field][dim][FluxIndex]) *
                            geofacr;

                        /* Right side */
                        xl = CellLeftEdge[0][i + Offset];
                        xc = xl + 0.5 * CellWidth[0][i + Offset];
                        geofacl = xl / xc;
                        BaryonField[field][FieldIndex + Offset] -=
                            (InitialFluxes->RightFluxes[field][dim][FluxIndex] -
                             RefinedFluxes->RightFluxes[field][dim][FluxIndex]) *
                            geofacl;
                      }
                      if (dim == 1) {
                        /* Left side */
                        BaryonField[field][FieldIndex] +=
                            (InitialFluxes->LeftFluxes[field][dim][FluxIndex] -
                             RefinedFluxes->LeftFluxes[field][dim][FluxIndex]);
                        /* Right side */
                        BaryonField[field][FieldIndex + Offset] -=
                            (InitialFluxes->RightFluxes[field][dim][FluxIndex] -
                             RefinedFluxes->RightFluxes[field][dim][FluxIndex]);
                      }
                      if (dim == 2) {
                        /* Left side */
                        xc = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
                        BaryonField[field][FieldIndex] +=
                            (InitialFluxes->LeftFluxes[field][dim][FluxIndex] -
                             RefinedFluxes->LeftFluxes[field][dim][FluxIndex]) *
                            xc;
                        /* Right side */
                        xl = CellLeftEdge[0][i + Offset];
                        xc = xl + 0.5 * CellWidth[0][i + Offset];
                        BaryonField[field][FieldIndex + Offset] -=
                            (InitialFluxes->RightFluxes[field][dim][FluxIndex] -
                             RefinedFluxes->RightFluxes[field][dim][FluxIndex]) *
                            xc;
                      }
                      /* Check for positivity and undo flux correction if negative */
                      if ((FieldType[field] == Density || FieldType[field] == TotalEnergy ||
                           FieldType[field] == InternalEnergy ||
                           (FieldType[field] >= ElectronDensity &&
                            FieldType[field] <= ExtraType1)) &&
                          BaryonField[field][FieldIndex] <= 0) {
                        /* If new density & energy is < 0 then undo the flux correction. */
                        for (size_t undoIndex = 0; undoIndex < fieldNumberList.size();
                             ++undoIndex) {
                          ffield = fieldNumberList[undoIndex];
                          if (undoIndex <= index) {
                            BaryonField[ffield][FieldIndex] -=
                                (InitialFluxes->LeftFluxes[ffield][dim][FluxIndex] -
                                 RefinedFluxes->LeftFluxes[ffield][dim][FluxIndex]);
                          }
                          RefinedFluxes->LeftFluxes[ffield][dim][FluxIndex] =
                              InitialFluxes->LeftFluxes[ffield][dim][FluxIndex];
                        }
                      }
                      if ((FieldType[field] == Density || FieldType[field] == TotalEnergy ||
                           FieldType[field] == InternalEnergy ||
                           (FieldType[field] >= ElectronDensity &&
                            FieldType[field] <= ExtraType1)) &&
                          BaryonField[field][FieldIndex + Offset] <= 0.0) {
                        /* If new density & energy is < 0 then undo the flux correction. */
                        for (size_t undoIndex = 0; undoIndex < fieldNumberList.size();
                             ++undoIndex) {
                          ffield = fieldNumberList[undoIndex];
                          if (undoIndex <= index) {
                            BaryonField[ffield][FieldIndex + Offset] +=
                                (InitialFluxes->RightFluxes[ffield][dim][FluxIndex] -
                                 RefinedFluxes->RightFluxes[ffield][dim][FluxIndex]);
                          }
                          RefinedFluxes->RightFluxes[ffield][dim][FluxIndex] =
                              InitialFluxes->RightFluxes[ffield][dim][FluxIndex];
                        }
                      }
                    }  // i
                  }  // j
                }  // k
              }
            }  // if (Cylindrical)

            /* Return faces to original quantity. */

            if (HydroMethod != Zeus_Hydro) {
              for (field = 0; field < NumberOfBaryonFields; field++) {
                if (MakeFieldConservative(FieldType[field])) {
                  if (RadiativeCooling == 0 ||
                      (FieldType[field] != TotalEnergy && FieldType[field] != InternalEnergy)) {
                    for (k = Start[2]; k <= End[2]; k++) {
                      for (j = Start[1]; j <= End[1]; j++) {
                        index = (k * GridDimension[1] + j) * GridDimension[0] + Start[0];
                        for (i = Start[0]; i <= End[0]; i++, index++) {
                          BaryonField[field][index] /= BaryonField[DensNum][index];
                          BaryonField[field][index + Offset] /=
                              BaryonField[DensNum][index + Offset];
                        }
                      }
                    }
                  }
                }
              }
            }

            /* If appropriate, restore consistency between total and internal
       energy in corrected faces. */

            if (DualEnergyFormalism == TRUE) {
              const bool use_mhd_cpu = (enzo::hydro::is_mhd(HydroMethod) != 0);
              const bool has_grav_l = (pinfo_cpu.d_pot != nullptr) && (CorrectLeftBaryonField != 0);
              const bool has_grav_r =
                  (pinfo_cpu.d_pot != nullptr) && (CorrectRightBaryonField != 0);
              const Real tiny_v = static_cast<Real>(tiny_number);
              const Real de_eta1 = static_cast<Real>(DualEnergyFormalismEta1);
              const enzo::eos::Params eos_p =
                  enzo::eos::make_params_at_time(EOSType, this->ReturnTime());
              for (k = Start[2]; k <= End[2]; k++) {
                for (j = Start[1]; j <= End[1]; j++) {
                  i1 = (k * GridDimension[1] + j) * GridDimension[0] + Start[0];
                  i2 = i1 + Offset;
                  for (i = Start[0]; i <= End[0]; i++, i1++, i2++) {
                    const Real vy1 = (GridRank > 1) ? BaryonField[Vel2Num][i1] : Real(0.0);
                    const Real vz1 = (GridRank > 2) ? BaryonField[Vel3Num][i1] : Real(0.0);
                    const Real bx1 = use_mhd_cpu ? BaryonField[B1Num][i1] : Real(0.0);
                    const Real by1 = use_mhd_cpu ? BaryonField[B2Num][i1] : Real(0.0);
                    const Real bz1 = use_mhd_cpu ? BaryonField[B3Num][i1] : Real(0.0);
                    sync_ufg_dual_energy_cell(BaryonField[TENum][i1], BaryonField[GENum][i1],
                                              BaryonField[DensNum][i1], BaryonField[Vel1Num][i1],
                                              vy1, vz1, bx1, by1, bz1, GridRank, use_mhd_cpu,
                                              has_grav_l, tiny_v, de_eta1, eos_p);
                    const Real vy2 = (GridRank > 1) ? BaryonField[Vel2Num][i2] : Real(0.0);
                    const Real vz2 = (GridRank > 2) ? BaryonField[Vel3Num][i2] : Real(0.0);
                    const Real bx2 = use_mhd_cpu ? BaryonField[B1Num][i2] : Real(0.0);
                    const Real by2 = use_mhd_cpu ? BaryonField[B2Num][i2] : Real(0.0);
                    const Real bz2 = use_mhd_cpu ? BaryonField[B3Num][i2] : Real(0.0);
                    sync_ufg_dual_energy_cell(BaryonField[TENum][i2], BaryonField[GENum][i2],
                                              BaryonField[DensNum][i2], BaryonField[Vel1Num][i2],
                                              vy2, vz2, bx2, by2, bz2, GridRank, use_mhd_cpu,
                                              has_grav_r, tiny_v, de_eta1, eos_p);
                  }
                }
              }  // end: loop over faces
            }  // end: if (DualEnergyFormalism)

            /* Multiply species by density to return from fractional to real
         density. (see comments above regarding species). */

            if (FluxCorrection == 1) {
              for (field = 0; field < NumberOfBaryonFields; field++)
                if (enzo::chem::is_passive_mass_scalar(FieldType[field]) &&
                    FieldTypeNoInterpolate(FieldType[field]) == FALSE &&
                    FieldTypeIsRadiation(FieldType[field]) == FALSE)
                  for (k = Start[2]; k <= End[2]; k++)
                    for (j = Start[1]; j <= End[1]; j++) {
                      index = (k * GridDimension[1] + j) * GridDimension[0] + Start[0];
                      for (i = Start[0]; i <= End[0]; i++, index++) {
                        BaryonField[field][index] *= BaryonField[DensNum][index];
                        BaryonField[field][index + Offset] *= BaryonField[DensNum][index + Offset];
                      }
                    }
            }
          }  // else (!use_gpu_flux)

        }  // if( CorrectLeftBaryonField || CorrectRightBaryonField)

      }  // end: if GridDimension[dim] > 1
      // Step 5: Delete RefinedFluxes buffers for legacy non-slab allocations only;
      // slab-backed fluxes are reused across subgrids and freed via DeleteFluxes.

      if (RefinedFluxes->FluxHostSlab == nullptr && RefinedFluxes->FluxDeviceSlab == nullptr) {
        for (field = 0; field < NumberOfBaryonFields; field++) {
          delete[] RefinedFluxes->LeftFluxes[field][dim];
          delete[] RefinedFluxes->RightFluxes[field][dim];
          RefinedFluxes->LeftFluxes[field][dim] = NULL;
          RefinedFluxes->RightFluxes[field][dim] = NULL;
        }
      }

    }  // next dimension
#ifdef TRANSFER
    this->MarkRTFieldsDirty();
    this->MarkKdissH2IDirty();
#endif
  }  // Number of baryons fields > 0

  return SUCCESS;
}

// Purpose: Level-batched GPU driver for rank-local conservative AMR refluxing
// called from UpdateFromFinerGrids (and as the local-overlap pass of
// UpdateFromFinerGridsFluxLevelDeviceAllRanks).
//
// Algorithm:
//   Step 1: Check GPU/hydro/Cartesian preconditions and verify uniform
//           (GridRank, NumberOfBaryonFields, FieldType) across local parents.
//   Step 2: Gather rank-local proper subgrid and external SUBling UfgPairEntry
//           descriptors, requiring device-valid child BoundaryFluxes slabs.
//   Step 3: Delegate wave-coalesced GPU boundary-flux replacement and cell
//           refluxing to execute_ufg_flux_pairs_device.
//
// Residency & Invariants:
//   Processes only rank-local pairs (ProcessorNumber == MyProcessorNumber) with
//   zero MPI collectives. Returns false on any precondition failure so the caller
//   falls back cleanly to per-grid host refluxing.
bool enzo::level::LevelPipeline::UpdateFromFinerGridsFluxLevelDevice(
    HierarchyEntry *Grids[], const int *local_flux_grids, int nloc_flux, int NumberOfSubgrids[],
    fluxes **SubgridFluxesEstimate[], LevelHierarchyEntry *SUBlingList[], TopGridData *MetaData) {
  if (!enzo::target::gpu_active() || !enzo::hydro::is_active(HydroMethod) ||
      Coordinate != Cartesian) {
    return false;
  }
  if (nloc_flux <= 0) {
    return true;
  }

  static thread_local std::vector<UfgPairEntry> pairs;
  static thread_local std::vector<grid *> touched_parents;
  pairs.clear();
  touched_parents.clear();
  pairs.reserve(static_cast<std::size_t>(nloc_flux) * 4u);
  touched_parents.reserve(static_cast<std::size_t>(nloc_flux));

  int ref_rank = -1;
  int ref_nbf = -1;
  int ref_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  int DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
  int B1Num = 0, B2Num = 0, B3Num = 0;

  // Step 1: Validate uniform (rank, nbf, FieldType) across local parents and
  // identify physical field indices once for the level batch.
  for (int idx = 0; idx < nloc_flux; ++idx) {
    const int g1 = local_flux_grids[idx];
    grid *parent = Grids[g1]->GridData;
    if (parent == nullptr || parent->ProcessorNumber != MyProcessorNumber) {
      continue;
    }
    if (parent->NumberOfBaryonFields <= 0) {
      continue;
    }
    if (ref_nbf < 0) {
      ref_rank = parent->GridRank;
      ref_nbf = parent->NumberOfBaryonFields;
      for (int f = 0; f < ref_nbf; ++f) {
        ref_ft[f] = parent->FieldType[f];
      }
      if (parent->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum,
                                             B1Num, B2Num, B3Num) == FAIL) {
        return false;
      }
    } else {
      if (parent->GridRank != ref_rank || parent->NumberOfBaryonFields != ref_nbf ||
          std::memcmp(parent->FieldType, ref_ft, static_cast<std::size_t>(ref_nbf) * sizeof(int)) !=
              0) {
        return false;
      }
    }

    const int bf_slot = NumberOfSubgrids[g1] - 1;
    fluxes *bf_flux = (bf_slot >= 0) ? SubgridFluxesEstimate[g1][bf_slot] : nullptr;
    const int cur_parent_idx = static_cast<int>(touched_parents.size());
    bool parent_has_pair = false;

    // Step 2a: Collect rank-local proper subgrids referencing SubgridFluxesEstimate[g1][loc_sub].
    HierarchyEntry *LocNextGrid = Grids[g1]->NextGridNextLevel;
    int loc_sub = 0;
    while (LocNextGrid != NULL) {
      grid *child = LocNextGrid->GridData;
      if (child != nullptr && child->ProcessorNumber == MyProcessorNumber) {
        if (child->NumberOfBaryonFields > 0) {
          if (child->NumberOfBaryonFields != ref_nbf || child->GridRank != ref_rank) {
            return false;
          }
          if (child->BoundaryFluxes == NULL) {
            child->PrepareBoundaryFluxes();
          }
          if (!child->BoundaryFluxes->FluxDeviceValid ||
              child->BoundaryFluxes->FluxDeviceSlab == nullptr) {
            return false;
          }
          fluxes *init_f = SubgridFluxesEstimate[g1][loc_sub];
          if (init_f == nullptr) {
            return false;
          }
          UfgPairEntry pe{};
          pe.parent = parent;
          pe.child = child;
          pe.child_flux = child->BoundaryFluxes;
          pe.init_flux = init_f;
          pe.bf_flux = bf_flux;
          pe.parent_idx = cur_parent_idx;
          pe.is_subling = false;
          pairs.push_back(pe);
          parent_has_pair = true;
        }
      }
      LocNextGrid = LocNextGrid->NextGridThisLevel;
      loc_sub++;
    }

    // Step 2b: Collect rank-local external SUBlings referencing the parent boundary slot bf_flux.
    LevelHierarchyEntry *LocNextEntry = SUBlingList[g1];
    while (LocNextEntry != NULL) {
      if (LocNextEntry->GridHierarchyEntry->ParentGrid != Grids[g1]) {
        grid *child = LocNextEntry->GridData;
        if (child != nullptr && child->ProcessorNumber == MyProcessorNumber) {
          if (child->NumberOfBaryonFields > 0) {
            if (child->NumberOfBaryonFields != ref_nbf || child->GridRank != ref_rank) {
              return false;
            }
            if (child->BoundaryFluxes == NULL) {
              child->PrepareBoundaryFluxes();
            }
            if (!child->BoundaryFluxes->FluxDeviceValid ||
                child->BoundaryFluxes->FluxDeviceSlab == nullptr) {
              return false;
            }
            if (bf_flux == nullptr) {
              return false;
            }
            UfgPairEntry pe{};
            pe.parent = parent;
            pe.child = child;
            pe.child_flux = child->BoundaryFluxes;
            pe.init_flux = bf_flux;
            pe.bf_flux = bf_flux;
            pe.parent_idx = cur_parent_idx;
            pe.is_subling = true;
            pairs.push_back(pe);
            parent_has_pair = true;
          }
        }
      }
      LocNextEntry = LocNextEntry->NextGridThisLevel;
    }

    if (parent_has_pair) {
      touched_parents.push_back(parent);
    }
  }

  // Step 3: Execute batched GPU boundary-flux replacement and wave-ordered cell refluxing.
  const int ufg_level = touched_parents.empty() ? 0 : touched_parents[0]->GetLevel();
  return execute_ufg_flux_pairs_device(pairs, touched_parents, ref_rank, ref_nbf, ref_ft, DensNum,
                                       GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num, B3Num,
                                       MetaData, ufg_level);
}

// Purpose & pipeline role:
//   All-ranks GPU-resident coalesced conservative refluxing called from
//   UpdateFromFinerGrids. Downsamples outbound child/SUBling boundary fluxes on
//   GPU into one coalesced peer send slab (Tag::kUfgFlux), overlaps rank-local
//   GPU refluxing while MPI transfers are in flight, and applies received fluxes
//   via execute_ufg_flux_pairs_device.
//
// Algorithm steps (matching inline markers):
//   Pre-flight: Classify all proper subgrids and external SUBlings into rank-local
//               vs peer-grouped send/recv RemoteFluxItem lists, validate uniform
//               local parent schema and device-valid child flux slabs, and agree
//               globally on eligibility via MPI_Allreduce(MPI_LAND).
//   Step 1: Sort peers deterministically, compute contiguous peer slab spans,
//           allocate device-backed SendRecvSlabPair buffers, and pre-post irecv_large.
//   Step 2: Downsample outbound cross-rank child fluxes on GPU (ufg_project_flux
//           into packed send_slab via 256-cell tiles), D2H once, and issue isend_large.
//   Step 3: Overlap rank-local UpdateFromFinerGridsFluxLevelDevice while MPI runs.
//   Step 4: MPI_Waitall, sync recv_slab H2D once, wrap received slices as remote
//           UfgPairEntry items, and apply execute_ufg_flux_pairs_device.
//
// Collective & residency invariants:
//   Disabled under BITWISE_IDENTICALITY or FORCE_MSG_PROGRESS. Eligibility is
//   strictly rank-symmetric via MPI_Allreduce(MPI_LAND), and sorted peer spans
//   guarantee identical send/receive buffer ordering across ranks.
bool enzo::level::LevelPipeline::UpdateFromFinerGridsFluxLevelDeviceAllRanks(
    [[maybe_unused]] int level, [[maybe_unused]] HierarchyEntry *Grids[],
    [[maybe_unused]] int NumberOfGrids, [[maybe_unused]] int NumberOfSubgrids[],
    [[maybe_unused]] fluxes **SubgridFluxesEstimate[],
    [[maybe_unused]] LevelHierarchyEntry *SUBlingList[], [[maybe_unused]] TopGridData *MetaData) {
#if defined(BITWISE_IDENTICALITY) || defined(FORCE_MSG_PROGRESS) || !defined(USE_MPI)
  return false;
#else
  if (NumberOfGrids <= 0 || NumberOfProcessors <= 1 || !enzo::target::gpu_active() ||
      !enzo::hydro::is_active(HydroMethod) || Coordinate != Cartesian || !FluxCorrection) {
    return false;
  }

  struct RemoteFluxItem {
    grid *parent = nullptr;
    grid *child = nullptr;
    fluxes *init_flux = nullptr;
    fluxes *bf_flux = nullptr;
    int parent_g1 = 0;
    int sub_idx = -1;
    int parent_idx = 0;
    bool is_subling = false;
    int rf[MAX_DIMENSION] = {1, 1, 1};
    int child_dims[MAX_DIMENSION][3] = {{1, 1, 1}, {1, 1, 1}, {1, 1, 1}};
    int pdims[MAX_DIMENSION][3] = {{1, 1, 1}, {1, 1, 1}, {1, 1, 1}};
    std::size_t p_dim_off[MAX_DIMENSION] = {0, 0, 0};
    std::size_t p_face[MAX_DIMENSION] = {0, 0, 0};
    int nbf = 0;
    std::size_t buf_offset = 0;
    std::size_t total_elems = 0;
  };

  struct PeerSpan {
    int peer = 0;
    std::size_t offset = 0;
    std::size_t count = 0;
  };

  // Per-level epoch-keyed topology & geometry plan cache for cross-rank UFG flux exchange:
  // skips O(N_grids + N_subgrids + N_sublings) serial scans and compute_flux_geom across
  // unchanged subcycles between RebuildHierarchy calls while re-binding live SubgridFluxesEstimate
  // and FluxDeviceSlab pointers every step.
  struct CachedUfgAllRanksPlan {
    bool valid = false;
    std::uint64_t lvl_sib_ep = 0u;
    std::uint64_t ch_sib_ep = 0u;
    std::uint64_t lvl_topo_ep = 0u;
    std::uint64_t ch_topo_ep = 0u;
    int num_grids = 0;
    grid *first_grid = nullptr;
    std::uint64_t first_grid_id = 0u;
    grid *last_grid = nullptr;
    std::uint64_t last_grid_id = 0u;
    grid *first_child = nullptr;
    std::uint64_t first_child_id = 0u;
    int ref_rank = -1;
    int ref_nbf = -1;
    int ref_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    int DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
    int B1Num = 0, B2Num = 0, B3Num = 0;
    std::vector<int> local_flux_grids;
    std::vector<grid *> local_check_children;
    std::vector<std::pair<int, int>> local_check_sfe;
    std::vector<PeerSpan> send_spans;
    std::vector<PeerSpan> recv_spans;
    std::vector<RemoteFluxItem> flat_sends;
    std::vector<RemoteFluxItem> flat_recvs;
    std::vector<grid *> recv_touched_parents;
    std::size_t total_send_elems = 0u;
    std::size_t total_recv_elems = 0u;
    bool any_cross_rank_global = true;
  };
  thread_local CachedUfgAllRanksPlan s_ufg_ar_plans[MAX_DEPTH_OF_HIERARCHY];

  // Validate whether the cached level plan still matches live sibling/topology epochs.
  const bool plan_cacheable = (level >= 0 && level + 1 < MAX_DEPTH_OF_HIERARCHY);
  const std::uint64_t cur_lvl_sib_ep = plan_cacheable ? GetLevelSiblingEpoch(level) : 0u;
  const std::uint64_t cur_ch_sib_ep = plan_cacheable ? GetLevelSiblingEpoch(level + 1) : 0u;
  const std::uint64_t cur_lvl_topo_ep =
      plan_cacheable ? enzo::mpi::level_topology_epoch(level) : 0u;
  const std::uint64_t cur_ch_topo_ep =
      plan_cacheable ? enzo::mpi::level_topology_epoch(level + 1) : 0u;
  grid *const g_first = Grids[0]->GridData;
  grid *const g_last = Grids[NumberOfGrids - 1]->GridData;
  grid *g_first_ch = nullptr;
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    if (Grids[g1]->NextGridNextLevel != nullptr) {
      g_first_ch = Grids[g1]->NextGridNextLevel->GridData;
      break;
    }
  }
  CachedUfgAllRanksPlan *const cp = plan_cacheable ? &s_ufg_ar_plans[level] : nullptr;
  bool plan_hit =
      (cp != nullptr && cp->valid && cur_lvl_sib_ep != 0u && cur_ch_sib_ep != 0u &&
       cur_lvl_topo_ep != 0u && cur_ch_topo_ep != 0u && cp->lvl_sib_ep == cur_lvl_sib_ep &&
       cp->ch_sib_ep == cur_ch_sib_ep && cp->lvl_topo_ep == cur_lvl_topo_ep &&
       cp->ch_topo_ep == cur_ch_topo_ep && cp->num_grids == NumberOfGrids &&
       cp->first_grid == g_first && cp->first_grid_id == g_first->GetGridInstanceID() &&
       cp->last_grid == g_last && cp->last_grid_id == g_last->GetGridInstanceID() &&
       cp->first_child == g_first_ch &&
       (g_first_ch == nullptr || cp->first_child_id == g_first_ch->GetGridInstanceID()));

  // Compute parent-resolution downsampled face dimensions and packed offsets per axis.
  auto compute_flux_geom = [&](grid *parent, grid *child, RemoteFluxItem &it) -> bool {
    const int nbf = (child->ProcessorNumber == MyProcessorNumber) ? child->NumberOfBaryonFields
                                                                  : parent->NumberOfBaryonFields;
    const int rank = parent->GridRank;
    if (nbf <= 0 || rank <= 0) {
      return false;
    }
    it.parent = parent;
    it.child = child;
    it.nbf = nbf;
    parent->ComputeRefinementFactors(child, it.rf);
    for (int d = rank; d < MAX_DIMENSION; ++d) {
      it.rf[d] = 1;
    }

    std::int64_t ls[MAX_DIMENSION][MAX_DIMENSION] = {};
    std::int64_t le[MAX_DIMENSION][MAX_DIMENSION] = {};
    std::int64_t rs[MAX_DIMENSION][MAX_DIMENSION] = {};
    std::int64_t re[MAX_DIMENSION][MAX_DIMENSION] = {};
    compute_child_flux_global_indices(child, rank, ls, le, rs, re);

    std::size_t elems = 0;
    for (int dim = 0; dim < rank; ++dim) {
      if (parent->GridDimension[dim] <= 1 || child->GridDimension[dim] <= 1) {
        it.p_dim_off[dim] = elems;
        it.p_face[dim] = 0;
        continue;
      }
      for (int i = 0; i < 3; ++i) {
        it.child_dims[dim][i] = (i < rank) ? static_cast<int>(le[dim][i] - ls[dim][i] + 1) : 1;
        it.pdims[dim][i] = (i < rank && i != dim) ? (it.child_dims[dim][i] / it.rf[i]) : 1;
      }
      const std::size_t pf = static_cast<std::size_t>(it.pdims[dim][0]) *
                             static_cast<std::size_t>(it.pdims[dim][1]) *
                             static_cast<std::size_t>(it.pdims[dim][2]);
      it.p_dim_off[dim] = elems;
      it.p_face[dim] = pf;
      elems += static_cast<std::size_t>(2 * nbf) * pf;
    }
    it.total_elems = elems;
    return elems > 0;
  };

  // Validate cached flux pointers or scan all level grids to rebuild the plan.
  const int nranks = std::max(1, NumberOfProcessors);
  std::vector<int> local_flux_grids_tmp;
  std::vector<PeerSpan> send_spans_tmp;
  std::vector<PeerSpan> recv_spans_tmp;
  std::vector<RemoteFluxItem> flat_sends_tmp;
  std::vector<RemoteFluxItem> flat_recvs_tmp;
  std::vector<grid *> recv_touched_parents_tmp;
  std::size_t total_send_elems = 0;
  std::size_t total_recv_elems = 0;

  int ref_rank = -1;
  int ref_nbf = -1;
  int ref_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  int DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
  int B1Num = 0, B2Num = 0, B3Num = 0;
  int loc_ok = 1;
  bool any_cross_rank_global = false;

  if (plan_hit) {
    // Fast-hit path: reuse cached topology/geometry and re-bind live flux pointers.
    any_cross_rank_global = cp->any_cross_rank_global;
    ref_rank = cp->ref_rank;
    ref_nbf = cp->ref_nbf;
    if (ref_nbf > 0) {
      std::memcpy(ref_ft, cp->ref_ft, static_cast<std::size_t>(ref_nbf) * sizeof(int));
    }
    DensNum = cp->DensNum;
    GENum = cp->GENum;
    Vel1Num = cp->Vel1Num;
    Vel2Num = cp->Vel2Num;
    Vel3Num = cp->Vel3Num;
    TENum = cp->TENum;
    B1Num = cp->B1Num;
    B2Num = cp->B2Num;
    B3Num = cp->B3Num;
    total_send_elems = cp->total_send_elems;
    total_recv_elems = cp->total_recv_elems;
    for (grid *child : cp->local_check_children) {
      if (child->BoundaryFluxes == nullptr) {
        child->PrepareBoundaryFluxes();
      }
      if (!child->BoundaryFluxes->FluxDeviceValid ||
          child->BoundaryFluxes->FluxDeviceSlab == nullptr) {
        loc_ok = 0;
        break;
      }
    }
    if (loc_ok != 0) {
      for (const auto &gs : cp->local_check_sfe) {
        if (SubgridFluxesEstimate[gs.first][gs.second] == nullptr) {
          loc_ok = 0;
          break;
        }
      }
    }
    // Verify outbound child device flux slabs remain valid.
    if (loc_ok != 0) {
      for (const RemoteFluxItem &it : cp->flat_sends) {
        grid *child = it.child;
        if (child->BoundaryFluxes == nullptr) {
          child->PrepareBoundaryFluxes();
        }
        if (!child->BoundaryFluxes->FluxDeviceValid ||
            child->BoundaryFluxes->FluxDeviceSlab == nullptr) {
          loc_ok = 0;
          break;
        }
      }
    }
    // Re-bind inbound SubgridFluxesEstimate pointers (may move between steps).
    if (loc_ok != 0) {
      for (RemoteFluxItem &it : cp->flat_recvs) {
        const int g1 = it.parent_g1;
        const int bf_slot = NumberOfSubgrids[g1] - 1;
        fluxes *bf_flux = (bf_slot >= 0) ? SubgridFluxesEstimate[g1][bf_slot] : nullptr;
        fluxes *init_f = it.is_subling ? bf_flux : SubgridFluxesEstimate[g1][it.sub_idx];
        if (init_f == nullptr) {
          loc_ok = 0;
          break;
        }
        it.init_flux = init_f;
        it.bf_flux = bf_flux;
      }
    }
    if (!cp->recv_spans.empty() && ref_nbf <= 0) {
      loc_ok = 0;
    }
  } else {
    // Miss path: scan all parents, proper subgrids, and external SUBling neighbors.
    local_flux_grids_tmp.reserve(static_cast<std::size_t>(NumberOfGrids));
    std::vector<std::vector<RemoteFluxItem>> send_by_peer(static_cast<std::size_t>(nranks));
    std::vector<std::vector<RemoteFluxItem>> recv_by_peer(static_cast<std::size_t>(nranks));
    std::vector<int> send_peers;
    std::vector<int> recv_peers;
    std::vector<grid *> local_check_children_tmp;
    std::vector<std::pair<int, int>> local_check_sfe_tmp;

    // Validate uniform local parent schema and classify proper child / SUBling pairs.
    for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
      grid *parent = Grids[g1]->GridData;
      const int p_proc = parent->ProcessorNumber;
      if (p_proc == MyProcessorNumber) {
        local_flux_grids_tmp.push_back(g1);
        if (parent->NumberOfBaryonFields > 0) {
          if (ref_nbf < 0) {
            ref_rank = parent->GridRank;
            ref_nbf = parent->NumberOfBaryonFields;
            for (int f = 0; f < ref_nbf; ++f) {
              ref_ft[f] = parent->FieldType[f];
            }
            if (parent->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum,
                                                   B1Num, B2Num, B3Num) == FAIL) {
              loc_ok = 0;
            }
          } else if (parent->GridRank != ref_rank || parent->NumberOfBaryonFields != ref_nbf) {
            loc_ok = 0;
          } else {
            for (int f = 0; f < ref_nbf; ++f) {
              if (parent->FieldType[f] != ref_ft[f]) {
                loc_ok = 0;
                break;
              }
            }
          }
        }
      }

      const int bf_slot = (p_proc == MyProcessorNumber) ? (NumberOfSubgrids[g1] - 1) : -1;
      fluxes *bf_flux = (bf_slot >= 0) ? SubgridFluxesEstimate[g1][bf_slot] : nullptr;
      const int cur_parent_idx = static_cast<int>(recv_touched_parents_tmp.size());
      bool parent_has_recv = false;

      // Classify proper child subgrids (local validation, outbound sends, or inbound recvs).
      HierarchyEntry *NextGrid = Grids[g1]->NextGridNextLevel;
      int sub_idx = 0;
      while (NextGrid != nullptr) {
        grid *child = NextGrid->GridData;
        const int c_proc = child->ProcessorNumber;
        if (c_proc == p_proc && c_proc == MyProcessorNumber && parent->NumberOfBaryonFields > 0 &&
            child->NumberOfBaryonFields > 0) {
          if (child->NumberOfBaryonFields != ref_nbf || child->GridRank != ref_rank) {
            loc_ok = 0;
          } else {
            if (child->BoundaryFluxes == nullptr) {
              child->PrepareBoundaryFluxes();
            }
            if (!child->BoundaryFluxes->FluxDeviceValid ||
                child->BoundaryFluxes->FluxDeviceSlab == nullptr ||
                SubgridFluxesEstimate[g1][sub_idx] == nullptr) {
              loc_ok = 0;
            } else {
              local_check_children_tmp.push_back(child);
              local_check_sfe_tmp.emplace_back(g1, sub_idx);
            }
          }
        } else if (c_proc != p_proc) {
          any_cross_rank_global = true;
          if (c_proc == MyProcessorNumber) {
            RemoteFluxItem it{};
            if (compute_flux_geom(parent, child, it)) {
              if (child->BoundaryFluxes == nullptr) {
                child->PrepareBoundaryFluxes();
              }
              if (!child->BoundaryFluxes->FluxDeviceValid ||
                  child->BoundaryFluxes->FluxDeviceSlab == nullptr) {
                loc_ok = 0;
              }
              it.parent_g1 = g1;
              it.sub_idx = sub_idx;
              it.is_subling = false;
              auto &vec = send_by_peer[static_cast<std::size_t>(p_proc)];
              if (vec.empty()) {
                send_peers.push_back(p_proc);
              }
              vec.push_back(it);
            }
          } else if (p_proc == MyProcessorNumber) {
            RemoteFluxItem it{};
            if (compute_flux_geom(parent, child, it)) {
              fluxes *init_f = SubgridFluxesEstimate[g1][sub_idx];
              if (init_f == nullptr) {
                loc_ok = 0;
              }
              it.init_flux = init_f;
              it.bf_flux = bf_flux;
              it.parent_g1 = g1;
              it.sub_idx = sub_idx;
              it.parent_idx = cur_parent_idx;
              it.is_subling = false;
              auto &vec = recv_by_peer[static_cast<std::size_t>(c_proc)];
              if (vec.empty()) {
                recv_peers.push_back(c_proc);
              }
              vec.push_back(it);
              parent_has_recv = true;
            }
          }
        }
        NextGrid = NextGrid->NextGridThisLevel;
        sub_idx++;
      }

      // Classify external SUBling neighbors (excluding proper subgrids handled above).
      LevelHierarchyEntry *NextEntry = SUBlingList[g1];
      while (NextEntry != nullptr) {
        if (NextEntry->GridHierarchyEntry->ParentGrid != Grids[g1]) {
          grid *child = NextEntry->GridData;
          const int c_proc = child->ProcessorNumber;
          if (c_proc == p_proc && c_proc == MyProcessorNumber && parent->NumberOfBaryonFields > 0 &&
              child->NumberOfBaryonFields > 0) {
            if (child->NumberOfBaryonFields != ref_nbf || child->GridRank != ref_rank) {
              loc_ok = 0;
            } else {
              if (child->BoundaryFluxes == nullptr) {
                child->PrepareBoundaryFluxes();
              }
              if (!child->BoundaryFluxes->FluxDeviceValid ||
                  child->BoundaryFluxes->FluxDeviceSlab == nullptr || bf_flux == nullptr) {
                loc_ok = 0;
              } else {
                local_check_children_tmp.push_back(child);
                local_check_sfe_tmp.emplace_back(g1, bf_slot);
              }
            }
          } else if (c_proc != p_proc) {
            any_cross_rank_global = true;
            if (c_proc == MyProcessorNumber) {
              RemoteFluxItem it{};
              if (compute_flux_geom(parent, child, it)) {
                if (child->BoundaryFluxes == nullptr) {
                  child->PrepareBoundaryFluxes();
                }
                if (!child->BoundaryFluxes->FluxDeviceValid ||
                    child->BoundaryFluxes->FluxDeviceSlab == nullptr) {
                  loc_ok = 0;
                }
                it.parent_g1 = g1;
                it.sub_idx = -1;
                it.is_subling = true;
                auto &vec = send_by_peer[static_cast<std::size_t>(p_proc)];
                if (vec.empty()) {
                  send_peers.push_back(p_proc);
                }
                vec.push_back(it);
              }
            } else if (p_proc == MyProcessorNumber) {
              RemoteFluxItem it{};
              if (compute_flux_geom(parent, child, it)) {
                if (bf_flux == nullptr) {
                  loc_ok = 0;
                }
                it.init_flux = bf_flux;
                it.bf_flux = bf_flux;
                it.parent_g1 = g1;
                it.sub_idx = -1;
                it.parent_idx = cur_parent_idx;
                it.is_subling = true;
                auto &vec = recv_by_peer[static_cast<std::size_t>(c_proc)];
                if (vec.empty()) {
                  recv_peers.push_back(c_proc);
                }
                vec.push_back(it);
                parent_has_recv = true;
              }
            }
          }
        }
        NextEntry = NextEntry->NextGridThisLevel;
      }

      if (parent_has_recv) {
        recv_touched_parents_tmp.push_back(parent);
      }
    }

    // Sort send/recv peers deterministically and flatten contiguous slab spans.
    if (!recv_peers.empty() && ref_nbf <= 0) {
      loc_ok = 0;
    }
    std::sort(send_peers.begin(), send_peers.end());
    std::sort(recv_peers.begin(), recv_peers.end());
    send_spans_tmp.reserve(send_peers.size());
    for (int p : send_peers) {
      const std::size_t p_off = total_send_elems;
      for (RemoteFluxItem &it : send_by_peer[static_cast<std::size_t>(p)]) {
        it.buf_offset = total_send_elems;
        total_send_elems += it.total_elems;
        flat_sends_tmp.push_back(it);
      }
      send_spans_tmp.push_back({p, p_off, total_send_elems - p_off});
    }
    recv_spans_tmp.reserve(recv_peers.size());
    for (int p : recv_peers) {
      const std::size_t p_off = total_recv_elems;
      for (RemoteFluxItem &it : recv_by_peer[static_cast<std::size_t>(p)]) {
        it.buf_offset = total_recv_elems;
        total_recv_elems += it.total_elems;
        flat_recvs_tmp.push_back(it);
      }
      recv_spans_tmp.push_back({p, p_off, total_recv_elems - p_off});
    }

    // Store newly built plan in the per-level epoch-keyed cache slot.
    if (cp != nullptr && loc_ok != 0 && cur_lvl_sib_ep != 0u && cur_ch_sib_ep != 0u &&
        cur_lvl_topo_ep != 0u && cur_ch_topo_ep != 0u) {
      cp->valid = true;
      cp->lvl_sib_ep = cur_lvl_sib_ep;
      cp->ch_sib_ep = cur_ch_sib_ep;
      cp->lvl_topo_ep = cur_lvl_topo_ep;
      cp->ch_topo_ep = cur_ch_topo_ep;
      cp->num_grids = NumberOfGrids;
      cp->first_grid = g_first;
      cp->first_grid_id = g_first->GetGridInstanceID();
      cp->last_grid = g_last;
      cp->last_grid_id = g_last->GetGridInstanceID();
      cp->first_child = g_first_ch;
      cp->first_child_id = (g_first_ch != nullptr) ? g_first_ch->GetGridInstanceID() : 0u;
      cp->ref_rank = ref_rank;
      cp->ref_nbf = ref_nbf;
      if (ref_nbf > 0) {
        std::memcpy(cp->ref_ft, ref_ft, static_cast<std::size_t>(ref_nbf) * sizeof(int));
      }
      cp->DensNum = DensNum;
      cp->GENum = GENum;
      cp->Vel1Num = Vel1Num;
      cp->Vel2Num = Vel2Num;
      cp->Vel3Num = Vel3Num;
      cp->TENum = TENum;
      cp->B1Num = B1Num;
      cp->B2Num = B2Num;
      cp->B3Num = B3Num;
      cp->local_flux_grids = std::move(local_flux_grids_tmp);
      cp->local_check_children = std::move(local_check_children_tmp);
      cp->local_check_sfe = std::move(local_check_sfe_tmp);
      cp->send_spans = std::move(send_spans_tmp);
      cp->recv_spans = std::move(recv_spans_tmp);
      cp->flat_sends = std::move(flat_sends_tmp);
      cp->flat_recvs = std::move(flat_recvs_tmp);
      cp->recv_touched_parents = std::move(recv_touched_parents_tmp);
      cp->total_send_elems = total_send_elems;
      cp->total_recv_elems = total_recv_elems;
      cp->any_cross_rank_global = any_cross_rank_global;
      plan_hit = true;
    }
  }

  const std::vector<int> &local_flux_grids = plan_hit ? cp->local_flux_grids : local_flux_grids_tmp;
  const std::vector<PeerSpan> &send_spans = plan_hit ? cp->send_spans : send_spans_tmp;
  const std::vector<PeerSpan> &recv_spans = plan_hit ? cp->recv_spans : recv_spans_tmp;
  const std::vector<RemoteFluxItem> &flat_sends = plan_hit ? cp->flat_sends : flat_sends_tmp;
  const std::vector<RemoteFluxItem> &flat_recvs = plan_hit ? cp->flat_recvs : flat_recvs_tmp;
  std::vector<grid *> &recv_touched_parents =
      plan_hit ? cp->recv_touched_parents : recv_touched_parents_tmp;

  // When every (parent, child) and (parent, SUBling) pair on this level is co-located
  // on the same rank (`!any_cross_rank_global`, rank-symmetric across all ranks), zero
  // cross-rank messages exist on either the GPU or host path so we skip MPI_Allreduce.
  if (any_cross_rank_global) {
    int glob_ok = loc_ok;
    MPI_Allreduce(&loc_ok, &glob_ok, 1, MPI_INT, MPI_LAND, MPI_COMM_WORLD);
    if (glob_ok == 0) {
      return false;
    }
  } else if (loc_ok == 0) {
    return false;
  }

  // Fast path when this rank has zero cross-rank flux peers: run local GPU batch directly.
  if (send_spans.empty() && recv_spans.empty()) {
    if (!local_flux_grids.empty()) {
      return UpdateFromFinerGridsFluxLevelDevice(
          Grids, local_flux_grids.data(), static_cast<int>(local_flux_grids.size()),
          NumberOfSubgrids, SubgridFluxesEstimate, SUBlingList, MetaData);
    }
    return true;
  }

  auto &gipc = enzo::mpi::NodeGpuIpcP2P::get(enzo::mpi::GpuIpcChannelId::kDefault);
  const bool ipc_ready = gipc.ensure_initialized();
  bool all_ipc_send = ipc_ready;
  bool all_ipc_recv = ipc_ready;
  if (ipc_ready) {
    for (const PeerSpan &ss : send_spans) {
      if (ss.count > 0 && !gipc.is_intra_node_peer(ss.peer)) {
        all_ipc_send = false;
        break;
      }
    }
    for (const PeerSpan &rs : recv_spans) {
      if (rs.count > 0 && !gipc.is_intra_node_peer(rs.peer)) {
        all_ipc_recv = false;
        break;
      }
    }
  }
  enzo::mpi::SendRecvSlabPair<Real> send_slab(total_send_elems, /*on_dev=*/true, all_ipc_send);
  enzo::mpi::SendRecvSlabPair<Real> recv_slab(total_recv_elems, /*on_dev=*/true, all_ipc_recv);

  const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
  constexpr int kTag = enzo::mpi::Tag::kUfgFlux;
  enzo::mpi::GpuPeerSpanExchange<Real> gpu_ipc_xfer(enzo::mpi::GpuIpcChannelId::kDefault);

  // Step 1: Prepare hybrid NVLink IPC / MPI receives before GPU downsampling.
  gpu_ipc_xfer.prepare(send_spans, recv_spans, recv_slab, mpi_real, kTag, MPI_COMM_WORLD);

  // Step 2: Downsample outbound cross-rank child fluxes on GPU in one launch, D2H once, and send.
  if (!flat_sends.empty()) {
    std::vector<UfgFluxPackTask> h_ptasks;
    std::vector<std::int32_t> h_ptoffs;
    h_ptasks.reserve(flat_sends.size() * 3u);
    h_ptoffs.reserve(flat_sends.size() * 3u + 1u);
    h_ptoffs.push_back(0);
    Real *d_send_base = send_slab.device_ptr();

    // Build one UfgFluxPackTask per active child face targeting packed send_slab slices.
    for (const RemoteFluxItem &it : flat_sends) {
      grid *child = it.child;
      RequireFluxesOnDevice(child->BoundaryFluxes, child->GridRank, it.nbf,
                            enzo::target::AccessMode::kReadOnly);
      const Real *d_cflux = child->BoundaryFluxes->FluxDeviceSlab;
      const int rank = child->GridRank;
      const Real dArea = Real(1.0) / static_cast<Real>(it.rf[0] * it.rf[1] * it.rf[2]);
      for (int dim = 0; dim < rank; ++dim) {
        if (it.p_face[dim] == 0) {
          continue;
        }
        UfgFluxPackTask pt{};
        pt.d_src = d_cflux;
        pt.d_dst = d_send_base;
        pt.src_dim_off = child->BoundaryFluxes->FluxDimOffset[dim];
        pt.src_face = static_cast<std::size_t>(child->BoundaryFluxes->FluxFaceSize[dim]);
        pt.dst_off = it.buf_offset + it.p_dim_off[dim];
        pt.dst_face = it.p_face[dim];
        pt.nbf = it.nbf;
        pt.d0 = it.child_dims[dim][0];
        pt.d1 = it.child_dims[dim][1];
        pt.p0 = it.pdims[dim][0];
        pt.p1 = it.pdims[dim][1];
        pt.p2 = it.pdims[dim][2];
        pt.rx = (dim == 0) ? 1 : it.rf[0];
        pt.ry = (dim == 1) ? 1 : it.rf[1];
        pt.rz = (dim == 2) ? 1 : it.rf[2];
        pt.dArea = dArea;
        enzo::batch::append_tile_offset(
            h_ptoffs,
            static_cast<std::int64_t>(2 * pt.nbf) * static_cast<std::int64_t>(pt.dst_face), 256);
        h_ptasks.push_back(pt);
      }
    }

    // Stage pack tasks via StagingPack and downsample all outbound faces on GPU.
    if (h_ptoffs.back() > 0) {
      enzo::staging::StagingPack pack;
      const auto s_pt = pack.reserve<UfgFluxPackTask>(h_ptasks);
      const auto s_po = pack.reserve<std::int32_t>(h_ptoffs);
      pack.allocate();
      pack.copy_in(s_pt, h_ptasks);
      pack.copy_in(s_po, h_ptoffs);
      const UfgFluxPackTask *d_pt = pack.device_ptr(s_pt);
      const std::int32_t *d_po = pack.device_ptr(s_po);
      enzo::batch::dispatch_with_staging(
          pack,
          [&]([[maybe_unused]] void *d_stage, [[maybe_unused]] const void *h_stage,
              [[maybe_unused]] std::size_t h2d_bytes) -> bool {
#if defined(ENZO_GPU_GRAPHS)
            return enzo::sbc::runtime::try_launch_ufg_pack_flux_direct(
                d_stage, h_stage, h2d_bytes, d_pt, d_po, h_ptasks.size(), h_ptoffs.back(),
                /*do_sync=*/false);
#else
            return false;
#endif
          },
          [&]() {
            enzo::batch::for_each_tile_offsets_batch<256>(
                d_po, h_ptasks.size(), h_ptoffs.back(),
                [=](std::int32_t tidx, std::int32_t lin) { ufg_pack_flux_item(d_pt, tidx, lin); });
          });
    }

    const auto &sops_ufg = enzo::device_pool::device_stream_ops();
    const bool defer_ipc_flush =
        (!local_flux_grids.empty() && sops_ufg.async_pipeline_enabled != nullptr &&
         sops_ufg.async_pipeline_enabled());
    gpu_ipc_xfer.send(send_slab, level, enzo::target::FieldGroupIndex::kFluxes, defer_ipc_flush);
  }

  // Step 3: Overlap rank-local GPU flux correction while IPC/MPI transfers are in flight.
  if (!local_flux_grids.empty()) {
    if (!UpdateFromFinerGridsFluxLevelDevice(
            Grids, local_flux_grids.data(), static_cast<int>(local_flux_grids.size()),
            NumberOfSubgrids, SubgridFluxesEstimate, SUBlingList, MetaData)) {
      ENZO_FAIL("Error in UpdateFromFinerGridsFluxLevelDevice (local overlap).\n");
    }
  }

  // Step 4: Wait for incoming remote fluxes (direct NVLink IPC or MPI+H2D) and apply wave.
  gpu_ipc_xfer.finish_recv(send_slab, recv_slab, level, enzo::target::FieldGroupIndex::kFluxes);

  // Wrap received device flux slices as UfgPairEntry items and run wave-coalesced GPU refluxing.
  if (!flat_recvs.empty()) {
    const Real *d_recv_base = recv_slab.device_ptr();

    std::vector<UfgPairEntry> recv_pairs;
    recv_pairs.reserve(flat_recvs.size());
    for (const RemoteFluxItem &it : flat_recvs) {
      UfgPairEntry pe{};
      pe.parent = it.parent;
      pe.child = it.child;
      pe.init_flux = it.init_flux;
      pe.bf_flux = it.bf_flux;
      pe.remote_flux_dev = d_recv_base + it.buf_offset;
      for (int dim = 0; dim < MAX_DIMENSION; ++dim) {
        pe.remote_dim_off[dim] = it.p_dim_off[dim];
        pe.remote_face[dim] = it.p_face[dim];
        for (int i = 0; i < 3; ++i) {
          pe.remote_pdims[dim][i] = it.pdims[dim][i];
        }
      }
      pe.parent_idx = it.parent_idx;
      pe.is_subling = it.is_subling;
      recv_pairs.push_back(pe);
    }

    if (!execute_ufg_flux_pairs_device(recv_pairs, recv_touched_parents, ref_rank, ref_nbf, ref_ft,
                                       DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num, MetaData, level)) {
      ENZO_FAIL("Error in execute_ufg_flux_pairs_device (remote UFG flux).\n");
    }
  }
  gpu_ipc_xfer.finish_send();

  return true;
#endif
}

namespace enzo::graph {

bool get_cached_ufg_flux_level([[maybe_unused]] int level, [[maybe_unused]] const grid *first_child,
                               UfgFluxCacheSnap &out) {
  out = UfgFluxCacheSnap{};
#if !defined(_OPENMP) || !defined(ENZO_OMP_OFFLOAD) || !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (level < 0 || level + 1 >= MAX_DEPTH_OF_HIERARCHY || first_child == nullptr) {
    return false;
  }
  const int dev = enzo::target::target_device();
  const std::uint64_t cur_gen = enzo::device_pool::level_epoch_cache_generation(level);
  const std::uint64_t child_gen = enzo::device_pool::level_epoch_cache_generation(level + 1);
  const std::uint64_t child_sib = GetLevelSiblingEpoch(level + 1);
  const int active_slots = enzo::device_pool::vram_cache_max_slots(kUfgCacheSlots);
  for (int k = 0; k < active_slots; ++k) {
    const UfgFluxLevelCache &c = g_ufg_cache[k];
    if (!c.valid || c.dev != dev || c.level != level || c.cache_gen != cur_gen ||
        c.child_cache_gen != child_gen || c.child_sib_ep != child_sib || c.d_slab == nullptr ||
        c.hydro_method != HydroMethod || c.rad_cool != RadiativeCooling ||
        c.flux_corr != FluxCorrection || c.corr_pbf != CorrectParentBoundaryFlux ||
        c.pair_children.empty() || c.wave_tiles.size() > 12u) {
      continue;
    }
    bool ok = true;
    for (std::size_t i = 0; ok && i < c.pair_parents.size(); ++i) {
      grid *p = c.pair_parents[i];
      grid *ch = c.pair_children[i];
      if (p == nullptr || ch == nullptr || p->GetGridInstanceID() != c.pair_parent_ids[i] ||
          ch->GetGridInstanceID() != c.pair_child_ids[i] || p->GetDeviceBaryonSlab() == nullptr ||
          ch->ReturnBoundaryFluxesPtr() == nullptr ||
          ch->ReturnBoundaryFluxesPtr()->FluxDeviceSlab == nullptr) {
        ok = false;
      }
    }
    if (!ok) {
      continue;
    }
    const auto *base = static_cast<const char *>(c.d_slab);
    out.valid = true;
    out.d_meta = reinterpret_cast<const FluxCorrectMeta *>(base + c.off_meta);
    out.d_bfo = reinterpret_cast<const std::int32_t *>(base + c.off_bfo);
    out.d_co = reinterpret_cast<const std::int32_t *>(base + c.off_co);
    out.total_bf_tiles = c.total_bf_tiles;
    out.total_cell_tiles = c.total_cell_tiles;
    out.pair_parents = c.pair_parents;
    out.pair_children = c.pair_children;
    out.pair_is_subling = c.pair_is_subling;
    out.h_bf_tasks = c.h_bf_tasks;
    out.bf_pair_idx = c.bf_pair_idx;
    out.h_cell_tasks = c.h_cell_tasks;
    out.cell_pair_idx = c.cell_pair_idx;
    out.wave_t_beg = c.wave_t_beg;
    out.wave_t_end = c.wave_t_end;
    out.wave_off_beg = c.wave_off_beg;
    out.wave_tiles = c.wave_tiles;
    return true;
  }
  return false;
#endif
}

}  // namespace enzo::graph
