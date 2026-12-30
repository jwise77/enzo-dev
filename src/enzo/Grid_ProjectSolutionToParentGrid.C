/***********************************************************************
/
/  GRID CLASS (PROJECT SOLUTION IN CURRENT GRID TO PARENT GRID
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
/  NOTE: This routine assumes that the parent and current grids have the
/        same baryon fields.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <math.h>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoDevicePool.h"
#include "EnzoEOS.h"
#include "EnzoExec.h"
#include "EnzoDeviceStaging.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "MhdCtDeviceKernels.h"
#include "communication.h"
#include "EnzoMpiTags.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiExchange.h"
#include "mpi/EnzoMpiGpuIpcP2P.h"
#include "graph/UfgDeviceKernels.h"
#include "graph/HfLevelCacheSnapshots.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/SbcGraphRuntime.h"
#endif
#include "fortran.def"

/* function prototypes */

extern "C" void FORTRAN_NAME(mult3d)(Real *source, Real *dest, int *sdim1, int *sdim2, int *sdim3,
                                     int *ddim1, int *ddim2, int *ddim3, int *sstart1, int *sstart2,
                                     int *sstart3, int *dstart1, int *dstart2, int *dstart3);
extern "C" void FORTRAN_NAME(div3d)(Real *source, Real *dest, int *sdim1, int *sdim2, int *sdim3,
                                    int *ddim1, int *ddim2, int *ddim3, int *sstart1, int *sstart2,
                                    int *sstart3, int *dstart1, int *dstart2, int *dstart3,
                                    int *rstart1, int *rstart2, int *rstart3, int *rend1,
                                    int *rend2, int *rend3);
int MakeFieldConservative(field_type field);

namespace {

using enzo::ufg::ProjFieldMeta;
using enzo::ufg::ProjPairDesc;

struct ProjUnpackDesc {
  Real *d_parent = nullptr;
  const Real *d_src = nullptr;
  int p_stride = 0;
  int pd0 = 1;
  int pd1 = 1;
  int ps0 = 0;
  int ps1 = 0;
  int ps2 = 0;
  int pnx = 1;
  int pny = 1;
  int pnz = 1;
  int pplane = 1;
  int pbox = 1;
  int nbf = 0;
  int meta_off = 0;
};

// Purpose & execution model:
//   Executes the two-pass batched GPU solution restriction shared by rank-local
//   ProjectSolutionToParentGridBatch and cross-rank ExchangeAndProjectSolutionToParentDevice.
//
// Physics & equations:
//   Launch 1 performs volume-weighted restriction (wgt = rel_vol * sx * sy * sz,
//   subsampling Zeus staggered velocities with skip_{x,y,z} = Refinement[axis])
//   and multiplies conservative fields by fine density rho_f on the fly (zeroing
//   RaySegments and skipping FieldTypeNoInterpolate fields). Launch 2 divides
//   conservative fields by restricted coarse density rho_c and restores parent
//   TotalEnergy from internal, kinetic, and MHD magnetic energy under
//   DualEnergyFormalism via enzo::eos::restore_total_energy.
//
// Layout & invariants:
//   Stages descriptors, field metadata, and 256-cell tile-offset tables in one
//   StagingPack upload. Destination slabs in `ProjPairDesc::d_parent` must cover
//   strictly disjoint parent boxes (or distinct packed send_slab slices).
void launch_project_solution_kernels_gpu(const ProjPairDesc *d_pairs, const ProjFieldMeta *d_metas,
                                         const std::int32_t *d_nbf_offs,
                                         const std::int32_t *d_cell_offs, std::size_t nb,
                                         std::int32_t total_nbf_tiles,
                                         std::int32_t total_cell_tiles) {
#if defined(ENZO_GPU_GRAPHS)
  if (enzo::sbc::runtime::try_launch_ufg_proj_direct(d_pairs, d_metas, d_nbf_offs, d_cell_offs, nb,
                                                     total_nbf_tiles, total_cell_tiles)) {
    return;
  }
#endif
  /* Launch 1: project all fields across all (parent, subgrid) pairs in 1 tile-offset pass. */
  enzo::batch::for_each_tile_offsets_batch<256>(
      d_nbf_offs, nb, total_nbf_tiles, [=](std::int32_t p, std::int32_t idx) {
        enzo::ufg::ufg_proj_restrict_item(d_pairs, d_metas, p, idx);
      });

  /* Launch 2: fused conservative divide-by-density + DualEnergyFormalism restore per coarse cell. */
  enzo::batch::for_each_tile_offsets_batch<256>(
      d_cell_offs, nb, total_cell_tiles, [=](std::int32_t p, std::int32_t rem) {
        enzo::ufg::ufg_proj_post_item(d_pairs, d_metas, p, rem);
      });
}

// Associative LRU persistent VRAM epoch cache for ProjectSolutionToParentGridBatch.
// Eliminates per-call pair descriptor construction, tile offset rebuild, and StagingPack H2D
// across RebuildHierarchyCycleSkip substeps.
constexpr int kProjParentCacheSlots = 32;

struct ProjParentLevelCache {
  bool valid = false;
  bool in_use = false;
  int dev = -1;
  int level = -1;
  int npairs = 0;
  int nbf = 0;
  std::int32_t total_nbf_tiles = 0;
  std::int32_t total_cell_tiles = 0;
  std::uint64_t cache_gen = 0;
  std::uint64_t lru_tick = 0;
  void *d_meta = nullptr;
  std::size_t meta_bytes = 0;
  const ProjPairDesc *d_pairs = nullptr;
  const ProjFieldMeta *d_metas = nullptr;
  const std::int32_t *d_nbf_offs = nullptr;
  const std::int32_t *d_cell_offs = nullptr;
  std::vector<grid *> parents;
  std::vector<grid *> subs;
  std::vector<std::uint64_t> parent_ids;
  std::vector<std::uint64_t> sub_ids;
  std::vector<int> sub_dims;
  std::vector<int> par_dims;
  std::vector<FLOAT> sub_le;
  std::vector<FLOAT> par_le;
  std::vector<FLOAT> sub_cw;
  std::vector<FLOAT> par_cw;
  std::vector<const Real *> d_child;
  std::vector<const Real *> d_parent;
  int ref_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
};

static ProjParentLevelCache g_proj_parent_cache[kProjParentCacheSlots];
static std::uint64_t g_proj_parent_lru_clock = 0;
static bool g_proj_evictor_registered = false;

void ensure_proj_cache_evictor_registered() {
  if (!g_proj_evictor_registered) {
    g_proj_evictor_registered = true;
    enzo::device_pool::register_vram_cache_evictor([]() noexcept {
      for (int k = 0; k < kProjParentCacheSlots; ++k) {
        ProjParentLevelCache &c = g_proj_parent_cache[k];
        if (c.in_use) {
          continue;
        }
        if (c.d_meta != nullptr) {
          enzo::device_pool::free_device_slab(c.d_meta, c.meta_bytes);
          c.d_meta = nullptr;
          c.meta_bytes = 0;
        }
        c.d_pairs = nullptr;
        c.d_metas = nullptr;
        c.d_nbf_offs = nullptr;
        c.d_cell_offs = nullptr;
        c.valid = false;
      }
    });
    enzo::device_pool::register_vram_cache_level_evictor([](int min_level) noexcept {
      for (int k = 0; k < kProjParentCacheSlots; ++k) {
        ProjParentLevelCache &c = g_proj_parent_cache[k];
        if (c.in_use) {
          continue;
        }
        if (c.level >= min_level || c.level < 0) {
          if (c.d_meta != nullptr) {
            enzo::device_pool::free_device_slab(c.d_meta, c.meta_bytes);
            c.d_meta = nullptr;
            c.meta_bytes = 0;
          }
          c.d_pairs = nullptr;
          c.d_metas = nullptr;
          c.d_nbf_offs = nullptr;
          c.d_cell_offs = nullptr;
          c.valid = false;
        }
      }
    });
  }
}

void run_project_solution_batch_gpu(const std::vector<ProjPairDesc> &h_pairs,
                                    const std::vector<ProjFieldMeta> &h_metas,
                                    const std::vector<std::int32_t> &h_nbf_toffs,
                                    const std::vector<std::int32_t> &h_cell_toffs, int level = 0,
                                    bool store_cache = false, grid *const *Parents = nullptr,
                                    grid *const *Subgrids = nullptr, int cache_nbf = 0,
                                    const int *cache_ft = nullptr) {
  const std::size_t nb = h_pairs.size();
  const std::int32_t total_nbf_tiles = h_nbf_toffs.back();
  const std::int32_t total_cell_tiles = h_cell_toffs.back();
  if (nb == 0 || total_cell_tiles <= 0 || total_nbf_tiles <= 0) {
    return;
  }

  enzo::staging::StagingPack pack;
  const auto s_pairs = pack.reserve<ProjPairDesc>(h_pairs);
  const auto s_metas = pack.reserve<ProjFieldMeta>(h_metas);
  const auto s_nbf_offs = pack.reserve<std::int32_t>(h_nbf_toffs);
  const auto s_cell_offs = pack.reserve<std::int32_t>(h_cell_toffs);
  pack.allocate();
  pack.copy_in(s_pairs, h_pairs);
  pack.copy_in(s_metas, h_metas);
  pack.copy_in(s_nbf_offs, h_nbf_toffs);
  pack.copy_in(s_cell_offs, h_cell_toffs);

  const std::size_t proj_budget =
      enzo::device_pool::vram_cache_budget_bytes(0.02, std::size_t(64) * 1024u * 1024u);
  const int active_slots = enzo::device_pool::vram_cache_max_slots(kProjParentCacheSlots);
  if (store_cache && Parents != nullptr && Subgrids != nullptr && cache_ft != nullptr &&
      cache_nbf > 0 && cache_nbf <= MAX_NUMBER_OF_BARYON_FIELDS && proj_budget > 0u &&
      pack.total_bytes() <= proj_budget) {
    ensure_proj_cache_evictor_registered();
    const int dev = enzo::target::target_device();
    const int sub_lvl = Subgrids[0]->GetLevel();
    const std::uint64_t cur_cache_gen = enzo::device_pool::level_epoch_cache_generation(sub_lvl);
    const int np = static_cast<int>(nb);
    int slot = -1;
    for (int k = 0; k < active_slots; ++k) {
      const ProjParentLevelCache &cand = g_proj_parent_cache[k];
      if (!cand.in_use && cand.valid && cand.dev == dev && cand.cache_gen == cur_cache_gen &&
          cand.npairs == np && !cand.parents.empty() && cand.parents[0] == Parents[0] &&
          cand.subs[0] == Subgrids[0]) {
        slot = k;
        break;
      }
    }
    if (slot < 0) {
      for (int k = 0; k < active_slots; ++k) {
        if (!g_proj_parent_cache[k].in_use &&
            (!g_proj_parent_cache[k].valid ||
             g_proj_parent_cache[k].cache_gen !=
                 enzo::device_pool::level_epoch_cache_generation(g_proj_parent_cache[k].level))) {
          slot = k;
          break;
        }
      }
    }
    if (slot < 0) {
      for (int k = 0; k < active_slots; ++k) {
        if (g_proj_parent_cache[k].in_use) {
          continue;
        }
        if (slot < 0 || g_proj_parent_cache[k].lru_tick < g_proj_parent_cache[slot].lru_tick) {
          slot = k;
        }
      }
    }
    if (slot >= 0) {
      ProjParentLevelCache &c = g_proj_parent_cache[slot];
      enzo::device_pool::ScopedCacheSlotPin proj_pin(c.in_use);
      if (c.d_meta != nullptr) {
        enzo::device_pool::free_device_slab(c.d_meta, c.meta_bytes);
        c.d_meta = nullptr;
        c.meta_bytes = 0;
        c.d_pairs = nullptr;
        c.d_metas = nullptr;
        c.d_nbf_offs = nullptr;
        c.d_cell_offs = nullptr;
        c.valid = false;
      }
      const std::size_t total_b = pack.total_bytes();
      void *d_meta = enzo::device_pool::alloc_device_slab(total_b);
      if (d_meta != nullptr) {
        pack.upload_to(d_meta, level, enzo::target::FieldGroupIndex::kCount);
        auto *base = static_cast<char *>(d_meta);
        c.d_pairs = reinterpret_cast<const ProjPairDesc *>(base + s_pairs.offset);
        c.d_metas = reinterpret_cast<const ProjFieldMeta *>(base + s_metas.offset);
        c.d_nbf_offs = reinterpret_cast<const std::int32_t *>(base + s_nbf_offs.offset);
        c.d_cell_offs = reinterpret_cast<const std::int32_t *>(base + s_cell_offs.offset);
        c.d_meta = d_meta;
        c.meta_bytes = total_b;
        c.valid = true;
        c.dev = dev;
        c.level = sub_lvl;
        c.npairs = np;
        c.nbf = cache_nbf;
        c.total_nbf_tiles = total_nbf_tiles;
        c.total_cell_tiles = total_cell_tiles;
        c.cache_gen = cur_cache_gen;
        c.lru_tick = ++g_proj_parent_lru_clock;
        c.parents.resize(nb);
        c.subs.resize(nb);
        c.parent_ids.resize(nb);
        c.sub_ids.resize(nb);
        c.sub_dims.resize(nb * 3u);
        c.par_dims.resize(nb * 3u);
        c.sub_le.resize(nb * 3u);
        c.par_le.resize(nb * 3u);
        c.sub_cw.resize(nb * 3u);
        c.par_cw.resize(nb * 3u);
        c.d_child.resize(nb);
        c.d_parent.resize(nb);
        for (std::size_t i = 0; i < nb; ++i) {
          c.parents[i] = Parents[i];
          c.subs[i] = Subgrids[i];
          c.parent_ids[i] = Parents[i]->GetGridInstanceID();
          c.sub_ids[i] = Subgrids[i]->GetGridInstanceID();
          c.d_child[i] = h_pairs[i].d_child;
          c.d_parent[i] = h_pairs[i].d_parent;
          for (int d = 0; d < 3; ++d) {
            const std::size_t idx3 = i * 3u + static_cast<std::size_t>(d);
            c.sub_dims[idx3] = Subgrids[i]->GetGridDimension(d);
            c.par_dims[idx3] = Parents[i]->GetGridDimension(d);
            c.sub_le[idx3] = Subgrids[i]->GetGridLeftEdge(d);
            c.par_le[idx3] = Parents[i]->GetGridLeftEdge(d);
            c.sub_cw[idx3] = Subgrids[i]->GetCellWidthSafe(d);
            c.par_cw[idx3] = Parents[i]->GetCellWidthSafe(d);
          }
        }
        std::memcpy(c.ref_ft, cache_ft, static_cast<std::size_t>(cache_nbf) * sizeof(int));
        launch_project_solution_kernels_gpu(c.d_pairs, c.d_metas, c.d_nbf_offs, c.d_cell_offs, nb,
                                            total_nbf_tiles, total_cell_tiles);
        return;
      }
    }
  }

  pack.upload(level, enzo::target::FieldGroupIndex::kCount);
  launch_project_solution_kernels_gpu(pack.device_ptr(s_pairs), pack.device_ptr(s_metas),
                                      pack.device_ptr(s_nbf_offs), pack.device_ptr(s_cell_offs), nb,
                                      total_nbf_tiles, total_cell_tiles);
}

}  // namespace

// Batch-project (restrict) active regions of local subgrids onto their parent grids
// on the GPU via two fused tile-offset launches in run_project_solution_batch_gpu.
//
// Implements mass-weighted restriction for conservative fields (multiplying fine
// values by fine density during accumulation and dividing by restricted coarse
// density afterward), volume-weighted restriction otherwise, Zeus face-staggered
// velocity subsampling via skip_{x,y,z} = Refinement[axis], RaySegments zeroing,
// and FieldTypeNoInterpolate skipping. Under DualEnergyFormalism, restores parent
// TotalEnergy via enzo::eos::restore_total_energy.
//
// Algorithm steps:
//   Step 1: Validate pairs, compute parent overlap bounds, cache ProjFieldMeta across
//           matching pairs, acquire device kBaryons slabs, and build tile offsets.
//   Step 2: Invoke run_project_solution_batch_gpu (StagingPack upload + 2 launches).
//   Step 3: Run parent DebugCheck on owned pairs.
//
// Residency & invariants: Requires active GPU and non-MHDCT HydroMethod; otherwise
// delegates to scalar ProjectSolutionToParentGrid (also used for cross-rank pairs).
// Propagates RT/H2I dirty flags onto parents under TRANSFER.
int grid::ProjectSolutionToParentGridBatch(grid *const *Parents, grid *const *Subgrids,
                                           int npairs) {
  if (npairs <= 0 || Parents == NULL || Subgrids == NULL) {
    return SUCCESS;
  }
  if (!enzo::target::gpu_active() || enzo::hydro::is_mhd_ct(HydroMethod)) {
    for (int i = 0; i < npairs; ++i) {
      if (Subgrids[i]->ProjectSolutionToParentGrid(*Parents[i]) == FAIL) {
        return FAIL;
      }
    }
    return SUCCESS;
  }
  return grid::ProjectBaryonSolutionToParentGridBatchGpu(Parents, Subgrids, npairs);
}

// Internal GPU baryon-only batch projection helper shared by public non-MHDCT batch
// callers and scalar ProjectSolutionToParentGrid (which appends MHD_ProjectE/B).
int grid::ProjectBaryonSolutionToParentGridBatchGpu(grid *const *Parents, grid *const *Subgrids,
                                                    int npairs) {
  if (npairs <= 0 || Parents == NULL || Subgrids == NULL) {
    return SUCCESS;
  }
  if (!enzo::target::gpu_active()) {
    return FAIL;
  }

  // Fast associative LRU persistent VRAM epoch cache check: skips per-pair host prep,
  // tile-offset rebuild, and StagingPack H2D when all (parent, subgrid) pairs and device slabs
  // are unchanged within the current RebuildHierarchy epoch.
  const int dev = enzo::target::target_device();
  const int sub_lvl = (Subgrids[0] != NULL) ? Subgrids[0]->GetLevel() : -1;
  const std::uint64_t cur_cache_gen = enzo::device_pool::level_epoch_cache_generation(sub_lvl);
  const int active_slots = enzo::device_pool::vram_cache_max_slots(kProjParentCacheSlots);
  int cache_slot = -1;
  for (int k = 0; k < active_slots; ++k) {
    const ProjParentLevelCache &cand = g_proj_parent_cache[k];
    if (cand.valid && cand.dev == dev && cand.cache_gen == cur_cache_gen && cand.npairs == npairs &&
        !cand.parents.empty() && cand.parents[0] == Parents[0] && cand.subs[0] == Subgrids[0]) {
      cache_slot = k;
      break;
    }
  }
  if (cache_slot >= 0) {
    ProjParentLevelCache &c = g_proj_parent_cache[cache_slot];
    enzo::device_pool::ScopedCacheSlotPin proj_pin(c.in_use);
    bool hit = c.valid && (c.d_meta != nullptr);
    for (int idx = 0; idx < npairs; ++idx) {
      const std::size_t i = static_cast<std::size_t>(idx);
      grid *par = Parents[idx];
      grid *sub = Subgrids[idx];
      if (par != c.parents[i] || sub != c.subs[i] || par == NULL || sub == NULL ||
          par->GetGridInstanceID() != c.parent_ids[i] || sub->GetGridInstanceID() != c.sub_ids[i] ||
          par->CommunicationMethodShouldExit(sub) || sub->ProcessorNumber != MyProcessorNumber ||
          par->ProcessorNumber != MyProcessorNumber || sub->NumberOfBaryonFields != c.nbf ||
          sub->GridLeftEdge[0] != c.sub_le[i * 3u + 0u] ||
          sub->GridLeftEdge[1] != c.sub_le[i * 3u + 1u] ||
          sub->GridLeftEdge[2] != c.sub_le[i * 3u + 2u] ||
          par->GridLeftEdge[0] != c.par_le[i * 3u + 0u] ||
          par->GridLeftEdge[1] != c.par_le[i * 3u + 1u] ||
          par->GridLeftEdge[2] != c.par_le[i * 3u + 2u] ||
          sub->GetCellWidthSafe(0) != c.sub_cw[i * 3u + 0u] ||
          sub->GetCellWidthSafe(1) != c.sub_cw[i * 3u + 1u] ||
          sub->GetCellWidthSafe(2) != c.sub_cw[i * 3u + 2u] ||
          par->GetCellWidthSafe(0) != c.par_cw[i * 3u + 0u] ||
          par->GetCellWidthSafe(1) != c.par_cw[i * 3u + 1u] ||
          par->GetCellWidthSafe(2) != c.par_cw[i * 3u + 2u] ||
          sub->GridDimension[0] != c.sub_dims[i * 3u + 0u] ||
          sub->GridDimension[1] != c.sub_dims[i * 3u + 1u] ||
          sub->GridDimension[2] != c.sub_dims[i * 3u + 2u] ||
          par->GridDimension[0] != c.par_dims[i * 3u + 0u] ||
          par->GridDimension[1] != c.par_dims[i * 3u + 1u] ||
          par->GridDimension[2] != c.par_dims[i * 3u + 2u] ||
          (c.nbf > 0 && std::memcmp(sub->FieldType, c.ref_ft,
                                    static_cast<std::size_t>(c.nbf) * sizeof(int)) != 0)) {
        hit = false;
        break;
      }
    }
    if (hit) {
      grid *prev_par = nullptr;
      for (int idx = 0; idx < npairs; ++idx) {
        const std::size_t i = static_cast<std::size_t>(idx);
        grid *sub = c.subs[i];
        grid *par = c.parents[i];
        sub->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        if (par != prev_par) {
          par->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
          prev_par = par;
        }
        if (sub->GetDeviceBaryonSlab() != c.d_child[i] ||
            par->GetDeviceBaryonSlab() != c.d_parent[i]) {
          hit = false;
          break;
        }
      }
    }
    if (hit) {
      c.lru_tick = ++g_proj_parent_lru_clock;
      for (int idx = 0; idx < npairs; ++idx) {
        grid *sub = c.subs[static_cast<std::size_t>(idx)];
        sub->DebugCheck("ProjectSolutionToParentGrid (before)");
#ifdef TRANSFER
        grid *par = c.parents[static_cast<std::size_t>(idx)];
        if (sub->RTFieldsDirty || sub->HasRadiation)
          par->MarkRTFieldsDirty();
        if (sub->kdissH2IDirty || sub->kdissH2IActiveNonZero)
          par->MarkKdissH2IDirty();
#endif
      }
      launch_project_solution_kernels_gpu(c.d_pairs, c.d_metas, c.d_nbf_offs, c.d_cell_offs,
                                          static_cast<std::size_t>(npairs), c.total_nbf_tiles,
                                          c.total_cell_tiles);
      for (int idx = 0; idx < npairs; ++idx) {
        c.parents[static_cast<std::size_t>(idx)]->DebugCheck(
            "ProjectSolutionToParentGrid (Parent, after)");
      }
      return SUCCESS;
    }
  }

  thread_local std::vector<ProjPairDesc> h_pairs;
  thread_local std::vector<ProjFieldMeta> h_metas;
  thread_local std::vector<std::int32_t> h_nbf_toffs;
  thread_local std::vector<std::int32_t> h_cell_toffs;
  h_pairs.clear();
  h_metas.clear();
  h_nbf_toffs.clear();
  h_cell_toffs.clear();
  h_pairs.reserve(static_cast<std::size_t>(npairs));
  h_nbf_toffs.reserve(static_cast<std::size_t>(npairs) + 1u);
  h_cell_toffs.reserve(static_cast<std::size_t>(npairs) + 1u);
  h_nbf_toffs.push_back(0);
  h_cell_toffs.push_back(0);

  // Cache IdentifyPhysicalQuantities + ProjFieldMeta across uniform pairs in the level batch.
  bool have_cached_meta = false;
  int cached_nbf = -1;
  int cached_ref[3] = {1, 1, 1};
  int cached_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  int cached_meta_off = 0;
  int c_DensNum = 0, c_GENum = 0, c_Vel1Num = 0, c_Vel2Num = 0, c_Vel3Num = 0, c_TENum = 0;
  int c_B1Num = 0, c_B2Num = 0, c_B3Num = 0;

  // Step 1: Validate each (parent, subgrid) pair, compute overlap boxes, cache
  // field metadata, and collect device baryon slabs + 256-cell tile offsets.
  for (int idx = 0; idx < npairs; ++idx) {
    grid *sub = Subgrids[idx];
    grid *par = Parents[idx];
    if (par == NULL || sub == NULL) {
      continue;
    }
    if (par->CommunicationMethodShouldExit(sub) || sub->NumberOfBaryonFields == 0) {
      continue;
    }
    if (sub->ProcessorNumber != MyProcessorNumber || par->ProcessorNumber != MyProcessorNumber) {
      if (sub->ProjectSolutionToParentGrid(*par) == FAIL) {
        return FAIL;
      }
      continue;
    }

    sub->DebugCheck("ProjectSolutionToParentGrid (before)");

    // Compute active subgrid dimensions, refinement factors, and parent cell bounds.
    int ParentStartIndex[MAX_DIMENSION] = {0, 0, 0};
    int ParentEndIndex[MAX_DIMENSION] = {0, 0, 0};
    int ParentDim[MAX_DIMENSION] = {1, 1, 1};
    int Refinement[MAX_DIMENSION] = {1, 1, 1};
    int Dim[MAX_DIMENSION] = {1, 1, 1};

    for (int dim = 0; dim < sub->GridRank; ++dim) {
      ParentDim[dim] = par->GridDimension[dim];
      Dim[dim] = sub->GridEndIndex[dim] - sub->GridStartIndex[dim] + 1;
    }
    par->ComputeRefinementFactors(sub, Refinement);

    bool overlap = true;
    for (int dim = 0; dim < sub->GridRank; ++dim) {
      if (sub->GridLeftEdge[dim] >= par->GridRightEdge[dim] ||
          sub->GridRightEdge[dim] <= par->GridLeftEdge[dim]) {
        overlap = false;
        break;
      }
      ParentStartIndex[dim] =
          enzo::nint((sub->GridLeftEdge[dim] - par->GridLeftEdge[dim]) / (par->CellWidth[dim][0])) +
          par->GridStartIndex[dim];
      ParentEndIndex[dim] = ParentStartIndex[dim] + Dim[dim] / Refinement[dim] - 1;
    }
    if (!overlap) {
      continue;
    }

    // Reuse ProjFieldMeta when field types and refinement factors match the previous pair.
    const bool meta_match = have_cached_meta && sub->NumberOfBaryonFields == cached_nbf &&
                            Refinement[0] == cached_ref[0] && Refinement[1] == cached_ref[1] &&
                            Refinement[2] == cached_ref[2] &&
                            std::memcmp(sub->FieldType, cached_ft,
                                        static_cast<std::size_t>(cached_nbf) * sizeof(int)) == 0;
    if (!meta_match) {
      c_DensNum = c_GENum = c_Vel1Num = c_Vel2Num = c_Vel3Num = c_TENum = 0;
      c_B1Num = c_B2Num = c_B3Num = 0;
      if (sub->IdentifyPhysicalQuantities(c_DensNum, c_GENum, c_Vel1Num, c_Vel2Num, c_Vel3Num,
                                          c_TENum, c_B1Num, c_B2Num, c_B3Num) == FAIL) {
        ENZO_FAIL("Error in grid->IdentifyPhysicalQuantities.\n");
      }
      cached_meta_off = static_cast<int>(h_metas.size());
      for (int field = 0; field < sub->NumberOfBaryonFields; ++field) {
        ProjFieldMeta fm{};
        fm.no_interp = FieldTypeNoInterpolate(sub->FieldType[field]) ? 1 : 0;
        fm.is_ray_seg = (sub->FieldType[field] == RaySegments) ? 1 : 0;
        fm.is_conservative = MakeFieldConservative(sub->FieldType[field]) ? 1 : 0;
        fm.skip_x = static_cast<std::uint8_t>(
            (HydroMethod == Zeus_Hydro && sub->FieldType[field] == Velocity1) ? Refinement[0] : 1);
        fm.skip_y = static_cast<std::uint8_t>(
            (HydroMethod == Zeus_Hydro && sub->FieldType[field] == Velocity2) ? Refinement[1] : 1);
        fm.skip_z = static_cast<std::uint8_t>(
            (HydroMethod == Zeus_Hydro && sub->FieldType[field] == Velocity3) ? Refinement[2] : 1);
        h_metas.push_back(fm);
      }
      cached_nbf = sub->NumberOfBaryonFields;
      cached_ref[0] = Refinement[0];
      cached_ref[1] = Refinement[1];
      cached_ref[2] = Refinement[2];
      std::memcpy(cached_ft, sub->FieldType, static_cast<std::size_t>(cached_nbf) * sizeof(int));
      have_cached_meta = true;
    }
    const int DensNum = c_DensNum, GENum = c_GENum, Vel1Num = c_Vel1Num, Vel2Num = c_Vel2Num,
              Vel3Num = c_Vel3Num, TENum = c_TENum, B1Num = c_B1Num, B2Num = c_B2Num,
              B3Num = c_B3Num;

    // Ensure child (read-only) and parent (read-write) baryon slabs are device-resident
    // and pack the POD ProjPairDesc + 256-cell tile offsets.
    Real RelativeVolume = Real(1.0);
    for (int dim = 0; dim < sub->GridRank; ++dim) {
      RelativeVolume /= Real(Refinement[dim]);
    }

    sub->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    par->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

    ProjPairDesc pd{};
    pd.d_child = sub->GetDeviceBaryonSlab();
    pd.d_parent = par->GetDeviceBaryonSlab();
    pd.c_stride = sub->GetBaryonFieldStride();
    pd.p_stride = par->GetBaryonFieldStride();
    pd.gd0 = sub->GridDimension[0];
    pd.gd1 = sub->GridDimension[1];
    pd.gs0 = sub->GridStartIndex[0];
    pd.gs1 = sub->GridStartIndex[1];
    pd.gs2 = sub->GridStartIndex[2];
    pd.pd0 = ParentDim[0];
    pd.pd1 = ParentDim[1];
    pd.ps0 = ParentStartIndex[0];
    pd.ps1 = ParentStartIndex[1];
    pd.ps2 = ParentStartIndex[2];
    pd.pnx = ParentEndIndex[0] - ParentStartIndex[0] + 1;
    pd.pny = ParentEndIndex[1] - ParentStartIndex[1] + 1;
    pd.pnz = ParentEndIndex[2] - ParentStartIndex[2] + 1;
    pd.pplane = pd.pnx * pd.pny;
    pd.pbox = pd.pplane * pd.pnz;
    pd.r0 = (sub->GridRank > 0) ? Refinement[0] : 1;
    pd.r1 = (sub->GridRank > 1) ? Refinement[1] : 1;
    pd.r2 = (sub->GridRank > 2) ? Refinement[2] : 1;
    // Copy cached physical/MHD field indices and append 256-cell tile offsets.
    pd.nbf = sub->NumberOfBaryonFields;
    pd.dens_f = DensNum;
    pd.ge_f = GENum;
    pd.te_f = TENum;
    pd.v1_f = Vel1Num;
    pd.v2_f = Vel2Num;
    pd.v3_f = Vel3Num;
    pd.b1_f = B1Num;
    pd.b2_f = B2Num;
    pd.b3_f = B3Num;
    pd.rank = sub->GridRank;
    pd.dual_energy = DualEnergyFormalism ? 1 : 0;
    pd.use_mhd = (enzo::hydro::is_mhd(HydroMethod) != 0) ? 1 : 0;
    pd.meta_off = cached_meta_off;
    pd.rel_vol = RelativeVolume;

    enzo::batch::append_tile_offset(
        h_nbf_toffs, static_cast<std::int64_t>(pd.nbf) * static_cast<std::int64_t>(pd.pbox), 256);
    enzo::batch::append_tile_offset(h_cell_toffs, static_cast<std::int64_t>(pd.pbox), 256);
    h_pairs.push_back(pd);

#ifdef TRANSFER
    if (sub->RTFieldsDirty || sub->HasRadiation)
      par->MarkRTFieldsDirty();
    if (sub->kdissH2IDirty || sub->kdissH2IActiveNonZero)
      par->MarkKdissH2IDirty();
#endif
  }

  // Step 2: Execute batched GPU restriction and Step 3: verify owned parent grids.
  const bool can_cache = (static_cast<int>(h_pairs.size()) == npairs && have_cached_meta &&
                          static_cast<int>(h_metas.size()) == cached_nbf);
  run_project_solution_batch_gpu(h_pairs, h_metas, h_nbf_toffs, h_cell_toffs, 0, can_cache, Parents,
                                 Subgrids, cached_nbf, cached_ft);

  for (int idx = 0; idx < npairs; ++idx) {
    if (Parents[idx] != NULL && Subgrids[idx] != NULL &&
        Subgrids[idx]->ProcessorNumber == MyProcessorNumber &&
        Parents[idx]->ProcessorNumber == MyProcessorNumber) {
      Parents[idx]->DebugCheck("ProjectSolutionToParentGrid (Parent, after)");
    }
  }
  return SUCCESS;
}

// Purpose & pipeline role:
//   All-ranks GPU-resident coalesced cross-rank solution projection called from
//   UpdateFromFinerGrids. Replaces per-grid 3-phase host MPI exchanges with one
//   device restriction into a packed send slab, one coalesced peer exchange on
//   Tag::kUfgProject, overlapped local projection, and one GPU unpack pass.
//
// Algorithm steps (matching inline markers):
//   Pre-flight: Classify all (parent, subgrid) pairs into local vs peer-grouped
//               outbound/inbound RemoteProjItem lists and confirm schema parity
//               globally via MPI_Allreduce(MPI_LAND).
//   Step 1: Sort peers deterministically, allocate device-backed SendRecvSlabPair
//           buffers, and pre-post irecv_large receives on Tag::kUfgProject.
//   Step 2: Project outbound subgrids on GPU directly into packed send_slab slices
//           via run_project_solution_batch_gpu, sync D2H once, and issue isend_large.
//   Step 3: Overlap rank-local GPU projection while cross-rank MPI is in flight.
//   Step 4: MPI_Waitall, sync recv_slab H2D once, and unpack received coarse boxes
//           into device-resident parent slabs via a 256-cell tile-offset kernel.
//
// Collective & residency invariants:
//   Disabled under BITWISE_IDENTICALITY, FORCE_MSG_PROGRESS, or MHD-CT. Eligibility
//   is strictly rank-symmetric via MPI_Allreduce(MPI_LAND). Peers are sorted in
//   ascending rank order so slab layouts match deterministically on sender and receiver.
bool grid::ExchangeAndProjectSolutionToParentDevice([[maybe_unused]] int level,
                                                    [[maybe_unused]] HierarchyEntry *Grids[],
                                                    [[maybe_unused]] int NumberOfGrids) {
#if defined(BITWISE_IDENTICALITY) || defined(FORCE_MSG_PROGRESS)
  return false;
#else
  if (NumberOfGrids <= 0 || NumberOfProcessors <= 1 || !enzo::target::gpu_active() ||
      enzo::hydro::is_mhd_ct(HydroMethod)) {
    return false;
  }

  struct RemoteProjItem {
    grid *parent = nullptr;
    grid *sub = nullptr;
    int ParentStartIndex[MAX_DIMENSION] = {0, 0, 0};
    int Refinement[MAX_DIMENSION] = {1, 1, 1};
    int pnx = 1;
    int pny = 1;
    int pnz = 1;
    int pbox = 1;
    int nbf = 0;
    std::size_t buf_offset = 0;
    std::size_t total_elems = 0;
  };

  // Compute parent overlap geometry and packed element count for a cross-rank pair.
  auto compute_proj_geom = [&](grid *par, grid *sub, RemoteProjItem &it) -> bool {
    const int nbf = (sub->ProcessorNumber == MyProcessorNumber) ? sub->NumberOfBaryonFields
                                                                : par->NumberOfBaryonFields;
    if (nbf <= 0) {
      return false;
    }
    int rf[MAX_DIMENSION] = {1, 1, 1};
    int dim_s[MAX_DIMENSION] = {1, 1, 1};
    par->ComputeRefinementFactors(sub, rf);
    for (int d = 0; d < sub->GridRank; ++d) {
      if (sub->GridLeftEdge[d] >= par->GridRightEdge[d] ||
          sub->GridRightEdge[d] <= par->GridLeftEdge[d]) {
        return false;
      }
      dim_s[d] = sub->GridEndIndex[d] - sub->GridStartIndex[d] + 1;
      it.ParentStartIndex[d] =
          enzo::nint((sub->GridLeftEdge[d] - par->GridLeftEdge[d]) / par->CellWidth[d][0]) +
          par->GridStartIndex[d];
      it.Refinement[d] = rf[d];
    }
    it.parent = par;
    it.sub = sub;
    it.nbf = nbf;
    it.pnx = dim_s[0] / rf[0];
    it.pny = (sub->GridRank > 1) ? (dim_s[1] / rf[1]) : 1;
    it.pnz = (sub->GridRank > 2) ? (dim_s[2] / rf[2]) : 1;
    it.pbox = it.pnx * it.pny * it.pnz;
    it.total_elems = static_cast<std::size_t>(nbf) * static_cast<std::size_t>(it.pbox);
    return it.total_elems > 0;
  };

  // Classify every (parent, subgrid) pair on this level into local pairs, outbound
  // peer sends, or inbound peer receives while checking baryon field-count parity.
  const int nranks = std::max(1, NumberOfProcessors);
  std::vector<grid *> local_parents;
  std::vector<grid *> local_subs;
  std::vector<std::vector<RemoteProjItem> > send_by_peer(static_cast<std::size_t>(nranks));
  std::vector<std::vector<RemoteProjItem> > recv_by_peer(static_cast<std::size_t>(nranks));
  std::vector<int> send_peers;
  std::vector<int> recv_peers;

  int loc_ok = 1;
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    HierarchyEntry *NextGrid = Grids[g1]->NextGridNextLevel;
    if (NextGrid == nullptr) {
      continue;
    }
    grid *par = Grids[g1]->GridData;
    const int p_proc = par->ProcessorNumber;
    while (NextGrid != nullptr) {
      grid *sub = NextGrid->GridData;
      const int s_proc = sub->ProcessorNumber;
      if (p_proc == MyProcessorNumber && s_proc == MyProcessorNumber) {
        local_parents.push_back(par);
        local_subs.push_back(sub);
      } else if (s_proc == MyProcessorNumber && p_proc != MyProcessorNumber) {
        if (sub->NumberOfBaryonFields <= 0 ||
            (par->NumberOfBaryonFields > 0 &&
             sub->NumberOfBaryonFields != par->NumberOfBaryonFields)) {
          loc_ok = 0;
        }
        RemoteProjItem it{};
        if (compute_proj_geom(par, sub, it)) {
          auto &vec = send_by_peer[static_cast<std::size_t>(p_proc)];
          if (vec.empty()) {
            send_peers.push_back(p_proc);
          }
          vec.push_back(it);
        }
      } else if (p_proc == MyProcessorNumber && s_proc != MyProcessorNumber) {
        // Inbound cross-rank projection: verify schema parity and group by child rank.
        if (par->NumberOfBaryonFields <= 0 ||
            (sub->NumberOfBaryonFields > 0 &&
             sub->NumberOfBaryonFields != par->NumberOfBaryonFields)) {
          loc_ok = 0;
        }
        RemoteProjItem it{};
        if (compute_proj_geom(par, sub, it)) {
          auto &vec = recv_by_peer[static_cast<std::size_t>(s_proc)];
          if (vec.empty()) {
            recv_peers.push_back(s_proc);
          }
          vec.push_back(it);
        }
      }
      NextGrid = NextGrid->NextGridThisLevel;
    }
  }

  // Rank-symmetric eligibility gate: fall back to host 3-phase MPI if any rank fails.
#ifdef USE_MPI
  int glob_ok = loc_ok;
  MPI_Allreduce(&loc_ok, &glob_ok, 1, MPI_INT, MPI_LAND, MPI_COMM_WORLD);
  if (glob_ok == 0) {
    return false;
  }
#else
  if (loc_ok == 0) {
    return false;
  }
#endif

  if (send_peers.empty() && recv_peers.empty()) {
    if (!local_parents.empty()) {
      if (grid::ProjectSolutionToParentGridBatch(local_parents.data(), local_subs.data(),
                                                 static_cast<int>(local_parents.size())) == FAIL) {
        ENZO_FAIL("Error in grid::ProjectSolutionToParentGridBatch.");
      }
    }
    return true;
  }

#ifdef USE_MPI
  // Sort peers in ascending rank order and compute contiguous slab spans per peer.
  std::sort(send_peers.begin(), send_peers.end());
  std::sort(recv_peers.begin(), recv_peers.end());

  struct PeerSpan {
    int peer = 0;
    std::size_t offset = 0;
    std::size_t count = 0;
  };
  std::vector<PeerSpan> send_spans;
  std::vector<RemoteProjItem> flat_sends;
  std::size_t total_send_elems = 0;
  for (int p : send_peers) {
    const std::size_t p_off = total_send_elems;
    for (RemoteProjItem &it : send_by_peer[static_cast<std::size_t>(p)]) {
      it.buf_offset = total_send_elems;
      total_send_elems += it.total_elems;
      flat_sends.push_back(it);
    }
    send_spans.push_back({p, p_off, total_send_elems - p_off});
  }

  std::vector<PeerSpan> recv_spans;
  std::vector<RemoteProjItem> flat_recvs;
  std::size_t total_recv_elems = 0;
  for (int p : recv_peers) {
    const std::size_t p_off = total_recv_elems;
    for (RemoteProjItem &it : recv_by_peer[static_cast<std::size_t>(p)]) {
      it.buf_offset = total_recv_elems;
      total_recv_elems += it.total_elems;
      flat_recvs.push_back(it);
    }
    recv_spans.push_back({p, p_off, total_recv_elems - p_off});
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
  constexpr int kTag = enzo::mpi::Tag::kUfgProject;
  enzo::mpi::GpuPeerSpanExchange<Real> gpu_ipc_xfer(enzo::mpi::GpuIpcChannelId::kDefault);

  // Step 1: Prepare hybrid NVLink IPC / MPI receives before GPU projection.
  gpu_ipc_xfer.prepare(send_spans, recv_spans, recv_slab, mpi_real, kTag, MPI_COMM_WORLD);

  // Step 2: Project cross-rank subgrids on GPU directly into send_slab, D2H once, and send.
  if (!flat_sends.empty()) {
    std::vector<ProjPairDesc> h_pairs;
    std::vector<ProjFieldMeta> h_metas;
    std::vector<std::int32_t> h_nbf_toffs{0};
    std::vector<std::int32_t> h_cell_toffs{0};
    h_pairs.reserve(flat_sends.size());

    bool have_cached_meta = false;
    int cached_nbf = -1;
    int cached_ref[3] = {1, 1, 1};
    int cached_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    int cached_meta_off = 0;
    int c_DensNum = 0, c_GENum = 0, c_Vel1Num = 0, c_Vel2Num = 0, c_Vel3Num = 0, c_TENum = 0;
    int c_B1Num = 0, c_B2Num = 0, c_B3Num = 0;
    Real *d_send_base = send_slab.device_ptr();

    // Build ProjPairDesc entries targeting packed send_slab offsets (ps = 0,
    // p_stride = pbox) while caching field metadata across matching subgrids.
    for (const RemoteProjItem &it : flat_sends) {
      grid *sub = it.sub;
      // Reuse ProjFieldMeta when field types and refinement factors match the previous pair.
      const bool meta_match = have_cached_meta && sub->NumberOfBaryonFields == cached_nbf &&
                              it.Refinement[0] == cached_ref[0] &&
                              it.Refinement[1] == cached_ref[1] &&
                              it.Refinement[2] == cached_ref[2] &&
                              std::memcmp(sub->FieldType, cached_ft,
                                          static_cast<std::size_t>(cached_nbf) * sizeof(int)) == 0;
      if (!meta_match) {
        c_DensNum = c_GENum = c_Vel1Num = c_Vel2Num = c_Vel3Num = c_TENum = 0;
        c_B1Num = c_B2Num = c_B3Num = 0;
        if (sub->IdentifyPhysicalQuantities(c_DensNum, c_GENum, c_Vel1Num, c_Vel2Num, c_Vel3Num,
                                            c_TENum, c_B1Num, c_B2Num, c_B3Num) == FAIL) {
          ENZO_FAIL("Error in grid->IdentifyPhysicalQuantities (remote proj send).\n");
        }
        cached_meta_off = static_cast<int>(h_metas.size());
        for (int field = 0; field < sub->NumberOfBaryonFields; ++field) {
          ProjFieldMeta fm{};
          fm.no_interp = FieldTypeNoInterpolate(sub->FieldType[field]) ? 1 : 0;
          fm.is_ray_seg = (sub->FieldType[field] == RaySegments) ? 1 : 0;
          fm.is_conservative = MakeFieldConservative(sub->FieldType[field]) ? 1 : 0;
          fm.skip_x = static_cast<std::uint8_t>(
              (HydroMethod == Zeus_Hydro && sub->FieldType[field] == Velocity1) ? it.Refinement[0]
                                                                                : 1);
          fm.skip_y = static_cast<std::uint8_t>(
              (HydroMethod == Zeus_Hydro && sub->FieldType[field] == Velocity2) ? it.Refinement[1]
                                                                                : 1);
          fm.skip_z = static_cast<std::uint8_t>(
              (HydroMethod == Zeus_Hydro && sub->FieldType[field] == Velocity3) ? it.Refinement[2]
                                                                                : 1);
          h_metas.push_back(fm);
        }
        cached_nbf = sub->NumberOfBaryonFields;
        cached_ref[0] = it.Refinement[0];
        cached_ref[1] = it.Refinement[1];
        cached_ref[2] = it.Refinement[2];
        std::memcpy(cached_ft, sub->FieldType, static_cast<std::size_t>(cached_nbf) * sizeof(int));
        have_cached_meta = true;
      }

      // Require child baryon slab on device and target its contiguous slice in send_slab.
      Real rel_vol = Real(1.0);
      for (int d = 0; d < sub->GridRank; ++d) {
        rel_vol /= Real(it.Refinement[d]);
      }
      sub->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      ProjPairDesc pd{};
      pd.d_child = sub->GetDeviceBaryonSlab();
      pd.d_parent = d_send_base + it.buf_offset;
      pd.c_stride = sub->GetBaryonFieldStride();
      pd.p_stride = it.pbox;
      pd.gd0 = sub->GridDimension[0];
      pd.gd1 = sub->GridDimension[1];
      pd.gs0 = sub->GridStartIndex[0];
      pd.gs1 = sub->GridStartIndex[1];
      pd.gs2 = sub->GridStartIndex[2];
      pd.pd0 = it.pnx;
      pd.pd1 = it.pny;
      pd.ps0 = 0;
      pd.ps1 = 0;
      pd.ps2 = 0;
      pd.pnx = it.pnx;
      pd.pny = it.pny;
      pd.pnz = it.pnz;
      pd.pplane = it.pnx * it.pny;
      pd.pbox = it.pbox;
      pd.r0 = (sub->GridRank > 0) ? it.Refinement[0] : 1;
      pd.r1 = (sub->GridRank > 1) ? it.Refinement[1] : 1;
      pd.r2 = (sub->GridRank > 2) ? it.Refinement[2] : 1;
      // Copy cached physical/MHD field indices and append 256-cell tile offsets.
      pd.nbf = it.nbf;
      pd.dens_f = c_DensNum;
      pd.ge_f = c_GENum;
      pd.te_f = c_TENum;
      pd.v1_f = c_Vel1Num;
      pd.v2_f = c_Vel2Num;
      pd.v3_f = c_Vel3Num;
      pd.b1_f = c_B1Num;
      pd.b2_f = c_B2Num;
      pd.b3_f = c_B3Num;
      pd.rank = sub->GridRank;
      pd.dual_energy = DualEnergyFormalism ? 1 : 0;
      pd.use_mhd = (enzo::hydro::is_mhd(HydroMethod) != 0) ? 1 : 0;
      pd.meta_off = cached_meta_off;
      pd.rel_vol = rel_vol;

      enzo::batch::append_tile_offset(
          h_nbf_toffs, static_cast<std::int64_t>(pd.nbf) * static_cast<std::int64_t>(pd.pbox), 256);
      enzo::batch::append_tile_offset(h_cell_toffs, static_cast<std::int64_t>(pd.pbox), 256);
      h_pairs.push_back(pd);
    }

    // Restrict all outbound subgrids into send_slab on GPU and dispatch via NVLink IPC / MPI.
    run_project_solution_batch_gpu(h_pairs, h_metas, h_nbf_toffs, h_cell_toffs, level);
    gpu_ipc_xfer.send(send_slab, level, enzo::target::FieldGroupIndex::kBaryons);
  }

  // Step 3: Overlap rank-local GPU projection while IPC/MPI is in flight.
  if (!local_parents.empty()) {
    if (grid::ProjectSolutionToParentGridBatch(local_parents.data(), local_subs.data(),
                                               static_cast<int>(local_parents.size())) == FAIL) {
      ENZO_FAIL("Error in grid::ProjectSolutionToParentGridBatch (local overlap).");
    }
  }

  // Step 4: Wait on inbound receives (direct NVLink IPC or MPI+H2D) and unpack on GPU.
  gpu_ipc_xfer.finish_recv(send_slab, recv_slab, level, enzo::target::FieldGroupIndex::kBaryons);
  if (!flat_recvs.empty()) {
    std::vector<ProjUnpackDesc> h_unpacks;
    std::vector<ProjFieldMeta> h_metas;
    std::vector<std::int32_t> h_toffs{0};
    h_unpacks.reserve(flat_recvs.size());

    bool have_cached = false;
    int cached_nbf = -1;
    int cached_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    int cached_meta_off = 0;
    const Real *d_recv_base = recv_slab.device_ptr();

    // Populate ProjUnpackDesc entries mapping received packed boxes into parent
    // device slabs while caching parent FieldType metadata across matching grids.
    for (const RemoteProjItem &it : flat_recvs) {
      grid *par = it.parent;
      par->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      const bool meta_match = have_cached && par->NumberOfBaryonFields == cached_nbf &&
                              std::memcmp(par->FieldType, cached_ft,
                                          static_cast<std::size_t>(cached_nbf) * sizeof(int)) == 0;
      if (!meta_match) {
        cached_meta_off = static_cast<int>(h_metas.size());
        for (int f = 0; f < par->NumberOfBaryonFields; ++f) {
          ProjFieldMeta fm{};
          fm.no_interp = FieldTypeNoInterpolate(par->FieldType[f]) ? 1 : 0;
          fm.is_ray_seg = (par->FieldType[f] == RaySegments) ? 1 : 0;
          h_metas.push_back(fm);
        }
        cached_nbf = par->NumberOfBaryonFields;
        std::memcpy(cached_ft, par->FieldType, static_cast<std::size_t>(cached_nbf) * sizeof(int));
        have_cached = true;
      }

      ProjUnpackDesc ud{};
      ud.d_parent = par->GetDeviceBaryonSlab();
      ud.d_src = d_recv_base + it.buf_offset;
      ud.p_stride = par->GetBaryonFieldStride();
      ud.pd0 = par->GridDimension[0];
      ud.pd1 = par->GridDimension[1];
      ud.ps0 = it.ParentStartIndex[0];
      ud.ps1 = it.ParentStartIndex[1];
      ud.ps2 = it.ParentStartIndex[2];
      ud.pnx = it.pnx;
      ud.pny = it.pny;
      ud.pnz = it.pnz;
      ud.pplane = it.pnx * it.pny;
      ud.pbox = it.pbox;
      ud.nbf = it.nbf;
      ud.meta_off = cached_meta_off;
      enzo::batch::append_tile_offset(
          h_toffs, static_cast<std::int64_t>(ud.nbf) * static_cast<std::int64_t>(ud.pbox), 256);
      h_unpacks.push_back(ud);

#ifdef TRANSFER
      par->MarkRTFieldsDirty();
      par->MarkKdissH2IDirty();
#endif
    }

    // Stage unpack descriptors/metadata via StagingPack and scatter received boxes
    // into device parent baryon slabs (zeroing RaySegments, skipping no_interp fields).
    if (h_toffs.back() > 0) {
      enzo::staging::StagingPack pack;
      const auto s_u = pack.reserve<ProjUnpackDesc>(h_unpacks);
      const auto s_m = pack.reserve<ProjFieldMeta>(h_metas);
      const auto s_o = pack.reserve<std::int32_t>(h_toffs);
      pack.allocate();
      pack.copy_in(s_u, h_unpacks);
      pack.copy_in(s_m, h_metas);
      pack.copy_in(s_o, h_toffs);
      pack.upload(level, enzo::target::FieldGroupIndex::kCount);

      const ProjUnpackDesc *d_u = pack.device_ptr(s_u);
      const ProjFieldMeta *d_m = pack.device_ptr(s_m);
      const std::int32_t *d_o = pack.device_ptr(s_o);
      // Unpack coarse (f, pk, pj, pi) cells from packed recv_slab into parent slabs.
      enzo::batch::for_each_tile_offsets_batch<256>(
          d_o, h_unpacks.size(), h_toffs.back(), [=](std::int32_t idx_u, std::int32_t lin) {
            const ProjUnpackDesc &ud = d_u[idx_u];
            if (lin >= ud.nbf * ud.pbox) {
              return;
            }
            const int f = lin / ud.pbox;
            const ProjFieldMeta fm = d_m[ud.meta_off + f];
            if (fm.no_interp && !fm.is_ray_seg) {
              return;
            }
            const int rem = lin - f * ud.pbox;
            const int pk = rem / ud.pplane;
            const int rem2 = rem - pk * ud.pplane;
            const int pj = rem2 / ud.pnx;
            const int pi = rem2 - pj * ud.pnx;
            const std::size_t pidx =
                static_cast<std::size_t>(f) * static_cast<std::size_t>(ud.p_stride) +
                (static_cast<std::size_t>(pk + ud.ps2) * static_cast<std::size_t>(ud.pd1) +
                 static_cast<std::size_t>(pj + ud.ps1)) *
                    static_cast<std::size_t>(ud.pd0) +
                static_cast<std::size_t>(pi + ud.ps0);
            ud.d_parent[pidx] =
                fm.is_ray_seg
                    ? Real(0.0)
                    : ud.d_src[static_cast<std::size_t>(f) * static_cast<std::size_t>(ud.pbox) +
                               static_cast<std::size_t>(rem)];
          });
    }
  }
  gpu_ipc_xfer.finish_send();
#endif  // USE_MPI

  return true;
#endif
}

// Project (restrict) this subgrid's active solution onto ParentGrid, covering
// baryons and optional MHDCT face-centered magnetic/edge-centered electric fields.
//
// Multiplies conservative baryon fields by density before volume-weighted accumulation
// (subsampling Zeus staggered velocities with compensating weights), zeros RaySegments
// without projecting FieldTypeNoInterpolate fields, then divides both child and parent
// conserved quantities back by density and restores DEF TotalEnergy. For MHDCT,
// optionally projects AvgElectricField onto ParentGrid.ElectricField (MHD_ProjectE)
// and MagneticField fluxes onto ParentGrid.MagneticField (MHD_ProjectB).
//
// Algorithm steps:
//   1. Compute active-region overlap, refinement factors, and RelativeVolume.
//   2. Fast-path local non-MHDCT GPU pairs to ProjectSolutionToParentGridBatch;
//      otherwise ensure host coherency on owned sides.
//   3. Multiply child conservative fields by density, allocate temporary parent buffers
//      when cross-rank, zero parent target zones, and accumulate baryon/MHDCT fields.
//   4. For cross-rank pairs, stage/receive data via CommunicationReceiveRegion into
//      the owning parent; divide conserved fields by density and restore DEF energy.
//   5. Free temporary remote buffers, propagate RT/H2I dirty flags, and DebugCheck.
//
// Residency & invariants: Parent and subgrid must share identical baryon field lists.
// Cross-rank calls participate in the 3-phase ExchangeContext protocol.
int grid::ProjectSolutionToParentGrid(grid &ParentGrid) {
  /* Return if this doesn't involve us. */

  if (ParentGrid.CommunicationMethodShouldExit(this) || NumberOfBaryonFields == 0)
    return SUCCESS;

  this->DebugCheck("ProjectSolutionToParentGrid (before)");

  /* declarations */

  int i, j, k, dim, field, One = 1, Zero = 0, skipi, skipj, skipk;
  int ParentStartIndex[MAX_DIMENSION], ParentDim[MAX_DIMENSION], ParentEndIndex[MAX_DIMENSION];
  int Refinement[MAX_DIMENSION], Dim[MAX_DIMENSION];

  /* compute size of current grid fields */

  int Size = 1;
  for (dim = 0; dim < GridRank; dim++) {
    Size *= GridDimension[dim];
    ParentDim[dim] = ParentGrid.GridDimension[dim];
    Dim[dim] = GridEndIndex[dim] - GridStartIndex[dim] + 1;
  }

  /* set values that are needed for triply-nested loops. */

  for (dim = GridRank; dim < MAX_DIMENSION; dim++) {
    ParentDim[dim] = 1;
    ParentStartIndex[dim] = 0;
    ParentEndIndex[dim] = 0;
    Dim[dim] = 1;
  }

  /* compute refinement factor */

  ParentGrid.ComputeRefinementFactors(this, Refinement);

  /* compute the offset (in parent grid index units) from the edge of the
     parent grid to the beginning of the active region in this grid. */

  for (dim = 0; dim < GridRank; dim++) {
    if (GridLeftEdge[dim] >= ParentGrid.GridRightEdge[dim] ||
        GridRightEdge[dim] <= ParentGrid.GridLeftEdge[dim])
      return SUCCESS;
    ParentStartIndex[dim] = enzo::nint((GridLeftEdge[dim] - ParentGrid.GridLeftEdge[dim]) /
                                       (ParentGrid.CellWidth[dim][0])) +
                            ParentGrid.GridStartIndex[dim];
    ParentEndIndex[dim] = ParentStartIndex[dim] + Dim[dim] / Refinement[dim] - 1;
  }

  /* Find fields: density, total energy, velocity1-3. */

  int DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num, B3Num;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in grid->IdentifyPhysicalQuantities.\n");
  }

  /* Compute the ratio Volume[ThisGridCell]/Volume[ParentCell]. */

  Real RelativeVolume = 1.0;
  for (dim = 0; dim < GridRank; dim++)
    RelativeVolume /= Real(Refinement[dim]);

  if (enzo::target::gpu_active() && ProcessorNumber == MyProcessorNumber &&
      ParentGrid.ProcessorNumber == MyProcessorNumber) {
    grid *parent_ptr = &ParentGrid;
    grid *sub_ptr = this;
    if (grid::ProjectBaryonSolutionToParentGridBatchGpu(&parent_ptr, &sub_ptr, 1) == FAIL) {
      return FAIL;
    }
    if (!enzo::hydro::is_mhd_ct(HydroMethod)) {
      return SUCCESS;
    }
    this->EnsureMHDSlabAdopted();
    ParentGrid.EnsureMHDSlabAdopted();
    this->RequireOnDevice(enzo::target::kMhdCt, enzo::target::AccessMode::kReadOnly);
    ParentGrid.RequireOnDevice(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
    const Real *d_sub_mhd = this->GetDeviceMHDSlab();
    Real *d_par_mhd = ParentGrid.GetDeviceMHDSlab();
    const bool mhd_on_gpu = (d_sub_mhd != nullptr && d_par_mhd != nullptr);
    if (!mhd_on_gpu) {
      this->RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadOnly);
      ParentGrid.RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
    }
    if (MHD_ProjectE == TRUE) {
      enzo::mhd_ct::ProjectMhdCtDesc pd{};
      int ntot = 0;
      for (int f = 0; f < 3; ++f) {
        pd.src[f] = mhd_on_gpu ? (d_sub_mhd + this->GetMHDFieldOffset(6 + f)) : AvgElectricField[f];
        pd.dst[f] = mhd_on_gpu ? (d_par_mhd + ParentGrid.GetMHDFieldOffset(3 + f))
                               : ParentGrid.ElectricField[f];
        pd.ps[f] = ParentStartIndex[f];
        pd.ss[f] = GridStartIndex[f];
        pd.rf[f] = (f < GridRank) ? Refinement[f] : 1;
        pd.pnx[f] = (ParentEndIndex[0] - ParentStartIndex[0] + 1) + ((f == 0) ? 0 : 1);
        pd.pny[f] = (ParentEndIndex[1] - ParentStartIndex[1] + 1) + ((f == 1) ? 0 : 1);
        pd.pnz[f] = (ParentEndIndex[2] - ParentStartIndex[2] + 1) + ((f == 2) ? 0 : 1);
        pd.n[f] = pd.pnx[f] * pd.pny[f] * pd.pnz[f];
        pd.pd0[f] = ParentDim[0] + ((f == 0) ? 0 : 1);
        pd.pd1[f] = ParentDim[1] + ((f == 1) ? 0 : 1);
        pd.sd0[f] = ElectricDims[f][0];
        pd.sd1[f] = ElectricDims[f][1];
        pd.w[f] = Real(1.0) / Real(Refinement[f]);
        ntot += pd.n[f];
      }
      pd.ntot = ntot;
      enzo::mhd_ct::launch_project_electric_field(pd, mhd_on_gpu);
    }
    if (MHD_ProjectB == TRUE) {
      enzo::mhd_ct::ProjectMhdCtDesc pd{};
      int ntot = 0;
      for (int f = 0; f < 3; ++f) {
        pd.src[f] = mhd_on_gpu ? (d_sub_mhd + this->GetMHDFieldOffset(f)) : MagneticField[f];
        pd.dst[f] = mhd_on_gpu ? (d_par_mhd + ParentGrid.GetMHDFieldOffset(f))
                               : ParentGrid.MagneticField[f];
        pd.ps[f] = ParentStartIndex[f];
        pd.ss[f] = GridStartIndex[f];
        pd.rf[f] = (f < GridRank) ? Refinement[f] : 1;
        pd.pnx[f] = (ParentEndIndex[0] - ParentStartIndex[0] + 1) + MHDAdd[f][0];
        pd.pny[f] = (ParentEndIndex[1] - ParentStartIndex[1] + 1) + MHDAdd[f][1];
        pd.pnz[f] = (ParentEndIndex[2] - ParentStartIndex[2] + 1) + MHDAdd[f][2];
        pd.n[f] = pd.pnx[f] * pd.pny[f] * pd.pnz[f];
        pd.pd0[f] = ParentDim[0] + MHDAdd[f][0];
        pd.pd1[f] = ParentDim[1] + MHDAdd[f][1];
        pd.sd0[f] = MagneticDims[f][0];
        pd.sd1[f] = MagneticDims[f][1];
        pd.w[f] = RelativeVolume * Real(pd.rf[f]);
        ntot += pd.n[f];
      }
      pd.ntot = ntot;
      enzo::mhd_ct::launch_project_magnetic_field(pd, mhd_on_gpu);
    }
    return SUCCESS;
  }
  if (enzo::target::gpu_active() && !enzo::hydro::is_mhd_ct(HydroMethod)) {
    /* Cross-rank parent: ensure host coherency on whichever side we own. */
    if (ProcessorNumber == MyProcessorNumber) {
      this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    }
    if (ParentGrid.ProcessorNumber == MyProcessorNumber &&
        CommunicationDirection != COMMUNICATION_POST_RECEIVE) {
      ParentGrid.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    }
  } else if (enzo::target::gpu_active()) {
    if (ProcessorNumber == MyProcessorNumber) {
      this->RequireOnHost(enzo::target::kBaryons | enzo::target::kMhdCt,
                          enzo::target::AccessMode::kReadWrite);
    }
    if (ParentGrid.ProcessorNumber == MyProcessorNumber &&
        CommunicationDirection != COMMUNICATION_POST_RECEIVE) {
      ParentGrid.RequireOnHost(enzo::target::kBaryons | enzo::target::kMhdCt,
                               enzo::target::AccessMode::kReadWrite);
    }
  }

  /* Multiply all fields by the density to get conserved quantities. */

  if (ProcessorNumber == MyProcessorNumber)
    for (field = 0; field < NumberOfBaryonFields; field++)
      if (MakeFieldConservative(FieldType[field]))
        FORTRAN_NAME(mult3d)(BaryonField[DensNum], BaryonField[field], &Size, &One, &One, &Size,
                             &One, &One, &Zero, &Zero, &Zero, &Zero, &Zero, &Zero);

  /* Allocate Parent temps if it is in another processor. */

  if (ParentGrid.ProcessorNumber != MyProcessorNumber) {
    int ParentSize = 1;
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      ParentStartIndex[dim] = 0;
      ParentDim[dim] = Dim[dim] / Refinement[dim];
      ParentEndIndex[dim] = ParentDim[dim] - 1;
      ParentSize *= ParentDim[dim];
    }
    for (field = 0; field < NumberOfBaryonFields; field++) {
      ParentGrid.FreeBaryonFieldSlot(field);
      ParentGrid.BaryonField[field] = new Real[ParentSize]();
    }
  }

  /* For each field, zero the appropriate parental zones. */

  int i1, j1, k1, pindex, gindex;
  if (ProcessorNumber == MyProcessorNumber)
    for (field = 0; field < NumberOfBaryonFields; field++) {
      // Do not zero out fields that won't be projected to parent.
      if (FieldType[field] != RaySegments)
        if (FieldTypeNoInterpolate(FieldType[field]) == TRUE)
          continue;
      for (k = ParentStartIndex[2]; k <= ParentEndIndex[2]; k++)
        for (j = ParentStartIndex[1]; j <= ParentEndIndex[1]; j++) {
          pindex = (k * ParentDim[1] + j) * ParentDim[0] + ParentStartIndex[0];
          for (i = ParentStartIndex[0]; i <= ParentEndIndex[0]; i++, pindex++)
            ParentGrid.BaryonField[field][pindex] = 0.0;
        }
    }
  /* For each field, accumulate it's conserved quantities in the parent
     grid. */

  if (ProcessorNumber == MyProcessorNumber) {
    for (field = 0; field < NumberOfBaryonFields; field++) {
      if (FieldTypeNoInterpolate(FieldType[field]) == TRUE)
        continue;
      skipi = skipj = skipk = 1;
      Real weight = RelativeVolume;
      if (HydroMethod == Zeus_Hydro) {
        if (FieldType[field] == Velocity1)
          skipi = Refinement[0];
        if (FieldType[field] == Velocity2)
          skipj = Refinement[1];
        if (FieldType[field] == Velocity3)
          skipk = Refinement[2];
      }
      if (skipi * skipj * skipk != 1)
        weight *= Real(skipi * skipj * skipk);
      for (k = 0; k < Dim[2]; k += skipk) {
        k1 = k / Refinement[2];
        for (j = 0; j < Dim[1]; j += skipj) {
          j1 = j / Refinement[1];

          pindex = (0 + ParentStartIndex[0]) + (j1 + ParentStartIndex[1]) * ParentDim[0] +
                   (k1 + ParentStartIndex[2]) * ParentDim[0] * ParentDim[1];

          gindex = 0 + GridStartIndex[0] + (j + GridStartIndex[1]) * GridDimension[0] +
                   (k + GridStartIndex[2]) * GridDimension[0] * GridDimension[1];

          for (i = 0; i < Dim[0]; i += skipi) {
            i1 = i / Refinement[0];
            ParentGrid.BaryonField[field][pindex + i1] += BaryonField[field][gindex + i] * weight;
          }
        }
      }
    }

    if (enzo::hydro::is_mhd_ct(HydroMethod) == TRUE) {
      if (MHD_ProjectE == TRUE) {
        int MHDeDim[3][3], MHDeParentDim[3][3], MHDeParentSize[3] = {1, 1, 1};
        Real RefineInv;
        for (field = 0; field < 3; field++) {
          for (dim = 0; dim < 3; dim++) {
            MHDeDim[field][dim] = Dim[dim] + ((field == dim) ? 0 : 1);
            MHDeParentDim[field][dim] = ParentDim[dim] + ((field == dim) ? 0 : 1);
            MHDeParentSize[field] *= MHDeParentDim[field][dim];
          }

          if (ParentGrid.ProcessorNumber != MyProcessorNumber) {
            if (ParentGrid.ElectricField[field] != NULL) {
              //             fprintf(stderr,"ProjectSolution: ElectricField not null where it should be.\n");
              //             fprintf(stderr,"Find out why, and where.\n");
              ParentGrid.FreeElectricFieldSlot(field);
            }
            ParentGrid.ElectricField[field] = new Real[MHDeParentSize[field]];
          }

          for (k = ParentStartIndex[2]; k <= ParentEndIndex[2] + ((field == 2) ? 0 : 1); k++)
            for (j = ParentStartIndex[1]; j <= ParentEndIndex[1] + ((field == 1) ? 0 : 1); j++)
              for (i = ParentStartIndex[0]; i <= ParentEndIndex[0] + ((field == 0) ? 0 : 1); i++) {
                pindex = i + MHDeParentDim[field][0] * (j + MHDeParentDim[field][1] * k);
                if (pindex >= MHDeParentSize[field])
                  ENZO_FAIL("ProjectSolutionToParentGrid: Memory Violation.\n");
                ParentGrid.ElectricField[field][pindex] = 0.0;
              }

        }  //field

        //Now do the actual projection
        //Since the Parent and Subgrid electric fields are co-located along one axis,
        //we skip the interspacing points when doing the projection.

        for (field = 0; field < 3; field++) {
          RefineInv = 1.0 / Refinement[field];
          for (k = 0; k < MHDeDim[field][2]; k += ((field == 2) ? 1 : Refinement[2])) {
            k1 = k / Refinement[2];
            for (j = 0; j < MHDeDim[field][1]; j += ((field == 1) ? 1 : Refinement[1])) {
              j1 = j / Refinement[1];

              pindex =
                  0 + ParentStartIndex[0] + (j1 + ParentStartIndex[1]) * MHDeParentDim[field][0] +
                  (k1 + ParentStartIndex[2]) * MHDeParentDim[field][1] * MHDeParentDim[field][0];

              gindex = 0 + GridStartIndex[0] + (j + GridStartIndex[1]) * ElectricDims[field][0] +
                       (k + GridStartIndex[2]) * ElectricDims[field][1] * ElectricDims[field][0];

              //Note that we use AvgElectricField on the subgrid, but ElectricField on the
              //Parent.  This is because Parent.ElectricField must reflect the time structure
              //of the subgrid advance.

              for (i = 0; i < MHDeDim[field][0]; i += ((field == 0) ? 1 : Refinement[0])) {
                i1 = i / Refinement[0];
                if (pindex + i1 >= MHDeParentSize[field])
                  ENZO_FAIL("ProjectSolutionToParentGrid: Memory Violation 2\n");
                ParentGrid.ElectricField[field][pindex + i1] +=
                    AvgElectricField[field][gindex + i] * RefineInv;
              }  //i

            }  //j
          }  //k
        }  //field

      }  //MHD_ProjectE

      if (MHD_ProjectB == TRUE) {
        // Project face-centered MHDCT magnetic fields onto coincident parent faces,
        // skipping interior subgrid faces via skip_{i,j,k} = Refinement[axis].
        int MHDDim[3][3], MHDParentDim[3][3], MHDParentSize[3] = {1, 1, 1};

        for (field = 0; field < 3; field++) {
          for (dim = 0; dim < 3; dim++) {
            MHDDim[field][dim] = Dim[dim] + MHDAdd[field][dim];
            MHDParentDim[field][dim] = ParentDim[dim] + MHDAdd[field][dim];
            MHDParentSize[field] *= MHDParentDim[field][dim];
          }
          if (ParentGrid.ProcessorNumber != MyProcessorNumber) {
            ParentGrid.FreeMagneticFieldSlot(field);
            ParentGrid.MagneticField[field] = new Real[MHDParentSize[field]];
          }

        }  //field

        for (field = 0; field < 3; field++)
          for (k = ParentStartIndex[2]; k <= ParentEndIndex[2] + MHDAdd[field][2]; k++)
            for (j = ParentStartIndex[1]; j <= ParentEndIndex[1] + MHDAdd[field][1]; j++)
              for (i = ParentStartIndex[0]; i <= ParentEndIndex[0] + MHDAdd[field][0]; i++) {
                pindex = i + (k * MHDParentDim[field][1] + j) * MHDParentDim[field][0];
                ParentGrid.MagneticField[field][pindex] = 0.0;
              }

        // Area-average fine face magnetic fluxes onto coarse parent faces.
        for (field = 0; field < 3; field++) {
          skipi = skipj = skipk = 1;
          Real weight = RelativeVolume;

          if (field == 0)
            skipi = Refinement[0];
          if (field == 1)
            skipj = Refinement[1];
          if (field == 2)
            skipk = Refinement[2];

          weight *= Real(skipi * skipj * skipk);

          for (k = 0; k < MHDDim[field][2]; k += skipk) {
            k1 = k / Refinement[2];
            for (j = 0; j < MHDDim[field][1]; j += skipj) {
              j1 = j / Refinement[1];

              pindex = (0 + ParentStartIndex[0]) +
                       (j1 + ParentStartIndex[1]) * MHDParentDim[field][0] +
                       (k1 + ParentStartIndex[2]) * MHDParentDim[field][0] * MHDParentDim[field][1];

              gindex = 0 + GridStartIndex[0] + (j + GridStartIndex[1]) * MagneticDims[field][0] +
                       (k + GridStartIndex[2]) * MagneticDims[field][0] * MagneticDims[field][1];

              for (i = 0; i < MHDDim[field][0]; i += skipi) {
                i1 = i / Refinement[0];
                ParentGrid.MagneticField[field][pindex + i1] +=
                    MagneticField[field][gindex + i] * weight;
              }
            }
          }

        }  //field
      }  //Proj B

    }  //UseMHDCT

  }  // if (ProcessorNumber == MyProcessorNumber)

  /* If necessary, copy the projected field from the 'fake' ParentGrid to
     the real one. */

  if (ProcessorNumber != ParentGrid.ProcessorNumber) {
    /* If posting a receive, then record details of call. */
    int FieldToSend = JUST_BARYONS;

    if (enzo::hydro::is_mhd_ct(HydroMethod) == TRUE) {
      if (MHD_ProjectB == TRUE) {
        FieldToSend = BARYONS_MAGNETIC;
      }
      if (MHD_ProjectE == TRUE) {
        FieldToSend = BARYONS_ELECTRIC;
      }
    }

#ifdef USE_MPI
    if (CommunicationDirection == COMMUNICATION_POST_RECEIVE &&
        MyProcessorNumber == ParentGrid.ProcessorNumber) {
      grid *self = this;
      grid *parent_ptr = &ParentGrid;
      enzo::mpi::stage_grid_receive(self, parent_ptr, 12, /*parallel_safe=*/true,
                                    /*g2_readonly=*/false,
                                    [self, parent_ptr](fluxes **[], int[], TopGridData *) -> int {
                                      return self->ProjectSolutionToParentGrid(*parent_ptr);
                                    });
    }
#endif /* USE_MPI */

    int ParentRegionDim[MAX_DIMENSION];
    for (dim = 0; dim < MAX_DIMENSION; dim++)
      ParentRegionDim[dim] = ParentEndIndex[dim] - ParentStartIndex[dim] + 1;
    ParentGrid.CommunicationReceiveRegion(&ParentGrid, ProcessorNumber, FieldToSend, NEW_ONLY,
                                          ParentStartIndex, ParentRegionDim, TRUE);

    /* Return if only posting the receive, not actually getting the data. */

    if (CommunicationDirection == COMMUNICATION_POST_RECEIVE)
      return SUCCESS;
  }

  /* Divide all fields by mass to return to original quantity. */

  for (field = 0; field < NumberOfBaryonFields; field++)
    if (MakeFieldConservative(FieldType[field])) {
      if (ProcessorNumber == MyProcessorNumber)
        FORTRAN_NAME(div3d)(BaryonField[DensNum], BaryonField[field], &Size, &One, &One, &Size,
                            &One, &One, &Zero, &Zero, &Zero, &Zero, &Zero, &Zero, &Zero, &Zero,
                            &Zero, &Size, &Zero, &Zero);
      if (ParentGrid.ProcessorNumber == MyProcessorNumber)
        FORTRAN_NAME(div3d)(
            ParentGrid.BaryonField[DensNum], ParentGrid.BaryonField[field],
            ParentGrid.GridDimension, ParentGrid.GridDimension + 1, ParentGrid.GridDimension + 2,
            ParentGrid.GridDimension, ParentGrid.GridDimension + 1, ParentGrid.GridDimension + 2,
            &Zero, &Zero, &Zero, &Zero, &Zero, &Zero, ParentStartIndex, ParentStartIndex + 1,
            ParentStartIndex + 2, ParentEndIndex, ParentEndIndex + 1, ParentEndIndex + 2);
    }

  /* If appropriate, restore consistency between total and internal
     energy in projected regions. */

  if (ParentGrid.ProcessorNumber == MyProcessorNumber)
    if (DualEnergyFormalism)
      for (k = ParentStartIndex[2]; k <= ParentEndIndex[2]; k++)
        for (j = ParentStartIndex[1]; j <= ParentEndIndex[1]; j++) {
          i1 = (k * ParentDim[1] + j) * ParentDim[0] + ParentStartIndex[0];

          for (i = ParentStartIndex[0]; i <= ParentEndIndex[0]; i++, i1++)
            ParentGrid.BaryonField[TENum][i1] =
                ParentGrid.BaryonField[GENum][i1] +
                0.5 * ParentGrid.BaryonField[Vel1Num][i1] * ParentGrid.BaryonField[Vel1Num][i1];

          i1 = (k * ParentDim[1] + j) * ParentDim[0] + ParentStartIndex[0];

          if (GridRank > 1)
            for (i = ParentStartIndex[0]; i <= ParentEndIndex[0]; i++, i1++)
              ParentGrid.BaryonField[TENum][i1] +=
                  0.5 * ParentGrid.BaryonField[Vel2Num][i1] * ParentGrid.BaryonField[Vel2Num][i1];

          i1 = (k * ParentDim[1] + j) * ParentDim[0] + ParentStartIndex[0];

          if (GridRank > 2)
            for (i = ParentStartIndex[0]; i <= ParentEndIndex[0]; i++, i1++)
              ParentGrid.BaryonField[TENum][i1] +=
                  0.5 * ParentGrid.BaryonField[Vel3Num][i1] * ParentGrid.BaryonField[Vel3Num][i1];

          if (enzo::hydro::is_mhd(HydroMethod)) {
            Real B2;
            i1 = (k * ParentDim[1] + j) * ParentDim[0] + ParentStartIndex[0];
            for (i = ParentStartIndex[0]; i <= ParentEndIndex[0]; i++, i1++) {
              B2 = pow(ParentGrid.BaryonField[B1Num][i1], 2) +
                   pow(ParentGrid.BaryonField[B2Num][i1], 2) +
                   pow(ParentGrid.BaryonField[B3Num][i1], 2);
              ParentGrid.BaryonField[TENum][i1] += 0.5 * B2 / ParentGrid.BaryonField[DensNum][i1];
            }
          }

        }  // end: loop over faces

  /* Clean up the fake ParentGrid. */

  if (ParentGrid.ProcessorNumber != MyProcessorNumber)

    for (field = 0; field < NumberOfBaryonFields; field++) {
      ParentGrid.FreeBaryonFieldSlot(field);
    }

#ifdef TRANSFER
  if (this->RTFieldsDirty || this->HasRadiation || ParentGrid.ProcessorNumber != MyProcessorNumber)
    ParentGrid.MarkRTFieldsDirty();
  if (this->kdissH2IDirty || this->kdissH2IActiveNonZero ||
      ParentGrid.ProcessorNumber != MyProcessorNumber)
    ParentGrid.MarkKdissH2IDirty();
#endif

  ParentGrid.DebugCheck("ProjectSolutionToParentGrid (Parent, after)");

  return SUCCESS;
}

namespace enzo::graph {

bool get_cached_ufg_proj_level([[maybe_unused]] int parent_level,
                               [[maybe_unused]] const grid *first_child,
                               UfgProjCacheSnap &out) noexcept {
  out = UfgProjCacheSnap{};
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (parent_level < 0 || parent_level + 1 >= MAX_DEPTH_OF_HIERARCHY || first_child == nullptr) {
    return false;
  }
  const int dev = enzo::target::target_device();
  const int sub_lvl = parent_level + 1;
  const std::uint64_t cur_gen = enzo::device_pool::level_epoch_cache_generation(sub_lvl);
  const int active_slots = enzo::device_pool::vram_cache_max_slots(kProjParentCacheSlots);
  for (int k = 0; k < active_slots; ++k) {
    const ProjParentLevelCache &c = g_proj_parent_cache[k];
    if (!c.valid || c.dev != dev || c.level != sub_lvl || c.cache_gen != cur_gen ||
        c.d_meta == nullptr || c.npairs <= 0) {
      continue;
    }
    bool ok = true;
    for (int i = 0; ok && i < c.npairs; ++i) {
      const std::size_t iu = static_cast<std::size_t>(i);
      grid *par = c.parents[iu];
      grid *sub = c.subs[iu];
      if (par == nullptr || sub == nullptr || par->GetGridInstanceID() != c.parent_ids[iu] ||
          sub->GetGridInstanceID() != c.sub_ids[iu] ||
          par->GetDeviceBaryonSlab() != c.d_parent[iu] ||
          sub->GetDeviceBaryonSlab() != c.d_child[iu]) {
        ok = false;
      }
    }
    if (!ok) {
      continue;
    }
    out.valid = true;
    out.d_pairs = c.d_pairs;
    out.d_metas = c.d_metas;
    out.d_nbf_offs = c.d_nbf_offs;
    out.d_cell_offs = c.d_cell_offs;
    out.npairs = c.npairs;
    out.total_nbf_tiles = c.total_nbf_tiles;
    out.total_cell_tiles = c.total_cell_tiles;
    return true;
  }
  return false;
#endif
}

}  // namespace enzo::graph
