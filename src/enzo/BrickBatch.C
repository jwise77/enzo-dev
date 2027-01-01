/***********************************************************************
/
/  HALO-OVERLAPPED 3D BRICK BATCH ENGINE & COALESCED MPI HALO EXCHANGE
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <map>
#include <unordered_set>
#include <vector>

#include "ErrorExceptions.h"
#include "EnzoBatchExec.h"
#include "EnzoBoxGeometry.h"
#include "EnzoOpenMP.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "HPRefinementParameters.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "LevelAdjacencyCache.h"
#include "FastSiblingLocator.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "BrickBatch.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/HfLevelCacheSnapshots.h"
#include "graph/SbcGraphRuntime.h"
#endif
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiGpuIpcP2P.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "mpi/EnzoMpiNodeShmP2P.h"

namespace enzo::amr {

// Frees host metadata slab and (on non-unified GPU builds) device metadata slab back to
// `enzo::device_pool`, then resets all patch/brick descriptors, error latches, and counts.
// Precondition: no active kernel or async transfer may reference this batch's device pointers.
void BrickBatch::release() noexcept {
  if (d_meta_buf_ != nullptr && !enzo::target::unified_memory_compiled()) {
    enzo::device_pool::free_device_slab(d_meta_buf_, meta_bytes_);
  }
  if (h_meta_buf_ != nullptr) {
    enzo::device_pool::free_host_slab(h_meta_buf_, meta_bytes_);
  }
  h_meta_buf_ = nullptr;
  d_meta_buf_ = nullptr;
  meta_bytes_ = 0;
  h_patches_ = nullptr;
  d_patches_ = nullptr;
  h_bricks_ = nullptr;
  d_bricks_ = nullptr;
  h_err_flag_ = nullptr;
  d_err_flag_ = nullptr;
  num_patches_ = 0;
  num_bricks_ = 0;
  max_brick_cells_ = 0;
  total_cells_ = 0;
  on_device_ = false;
}

// Packs `patches`, `bricks`, and a zeroed 32-bit error latch into one alignment-padded host
// slab (`meta_bytes_` bytes), mirroring it to device memory when `use_device` is true.
// Releases any prior allocation first; unified-memory builds alias `d_meta_buf_` to host.
void BrickBatch::upload_metadata(const std::vector<PatchDescriptor> &patches,
                                 const std::vector<enzo::exec::BrickDescriptor> &bricks,
                                 bool use_device) {
  this->release();
  num_patches_ = static_cast<int>(patches.size());
  num_bricks_ = static_cast<int>(bricks.size());
  on_device_ = use_device;
  if (num_patches_ == 0 || num_bricks_ == 0) {
    return;
  }

  const std::size_t patch_bytes =
      enzo::target::align_up_bytes(patches.size() * sizeof(PatchDescriptor));
  const std::size_t brick_bytes =
      enzo::target::align_up_bytes(bricks.size() * sizeof(enzo::exec::BrickDescriptor));
  const std::size_t err_bytes = enzo::target::align_up_bytes(sizeof(std::int32_t));
  meta_bytes_ = patch_bytes + brick_bytes + err_bytes;

  h_meta_buf_ = static_cast<std::uint8_t *>(enzo::device_pool::alloc_host_slab(meta_bytes_));
  std::memset(h_meta_buf_, 0, meta_bytes_);
  h_patches_ = reinterpret_cast<PatchDescriptor *>(h_meta_buf_);
  h_bricks_ = reinterpret_cast<enzo::exec::BrickDescriptor *>(h_meta_buf_ + patch_bytes);
  h_err_flag_ = reinterpret_cast<std::int32_t *>(h_meta_buf_ + patch_bytes + brick_bytes);

  std::memcpy(h_patches_, patches.data(), patches.size() * sizeof(PatchDescriptor));
  std::memcpy(h_bricks_, bricks.data(), bricks.size() * sizeof(enzo::exec::BrickDescriptor));
  *h_err_flag_ = 0;

  // Mirror packed metadata slab to device (aliased under unified memory).
  if (use_device) {
    if (enzo::target::unified_memory_compiled()) {
      d_meta_buf_ = h_meta_buf_;
    } else {
      d_meta_buf_ = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(meta_bytes_));
      enzo::device_pool::memcpy_h2d(d_meta_buf_, h_meta_buf_, meta_bytes_, 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }
    d_patches_ = reinterpret_cast<PatchDescriptor *>(d_meta_buf_);
    d_bricks_ = reinterpret_cast<enzo::exec::BrickDescriptor *>(d_meta_buf_ + patch_bytes);
    d_err_flag_ = reinterpret_cast<std::int32_t *>(d_meta_buf_ + patch_bytes + brick_bytes);
  }
}

// Builds a uniform virtual-brick execution batch over MPI-local grids in
// `grids[0..num_grids-1]`, packing patch descriptors, brick descriptors, and an error latch
// into one coalesced metadata slab for `BrickBatch` kernel and reduction launches.
//
// Each patch's active `[start, end]` interior (or effective halo `[start - eff_g, end + eff_g]`
// clamped to `[0, dims - 1]` when `include_ghosts` is true) is tiled into axis-aligned
// `(i0, j0, k0, ni, nj, nk)` bricks clamped to >= 1 cell with no inter-brick halo copies. Lengths (`left_edge`, `cell_width`, `gmf_cell_size`) are
// in Enzo code units; `gmf_offset` is in integer cell indices.
//
// Algorithm steps:
//   1. Determine GPU eligibility, clamp brick extents, and reserve patch storage.
//   2. Filter MPI-local grids and enforce host/device residency for read and write masks.
//   3. Populate `PatchDescriptor` geometry, slab pointers, and physical/species indices.
//   4. Tile each patch into 3D bricks, accumulate cell counts, and upload packed metadata.
//
// MPI / OpenMP / GPU invariants: host-only setup skipping null or remote grids; computes
// `ro_only = read_mask & ~write_mask` so writable field groups stay write-accessible.
void BrickBatch::build_from_grids(grid *const *grids, int num_grids, std::uint32_t read_mask,
                                  std::uint32_t write_mask, enzo::target::AccessMode write_mode,
                                  BrickShape shape, bool allow_gpu, bool include_ghosts) {
  // Step 1: Resolve device eligibility, clamp brick extents, and reserve patch descriptors.
  const bool use_dev = allow_gpu && enzo::target::gpu_active();
  const int bx = enzo::max(shape.bx, int(1));
  const int by = enzo::max(shape.by, int(1));
  const int bz = enzo::max(shape.bz, int(1));

  std::vector<PatchDescriptor> patches;
  std::vector<enzo::exec::BrickDescriptor> bricks;
  patches.reserve(static_cast<std::size_t>(enzo::max(num_grids, int(0))));
  int tot_cells = 0;
  int max_bc = 0;

  for (int gidx = 0; gidx < num_grids; ++gidx) {
    grid *g = grids[gidx];
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }

    // Step 2: Enforce host/device residency; avoid downgrading written groups to read-only.
    const std::uint32_t ro_only = read_mask & ~write_mask;
    if (use_dev) {
      if (ro_only != enzo::target::kNone) {
        g->RequireOnDevice(ro_only, enzo::target::AccessMode::kReadOnly);
      }
      if (write_mask != enzo::target::kNone) {
        g->RequireOnDevice(write_mask, write_mode);
      }
    } else {
      if (ro_only != enzo::target::kNone) {
        g->RequireOnHost(ro_only, enzo::target::AccessMode::kReadOnly);
      }
      if (write_mask != enzo::target::kNone) {
        g->RequireOnHost(write_mask, write_mode);
      }
    }

    // Step 3: Populate patch geometry, code-unit coordinates, and gravitating-mass offsets.
    PatchDescriptor pd;
    pd.grid_index = gidx;
    pd.rank = g->GetGridRank();
    pd.num_fields = g->ReturnNumberOfBaryonFields();
    pd.field_stride = g->GetBaryonFieldStride();
    pd.old_field_stride = g->GetOldBaryonFieldStride();
    pd.accel_stride = g->GetAccelFieldStride();
    pd.gmf_cell_size = g->ReturnGravitatingMassFieldCellSize();

    for (int d = 0; d < 3; ++d) {
      if (d < pd.rank) {
        pd.dims[d] = g->GetGridDimension(d);
        pd.start[d] = g->GetGridStartIndex(d);
        pd.end[d] = g->GetGridEndIndex(d);
        pd.left_edge[d] = g->GetCellLeftEdge(d, 0);
        pd.cell_width[d] = g->GetCellWidth(d, 0);
        pd.gmf_dims[d] = g->ReturnGravitatingMassFieldDimension(d);
        if (pd.gmf_cell_size > FLOAT(0.0) && pd.gmf_dims[d] > 0) {
          pd.gmf_offset[d] = enzo::nint(
              (pd.left_edge[d] - g->ReturnGravitatingMassFieldLeftEdge(d)) / pd.cell_width[d]);
        }
      } else {
        pd.dims[d] = 1;
        pd.start[d] = 0;
        pd.end[d] = 0;
        pd.left_edge[d] = FLOAT(0.0);
        pd.cell_width[d] = FLOAT(1.0);
        pd.gmf_dims[d] = 1;
        pd.gmf_offset[d] = 0;
      }
    }

    // Bind device or host slab pointers matching `use_dev` residency selected above.
    if (use_dev) {
      pd.baryon_slab = g->GetDeviceBaryonSlab();
      pd.old_baryon_slab = g->GetDeviceOldBaryonSlab();
      pd.accel_slab = g->GetDeviceAccelSlab();
      pd.potential_field = g->GetDevicePotentialField();
      pd.grav_mass_field = g->GetDeviceGravitatingMassField();
      pd.flagging_field = g->GetDeviceFlaggingField();
    } else {
      pd.baryon_slab = g->GetBaryonSlabHost();
      pd.old_baryon_slab = g->GetOldBaryonSlabHost();
      pd.accel_slab = g->GetAccelSlabHost();
      pd.potential_field = g->GetPotentialFieldHost();
      pd.grav_mass_field = g->GetGravitatingMassFieldHost();
      pd.flagging_field = g->GetFlaggingFieldHost();
    }

    // Populate canonical baryon, cosmic-ray, and MultiSpecies field-index bundle entries.
    if (pd.num_fields > 0) {
      int d_num = 0, ge_num = 0, v1_num = 0, v2_num = 0, v3_num = 0, te_num = 0;
      int b1_num = 0, b2_num = 0, b3_num = 0, phi_num = 0;
      if (g->IdentifyPhysicalQuantities(d_num, ge_num, v1_num, v2_num, v3_num, te_num, b1_num,
                                        b2_num, b3_num, phi_num) == SUCCESS) {
        pd.fields.dens = d_num;
        pd.fields.ge = ge_num;
        pd.fields.te = te_num;
        pd.fields.vel1 = v1_num;
        pd.fields.vel2 = v2_num;
        pd.fields.vel3 = v3_num;
        pd.fields.b1 = b1_num;
        pd.fields.b2 = b2_num;
        pd.fields.b3 = b3_num;
      }
      if (CRModel) {
        int cr_num = 0;
        if (g->IdentifyPhysicalQuantities(d_num, ge_num, v1_num, v2_num, v3_num, te_num, cr_num) ==
            SUCCESS) {
          pd.fields.cr = cr_num;
        }
      }
      if (MultiSpecies > 1) {
        int de = 0, hi = 0, hii = 0, hei = 0, heii = 0, heiii = 0;
        int hm = 0, h2i = 0, h2ii = 0, di = 0, dii = 0, hdi = 0;
        if (g->IdentifySpeciesFields(de, hi, hii, hei, heii, heiii, hm, h2i, h2ii, di, dii, hdi) ==
            SUCCESS) {
          pd.fields.de = de;
          pd.fields.hi = hi;
          pd.fields.hii = hii;
          pd.fields.hei = hei;
          pd.fields.heii = heii;
          pd.fields.heiii = heiii;
          pd.fields.h2i = h2i;
          pd.fields.h2ii = h2ii;
        }
      }
    }

    // Step 4: Tile active interior (or populated effective ghost box) into 3D bricks.
    const int patch_id = static_cast<int>(patches.size());
    patches.push_back(pd);

    const int eff_g =
        (g->GetEffectiveGhostZones() > 0) ? g->GetEffectiveGhostZones() : NumberOfGhostZones;
    const int k_start =
        (include_ghosts && pd.rank > 2) ? std::max(0, pd.start[2] - eff_g) : pd.start[2];
    const int k_end =
        (include_ghosts && pd.rank > 2) ? std::min(pd.dims[2] - 1, pd.end[2] + eff_g) : pd.end[2];
    const int j_start =
        (include_ghosts && pd.rank > 1) ? std::max(0, pd.start[1] - eff_g) : pd.start[1];
    const int j_end =
        (include_ghosts && pd.rank > 1) ? std::min(pd.dims[1] - 1, pd.end[1] + eff_g) : pd.end[1];
    const int i_start = include_ghosts ? std::max(0, pd.start[0] - eff_g) : pd.start[0];
    const int i_end = include_ghosts ? std::min(pd.dims[0] - 1, pd.end[0] + eff_g) : pd.end[0];

    for (int k0 = k_start; k0 <= k_end; k0 += bz) {
      const int nk = enzo::min(bz, k_end - k0 + 1);
      for (int j0 = j_start; j0 <= j_end; j0 += by) {
        const int nj = enzo::min(by, j_end - j0 + 1);
        for (int i0 = i_start; i0 <= i_end; i0 += bx) {
          const int ni = enzo::min(bx, i_end - i0 + 1);
          enzo::exec::BrickDescriptor bd;
          bd.patch_id = patch_id;
          bd.i0 = i0;
          bd.j0 = j0;
          bd.k0 = k0;
          bd.ni = ni;
          bd.nj = nj;
          bd.nk = nk;
          bricks.push_back(bd);
          const int bcells = ni * nj * nk;
          tot_cells += bcells;
          max_bc = enzo::max(max_bc, bcells);
        }
      }
    }
  }

  upload_metadata(patches, bricks, use_dev);
  max_brick_cells_ = max_bc;
  total_cells_ = tot_cells;
}

// Extracts raw `grid *` pointers from `entries[0..num_grids-1]` (using `nullptr` for null
// entries) and delegates brick partitioning and metadata upload to `build_from_grids`.
// Masks, `write_mode`, `shape`, `allow_gpu`, and `include_ghosts` match `build_from_grids`.
void BrickBatch::build_from_hierarchy(HierarchyEntry *const *entries, int num_grids,
                                      std::uint32_t read_mask, std::uint32_t write_mask,
                                      enzo::target::AccessMode write_mode, BrickShape shape,
                                      bool allow_gpu, bool include_ghosts) {
  std::vector<grid *> ptrs;
  ptrs.reserve(static_cast<std::size_t>(enzo::max(num_grids, int(0))));
  for (int i = 0; i < num_grids; ++i) {
    ptrs.push_back((entries != nullptr && entries[i] != nullptr) ? entries[i]->GridData : nullptr);
  }
  build_from_grids(ptrs.data(), num_grids, read_mask, write_mask, write_mode, shape, allow_gpu,
                   include_ghosts);
}

// Returns the 32-bit error latch written by batched brick kernels (0 if unallocated/clean).
// Performs a synchronous D2H copy of one `std::int32_t` on discrete-GPU builds; call only
// after the producing kernel has synchronized.
std::int32_t BrickBatch::fetch_error() const {
  if (h_err_flag_ == nullptr) {
    return 0;
  }
  if (on_device_ && !enzo::target::unified_memory_compiled() && d_err_flag_ != nullptr) {
    std::int32_t val = 0;
    enzo::device_pool::memcpy_d2h(&val, d_err_flag_, sizeof(std::int32_t), 0,
                                  enzo::target::FieldGroupIndex::kCount);
    return val;
  }
  return *h_err_flag_;
}

// Resets the 32-bit error latch to 0 on host and, on non-unified GPU builds, pushes the
// cleared word synchronously via H2D before launching the next brick kernel.
void BrickBatch::clear_error() {
  if (h_err_flag_ == nullptr) {
    return;
  }
  *h_err_flag_ = 0;
  if (on_device_ && !enzo::target::unified_memory_compiled() && d_err_flag_ != nullptr) {
    enzo::device_pool::memcpy_h2d(d_err_flag_, h_err_flag_, sizeof(std::int32_t), 0,
                                  enzo::target::FieldGroupIndex::kCount);
  }
}

namespace {

// Computes the 3D index overlap between `dst` (shifted by periodic `EdgeOffset` in code
// length units) and `src` for boundary field group `target`, filling `out` with slab start
// indices, overlap extents, and field-major `total_elems`. Returns false if `target` has no
// fields or shifted bounding boxes do not overlap. Host-only setup helper.
bool compute_sibling_halo_block(grid *dst, grid *src, const FLOAT EdgeOffset[MAX_DIMENSION],
                                BoundaryFieldTarget target, HaloCopyBlock &out) {
  const int rank = dst->GetGridRank();
  const int nbf = dst->GetBoundaryTargetNumFields(target);
  if (nbf <= 0) {
    return false;
  }

  // Trim unused outer ghost layers when HPParams requests it, then reject disjoint boxes.
  FLOAT grid_left[MAX_DIMENSION];
  FLOAT grid_right[MAX_DIMENSION];
  int lo_idx[MAX_DIMENSION] = {0, 0, 0};
  int hi_idx[MAX_DIMENSION] = {0, 0, 0};
  const bool trim_halos = (HPParams.enabled != 0) && (HPParams.trim_active_ghosts != 0);
  const int eff_g = dst->GetEffectiveGhostZones();
  for (int dim = 0; dim < rank; ++dim) {
    const int gdim = dst->GetGridDimension(dim);
    const int trim = (trim_halos && gdim > 1 && eff_g > 0 && eff_g < dst->GetGridStartIndex(dim))
                         ? (dst->GetGridStartIndex(dim) - eff_g)
                         : 0;
    lo_idx[dim] = (trim > 0) ? trim : 0;
    hi_idx[dim] = (trim > 0) ? (gdim - 1 - trim) : (gdim - 1);
    grid_left[dim] = dst->GetCellLeftEdge(dim, lo_idx[dim]) + EdgeOffset[dim];
    grid_right[dim] = dst->GetCellLeftEdge(dim, hi_idx[dim]) + dst->GetCellWidth(dim, hi_idx[dim]) +
                      EdgeOffset[dim];
    if (grid_left[dim] >= src->GetGridRightEdge(dim) ||
        grid_right[dim] <= src->GetGridLeftEdge(dim)) {
      return false;
    }
  }

  // Map source grid bounds into `dst`'s integer cell frame (`nint` snaps aligned faces).
  int start[3] = {0, 0, 0};
  int start_other[3] = {0, 0, 0};
  int dim_box[3] = {1, 1, 1};
  int src_dims[3] = {1, 1, 1};
  int dst_dims[3] = {1, 1, 1};
  int dst_lo[3] = {0, 0, 0};
  int dst_hi[3] = {0, 0, 0};
  int src_in_dst_lo[3] = {0, 0, 0};
  int src_in_dst_hi[3] = {0, 0, 0};

  for (int dim = 0; dim < rank; ++dim) {
    dst_dims[dim] = dst->GetGridDimension(dim);
    src_dims[dim] = src->GetGridDimension(dim);
    if (dst_dims[dim] > 1) {
      const FLOAT dx = dst->GetCellWidth(dim, 0);
      dst_lo[dim] = lo_idx[dim];
      dst_hi[dim] = hi_idx[dim];
      src_in_dst_lo[dim] =
          lo_idx[dim] + enzo::nint((src->GetGridLeftEdge(dim) - grid_left[dim]) / dx);
      src_in_dst_hi[dim] =
          lo_idx[dim] + enzo::nint((src->GetGridRightEdge(dim) - grid_left[dim]) / dx) - 1;
    }
  }

  // Intersect inclusive 3D cell ranges and translate the overlap origin back to `src`.
  int ov_lo[3] = {0, 0, 0};
  int ov_hi[3] = {0, 0, 0};
  if (!enzo::geo::intersect_boxes_3d(dst_lo, dst_hi, src_in_dst_lo, src_in_dst_hi, ov_lo, ov_hi)) {
    return false;
  }

  for (int dim = 0; dim < rank; ++dim) {
    if (dst_dims[dim] > 1) {
      const FLOAT dx = dst->GetCellWidth(dim, 0);
      const FLOAT left = enzo::max(grid_left[dim], src->GetGridLeftEdge(dim));
      start[dim] = ov_lo[dim];
      dim_box[dim] = ov_hi[dim] - ov_lo[dim] + 1;
      start_other[dim] = enzo::nint((left - src->GetCellLeftEdge(dim, 0)) / dx);
    }
  }

  // Populate descriptor geometry and total field-major element count for buffer sizing.
  out.src_dim0 = src_dims[0];
  out.src_dim1 = src_dims[1];
  out.dst_dim0 = dst_dims[0];
  out.dst_dim1 = dst_dims[1];
  out.src_start0 = start_other[0];
  out.src_start1 = start_other[1];
  out.src_start2 = start_other[2];
  out.dst_start0 = start[0];
  out.dst_start1 = start[1];
  out.dst_start2 = start[2];
  out.dim0 = dim_box[0];
  out.dim1 = dim_box[1];
  out.dim2 = dim_box[2];
  out.num_fields = nbf;
  out.total_elems = static_cast<std::size_t>(nbf) * static_cast<std::size_t>(dim_box[0]) *
                    static_cast<std::size_t>(dim_box[1]) * static_cast<std::size_t>(dim_box[2]);
  return out.total_elems > 0;
}

// Enumerates periodic image shifts via `enumerate_periodic_images_3d` for `dst`'s outer
// cell-left bounds (code length units) against `src`, invoking `cb(HaloCopyBlock &)` for
// each non-empty overlap. Suppresses the zero shift on self-pairs (`dst == src`) so only
// genuine periodic wraps are copied.
template <typename CallbackT>
void enumerate_periodic_overlaps(grid *dst, grid *src,
                                 const boundary_type LeftFaceBoundaryCondition[],
                                 const boundary_type RightFaceBoundaryCondition[],
                                 BoundaryFieldTarget target, CallbackT &&cb) {
  const int rank = dst->GetGridRank();
  FLOAT dst_left[MAX_DIMENSION] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT dst_right[MAX_DIMENSION] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  for (int dim = 0; dim < rank; ++dim) {
    const int gdim = dst->GetGridDimension(dim);
    dst_left[dim] = dst->GetCellLeftEdge(dim, 0);
    dst_right[dim] = dst->GetCellLeftEdge(dim, gdim - 1);
  }
  enzo::geo::enumerate_periodic_images_3d(
      rank, dst_left, dst_right, LeftFaceBoundaryCondition, RightFaceBoundaryCondition,
      DomainLeftEdge, DomainRightEdge, dst != src, [&](const FLOAT offset[MAX_DIMENSION]) {
        HaloCopyBlock blk;
        if (compute_sibling_halo_block(dst, src, offset, target, blk)) {
          cb(blk);
        }
      });
}

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
// Single-source GPU local D2D halo copy kernel operating on already-resident device descriptors.
void launch_local_d2d_device(const HaloCopyBlock *d_blocks, const std::int32_t *d_toffs,
                             std::size_t nblk, std::int32_t total_tiles) {
  if (nblk == 0 || total_tiles <= 0) {
    return;
  }
#if defined(ENZO_GPU_GRAPHS)
  if (enzo::sbc::runtime::try_launch_sib_d2d_direct(d_blocks, d_toffs, nblk, total_tiles)) {
    return;
  }
#endif
  enzo::batch::for_each_tile_offsets_batch<256>(
      d_toffs, nblk, total_tiles, [d_blocks](std::int32_t b, std::int32_t elem_i32) noexcept {
        sib_halo_d2d_item(d_blocks, b, elem_i32);
      });
}

// 32-slot associative LRU persistent VRAM cache for single-rank synchronous sibling halo copies:
// caches HaloCopyBlock descriptors and tile offsets across substeps within the same hierarchy epoch.
struct SiblingHaloLocalCache {
  bool valid = false;
  int dev = -1;
  int level = -1;
  int ngrids = 0;
  BoundaryFieldTarget target = BoundaryFieldTarget::Baryons;
  std::uint64_t cache_gen = 0;
  std::uint64_t sib_epoch = 0;
  const grid *first_grid = nullptr;
  std::uint64_t first_grid_id = 0;
  std::uint64_t sib_sig = 0;
  std::uint64_t last_use = 0;
  void *d_slab = nullptr;
  std::size_t slab_bytes = 0;
  const HaloCopyBlock *d_blocks = nullptr;
  const std::int32_t *d_toffs = nullptr;
  std::size_t nblk = 0;
  std::int32_t total_tiles = 0;
  std::vector<grid *> grids;
  std::vector<std::uint64_t> grid_ids;
  std::vector<const Real *> slabs;
  std::vector<int> strides;
  std::vector<int> nfields;
  std::vector<std::uint8_t> dst_has_write;
  std::vector<std::pair<grid *, grid *>> dirty_edges;  // (dst, src)
};

constexpr int kSibHaloCacheSlots = 32;
static SiblingHaloLocalCache g_sib_halo_cache[kSibHaloCacheSlots];
static std::uint64_t g_sib_halo_lru = 0;
static bool g_sib_halo_evictor_registered = false;

void evict_sib_halo_vram_cache_from_level(int min_level) noexcept {
  for (int si = 0; si < kSibHaloCacheSlots; ++si) {
    SiblingHaloLocalCache &c = g_sib_halo_cache[si];
    if (c.level >= min_level || c.level < 0) {
      if (c.d_slab != nullptr) {
        enzo::device_pool::free_device_slab(c.d_slab, c.slab_bytes);
        c.d_slab = nullptr;
        c.slab_bytes = 0;
      }
      c.valid = false;
    }
  }
}

void ensure_sib_halo_evictor_registered() {
  if (!g_sib_halo_evictor_registered) {
    g_sib_halo_evictor_registered = true;
    enzo::device_pool::register_vram_cache_evictor(
        []() noexcept { evict_sib_halo_vram_cache_from_level(0); });
    enzo::device_pool::register_vram_cache_level_evictor(&evict_sib_halo_vram_cache_from_level);
  }
}
#endif

enum class HaloTransferMode { kPack, kUnpack, kLocalD2D };

// Single-source batched halo transfer engine handling MPI send packing (`kPack`), MPI recv
// unpacking (`kUnpack`), and local sibling copies (`kLocalD2D`) across host OpenMP and GPU
// OpenMP-target execution.
//
// Super-buffer layout is contiguous field-major `[f][k][j][i]` starting at `blk.buf_offset`
// (in `Real` elements); grid slabs advance by `src_stride` / `dst_stride` per field.
//
// Algorithm steps:
//   1. GPU path: build 256-element tile prefix offsets (`h_toffs`), stage `h_blocks` and
//      `h_toffs` via `StagingPack`, and dispatch `for_each_tile_offsets_batch<256>` across
//      flattened field-major elements.
//   2. CPU fallback: stream contiguous x-rows via `std::memcpy` in `run_one_block`.
//   3. CPU parallelism: run `kPack` across all blocks (disjoint buffer slices), and group
//      `kUnpack`/`kLocalD2D` by `dst_slab` pointer so each destination has one writer thread.
//
// OpenMP / GPU invariants: `kLocalD2D` ignores `super_buf_ptr`; slab pointers embedded in
// `h_blocks` must be device-resident when `on_device` is true.
template <HaloTransferMode Mode>
void ExecuteHaloTransfer(const HaloCopyBlock *h_blocks, int num_blocks, Real *super_buf_ptr,
                         bool on_device) {
  if (num_blocks <= 0 || h_blocks == nullptr) {
    return;
  }
  if constexpr (Mode != HaloTransferMode::kLocalD2D) {
    if (super_buf_ptr == nullptr) {
      return;
    }
  }

// Step 1: GPU offload path stages block descriptors and tile offsets for batched transfer.
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (on_device && enzo::target::gpu_active()) {
    const std::size_t nblk = static_cast<std::size_t>(num_blocks);
    std::vector<std::int32_t> h_toffs;
    h_toffs.reserve(nblk + 1u);
    h_toffs.push_back(0);
    for (int b = 0; b < num_blocks; ++b) {
      const std::int64_t reg_sz = static_cast<std::int64_t>(h_blocks[b].dim0) *
                                  static_cast<std::int64_t>(h_blocks[b].dim1) *
                                  static_cast<std::int64_t>(h_blocks[b].dim2);
      const std::int64_t total_elems = reg_sz * static_cast<std::int64_t>(h_blocks[b].num_fields);
      enzo::batch::append_tile_offset(h_toffs, total_elems, 256);
    }
    if (h_toffs.back() <= 0) {
      return;
    }
    enzo::staging::StagingPack blk_pack;
    const auto s_blocks = blk_pack.reserve<HaloCopyBlock>(nblk);
    const auto s_toffs = blk_pack.reserve(h_toffs);
    blk_pack.allocate();
    blk_pack.copy_in(s_blocks, h_blocks, nblk);
    blk_pack.copy_in(s_toffs, h_toffs);
    const HaloCopyBlock *d_blocks = blk_pack.device_ptr(s_blocks);
    const std::int32_t *d_toffs = blk_pack.device_ptr(s_toffs);
    // Dispatch tiled GPU kernel over flattened `(field, k, j, i)` elements per block.
    if constexpr (Mode == HaloTransferMode::kLocalD2D) {
#if defined(ENZO_GPU_GRAPHS)
      if (enzo::sbc::runtime::try_upload_staging_async(blk_pack.device_base(), blk_pack.host_base(),
                                                       blk_pack.total_bytes())) {
        if (enzo::sbc::runtime::try_launch_sib_d2d_direct(d_blocks, d_toffs, nblk,
                                                          h_toffs.back())) {
          return;
        }
        enzo::sbc::runtime::sync_direct_stream();
      } else {
        blk_pack.upload(0, enzo::target::FieldGroupIndex::kCount);
      }
#else
      blk_pack.upload(0, enzo::target::FieldGroupIndex::kCount);
#endif
      launch_local_d2d_device(d_blocks, d_toffs, nblk, h_toffs.back());
    } else {
      // Pack source slabs into `super_buf_ptr` or unpack `super_buf_ptr` into destination slabs.
      Real *sbuf = super_buf_ptr;
#if defined(ENZO_GPU_GRAPHS)
      if (enzo::sbc::runtime::try_upload_staging_async(blk_pack.device_base(), blk_pack.host_base(),
                                                       blk_pack.total_bytes())) {
        bool launched = false;
        if constexpr (Mode == HaloTransferMode::kPack) {
          launched = enzo::sbc::runtime::try_launch_sib_pack_direct(d_blocks, d_toffs, sbuf, nblk,
                                                                    h_toffs.back(),
                                                                    /*do_sync=*/false);
        } else {
          launched = enzo::sbc::runtime::try_launch_sib_unpack_direct(d_blocks, d_toffs, sbuf, nblk,
                                                                      h_toffs.back(),
                                                                      /*do_sync=*/true);
        }
        if (launched) {
          return;
        }
        enzo::sbc::runtime::sync_direct_stream();
      } else {
        blk_pack.upload(0, enzo::target::FieldGroupIndex::kCount);
      }
#else
      blk_pack.upload(0, enzo::target::FieldGroupIndex::kCount);
#endif
      enzo::batch::for_each_tile_offsets_batch<256>(
          d_toffs, nblk, h_toffs.back(),
          [d_blocks, sbuf](std::int32_t b, std::int32_t elem_i32) noexcept {
            if constexpr (Mode == HaloTransferMode::kPack) {
              enzo::amr::sib_halo_pack_item(d_blocks, sbuf, b, elem_i32);
            } else {
              enzo::amr::sib_halo_unpack_item(d_blocks, sbuf, b, elem_i32);
            }
          });
    }
    return;
  }
#endif

  // Step 2: CPU fallback streams contiguous x-rows via `std::memcpy` per field/plane.
  auto run_one_block = [&](const HaloCopyBlock &blk) {
    const std::size_t row_bytes = static_cast<std::size_t>(blk.dim0) * sizeof(Real);
    std::size_t buf_idx = 0;
    for (int f = 0; f < blk.num_fields; ++f) {
      const Real *sfield = (Mode != HaloTransferMode::kUnpack)
                               ? (blk.src_slab + static_cast<std::size_t>(f) *
                                                     static_cast<std::size_t>(blk.src_stride))
                               : nullptr;
      Real *dfield = (Mode != HaloTransferMode::kPack)
                         ? (blk.dst_slab +
                            static_cast<std::size_t>(f) * static_cast<std::size_t>(blk.dst_stride))
                         : nullptr;
      for (int k = 0; k < blk.dim2; ++k) {
        for (int j = 0; j < blk.dim1; ++j) {
          if constexpr (Mode == HaloTransferMode::kPack) {
            const std::size_t sbase = enzo::geo::grid_offset_3d(
                blk.src_start0, j + blk.src_start1, k + blk.src_start2, blk.src_dim0, blk.src_dim1);
            std::memcpy(super_buf_ptr + blk.buf_offset + buf_idx, sfield + sbase, row_bytes);
            buf_idx += static_cast<std::size_t>(blk.dim0);
          } else if constexpr (Mode == HaloTransferMode::kUnpack) {
            const std::size_t dbase = enzo::geo::grid_offset_3d(
                blk.dst_start0, j + blk.dst_start1, k + blk.dst_start2, blk.dst_dim0, blk.dst_dim1);
            std::memcpy(dfield + dbase, super_buf_ptr + blk.buf_offset + buf_idx, row_bytes);
            buf_idx += static_cast<std::size_t>(blk.dim0);
          } else {
            const std::size_t sbase = enzo::geo::grid_offset_3d(
                blk.src_start0, j + blk.src_start1, k + blk.src_start2, blk.src_dim0, blk.src_dim1);
            const std::size_t dbase = enzo::geo::grid_offset_3d(
                blk.dst_start0, j + blk.dst_start1, k + blk.dst_start2, blk.dst_dim0, blk.dst_dim1);
            std::memcpy(dfield + dbase, sfield + sbase, row_bytes);
          }
        }
      }
    }
  };

  // Step 3: Select lock-free parallelization preserving canonical destination write order.
  if constexpr (Mode == HaloTransferMode::kPack) {
    // Disjoint buf_offset slices: safe to parallelize across all send blocks.
#ifdef _OPENMP
#pragma omp parallel for if (num_blocks > 1) schedule(dynamic, 1)
#endif
    for (int b = 0; b < num_blocks; ++b) {
      run_one_block(h_blocks[b]);
    }
  } else {
    // Group by destination slab pointer in flat sorted order (no std::map tree allocations)
    // so each destination grid is written by at most one OpenMP thread in canonical order.
    thread_local std::vector<std::pair<Real *, int>> dst_order;
    dst_order.resize(static_cast<std::size_t>(num_blocks));
    for (int b = 0; b < num_blocks; ++b) {
      dst_order[static_cast<std::size_t>(b)] = {h_blocks[b].dst_slab, b};
    }
    std::sort(dst_order.begin(), dst_order.end());
    thread_local std::vector<int> group_offs;
    group_offs.clear();
    group_offs.push_back(0);
    for (int i = 1; i < num_blocks; ++i) {
      if (dst_order[static_cast<std::size_t>(i)].first !=
          dst_order[static_cast<std::size_t>(i - 1)].first) {
        group_offs.push_back(i);
      }
    }
    group_offs.push_back(num_blocks);
    const int ng = static_cast<int>(group_offs.size()) - 1;
    const int *const group_offs_ptr = group_offs.data();
    const std::pair<Real *, int> *const dst_order_ptr = dst_order.data();
#ifdef _OPENMP
#pragma omp parallel for if (ng > 1) schedule(dynamic, 1)
#endif
    for (int gi = 0; gi < ng; ++gi) {
      const int b0 = group_offs_ptr[gi];
      const int b1 = group_offs_ptr[gi + 1];
      for (int idx = b0; idx < b1; ++idx) {
        run_one_block(h_blocks[dst_order_ptr[idx].second]);
      }
    }
  }
}

}  // namespace

void PackHaloBlocks(const HaloCopyBlock *h_blocks, int num_blocks, Real *super_buf_ptr,
                    bool on_device) {
  ExecuteHaloTransfer<HaloTransferMode::kPack>(h_blocks, num_blocks, super_buf_ptr, on_device);
}

void UnpackHaloBlocks(const HaloCopyBlock *h_blocks, int num_blocks, const Real *super_buf_ptr,
                      bool on_device) {
  ExecuteHaloTransfer<HaloTransferMode::kUnpack>(h_blocks, num_blocks,
                                                 const_cast<Real *>(super_buf_ptr), on_device);
}

void ExecuteLocalHaloCopies(const HaloCopyBlock *h_blocks, int num_blocks, bool on_device) {
  ExecuteHaloTransfer<HaloTransferMode::kLocalD2D>(h_blocks, num_blocks, nullptr, on_device);
}

namespace {

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
// Launches an asynchronous `nowait` OpenMP target kernel executing local D2D halo copies
// from device-resident `d_blocks[0..num_blocks-1]`, chained on `depend(inout : *dep_tok)`.
// Precondition: caller must run `taskwait depend(in : *dep_tok)` before freeing `d_blocks`
// or reading updated destination halo cells.
void launch_local_halo_copies_async_gpu(const HaloCopyBlock *d_blocks, int num_blocks,
                                        std::uint8_t *dep_tok) noexcept {
  if (num_blocks <= 0 || d_blocks == nullptr || dep_tok == nullptr) {
    return;
  }
  const int dev = enzo::target::target_device();
  constexpr int kHaloTPB = 256;
  const std::int64_t total_threads =
      static_cast<std::int64_t>(num_blocks) * static_cast<std::int64_t>(kHaloTPB);
#pragma omp target teams distribute parallel for num_teams(num_blocks) num_threads(kHaloTPB)   \
    thread_limit(kHaloTPB) dist_schedule(static, kHaloTPB) device(dev) is_device_ptr(d_blocks) \
    firstprivate(num_blocks, total_threads) nowait depend(inout : *dep_tok)
  for (std::int64_t raw_id = 0; raw_id < total_threads; ++raw_id) {
    const int b = static_cast<int>(raw_id / kHaloTPB);
    const std::uint32_t tid =
        static_cast<std::uint32_t>(raw_id - static_cast<std::int64_t>(b) * kHaloTPB);
    if (b >= num_blocks) {
      continue;
    }
    const HaloCopyBlock blk = d_blocks[b];
    const std::uint32_t d0 = static_cast<std::uint32_t>(blk.dim0);
    const std::uint32_t plane = d0 * static_cast<std::uint32_t>(blk.dim1);
    const std::uint32_t reg_sz = plane * static_cast<std::uint32_t>(blk.dim2);
    const int nf = blk.num_fields;
    const std::size_t sstride = static_cast<std::size_t>(blk.src_stride);
    const std::size_t dstride = static_cast<std::size_t>(blk.dst_stride);
    const Real *src_slab = blk.src_slab;
    Real *dst_slab = blk.dst_slab;
    // Cell-strided loop unflattens `(i, j, k)` once and copies all fields with hoisted strides.
    for (std::uint32_t cell = tid; cell < reg_sz; cell += static_cast<std::uint32_t>(kHaloTPB)) {
      std::uint32_t i = 0;
      std::uint32_t j = 0;
      std::uint32_t k = 0;
      enzo::geo::unflatten_3d_plane(cell, d0, plane, i, j, k);
      const std::size_t scell = enzo::geo::grid_offset_3d(
          static_cast<int>(i) + blk.src_start0, static_cast<int>(j) + blk.src_start1,
          static_cast<int>(k) + blk.src_start2, blk.src_dim0, blk.src_dim1);
      const std::size_t dcell = enzo::geo::grid_offset_3d(
          static_cast<int>(i) + blk.dst_start0, static_cast<int>(j) + blk.dst_start1,
          static_cast<int>(k) + blk.dst_start2, blk.dst_dim0, blk.dst_dim1);
      for (int f = 0; f < nf; ++f) {
        dst_slab[static_cast<std::size_t>(f) * dstride + dcell] =
            src_slab[static_cast<std::size_t>(f) * sstride + scell];
      }
    }
  }
}
#endif

struct HostHaloScratchPool {
  std::vector<Real> send_buf;
  std::vector<Real> recv_buf;
  bool in_use = false;
};

HostHaloScratchPool &host_halo_scratch_pool() noexcept {
  static HostHaloScratchPool pool;
  return pool;
}

struct SiblingHaloSessionImpl {
  bool active = false;
  bool on_dev = false;
  bool async_local_pending = false;
  bool borrowed_host_pool = false;
  std::uint8_t local_dep_tok = 0;
  int level = 0;
  enzo::target::FieldGroupIndex xfer_grp = enzo::target::FieldGroupIndex::kBaryons;
  std::vector<HaloCopyBlock> local_blocks;
  HaloCopyBlock *d_local_blocks = nullptr;
  std::size_t local_blocks_bytes = 0;
#ifdef USE_MPI
  std::vector<HaloCopyBlock> recv_blocks;
  enzo::mpi::SendRecvSlabPair<Real> send_slab{0, false};
  enzo::mpi::SendRecvSlabPair<Real> recv_slab{0, false};
  std::vector<MPI_Request> requests;
  std::vector<MPI_Request> send_requests;
  std::vector<enzo::mpi::ShmP2PRecvSpan> shm_recvs;
  enzo::mpi::GpuPeerSpanExchange<Real> gpu_ipc_xfer{enzo::mpi::GpuIpcChannelId::kDefault};
  bool use_gpu_ipc = false;
#endif

  // Synchronizes any pending async GPU D2D task on `local_dep_tok`, frees device block
  // metadata, cancels and waits on uncompleted MPI requests, releases slab pairs, and
  // returns the borrowed host scratch pool slot. Safe to call repeatedly (`noexcept`).
  void release() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (async_local_pending) {
#pragma omp taskwait depend(in : local_dep_tok)
    }
#endif
    if (d_local_blocks != nullptr) {
      enzo::device_pool::free_device_slab(d_local_blocks, local_blocks_bytes);
      d_local_blocks = nullptr;
      local_blocks_bytes = 0;
    }
    local_blocks.clear();
#ifdef USE_MPI
    if (!requests.empty()) {
      for (MPI_Request &req : requests) {
        if (req != MPI_REQUEST_NULL) {
          MPI_Cancel(&req);
        }
      }
      MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
    }
    if (!send_requests.empty()) {
      for (MPI_Request &req : send_requests) {
        if (req != MPI_REQUEST_NULL) {
          MPI_Cancel(&req);
        }
      }
      MPI_Waitall(static_cast<int>(send_requests.size()), send_requests.data(),
                  MPI_STATUSES_IGNORE);
    }
    recv_blocks.clear();
    requests.clear();
    send_requests.clear();
    shm_recvs.clear();
    gpu_ipc_xfer.cancel_pending();
    use_gpu_ipc = false;
    send_slab = enzo::mpi::SendRecvSlabPair<Real>(0, false);
    recv_slab = enzo::mpi::SendRecvSlabPair<Real>(0, false);
#endif
    if (borrowed_host_pool) {
      host_halo_scratch_pool().in_use = false;
      borrowed_host_pool = false;
    }
    async_local_pending = false;
    active = false;
  }
};

}  // namespace

SiblingHaloSession::~SiblingHaloSession() noexcept {
  release();
}

// Synchronizes and destroys the owned `SiblingHaloSessionImpl`, resetting `impl_` to null.
// Safe to call on an already-released or default-constructed session.
void SiblingHaloSession::release() noexcept {
  if (impl_ != nullptr) {
    auto *p = static_cast<SiblingHaloSessionImpl *>(impl_);
    p->release();
    delete p;
    impl_ = nullptr;
  }
}

// Returns true when this session is active and still holds unwaited MPI halo requests
// (`USE_MPI` builds only; always returns false without MPI).
bool SiblingHaloSession::has_inflight_mpi() const noexcept {
#ifdef USE_MPI
  if (impl_ != nullptr) {
    const auto *p = static_cast<const SiblingHaloSessionImpl *>(impl_);
    return p->active && !p->requests.empty();
  }
#endif
  return false;
}

// Opens an RAII coalesced sibling halo exchange session over `Grids[StartGrid..EndGrid-1]`
// for boundary field group `target`, decoupling local D2D copies from non-blocking MPI so
// callers can overlap computation between `begin()` and `finish()`.
//
// Outgoing and incoming blocks per peer rank are coalesced into contiguous field-major
// `SendRecvSlabPair<Real>` super-buffers (`[f][k][j][i]` order), eliminating per-grid MPI
// message overhead while keeping remote transfers deterministic.
//
// Algorithm steps:
//   1. Allocate session state, select field-group mask (`kBaryons`/`kAccel`), and bind
//      host or device slab/stride accessors.
//   2. Fast GPU path (`StartGrid == 0`, `nranks <= 64`): discover local and remote overlaps
//      in parallel with `schedule(static)` into per-thread buckets, apply deferred RT/Kdiss
//      dirty flags, coalesce MPI peer spans (direct P2P for `nranks <= 4`, cached collective
//      neighborhood otherwise), and overlap local D2D copies (optionally async `nowait`).
//   3. General host / large-rank path: bucket overlaps into local, send-by-peer, and
//      recv-by-peer lists with deduplicated GPU residency transitions.
//   4. Under `USE_MPI`, sort peers canonically, compute contiguous `PeerSpan` offsets, and
//      borrow the singleton host scratch pool when uncontended on CPU.
//   5. Post non-blocking MPI transfers (P2P `irecv_large`/`isend_large` on host or `<= 4`
//      ranks; device pack, D2H sync, and `exchange_peer_spans_collective_async` on GPU).
//   6. Run local D2D sibling copies synchronously or via async `nowait` GPU offload.
//
// MPI / OpenMP / GPU invariants: defers `Mark*Dirty()` mutations past OpenMP discovery to
// prevent data races; returns `SUCCESS` or raises `ENZO_FAIL` on null non-empty MPI slabs.
int SiblingHaloSession::begin(HierarchyEntry *Grids[], int StartGrid, int EndGrid,
                              SiblingGridList SiblingList[], TopGridData *MetaData, int level,
                              [[maybe_unused]] bool async_local_d2d, BoundaryFieldTarget target) {
  // Step 1: Reset prior state, bind target field-group mask, and select slab accessors.
  release();
  const bool on_dev_fast = enzo::target::gpu_active();
  const bool accel_mode_fast = is_accel_target(target);
  const std::uint32_t fg_mask_fast =
      accel_mode_fast ? enzo::target::kAccel : enzo::target::kBaryons;
  const enzo::target::FieldGroupIndex xfer_grp_fast = accel_mode_fast
                                                          ? enzo::target::FieldGroupIndex::kAccel
                                                          : enzo::target::FieldGroupIndex::kBaryons;

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  // Fast persistent VRAM epoch cache for single-rank or single-owner consolidated GPU levels:
  // skips SiblingHaloSessionImpl allocation, periodic overlap enumeration, and StagingPack H2D.
  const int nranks_fast = std::max(1, NumberOfProcessors);
  const int ngrids_fast = std::max(0, EndGrid - StartGrid);
  int single_owner_sib = -1;
  if (nranks_fast > 1 && StartGrid == 0 && ngrids_fast > 0 && ngrids_fast <= 256 &&
      Grids[0] != nullptr && Grids[0]->GridData != nullptr) {
    const int cand = Grids[0]->GridData->ReturnProcessorNumber();
    if (cand >= 0 && cand < nranks_fast) {
      bool all_same = true;
      for (int g1 = 1; g1 < ngrids_fast; ++g1) {
        if (Grids[g1] == nullptr || Grids[g1]->GridData == nullptr ||
            Grids[g1]->GridData->ReturnProcessorNumber() != cand) {
          all_same = false;
          break;
        }
      }
      if (all_same) {
        single_owner_sib = cand;
      }
    }
  }
  if (single_owner_sib >= 0 && MyProcessorNumber != single_owner_sib) {
    return SUCCESS;
  }
  int sib_cache_slot = -1;
  std::uint64_t sib_sig_cur = 0;
  const std::uint64_t cur_cache_gen = enzo::device_pool::level_epoch_cache_generation(level);
  const std::uint64_t cur_sib_epoch =
      (level >= 0 && level < MAX_DEPTH_OF_HIERARCHY) ? GetLevelSiblingEpoch(level) : 0u;
  const bool can_use_sib_cache =
      (on_dev_fast && StartGrid == 0 &&
       (nranks_fast == 1 || single_owner_sib == MyProcessorNumber) && !async_local_d2d &&
       ngrids_fast > 0);
  if (can_use_sib_cache) {
    ensure_sib_halo_evictor_registered();
    const int dev = enzo::target::target_device();
    const int active_slots = enzo::device_pool::vram_cache_max_slots(kSibHaloCacheSlots);
    const grid *fg = Grids[0]->GridData;
    const std::uint64_t fg_id = fg->GetGridInstanceID();
    std::uint64_t h = 0xcbf29ce484222325ull;
    for (int g1 = 0; g1 < ngrids_fast; ++g1) {
      const std::uint64_t gid = Grids[g1]->GridData->GetGridInstanceID();
      const int nsib = SiblingList[g1].NumberOfSiblings;
      h ^= gid + 0x9e3779b97f4a7c15ull + (h << 6) + (h >> 2);
      h ^= static_cast<std::uint64_t>(nsib) + 0x9e3779b97f4a7c15ull + (h << 6) + (h >> 2);
      if (cur_sib_epoch == 0u) {
        for (int s = 0; s < nsib; ++s) {
          const std::uint64_t sgid = (SiblingList[g1].GridList[s] != nullptr)
                                         ? SiblingList[g1].GridList[s]->GetGridInstanceID()
                                         : 0u;
          h ^= sgid + 0x9e3779b97f4a7c15ull + (h << 6) + (h >> 2);
        }
      }
    }
    sib_sig_cur = h;

    std::uint64_t oldest = ~std::uint64_t(0);
    int evict = 0;
    for (int si = 0; si < active_slots; ++si) {
      const SiblingHaloLocalCache &cand = g_sib_halo_cache[si];
      if (!cand.valid ||
          cand.cache_gen != enzo::device_pool::level_epoch_cache_generation(cand.level)) {
        evict = si;
        oldest = 0;
      } else if (cand.last_use < oldest) {
        oldest = cand.last_use;
        evict = si;
      }
      if (cand.valid && cand.dev == dev && cand.cache_gen == cur_cache_gen &&
          cand.sib_epoch == cur_sib_epoch && cand.level == level && cand.ngrids == ngrids_fast &&
          cand.target == target && cand.first_grid == fg && cand.first_grid_id == fg_id &&
          cand.sib_sig == sib_sig_cur) {
        sib_cache_slot = si;
        break;
      }
    }
    if (sib_cache_slot < 0) {
      sib_cache_slot = evict;
    }

    SiblingHaloLocalCache &c = g_sib_halo_cache[sib_cache_slot];
    if (c.valid && c.dev == dev && c.cache_gen == cur_cache_gen && c.sib_epoch == cur_sib_epoch &&
        c.level == level && c.ngrids == ngrids_fast && c.target == target && c.first_grid == fg &&
        c.first_grid_id == fg_id && c.sib_sig == sib_sig_cur) {
      bool hit = true;
      for (int g1 = 0; g1 < ngrids_fast; ++g1) {
        grid *g = Grids[g1]->GridData;
        const std::size_t idx = static_cast<std::size_t>(g1);
        if (g != c.grids[idx] || g->GetGridInstanceID() != c.grid_ids[idx] ||
            g->ReturnProcessorNumber() != MyProcessorNumber) {
          hit = false;
          break;
        }
        if (c.slabs[idx] != nullptr) {
          if (g->GetDeviceBoundaryTargetSlab(target) != c.slabs[idx] ||
              g->GetBoundaryTargetStride(target) != c.strides[idx] ||
              g->GetBoundaryTargetNumFields(target) != c.nfields[idx] ||
              !g->GetDeviceState().is_device_valid(xfer_grp_fast)) {
            hit = false;
            break;
          }
        }
      }
      if (hit) {
        c.last_use = ++g_sib_halo_lru;
#ifdef TRANSFER
        if (!accel_mode_fast) {
          for (const auto &edge : c.dirty_edges) {
            if (edge.second->ReturnRTFieldsDirty() || edge.second->RadiationPresent()) {
              edge.first->MarkRTFieldsDirty();
            }
            if (edge.second->ReturnKdissH2IDirty()) {
              edge.first->MarkKdissH2IDirty();
            }
          }
        }
#endif
        for (int g1 = 0; g1 < ngrids_fast; ++g1) {
          if (c.dst_has_write[static_cast<std::size_t>(g1)] != 0) {
            Grids[g1]->GridData->RequireOnDevice(fg_mask_fast,
                                                 enzo::target::AccessMode::kReadWrite);
          }
        }
        if (c.nblk > 0 && c.total_tiles > 0) {
          launch_local_d2d_device(c.d_blocks, c.d_toffs, c.nblk, c.total_tiles);
        }
        return SUCCESS;
      }
    }
  }
#endif

  auto *st = new SiblingHaloSessionImpl();
  impl_ = st;
  st->active = true;
  st->on_dev = on_dev_fast;
  st->level = level;

  const bool on_dev = st->on_dev;
  const bool accel_mode = accel_mode_fast;
  const std::uint32_t fg_mask = fg_mask_fast;
  st->xfer_grp = xfer_grp_fast;
  auto get_slab = [&](grid *g) -> Real * {
    return on_dev ? g->GetDeviceBoundaryTargetSlab(target) : g->GetBoundaryTargetSlabHost(target);
  };
  auto get_stride = [&](grid *g) -> int { return g->GetBoundaryTargetStride(target); };

  struct PendingLocal {
    grid *dst;
    grid *src;
    HaloCopyBlock blk;
  };
  struct PendingRemote {
    grid *local_grid;
    HaloCopyBlock blk;
  };

  const int nranks = std::max(1, NumberOfProcessors);
  // Fast GPU path (single-rank and small/medium multi-rank <= 64): skip
  // std::unordered_set hashing (50K+ heap allocations/call), snapshot RT dirty
  // flags before the parallel region, discover sibling overlap blocks into
  // reentrant local per-thread buckets with schedule(static) so per-peer
  // (g1, g2) wire order is identical across ranks, and request kReadWrite only
  // on modified destination grids while pure-source siblings request kReadOnly.
  if (on_dev && StartGrid == 0 && (nranks == 1 || nranks <= 64)) {
    const int ngrids = std::max(0, EndGrid - StartGrid);
    const int nthr = (ngrids >= 32) ? std::max(1, enzo_omp::max_threads()) : 1;
    std::vector<std::vector<PendingLocal>> thr_pending(static_cast<std::size_t>(nthr));
    std::vector<std::vector<std::vector<PendingRemote>>> thr_send;
    std::vector<std::vector<std::vector<PendingRemote>>> thr_recv;
    if (nranks > 1) {
      thr_send.resize(static_cast<std::size_t>(nthr),
                      std::vector<std::vector<PendingRemote>>(static_cast<std::size_t>(nranks)));
      thr_recv.resize(static_cast<std::size_t>(nthr),
                      std::vector<std::vector<PendingRemote>>(static_cast<std::size_t>(nranks)));
    }
    std::vector<std::uint8_t> dst_has_write(static_cast<std::size_t>(ngrids), 0);
#ifdef TRANSFER
    std::vector<std::uint8_t> dst_mark_rt(static_cast<std::size_t>(ngrids), 0);
    std::vector<std::uint8_t> dst_mark_kdiss(static_cast<std::size_t>(ngrids), 0);
#endif

#ifdef _OPENMP
#pragma omp parallel for if (nthr > 1) schedule(static) num_threads(nthr)
#endif
    // Apply deferred dirty markers serially and request `kReadWrite` only on modified grids.
    for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
#ifdef _OPENMP
      const int tid = (nthr > 1) ? omp_get_thread_num() : 0;
#else
      const int tid = 0;
#endif
      auto &out_vec = thr_pending[static_cast<std::size_t>(tid)];
      const std::size_t didx = static_cast<std::size_t>(g1 - StartGrid);
      grid *dst = Grids[g1]->GridData;
      const int dst_proc = dst->ReturnProcessorNumber();
      const bool dst_local = (dst_proc == MyProcessorNumber);
      const int nsib = SiblingList[g1].NumberOfSiblings;
      bool wrote_any = false;
#ifdef TRANSFER
      bool mark_rt = false;
      bool mark_kdiss = false;
#endif
      for (int g2 = 0; g2 < nsib; ++g2) {
        grid *src = SiblingList[g1].GridList[g2];
        const int src_proc = src->ReturnProcessorNumber();
        const bool src_local = (src_proc == MyProcessorNumber);
        if (!dst_local && !src_local) {
          continue;
        }
        enumerate_periodic_overlaps(
            dst, src, MetaData->LeftFaceBoundaryCondition, MetaData->RightFaceBoundaryCondition,
            target, [&](HaloCopyBlock &blk) {
              if (dst_local && src_local) {
                out_vec.push_back({dst, src, blk});
                wrote_any = true;
#ifdef TRANSFER
                if (!accel_mode) {
                  // All Mark*Dirty() mutations are deferred until after this
                  // parallel region, so reading src flags here is race-free.
                  if (src->ReturnRTFieldsDirty() || src->RadiationPresent()) {
                    mark_rt = true;
                  }
                  if (src->ReturnKdissH2IDirty()) {
                    mark_kdiss = true;
                  }
                }
#endif
              } else if (src_local) {
                thr_send[static_cast<std::size_t>(tid)][static_cast<std::size_t>(dst_proc)]
                    .push_back({src, blk});
              } else {
                thr_recv[static_cast<std::size_t>(tid)][static_cast<std::size_t>(src_proc)]
                    .push_back({dst, blk});
                wrote_any = true;
#ifdef TRANSFER
                if (!accel_mode) {
                  mark_rt = true;
                  mark_kdiss = true;
                }
#endif
              }
            });
      }
      // Record destination write and deferred RT dirty flags in disjoint per-grid slots.
      if (dst_local && wrote_any) {
        dst_has_write[didx] = 1;
      }
#ifdef TRANSFER
      if (dst_local) {
        if (mark_rt) {
          dst_mark_rt[didx] = 1;
        }
        if (mark_kdiss) {
          dst_mark_kdiss[didx] = 1;
        }
      }
#endif
    }

    // Apply deferred dirty markers serially and request `kReadWrite` only on modified grids.
    for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
      const std::size_t didx = static_cast<std::size_t>(g1 - StartGrid);
      grid *dst = Grids[g1]->GridData;
      if (dst->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
#ifdef TRANSFER
      if (dst_mark_rt[didx] != 0) {
        dst->MarkRTFieldsDirty();
      }
      if (dst_mark_kdiss[didx] != 0) {
        dst->MarkKdissH2IDirty();
      }
#endif
      if (dst_has_write[didx] != 0) {
        if (accel_mode && dst->GetAccelerationFieldHost(0) == NULL) {
          dst->AllocateAccelSlab(dst->GetGridSize(), true);
        }
        dst->RequireOnDevice(fg_mask, enzo::target::AccessMode::kReadWrite);
      }
    }

    // Flatten thread-local lists and ensure pure-source slabs are device-valid (`kReadOnly`).
    auto ensure_src_on_device = [&](grid *src) {
      if (get_slab(src) == nullptr || !src->GetDeviceState().is_device_valid(st->xfer_grp)) {
        src->RequireOnDevice(fg_mask, enzo::target::AccessMode::kReadOnly);
      }
    };

    std::size_t tot_blk = 0;
    for (int t = 0; t < nthr; ++t) {
      tot_blk += thr_pending[static_cast<std::size_t>(t)].size();
    }
    st->local_blocks.reserve(tot_blk);
    for (int t = 0; t < nthr; ++t) {
      for (auto &pl : thr_pending[static_cast<std::size_t>(t)]) {
        ensure_src_on_device(pl.src);
        pl.blk.src_slab = get_slab(pl.src);
        pl.blk.dst_slab = get_slab(pl.dst);
        pl.blk.src_stride = get_stride(pl.src);
        pl.blk.dst_stride = get_stride(pl.dst);
        if (pl.blk.src_slab != nullptr && pl.blk.dst_slab != nullptr) {
          st->local_blocks.push_back(pl.blk);
        }
      }
    }

#ifdef USE_MPI
    if (nranks > 1 && single_owner_sib < 0) {
      constexpr int kCoalescedHaloTag = enzo::mpi::Tag::kCoalescedHalo;
      const MPI_Datatype mpi_real = enzo::mpi_type<Real>();

      struct PeerSpan {
        int peer = 0;
        std::size_t offset = 0;
        std::size_t count = 0;
      };
      std::vector<PeerSpan> send_spans;
      std::vector<HaloCopyBlock> send_blocks;
      std::size_t total_send_elems = 0;
      std::vector<PeerSpan> recv_spans;
      std::size_t total_recv_elems = 0;

      // Coalesce thread-local send/recv buckets per peer in canonical rank order.
      for (int p = 0; p < nranks; ++p) {
        const std::size_t send_off = total_send_elems;
        for (int t = 0; t < nthr; ++t) {
          for (PendingRemote &pr :
               thr_send[static_cast<std::size_t>(t)][static_cast<std::size_t>(p)]) {
            ensure_src_on_device(pr.local_grid);
            pr.blk.src_slab = get_slab(pr.local_grid);
            pr.blk.src_stride = get_stride(pr.local_grid);
            if (pr.blk.total_elems > 0 && pr.blk.src_slab == nullptr) {
              ENZO_FAIL("CoalescedHaloBatch: null source slab for non-empty MPI send block.");
            }
            pr.blk.buf_offset = total_send_elems;
            total_send_elems += pr.blk.total_elems;
            send_blocks.push_back(pr.blk);
          }
        }
        if (total_send_elems > send_off) {
          send_spans.push_back({p, send_off, total_send_elems - send_off});
        }

        // Flatten inbound peer spans preserving deterministic `(t, g1, g2)` ordering.
        const std::size_t recv_off = total_recv_elems;
        for (int t = 0; t < nthr; ++t) {
          for (PendingRemote &pr :
               thr_recv[static_cast<std::size_t>(t)][static_cast<std::size_t>(p)]) {
            pr.blk.dst_slab = get_slab(pr.local_grid);
            pr.blk.dst_stride = get_stride(pr.local_grid);
            if (pr.blk.total_elems > 0 && pr.blk.dst_slab == nullptr) {
              ENZO_FAIL("CoalescedHaloBatch: null destination slab for non-empty MPI recv block.");
            }
            pr.blk.buf_offset = total_recv_elems;
            total_recv_elems += pr.blk.total_elems;
            st->recv_blocks.push_back(pr.blk);
          }
        }
        if (total_recv_elems > recv_off) {
          recv_spans.push_back({p, recv_off, total_recv_elems - recv_off});
        }
      }

      // Prefer direct NVLink GPU IPC (zero D2H/H2D!) when intra-node peers are available;
      // fall back to host-staged P2P/neighborhood MPI only for inter-node/non-IPC peers.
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
      st->send_slab = enzo::mpi::SendRecvSlabPair<Real>(total_send_elems, true, all_ipc_send);
      st->recv_slab = enzo::mpi::SendRecvSlabPair<Real>(total_recv_elems, true, all_ipc_recv);
      st->use_gpu_ipc = ipc_ready;

      if (st->use_gpu_ipc) {
        st->gpu_ipc_xfer.prepare(send_spans, recv_spans, st->recv_slab, mpi_real,
                                 kCoalescedHaloTag, MPI_COMM_WORLD);
        if (!send_blocks.empty()) {
          PackHaloBlocks(send_blocks.data(), static_cast<int>(send_blocks.size()),
                         st->send_slab.device_ptr(), true);
        }
        bool defer_ipc_flush = false;
#if defined(ENZO_GPU_GRAPHS)
        defer_ipc_flush = (!st->local_blocks.empty() && enzo::graph::async_pipeline_enabled());
#endif
        st->gpu_ipc_xfer.send(st->send_slab, level, st->xfer_grp, defer_ipc_flush);
      } else {
        const bool use_direct_p2p = (nranks <= 4);
        if (use_direct_p2p) {
          st->requests.reserve(send_spans.size() + recv_spans.size());
          for (const PeerSpan &rs : recv_spans) {
            enzo::mpi::irecv_large(st->recv_slab.mpi_ptr() + rs.offset, rs.count, mpi_real,
                                   rs.peer, kCoalescedHaloTag, MPI_COMM_WORLD, st->requests);
          }
        }

        if (!send_blocks.empty()) {
          PackHaloBlocks(send_blocks.data(), static_cast<int>(send_blocks.size()),
                         st->send_slab.device_ptr(), true);
          st->send_slab.sync_d2h(level, st->xfer_grp);
        }

        if (use_direct_p2p) {
          for (const PeerSpan &ss : send_spans) {
            enzo::mpi::isend_large(st->send_slab.mpi_ptr() + ss.offset, ss.count, mpi_real,
                                   ss.peer, kCoalescedHaloTag, MPI_COMM_WORLD, st->requests);
          }
        } else {
          // Key cached `MPI_Ineighbor_alltoallv` topology on slot, level, fields, ghost depth.
          const auto slot_kind = accel_mode ? enzo::mpi::NeighborhoodSlot::kSiblingHaloAccel
                                            : enzo::mpi::NeighborhoodSlot::kSiblingHaloBaryon;
          const int key_nfields =
              (StartGrid < EndGrid && Grids[StartGrid] != NULL && Grids[StartGrid]->GridData != NULL)
                  ? Grids[StartGrid]->GridData->GetBoundaryTargetNumFields(target)
                  : 0;
          const int key_gz =
              (StartGrid < EndGrid && Grids[StartGrid] != NULL && Grids[StartGrid]->GridData != NULL)
                  ? Grids[StartGrid]->GridData->GetEffectiveGhostZones()
                  : 0;
          const enzo::mpi::NeighborhoodPlanKey nb_key{slot_kind, level, key_nfields, key_gz,
                                                      StartGrid};
          enzo::mpi::exchange_peer_spans_collective_async(
              nb_key, st->send_slab.mpi_ptr(), send_spans, st->recv_slab.mpi_ptr(), recv_spans,
              mpi_real, kCoalescedHaloTag, MPI_COMM_WORLD, st->requests);
        }
      }
    }
#endif

    // Dispatch local D2D copies (async `nowait` when requested) overlapped with MPI.
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (can_use_sib_cache && sib_cache_slot >= 0) {
      const std::size_t sib_budget =
          enzo::device_pool::vram_cache_budget_bytes(0.02, std::size_t(64) * 1024u * 1024u);
      SiblingHaloLocalCache &c = g_sib_halo_cache[sib_cache_slot];
      if (c.d_slab != nullptr) {
        enzo::device_pool::free_device_slab(c.d_slab, c.slab_bytes);
        c.d_slab = nullptr;
        c.slab_bytes = 0;
      }
      c.valid = true;
      c.dev = enzo::target::target_device();
      c.level = level;
      c.ngrids = ngrids_fast;
      c.target = target;
      c.cache_gen = cur_cache_gen;
      c.sib_epoch = cur_sib_epoch;
      c.first_grid = Grids[0]->GridData;
      c.first_grid_id = Grids[0]->GridData->GetGridInstanceID();
      c.sib_sig = sib_sig_cur;
      c.last_use = ++g_sib_halo_lru;
      c.grids.resize(static_cast<std::size_t>(ngrids_fast));
      c.grid_ids.resize(static_cast<std::size_t>(ngrids_fast));
      c.slabs.resize(static_cast<std::size_t>(ngrids_fast));
      c.strides.resize(static_cast<std::size_t>(ngrids_fast));
      c.nfields.resize(static_cast<std::size_t>(ngrids_fast));
      c.dst_has_write = dst_has_write;
      for (int g1 = 0; g1 < ngrids_fast; ++g1) {
        grid *g = Grids[g1]->GridData;
        const std::size_t idx = static_cast<std::size_t>(g1);
        c.grids[idx] = g;
        c.grid_ids[idx] = g->GetGridInstanceID();
        c.slabs[idx] = g->GetDeviceBoundaryTargetSlab(target);
        c.strides[idx] = g->GetBoundaryTargetStride(target);
        c.nfields[idx] = g->GetBoundaryTargetNumFields(target);
      }
      c.dirty_edges.clear();
      c.dirty_edges.reserve(st->local_blocks.size());
      for (int t = 0; t < nthr; ++t) {
        for (const auto &pl : thr_pending[static_cast<std::size_t>(t)]) {
          if (pl.blk.src_slab != nullptr && pl.blk.dst_slab != nullptr) {
            c.dirty_edges.emplace_back(pl.dst, pl.src);
          }
        }
      }
      c.nblk = st->local_blocks.size();
      c.total_tiles = 0;
      c.d_blocks = nullptr;
      c.d_toffs = nullptr;
      if (c.nblk > 0) {
        std::vector<std::int32_t> h_toffs;
        h_toffs.reserve(c.nblk + 1u);
        h_toffs.push_back(0);
        for (std::size_t b = 0; b < c.nblk; ++b) {
          const HaloCopyBlock &hb = st->local_blocks[b];
          const std::int64_t reg_sz = static_cast<std::int64_t>(hb.dim0) *
                                      static_cast<std::int64_t>(hb.dim1) *
                                      static_cast<std::int64_t>(hb.dim2);
          enzo::batch::append_tile_offset(h_toffs,
                                          reg_sz * static_cast<std::int64_t>(hb.num_fields), 256);
        }
        c.total_tiles = h_toffs.back();
        if (c.total_tiles > 0) {
          enzo::staging::StagingPack blk_pack;
          const auto s_blocks = blk_pack.reserve<HaloCopyBlock>(st->local_blocks);
          const auto s_toffs = blk_pack.reserve(h_toffs);
          blk_pack.allocate();
          blk_pack.copy_in(s_blocks, st->local_blocks);
          blk_pack.copy_in(s_toffs, h_toffs);
          const std::size_t sbytes = blk_pack.total_bytes();
          if (sib_budget > 0u && sbytes <= sib_budget) {
            void *d_raw = enzo::device_pool::alloc_device_slab(sbytes);
            blk_pack.upload_to(d_raw, level, enzo::target::FieldGroupIndex::kCount);
            auto *db = static_cast<char *>(d_raw);
            c.d_slab = d_raw;
            c.slab_bytes = sbytes;
            c.d_blocks = reinterpret_cast<const HaloCopyBlock *>(db + s_blocks.offset);
            c.d_toffs = reinterpret_cast<const std::int32_t *>(db + s_toffs.offset);
            launch_local_d2d_device(c.d_blocks, c.d_toffs, c.nblk, c.total_tiles);
          } else {
            c.valid = false;
            blk_pack.upload(level, enzo::target::FieldGroupIndex::kCount);
            launch_local_d2d_device(blk_pack.device_ptr(s_blocks), blk_pack.device_ptr(s_toffs),
                                    c.nblk, c.total_tiles);
          }
        }
      }
      return SUCCESS;
    }
#endif
    if (!st->local_blocks.empty()) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
      if (async_local_d2d) {
        st->local_blocks_bytes = st->local_blocks.size() * sizeof(HaloCopyBlock);
        st->d_local_blocks = static_cast<HaloCopyBlock *>(
            enzo::device_pool::alloc_device_slab(st->local_blocks_bytes));
        if (st->d_local_blocks != nullptr) {
          enzo::device_pool::memcpy_h2d(st->d_local_blocks, st->local_blocks.data(),
                                        st->local_blocks_bytes, level,
                                        enzo::target::FieldGroupIndex::kCount);
          st->async_local_pending = true;
          launch_local_halo_copies_async_gpu(
              st->d_local_blocks, static_cast<int>(st->local_blocks.size()), &st->local_dep_tok);
        } else {
          ExecuteLocalHaloCopies(st->local_blocks.data(), static_cast<int>(st->local_blocks.size()),
                                 true);
        }
      } else
#endif
      {
        ExecuteLocalHaloCopies(st->local_blocks.data(), static_cast<int>(st->local_blocks.size()),
                               true);
      }
    }
    return SUCCESS;
  }

  // Step 3: General host / large-rank path reuses static scratch buffers (non-reentrant).
  static std::vector<PendingLocal> local_pending;
  static std::vector<std::vector<PendingRemote>> send_by_peer;
  static std::vector<std::vector<PendingRemote>> recv_by_peer;
  static std::vector<int> send_peers;
  static std::vector<int> recv_peers;
  local_pending.clear();
  if (static_cast<int>(send_by_peer.size()) < nranks) {
    send_by_peer.resize(static_cast<std::size_t>(nranks));
    recv_by_peer.resize(static_cast<std::size_t>(nranks));
  }
  send_peers.clear();
  recv_peers.clear();

  std::unordered_set<grid *> read_grids;
  std::unordered_set<grid *> write_grids;

  for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
    grid *dst = Grids[g1]->GridData;
    const int dst_proc = dst->ReturnProcessorNumber();
    const int nsib = SiblingList[g1].NumberOfSiblings;
    for (int g2 = 0; g2 < nsib; ++g2) {
      grid *src = SiblingList[g1].GridList[g2];
      const int src_proc = src->ReturnProcessorNumber();
      if (dst_proc != MyProcessorNumber && src_proc != MyProcessorNumber) {
        continue;
      }

      // Classify periodic overlaps into self-local, outgoing-send, or incoming-recv buckets.
      enumerate_periodic_overlaps(
          dst, src, MetaData->LeftFaceBoundaryCondition, MetaData->RightFaceBoundaryCondition,
          target, [&](HaloCopyBlock &blk) {
            if (dst_proc == MyProcessorNumber && src_proc == MyProcessorNumber) {
              local_pending.push_back({dst, src, blk});
              if (on_dev) {
                read_grids.insert(src);
                write_grids.insert(dst);
              } else {
                if (accel_mode && dst->GetAccelerationFieldHost(0) == NULL) {
                  dst->AllocateAccelSlab(dst->GetGridSize(), true);
                }
                if (get_slab(src) == nullptr) {
                  src->RequireOnHost(fg_mask, enzo::target::AccessMode::kReadOnly);
                }
                if (get_slab(dst) == nullptr) {
                  dst->RequireOnHost(fg_mask, enzo::target::AccessMode::kReadWrite);
                }
              }
#ifdef TRANSFER
              if (!accel_mode) {
                if (src->ReturnRTFieldsDirty() || src->RadiationPresent()) {
                  dst->MarkRTFieldsDirty();
                }
                if (src->ReturnKdissH2IDirty()) {
                  dst->MarkKdissH2IDirty();
                }
              }
#endif
            } else if (src_proc == MyProcessorNumber) {
              // Outgoing peer block: pack from local source and defer GPU residency to set loop.
              auto &vec = send_by_peer[static_cast<std::size_t>(dst_proc)];
              if (vec.empty()) {
                send_peers.push_back(dst_proc);
              }
              vec.push_back({src, blk});
              if (on_dev) {
                read_grids.insert(src);
              } else if (get_slab(src) == nullptr) {
                src->RequireOnHost(fg_mask, enzo::target::AccessMode::kReadOnly);
              }
            } else {
              auto &vec = recv_by_peer[static_cast<std::size_t>(src_proc)];
              if (vec.empty()) {
                recv_peers.push_back(src_proc);
              }
              vec.push_back({dst, blk});
              if (on_dev) {
                write_grids.insert(dst);
              } else {
                if (accel_mode && dst->GetAccelerationFieldHost(0) == NULL) {
                  dst->AllocateAccelSlab(dst->GetGridSize(), true);
                }
                if (get_slab(dst) == nullptr) {
                  dst->RequireOnHost(fg_mask, enzo::target::AccessMode::kReadWrite);
                }
              }
#ifdef TRANSFER
              if (!accel_mode) {
                dst->MarkRTFieldsDirty();
                dst->MarkKdissH2IDirty();
              }
#endif
            }
          });
    }
  }

  // Issue deduplicated GPU residency transitions, then bind slab pointers for local copies.
  if (on_dev) {
    for (grid *g : read_grids) {
      if (write_grids.find(g) != write_grids.end()) {
        continue;
      }
      g->RequireOnDevice(fg_mask, enzo::target::AccessMode::kReadOnly);
    }
    for (grid *g : write_grids) {
      if (accel_mode && g->GetAccelerationFieldHost(0) == NULL) {
        g->AllocateAccelSlab(g->GetGridSize(), true);
      }
      g->RequireOnDevice(fg_mask, enzo::target::AccessMode::kReadWrite);
    }
  }

  st->local_blocks.reserve(local_pending.size());
  for (auto &pl : local_pending) {
    pl.blk.src_slab = get_slab(pl.src);
    pl.blk.dst_slab = get_slab(pl.dst);
    pl.blk.src_stride = get_stride(pl.src);
    pl.blk.dst_stride = get_stride(pl.dst);
    if (pl.blk.src_slab != nullptr && pl.blk.dst_slab != nullptr) {
      st->local_blocks.push_back(pl.blk);
    }
  }

#ifdef USE_MPI
  constexpr int kCoalescedHaloTag = enzo::mpi::Tag::kCoalescedHalo;
  const MPI_Datatype mpi_real = enzo::mpi_type<Real>();

  // Step 4: Sort peer ranks canonically for deterministic super-buffer and collective layouts.
  std::sort(send_peers.begin(), send_peers.end());
  std::sort(recv_peers.begin(), recv_peers.end());

  struct PeerSpan {
    int peer = 0;
    std::size_t offset = 0;
    std::size_t count = 0;
  };

  std::vector<PeerSpan> send_spans;
  std::vector<HaloCopyBlock> send_blocks;
  std::size_t total_send_elems = 0;
  send_spans.reserve(send_peers.size());
  for (int peer : send_peers) {
    const std::size_t peer_off = total_send_elems;
    auto &vec = send_by_peer[static_cast<std::size_t>(peer)];
    for (auto &pr : vec) {
      pr.blk.src_slab = get_slab(pr.local_grid);
      pr.blk.src_stride = get_stride(pr.local_grid);
      if (pr.blk.total_elems > 0 && pr.blk.src_slab == nullptr) {
        ENZO_FAIL("CoalescedHaloBatch: null source slab for non-empty MPI send block.");
      }
      pr.blk.buf_offset = total_send_elems;
      total_send_elems += pr.blk.total_elems;
      send_blocks.push_back(pr.blk);
    }
    vec.clear();
    send_spans.push_back({peer, peer_off, total_send_elems - peer_off});
  }

  // Lay out incoming peer spans and guard against null destination slabs before allocation.
  std::vector<PeerSpan> recv_spans;
  std::size_t total_recv_elems = 0;
  recv_spans.reserve(recv_peers.size());
  for (int peer : recv_peers) {
    const std::size_t peer_off = total_recv_elems;
    auto &vec = recv_by_peer[static_cast<std::size_t>(peer)];
    for (auto &pr : vec) {
      pr.blk.dst_slab = get_slab(pr.local_grid);
      pr.blk.dst_stride = get_stride(pr.local_grid);
      if (pr.blk.total_elems > 0 && pr.blk.dst_slab == nullptr) {
        ENZO_FAIL("CoalescedHaloBatch: null destination slab for non-empty MPI recv block.");
      }
      pr.blk.buf_offset = total_recv_elems;
      total_recv_elems += pr.blk.total_elems;
      st->recv_blocks.push_back(pr.blk);
    }
    vec.clear();
    recv_spans.push_back({peer, peer_off, total_recv_elems - peer_off});
  }

  // Borrow singleton host scratch pool when uncontended on CPU to avoid vector churn.
  if (!on_dev && !host_halo_scratch_pool().in_use) {
    auto &pool = host_halo_scratch_pool();
    pool.in_use = true;
    st->borrowed_host_pool = true;
    if (pool.send_buf.size() < total_send_elems) {
      pool.send_buf.resize(total_send_elems);
    }
    if (pool.recv_buf.size() < total_recv_elems) {
      pool.recv_buf.resize(total_recv_elems);
    }
    st->send_slab = enzo::mpi::SendRecvSlabPair<Real>::borrow(
        total_send_elems > 0 ? pool.send_buf.data() : nullptr, nullptr, total_send_elems, false);
    st->recv_slab = enzo::mpi::SendRecvSlabPair<Real>::borrow(
        total_recv_elems > 0 ? pool.recv_buf.data() : nullptr, nullptr, total_recv_elems, false);
  } else {
    auto &gipc = enzo::mpi::NodeGpuIpcP2P::get(enzo::mpi::GpuIpcChannelId::kDefault);
    const bool ipc_ready = on_dev && gipc.ensure_initialized();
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
    st->send_slab = enzo::mpi::SendRecvSlabPair<Real>(total_send_elems, on_dev, all_ipc_send);
    st->recv_slab = enzo::mpi::SendRecvSlabPair<Real>(total_recv_elems, on_dev, all_ipc_recv);
    st->use_gpu_ipc = ipc_ready;
  }

  // Step 5: Post non-blocking MPI exchanges using SHM/P2P on host/small-P or cached collectives.
  if (!on_dev) {
    // Post non-blocking P2P receives into `requests` (or SHM) and sends into `send_requests` so
    // `finish()` completes receives first and overlaps unpacking with outbound send drain.
    auto &shm = enzo::mpi::NodeShmP2PChannel::get(enzo::mpi::ShmP2PChannelId::kSiblingHalo);
    shm.ensure_initialized();
    st->requests.reserve(recv_spans.size());
    st->send_requests.reserve(send_spans.size());
    st->shm_recvs.reserve(recv_spans.size());
    for (const PeerSpan &rs : recv_spans) {
      if (shm.can_fit_bytes(rs.count * sizeof(Real))) {
        st->shm_recvs.push_back({rs.peer, rs.offset, rs.count});
      } else {
        enzo::mpi::irecv_large(st->recv_slab.mpi_ptr() + rs.offset, rs.count, mpi_real, rs.peer,
                               kCoalescedHaloTag, MPI_COMM_WORLD, st->requests);
      }
    }
    if (!send_blocks.empty()) {
      PackHaloBlocks(send_blocks.data(), static_cast<int>(send_blocks.size()),
                     st->send_slab.device_ptr(), false);
    }
    for (const PeerSpan &ss : send_spans) {
      if (shm.can_fit_bytes(ss.count * sizeof(Real))) {
        shm.send_bytes(ss.peer, st->send_slab.mpi_ptr() + ss.offset, ss.count * sizeof(Real));
      } else {
        enzo::mpi::isend_large(st->send_slab.mpi_ptr() + ss.offset, ss.count, mpi_real, ss.peer,
                               kCoalescedHaloTag, MPI_COMM_WORLD, st->send_requests);
      }
    }
  } else if (st->use_gpu_ipc) {
    st->gpu_ipc_xfer.prepare(send_spans, recv_spans, st->recv_slab, mpi_real, kCoalescedHaloTag,
                             MPI_COMM_WORLD);
    if (!send_blocks.empty()) {
      PackHaloBlocks(send_blocks.data(), static_cast<int>(send_blocks.size()),
                     st->send_slab.device_ptr(), on_dev);
    }
    bool defer_ipc_flush = false;
#if defined(ENZO_GPU_GRAPHS)
    defer_ipc_flush = (!st->local_blocks.empty() && enzo::graph::async_pipeline_enabled());
#endif
    st->gpu_ipc_xfer.send(st->send_slab, level, st->xfer_grp, defer_ipc_flush);
  } else {
    const bool use_direct_p2p = (NumberOfProcessors <= 4);
    if (use_direct_p2p) {
      st->requests.reserve(send_spans.size() + recv_spans.size());
      for (const PeerSpan &rs : recv_spans) {
        enzo::mpi::irecv_large(st->recv_slab.mpi_ptr() + rs.offset, rs.count, mpi_real, rs.peer,
                               kCoalescedHaloTag, MPI_COMM_WORLD, st->requests);
      }
    }
    if (!send_blocks.empty()) {
      PackHaloBlocks(send_blocks.data(), static_cast<int>(send_blocks.size()),
                     st->send_slab.device_ptr(), on_dev);
      st->send_slab.sync_d2h(0, st->xfer_grp);
    }

    if (use_direct_p2p) {
      for (const PeerSpan &ss : send_spans) {
        enzo::mpi::isend_large(st->send_slab.mpi_ptr() + ss.offset, ss.count, mpi_real, ss.peer,
                               kCoalescedHaloTag, MPI_COMM_WORLD, st->requests);
      }
    } else {
      // Key cached `MPI_Ineighbor_alltoallv` topology on slot, level, fields, ghost depth.
      const auto slot_kind = accel_mode ? enzo::mpi::NeighborhoodSlot::kSiblingHaloAccel
                                        : enzo::mpi::NeighborhoodSlot::kSiblingHaloBaryon;
      const int key_nfields =
          (StartGrid < EndGrid && Grids[StartGrid] != NULL && Grids[StartGrid]->GridData != NULL)
              ? Grids[StartGrid]->GridData->GetBoundaryTargetNumFields(target)
              : 0;
      const int key_gz =
          (StartGrid < EndGrid && Grids[StartGrid] != NULL && Grids[StartGrid]->GridData != NULL)
              ? Grids[StartGrid]->GridData->GetEffectiveGhostZones()
              : 0;
      const enzo::mpi::NeighborhoodPlanKey nb_key{slot_kind, level, key_nfields, key_gz, StartGrid};
      enzo::mpi::exchange_peer_spans_collective_async(
          nb_key, st->send_slab.mpi_ptr(), send_spans, st->recv_slab.mpi_ptr(), recv_spans,
          mpi_real, kCoalescedHaloTag, MPI_COMM_WORLD, st->requests);
    }
  }
#else
  for (int peer : send_peers) {
    send_by_peer[static_cast<std::size_t>(peer)].clear();
  }
  for (int peer : recv_peers) {
    recv_by_peer[static_cast<std::size_t>(peer)].clear();
  }
#endif

  // Step 6: Execute local D2D copies overlapped with in-flight MPI (async when requested).
  if (!st->local_blocks.empty()) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (async_local_d2d && on_dev) {
      st->local_blocks_bytes = st->local_blocks.size() * sizeof(HaloCopyBlock);
      st->d_local_blocks = static_cast<HaloCopyBlock *>(
          enzo::device_pool::alloc_device_slab(st->local_blocks_bytes));
      if (st->d_local_blocks != nullptr) {
        enzo::device_pool::memcpy_h2d(st->d_local_blocks, st->local_blocks.data(),
                                      st->local_blocks_bytes, level,
                                      enzo::target::FieldGroupIndex::kCount);
        st->async_local_pending = true;
        launch_local_halo_copies_async_gpu(
            st->d_local_blocks, static_cast<int>(st->local_blocks.size()), &st->local_dep_tok);
      } else {
        ExecuteLocalHaloCopies(st->local_blocks.data(), static_cast<int>(st->local_blocks.size()),
                               on_dev);
      }
    } else
#endif
    {
      ExecuteLocalHaloCopies(st->local_blocks.data(), static_cast<int>(st->local_blocks.size()),
                             on_dev);
    }
  }
  return SUCCESS;
}

// Synchronizes any pending async GPU D2D copy (`local_dep_tok`), waits for all in-flight
// MPI requests (`MPI_Waitall`), uploads the received super-buffer H2D on GPU builds, and
// unpacks remote halo blocks into destination slabs before releasing session resources.
// Safe to call when no session is active; always returns `SUCCESS`.
int SiblingHaloSession::finish() {
  if (impl_ == nullptr) {
    return SUCCESS;
  }
  auto *st = static_cast<SiblingHaloSessionImpl *>(impl_);
  if (!st->active) {
    return SUCCESS;
  }

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (st->async_local_pending) {
#pragma omp taskwait depend(in : st->local_dep_tok)
    st->async_local_pending = false;
  }
#endif

#ifdef USE_MPI
  if (st->use_gpu_ipc) {
    st->gpu_ipc_xfer.finish_recv(st->send_slab, st->recv_slab, st->level, st->xfer_grp);
    if (!st->recv_blocks.empty()) {
      UnpackHaloBlocks(st->recv_blocks.data(), static_cast<int>(st->recv_blocks.size()),
                       st->recv_slab.device_ptr(), st->on_dev);
    }
    st->gpu_ipc_xfer.finish_send();
  } else {
    if (!st->shm_recvs.empty()) {
      auto &shm = enzo::mpi::NodeShmP2PChannel::get(enzo::mpi::ShmP2PChannelId::kSiblingHalo);
      shm.wait_and_copy_recvs(st->shm_recvs, st->recv_slab.mpi_ptr());
      st->shm_recvs.clear();
    }
    if (!st->requests.empty()) {
      MPI_Waitall(static_cast<int>(st->requests.size()), st->requests.data(), MPI_STATUSES_IGNORE);
      st->requests.clear();
    }
    if (!st->recv_blocks.empty()) {
      st->recv_slab.sync_h2d(0, st->xfer_grp);
      UnpackHaloBlocks(st->recv_blocks.data(), static_cast<int>(st->recv_blocks.size()),
                       st->recv_slab.device_ptr(), st->on_dev);
    }
    if (!st->send_requests.empty()) {
      MPI_Waitall(static_cast<int>(st->send_requests.size()), st->send_requests.data(),
                  MPI_STATUSES_IGNORE);
      st->send_requests.clear();
    }
  }
#endif

  release();
  return SUCCESS;
}

// Synchronous wrapper running `SiblingHaloSession::begin(..., async_local_d2d=false)`
// followed immediately by `finish()` for boundary field group `target` on AMR `level`.
// Returns `FAIL` if `begin()` fails, otherwise the status returned by `finish()`.
int ExchangeSiblingHalosCoalesced(HierarchyEntry *Grids[], int StartGrid, int EndGrid,
                                  SiblingGridList SiblingList[], TopGridData *MetaData, int level,
                                  BoundaryFieldTarget target) {
  SiblingHaloSession sess;
  if (sess.begin(Grids, StartGrid, EndGrid, SiblingList, MetaData, level,
                 /*async_local_d2d=*/false, target) == FAIL) {
    return FAIL;
  }
  return sess.finish();
}

// Evaluates `dst[i] = w0 * a[i] + w1 * b[i]` on device (OpenMP target) or host (OpenMP CPU).
void BlendLinearFieldPair(Real *dst, const Real *a, const Real *b, Real w0, Real w1,
                          std::size_t count, [[maybe_unused]] bool on_device) noexcept {
  if (dst == nullptr || a == nullptr || b == nullptr || count == 0) {
    return;
  }
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (on_device && enzo::target::gpu_active()) {
    const int dev = enzo::target::target_device();
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(dst, a, b)
    for (std::size_t i = 0; i < count; ++i) {
      dst[i] = w0 * a[i] + w1 * b[i];
    }
    return;
  }
#endif
#ifdef _OPENMP
#pragma omp parallel for if (!omp_in_parallel() && count >= 16384) schedule(static)
#endif
  for (std::size_t i = 0; i < count; ++i) {
    dst[i] = w0 * a[i] + w1 * b[i];
  }
}

namespace {

// Returns true if baryon field type `ft` is evolved directly by RK hydro/MHD kernels and
// therefore has valid interior dense-output slopes recorded by `accumulate_dense_output_cell`.
bool is_rk_dense_evolved_field(int ft) noexcept {
  if (ft >= ChemicalTracerBase && ft <= ChemicalTracerMax) {
    return true;
  }
  switch (ft) {
    case Density:
    case TotalEnergy:
    case InternalEnergy:
    case Velocity1:
    case Velocity2:
    case Velocity3:
    case Bfield1:
    case Bfield2:
    case Bfield3:
    case PhiField:
    case CRDensity:
    case ElectronDensity:
    case HIDensity:
    case HIIDensity:
    case HeIDensity:
    case HeIIDensity:
    case HeIIIDensity:
    case HMDensity:
    case H2IDensity:
    case H2IIDensity:
    case DIDensity:
    case DIIDensity:
    case HDIDensity:
    case Metallicity:
    case SNColour:
    case MetalSNIaDensity:
    case MetalSNIIDensity:
    case ExtraType0:
    case ExtraType1:
      return true;
    default:
      return false;
  }
}

// Fills ghost cells (and non-evolved fields or all cells on fallback grids) of a local grid's
// dense-output slope slabs `(S0, S1)` with `New - Old` so outer non-periodic physical boundaries,
// auxiliary non-hydro fields, and fallback grids reduce smoothly to linear temporal interpolation.
void init_grid_dense_slope_boundaries(grid *g, bool fill_all_cells, bool on_dev) {
  const int nbf = g->ReturnNumberOfBaryonFields();
  if (nbf <= 0) {
    return;
  }
  const int d0 = g->GetGridDimension(0);
  const int d1 = g->GetGridDimension(1);
  const int d2 = g->GetGridDimension(2);
  const int gs0 = g->GetGridStartIndex(0);
  const int gs1 = g->GetGridStartIndex(1);
  const int gs2 = g->GetGridStartIndex(2);
  const int ge0 = g->GetGridEndIndex(0);
  const int ge1 = g->GetGridEndIndex(1);
  const int ge2 = g->GetGridEndIndex(2);
  const int ncells = d0 * d1 * d2;
  if (ncells <= 0) {
    return;
  }

  // Build a 128-bit mask of fields whose interior slopes were accumulated by the RK hydro/MHD step.
  std::uint64_t evolved_mask0 = 0u;
  std::uint64_t evolved_mask1 = 0u;
  if (!fill_all_cells) {
    for (int f = 0; f < nbf && f < 128; ++f) {
      if (is_rk_dense_evolved_field(
              static_cast<int>(g->GetBoundaryTargetFieldType(BoundaryFieldTarget::Baryons, f)))) {
        if (f < 64) {
          evolved_mask0 |= (std::uint64_t(1) << static_cast<unsigned>(f));
        } else {
          evolved_mask1 |= (std::uint64_t(1) << static_cast<unsigned>(f - 64));
        }
      }
    }
  }

  // Ensure New/Old baryon slabs and dense-output slopes are coherent in the chosen execution space.
  const std::uint32_t fmask = enzo::target::kBaryons | enzo::target::kOldBaryons;
  if (on_dev) {
    g->RequireOnDevice(fmask, enzo::target::AccessMode::kReadOnly);
    g->EnsureDenseOutputSlopesOnDevice();
  } else {
    g->RequireOnHost(fmask, enzo::target::AccessMode::kReadOnly);
    g->EnsureDenseOutputSlopesOnHost();
  }
  const Real *pnew = on_dev ? g->GetDeviceBaryonSlab() : g->GetBaryonSlabHost();
  const Real *pold = on_dev ? g->GetDeviceOldBaryonSlab() : g->GetOldBaryonSlabHost();
  Real *s0 = on_dev ? g->GetDeviceDenseOutputSlope0() : g->GetDenseOutputSlope0Host();
  Real *s1 = on_dev ? g->GetDeviceDenseOutputSlope1() : g->GetDenseOutputSlope1Host();
  if (pnew == nullptr || pold == nullptr || s0 == nullptr || s1 == nullptr) {
    return;
  }
  const std::size_t new_str = static_cast<std::size_t>(g->GetBaryonFieldStride());
  const std::size_t old_str = static_cast<std::size_t>(g->GetOldBaryonFieldStride());
  const std::size_t ds_str = static_cast<std::size_t>(g->GetDenseOutputSlopeStride());
  const std::size_t plane = static_cast<std::size_t>(d0) * static_cast<std::size_t>(d1);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (on_dev && enzo::target::gpu_active()) {
    // GPU path: fill ghost zones, non-evolved fields, or fallback grids with `New - Old`.
    const std::size_t total = static_cast<std::size_t>(nbf) * static_cast<std::size_t>(ncells);
    const int dev = enzo::target::target_device();
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(pnew, pold, s0, s1)
    for (std::size_t idx = 0; idx < total; ++idx) {
      const int f = static_cast<int>(idx / static_cast<std::size_t>(ncells));
      const std::size_t cell = idx - static_cast<std::size_t>(f) * static_cast<std::size_t>(ncells);
      const int k = static_cast<int>(cell / plane);
      const int rem = static_cast<int>(cell - static_cast<std::size_t>(k) * plane);
      const int j = rem / d0;
      const int i = rem - j * d0;
      const bool in_interior =
          (i >= gs0 && i <= ge0 && j >= gs1 && j <= ge1 && k >= gs2 && k <= ge2);
      const bool bit_set =
          (f < 64)
              ? (((evolved_mask0 >> static_cast<unsigned>(f)) & std::uint64_t(1)) != 0u)
              : ((f < 128) &&
                 (((evolved_mask1 >> static_cast<unsigned>(f - 64)) & std::uint64_t(1)) != 0u));
      const bool field_evolved = !fill_all_cells && bit_set;
      if (in_interior && field_evolved) {
        continue;
      }
      const Real diff = pnew[static_cast<std::size_t>(f) * new_str + cell] -
                        pold[static_cast<std::size_t>(f) * old_str + cell];
      const std::size_t didx = static_cast<std::size_t>(f) * ds_str + cell;
      s0[didx] = diff;
      s1[didx] = diff;
    }
    g->MarkDenseOutputSlopesDeviceModified();
    return;
  }
#endif

  // Host path: fill ghost zones, non-evolved fields, or fallback grids with `New - Old`.
  for (int f = 0; f < nbf; ++f) {
    const bool bit_set =
        (f < 64) ? (((evolved_mask0 >> static_cast<unsigned>(f)) & std::uint64_t(1)) != 0u)
                 : ((f < 128) &&
                    (((evolved_mask1 >> static_cast<unsigned>(f - 64)) & std::uint64_t(1)) != 0u));
    const bool field_evolved = !fill_all_cells && bit_set;
    const Real *nf = pnew + static_cast<std::size_t>(f) * new_str;
    const Real *of = pold + static_cast<std::size_t>(f) * old_str;
    Real *s0f = s0 + static_cast<std::size_t>(f) * ds_str;
    Real *s1f = s1 + static_cast<std::size_t>(f) * ds_str;
    for (int k = 0; k < d2; ++k) {
      const bool k_in = (k >= gs2 && k <= ge2);
      for (int j = 0; j < d1; ++j) {
        const bool kj_in = k_in && (j >= gs1 && j <= ge1);
        const std::size_t row = static_cast<std::size_t>(k) * plane +
                                static_cast<std::size_t>(j) * static_cast<std::size_t>(d0);
        for (int i = 0; i < d0; ++i) {
          if (field_evolved && kj_in && i >= gs0 && i <= ge0) {
            continue;
          }
          const std::size_t cell = row + static_cast<std::size_t>(i);
          const Real diff = nf[cell] - of[cell];
          s0f[cell] = diff;
          s1f[cell] = diff;
        }
      }
    }
  }
  g->MarkDenseOutputSlopesHostModified();
}

// Fills ghost faces (or all faces on fallback grids) of staggered CT magnetic dense-output slopes
// `(S0_B, S1_B)` with `MagneticField - OldMagneticField` (preserving discrete div(B) = 0).
void init_grid_dense_mag_slope_boundaries(grid *g, bool fill_all_faces, bool on_dev) {
  if (!enzo::hydro::is_mhd_ct(HydroMethod) || !g->HasValidDenseMagSlopes()) {
    return;
  }
  const int rank = g->GetGridRank();
  const int gs0 = g->GetGridStartIndex(0);
  const int gs1 = g->GetGridStartIndex(1);
  const int gs2 = g->GetGridStartIndex(2);
  const int ge0 = g->GetGridEndIndex(0);
  const int ge1 = g->GetGridEndIndex(1);
  const int ge2 = g->GetGridEndIndex(2);

  // Stage MHD-CT new/old slabs and staggered slopes in the active execution space.
  const std::uint32_t mhd_mask = enzo::target::kMhdCt | enzo::target::kOldMhdCt;
  if (on_dev) {
    g->RequireOnDevice(mhd_mask, enzo::target::AccessMode::kReadOnly);
    g->EnsureDenseOutputSlopesOnDevice();
  } else {
    g->RequireOnHost(mhd_mask, enzo::target::AccessMode::kReadOnly);
    g->EnsureDenseOutputSlopesOnHost();
  }
  const Real *mhd_new_base = on_dev ? g->GetDeviceMHDSlab() : nullptr;
  const Real *mhd_old_base = on_dev ? g->GetDeviceOldMHDSlab() : nullptr;

  // Populate non-interior (or all fallback) faces with `MagneticField - OldMagneticField`.
  for (int f = 0; f < 3; ++f) {
    const int msz = g->GetMagneticSize(f);
    if (msz <= 0) {
      continue;
    }
    const Real *pnew =
        on_dev ? ((mhd_new_base != nullptr) ? (mhd_new_base + g->GetMHDFieldOffset(f)) : nullptr)
               : g->GetMagneticFieldHost(f);
    const Real *pold =
        on_dev ? ((mhd_old_base != nullptr) ? (mhd_old_base + g->GetOldMHDFieldOffset(f)) : nullptr)
               : g->GetOldMagneticFieldHost(f);
    Real *s0 = on_dev ? g->GetDeviceDenseMagSlope0(f) : g->GetDenseMagSlope0Host(f);
    Real *s1 = on_dev ? g->GetDeviceDenseMagSlope1(f) : g->GetDenseMagSlope1Host(f);
    if (pnew == nullptr || pold == nullptr || s0 == nullptr || s1 == nullptr) {
      continue;
    }
    const int md0 = g->GetMagneticDim(f, 0);
    const int md1 = g->GetMagneticDim(f, 1);
    const int hi0 = ge0 + ((f == 0 && rank >= 1) ? 1 : 0);
    const int hi1 = ge1 + ((f == 1 && rank >= 2) ? 1 : 0);
    const int hi2 = ge2 + ((f == 2 && rank >= 3) ? 1 : 0);
    const bool all_faces = fill_all_faces || (rank == 1 && f == 0);
    const std::size_t mplane = static_cast<std::size_t>(md0) * static_cast<std::size_t>(md1);

    // Fill ghost (or all fallback) faces with `MagneticField - OldMagneticField`.
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = on_dev;
    enzo::exec::parallel_for_1d(msz, pol, [=](int idx_i) {
      const std::size_t idx = static_cast<std::size_t>(idx_i);
      const int k = static_cast<int>(idx / mplane);
      const int rem = static_cast<int>(idx - static_cast<std::size_t>(k) * mplane);
      const int j = rem / md0;
      const int i = rem - j * md0;
      const bool in_interior =
          (i >= gs0 && i <= hi0 && j >= gs1 && j <= hi1 && k >= gs2 && k <= hi2);
      if (!all_faces && in_interior) {
        return;
      }
      const Real diff = pnew[idx] - pold[idx];
      s0[idx] = diff;
      s1[idx] = diff;
    });
  }
  if (on_dev) {
    g->MarkDenseMagSlopesDeviceModified();
  } else {
    g->MarkDenseMagSlopesHostModified();
  }
}

// Mirrors staggered CT magnetic dense-output slopes `(S0_B, S1_B)` across reflecting external
// domain boundaries, negating the normal component (`f == dim`) to preserve symmetry and div(B)=0.
void mirror_grid_dense_mag_slopes_reflecting(grid *g,
                                             const boundary_type LeftFaceBoundaryCondition[],
                                             const boundary_type RightFaceBoundaryCondition[],
                                             bool on_dev) {
  if (!enzo::hydro::is_mhd_ct(HydroMethod) || !g->HasValidDenseMagSlopes()) {
    return;
  }
  const int rank = g->GetGridRank();
  const int GhostZones = NumberOfGhostZones;
  int left_off[MAX_DIMENSION] = {0, 0, 0};
  int right_off[MAX_DIMENSION] = {0, 0, 0};
  bool any_refl = false;
  for (int dim = 0; dim < rank; ++dim) {
    left_off[dim] =
        enzo::nint((g->GetGridLeftEdge(dim) - DomainLeftEdge[dim]) / g->GetCellWidth(dim, 0));
    right_off[dim] =
        enzo::nint((DomainRightEdge[dim] - g->GetGridRightEdge(dim)) / g->GetCellWidth(dim, 0));
    if ((LeftFaceBoundaryCondition[dim] == reflecting && left_off[dim] < GhostZones) ||
        (RightFaceBoundaryCondition[dim] == reflecting && right_off[dim] < GhostZones)) {
      any_refl = true;
    }
  }
  if (!any_refl) {
    return;
  }

  const int d[3] = {g->GetGridDimension(0), g->GetGridDimension(1), g->GetGridDimension(2)};
  const int s[3] = {g->GetGridStartIndex(0), g->GetGridStartIndex(1), g->GetGridStartIndex(2)};
  const int e[3] = {g->GetGridEndIndex(0), g->GetGridEndIndex(1), g->GetGridEndIndex(2)};
  enzo::exec::ExecPolicy pol;
  pol.allow_gpu = on_dev;

  for (int f = 0; f < 3; ++f) {
    Real *s0 = on_dev ? g->GetDeviceDenseMagSlope0(f) : g->GetDenseMagSlope0Host(f);
    Real *s1 = on_dev ? g->GetDeviceDenseMagSlope1(f) : g->GetDenseMagSlope1Host(f);
    if (s0 == nullptr || s1 == nullptr || g->GetMagneticSize(f) <= 0) {
      continue;
    }
    const int md0 = g->GetMagneticDim(f, 0);
    const int md1 = g->GetMagneticDim(f, 1);
    const int md2 = g->GetMagneticDim(f, 2);
    const std::size_t mplane = static_cast<std::size_t>(md0) * static_cast<std::size_t>(md1);

    // Mirror left-face staggered ghost slabs across each reflecting domain axis.
    for (int dim = 0; dim < rank; ++dim) {
      const Real sgn = (f == dim) ? Real(-1.0) : Real(1.0);
      const int md_dim = (dim == 0) ? md0 : ((dim == 1) ? md1 : md2);
      const bool is_norm = (f == dim);

      if (LeftFaceBoundaryCondition[dim] == reflecting && left_off[dim] < GhostZones) {
        const int ng = s[dim] - left_off[dim];
        if (ng > 0) {
          const int nface =
              (dim == 0) ? (ng * md1 * md2) : ((dim == 1) ? (md0 * ng * md2) : (md0 * md1 * ng));
          const int s_dim = s[dim];
          enzo::exec::parallel_for_1d(nface, pol, [=](int rem) {
            int i = 0, j = 0, k = 0;
            int si = 0, sj = 0, sk = 0;
            // Decode face-slice coordinates and map across left wall `s_dim`.
            if (dim == 0) {
              k = rem / (ng * md1);
              const int rem2 = rem - k * ng * md1;
              j = rem2 / ng;
              i = rem2 - j * ng;
              si = is_norm ? (2 * s_dim - i) : (2 * s_dim - 1 - i);
              sj = j;
              sk = k;
            } else if (dim == 1) {
              k = rem / (md0 * ng);
              const int rem2 = rem - k * md0 * ng;
              j = rem2 / md0;
              i = rem2 - j * md0;
              si = i;
              sj = is_norm ? (2 * s_dim - j) : (2 * s_dim - 1 - j);
              sk = k;
            } else {
              k = rem / (md0 * md1);
              const int rem2 = rem - k * md0 * md1;
              j = rem2 / md0;
              i = rem2 - j * md0;
              si = i;
              sj = j;
              sk = is_norm ? (2 * s_dim - k) : (2 * s_dim - 1 - k);
            }
            const int sc = (dim == 0) ? si : ((dim == 1) ? sj : sk);
            if (sc < 0 || sc >= md_dim) {
              return;
            }
            const std::size_t dst = static_cast<std::size_t>(i) +
                                    static_cast<std::size_t>(j) * static_cast<std::size_t>(md0) +
                                    static_cast<std::size_t>(k) * mplane;
            const std::size_t src = static_cast<std::size_t>(si) +
                                    static_cast<std::size_t>(sj) * static_cast<std::size_t>(md0) +
                                    static_cast<std::size_t>(sk) * mplane;
            s0[dst] = sgn * s0[src];
            s1[dst] = sgn * s1[src];
          });
        }
      }

      // Mirror right-face staggered ghost slabs across reflecting upper domain edge `e_dim`.
      if (RightFaceBoundaryCondition[dim] == reflecting && right_off[dim] < GhostZones) {
        const int ng = d[dim] - e[dim] - 1 - right_off[dim];
        if (ng > 0) {
          const int nface =
              (dim == 0) ? (ng * md1 * md2) : ((dim == 1) ? (md0 * ng * md2) : (md0 * md1 * ng));
          const int e_dim = e[dim];
          enzo::exec::parallel_for_1d(nface, pol, [=](int rem) {
            int i = 0, j = 0, k = 0;
            int si = 0, sj = 0, sk = 0;
            // Decode right-face ghost coordinates and map across upper wall.
            if (dim == 0) {
              k = rem / (ng * md1);
              const int rem2 = rem - k * ng * md1;
              j = rem2 / ng;
              const int kg = rem2 - j * ng;
              i = md0 - 1 - kg;
              si = is_norm ? (2 * (e_dim + 1) - i) : (2 * e_dim + 1 - i);
              sj = j;
              sk = k;
            } else if (dim == 1) {
              k = rem / (md0 * ng);
              const int rem2 = rem - k * md0 * ng;
              const int kg = rem2 / md0;
              i = rem2 - kg * md0;
              j = md1 - 1 - kg;
              si = i;
              sj = is_norm ? (2 * (e_dim + 1) - j) : (2 * e_dim + 1 - j);
              sk = k;
            } else {
              // Z-axis right-face staggered reflection using plane stride `md0 * md1`.
              const int kg = rem / (md0 * md1);
              const int rem2 = rem - kg * md0 * md1;
              j = rem2 / md0;
              i = rem2 - j * md0;
              k = md2 - 1 - kg;
              si = i;
              sj = j;
              sk = is_norm ? (2 * (e_dim + 1) - k) : (2 * e_dim + 1 - k);
            }
            const int sc = (dim == 0) ? si : ((dim == 1) ? sj : sk);
            if (sc < 0 || sc >= md_dim) {
              return;
            }
            const std::size_t dst = static_cast<std::size_t>(i) +
                                    static_cast<std::size_t>(j) * static_cast<std::size_t>(md0) +
                                    static_cast<std::size_t>(k) * mplane;
            const std::size_t src = static_cast<std::size_t>(si) +
                                    static_cast<std::size_t>(sj) * static_cast<std::size_t>(md0) +
                                    static_cast<std::size_t>(sk) * mplane;
            s0[dst] = sgn * s0[src];
            s1[dst] = sgn * s1[src];
          });
        }
      }
    }
  }
}

// Re-centers cell-centered `Bfield1..Bfield3` dense-output slopes `(S0, S1)` directly from
// staggered divergence-free `(S0_B, S1_B)` so cell-centered and staggered slopes agree.
void recenter_mhd_ct_dense_slopes(grid *g, bool on_dev) {
  if (!enzo::hydro::is_mhd_ct(HydroMethod) || !g->HasValidDenseOutputSlopes() ||
      !g->HasValidDenseMagSlopes()) {
    return;
  }
  const int nbf = g->ReturnNumberOfBaryonFields();
  int fb[3] = {-1, -1, -1};
  for (int f = 0; f < nbf; ++f) {
    const field_type ft = g->GetBoundaryTargetFieldType(BoundaryFieldTarget::Baryons, f);
    if (ft == Bfield1) {
      fb[0] = f;
    } else if (ft == Bfield2) {
      fb[1] = f;
    } else if (ft == Bfield3) {
      fb[2] = f;
    }
  }
  if (fb[0] < 0 || fb[1] < 0 || fb[2] < 0) {
    return;
  }
  Real *bs0 = on_dev ? g->GetDeviceDenseOutputSlope0() : g->GetDenseOutputSlope0Host();
  Real *bs1 = on_dev ? g->GetDeviceDenseOutputSlope1() : g->GetDenseOutputSlope1Host();
  const std::size_t ds_str = static_cast<std::size_t>(g->GetDenseOutputSlopeStride());
  if (bs0 == nullptr || bs1 == nullptr || ds_str == 0) {
    return;
  }
  const int rank = g->GetGridRank();
  const int d0 = g->GetGridDimension(0);
  const int d1 = g->GetGridDimension(1);
  const int d2 = g->GetGridDimension(2);
  const int gs0 = g->GetGridStartIndex(0), gs1 = g->GetGridStartIndex(1),
            gs2 = g->GetGridStartIndex(2);
  const int ge0 = g->GetGridEndIndex(0), ge1 = g->GetGridEndIndex(1), ge2 = g->GetGridEndIndex(2);
  const int ncells = d0 * d1 * d2;
  if (ncells <= 0) {
    return;
  }
  const std::size_t plane = static_cast<std::size_t>(d0) * static_cast<std::size_t>(d1);
  const bool use_4th = (MHD_CT_Method == CT_FourthOrder);

  // Project each staggered magnetic slope component onto cell centers (4th- or 2nd-order).
  enzo::exec::ExecPolicy pol;
  pol.allow_gpu = on_dev;

  for (int comp = 0; comp < 3; ++comp) {
    const Real *ms0 = on_dev ? g->GetDeviceDenseMagSlope0(comp) : g->GetDenseMagSlope0Host(comp);
    const Real *ms1 = on_dev ? g->GetDeviceDenseMagSlope1(comp) : g->GetDenseMagSlope1Host(comp);
    if (ms0 == nullptr || ms1 == nullptr) {
      continue;
    }
    const int md0 = g->GetMagneticDim(comp, 0);
    const int md1 = g->GetMagneticDim(comp, 1);
    const int gs_c = (comp == 0) ? gs0 : ((comp == 1) ? gs1 : gs2);
    const int ge_c = (comp == 0) ? ge0 : ((comp == 1) ? ge1 : ge2);
    const int d_c = (comp == 0) ? d0 : ((comp == 1) ? d1 : d2);
    const int act_c = ge_c - gs_c + 1;
    const std::size_t step =
        (comp == 0) ? std::size_t(1)
                    : ((comp == 1) ? static_cast<std::size_t>(md0)
                                   : static_cast<std::size_t>(md0) * static_cast<std::size_t>(md1));
    const std::size_t mplane = static_cast<std::size_t>(md0) * static_cast<std::size_t>(md1);
    Real *dst0 = bs0 + static_cast<std::size_t>(fb[comp]) * ds_str;
    Real *dst1 = bs1 + static_cast<std::size_t>(fb[comp]) * ds_str;

    // Evaluate cell-centered magnetic slope using Felker-Stone 4th-order or 2nd-order weights.
    enzo::exec::parallel_for_1d(ncells, pol, [=](int idx_i) {
      const std::size_t cell = static_cast<std::size_t>(idx_i);
      const int k = static_cast<int>(cell / plane);
      const int rem = static_cast<int>(cell - static_cast<std::size_t>(k) * plane);
      const int j = rem / d0;
      const int i = rem - j * d0;
      const std::size_t midx = static_cast<std::size_t>(i) +
                               static_cast<std::size_t>(j) * static_cast<std::size_t>(md0) +
                               static_cast<std::size_t>(k) * mplane;
      if (comp >= rank) {
        dst0[cell] = ms0[midx];
        dst1[cell] = ms1[midx];
        return;
      }
      const int c = (comp == 0) ? i : ((comp == 1) ? j : k);
      const bool in_int = (c >= gs_c && c <= ge_c);
      auto eval_center = [&](const Real *ms) noexcept -> Real {
        if (use_4th && in_int && act_c >= 3 && c == gs_c) {
          return (Real(9.0) * ms[midx] + Real(19.0) * ms[midx + step] -
                  Real(5.0) * ms[midx + std::size_t(2) * step] + ms[midx + std::size_t(3) * step]) *
                 Real(1.0 / 24.0);
        }
        if (use_4th && in_int && act_c >= 3 && c == ge_c) {
          return (ms[midx - std::size_t(2) * step] - Real(5.0) * ms[midx - step] +
                  Real(19.0) * ms[midx] + Real(9.0) * ms[midx + step]) *
                 Real(1.0 / 24.0);
        }
        if (use_4th && c > 0 && c < d_c - 1) {
          return (-ms[midx - step] + Real(13.0) * (ms[midx] + ms[midx + step]) -
                  ms[midx + std::size_t(2) * step]) *
                 Real(1.0 / 24.0);
        }
        return Real(0.5) * (ms[midx] + ms[midx + step]);
      };
      dst0[cell] = eval_center(ms0);
      dst1[cell] = eval_center(ms1);
    });
  }
}

// Mirrors baryon dense-output slopes `(S0, S1)` across reflecting external domain boundaries,
// negating normal velocity (`Velocity1 + dim`) and magnetic (`Bfield1 + dim`) components.
void mirror_grid_dense_slopes_reflecting(grid *g, const boundary_type LeftFaceBoundaryCondition[],
                                         const boundary_type RightFaceBoundaryCondition[],
                                         bool on_dev) {
  const int nbf = g->ReturnNumberOfBaryonFields();
  if (nbf <= 0 || !g->HasValidDenseOutputSlopes()) {
    return;
  }
  const int rank = g->GetGridRank();
  const int GhostZones = NumberOfGhostZones;
  int left_off[MAX_DIMENSION] = {0, 0, 0};
  int right_off[MAX_DIMENSION] = {0, 0, 0};
  bool any_refl = false;
  for (int dim = 0; dim < rank; ++dim) {
    left_off[dim] =
        enzo::nint((g->GetGridLeftEdge(dim) - DomainLeftEdge[dim]) / g->GetCellWidth(dim, 0));
    right_off[dim] =
        enzo::nint((DomainRightEdge[dim] - g->GetGridRightEdge(dim)) / g->GetCellWidth(dim, 0));
    if ((LeftFaceBoundaryCondition[dim] == reflecting && left_off[dim] < GhostZones) ||
        (RightFaceBoundaryCondition[dim] == reflecting && right_off[dim] < GhostZones)) {
      any_refl = true;
    }
  }
  if (!any_refl) {
    return;
  }

  // Resolve dense-output slope slabs and axis dimensions before per-axis reflection sweeps.
  Real *s0 = on_dev ? g->GetDeviceDenseOutputSlope0() : g->GetDenseOutputSlope0Host();
  Real *s1 = on_dev ? g->GetDeviceDenseOutputSlope1() : g->GetDenseOutputSlope1Host();
  const std::size_t ds_str = static_cast<std::size_t>(g->GetDenseOutputSlopeStride());
  if (s0 == nullptr || s1 == nullptr || ds_str == 0) {
    return;
  }

  const int d0 = g->GetGridDimension(0);
  const int d1 = g->GetGridDimension(1);
  const int d2 = g->GetGridDimension(2);
  const int s_idx[3] = {g->GetGridStartIndex(0), g->GetGridStartIndex(1), g->GetGridStartIndex(2)};
  const int e_idx[3] = {g->GetGridEndIndex(0), g->GetGridEndIndex(1), g->GetGridEndIndex(2)};
  const int d_arr[3] = {d0, d1, d2};
  enzo::exec::ExecPolicy pol;
  pol.allow_gpu = on_dev;

  for (int dim = 0; dim < rank; ++dim) {
    // Identify normal velocity/magnetic field slots and RaySegments exclusion mask.
    const field_type norm_vel = static_cast<field_type>(Velocity1 + dim);
    const field_type norm_bf = static_cast<field_type>(Bfield1 + dim);
    int vel_f = -1;
    int bf_f = -1;
    std::uint64_t ray_mask0 = 0u;
    std::uint64_t ray_mask1 = 0u;
    for (int f = 0; f < nbf && f < 128; ++f) {
      const field_type ft = g->GetBoundaryTargetFieldType(BoundaryFieldTarget::Baryons, f);
      if (ft == RaySegments) {
        if (f < 64) {
          ray_mask0 |= (std::uint64_t(1) << static_cast<unsigned>(f));
        } else {
          ray_mask1 |= (std::uint64_t(1) << static_cast<unsigned>(f - 64));
        }
      } else if (ft == norm_vel) {
        vel_f = f;
      } else if (ft == norm_bf) {
        bf_f = f;
      }
    }

    // Mirror left-face ghost cells across `s_idx[dim]` with sign flip on normal components.
    if (LeftFaceBoundaryCondition[dim] == reflecting && left_off[dim] < GhostZones) {
      const int ng = s_idx[dim] - left_off[dim];
      if (ng > 0) {
        const int nface =
            (dim == 0) ? (ng * d1 * d2) : ((dim == 1) ? (d0 * ng * d2) : (d0 * d1 * ng));
        const int total = nface * nbf;
        const int s_d = s_idx[dim];
        enzo::exec::parallel_for_1d(total, pol, [=](int idx) {
          const int f = idx / nface;
          const bool is_ray =
              (f < 64)
                  ? (((ray_mask0 >> static_cast<unsigned>(f)) & std::uint64_t(1)) != 0u)
                  : ((f < 128) &&
                     (((ray_mask1 >> static_cast<unsigned>(f - 64)) & std::uint64_t(1)) != 0u));
          if (is_ray) {
            return;
          }
          const Real sgn = (f == vel_f || f == bf_f) ? Real(-1.0) : Real(1.0);
          const int rem = idx - f * nface;
          const std::size_t fbase = static_cast<std::size_t>(f) * ds_str;
          std::size_t dst = 0u;
          std::size_t src = 0u;
          // Map left-face ghost cell `(i, j, k)` to its mirrored interior source cell.
          if (dim == 0) {
            const int k = rem / (ng * d1);
            const int rem2 = rem - k * ng * d1;
            const int j = rem2 / ng;
            const int i = rem2 - j * ng;
            const int si = 2 * s_d - 1 - i;
            if (si < 0 || si >= d0) {
              return;
            }
            dst = fbase + static_cast<std::size_t>(i) +
                  static_cast<std::size_t>(j) * static_cast<std::size_t>(d0) +
                  static_cast<std::size_t>(k) * static_cast<std::size_t>(d0 * d1);
            src = fbase + static_cast<std::size_t>(si) +
                  static_cast<std::size_t>(j) * static_cast<std::size_t>(d0) +
                  static_cast<std::size_t>(k) * static_cast<std::size_t>(d0 * d1);
          } else if (dim == 1) {
            const int k = rem / (d0 * ng);
            const int rem2 = rem - k * d0 * ng;
            const int j = rem2 / d0;
            const int i = rem2 - j * d0;
            const int sj = 2 * s_d - 1 - j;
            if (sj < 0 || sj >= d1) {
              return;
            }
            dst = fbase + static_cast<std::size_t>(i) +
                  static_cast<std::size_t>(j) * static_cast<std::size_t>(d0) +
                  static_cast<std::size_t>(k) * static_cast<std::size_t>(d0 * d1);
            src = fbase + static_cast<std::size_t>(i) +
                  static_cast<std::size_t>(sj) * static_cast<std::size_t>(d0) +
                  static_cast<std::size_t>(k) * static_cast<std::size_t>(d0 * d1);
          } else {
            // Z-axis left-face reflection using plane stride `d0 * d1`.
            const int k = rem / (d0 * d1);
            const int rem2 = rem - k * d0 * d1;
            const int j = rem2 / d0;
            const int i = rem2 - j * d0;
            const int sk = 2 * s_d - 1 - k;
            if (sk < 0 || sk >= d2) {
              return;
            }
            dst = fbase + static_cast<std::size_t>(i) +
                  static_cast<std::size_t>(j) * static_cast<std::size_t>(d0) +
                  static_cast<std::size_t>(k) * static_cast<std::size_t>(d0 * d1);
            src = fbase + static_cast<std::size_t>(i) +
                  static_cast<std::size_t>(j) * static_cast<std::size_t>(d0) +
                  static_cast<std::size_t>(sk) * static_cast<std::size_t>(d0 * d1);
          }
          s0[dst] = sgn * s0[src];
          s1[dst] = sgn * s1[src];
        });
      }
    }

    // Mirror right-face ghost cells across `e_idx[dim]` with sign flip on normal components.
    if (RightFaceBoundaryCondition[dim] == reflecting && right_off[dim] < GhostZones) {
      const int ng = d_arr[dim] - e_idx[dim] - 1 - right_off[dim];
      if (ng > 0) {
        const int nface =
            (dim == 0) ? (ng * d1 * d2) : ((dim == 1) ? (d0 * ng * d2) : (d0 * d1 * ng));
        const int total = nface * nbf;
        const int e_d = e_idx[dim];
        enzo::exec::parallel_for_1d(total, pol, [=](int idx) {
          const int f = idx / nface;
          const bool is_ray =
              (f < 64)
                  ? (((ray_mask0 >> static_cast<unsigned>(f)) & std::uint64_t(1)) != 0u)
                  : ((f < 128) &&
                     (((ray_mask1 >> static_cast<unsigned>(f - 64)) & std::uint64_t(1)) != 0u));
          if (is_ray) {
            return;
          }
          const Real sgn = (f == vel_f || f == bf_f) ? Real(-1.0) : Real(1.0);
          const int rem = idx - f * nface;
          const std::size_t fbase = static_cast<std::size_t>(f) * ds_str;
          std::size_t dst = 0u;
          std::size_t src = 0u;
          // Map right-face ghost cell `(i, j, k)` to its mirrored interior source cell.
          if (dim == 0) {
            const int k = rem / (ng * d1);
            const int rem2 = rem - k * ng * d1;
            const int j = rem2 / ng;
            const int kg = rem2 - j * ng;
            const int i = d0 - 1 - kg;
            const int si = 2 * e_d + 1 - i;
            if (si < 0 || si >= d0) {
              return;
            }
            dst = fbase + static_cast<std::size_t>(i) +
                  static_cast<std::size_t>(j) * static_cast<std::size_t>(d0) +
                  static_cast<std::size_t>(k) * static_cast<std::size_t>(d0 * d1);
            src = fbase + static_cast<std::size_t>(si) +
                  static_cast<std::size_t>(j) * static_cast<std::size_t>(d0) +
                  static_cast<std::size_t>(k) * static_cast<std::size_t>(d0 * d1);
          } else if (dim == 1) {
            const int k = rem / (d0 * ng);
            const int rem2 = rem - k * d0 * ng;
            const int kg = rem2 / d0;
            const int i = rem2 - kg * d0;
            const int j = d1 - 1 - kg;
            const int sj = 2 * e_d + 1 - j;
            if (sj < 0 || sj >= d1) {
              return;
            }
            dst = fbase + static_cast<std::size_t>(i) +
                  static_cast<std::size_t>(j) * static_cast<std::size_t>(d0) +
                  static_cast<std::size_t>(k) * static_cast<std::size_t>(d0 * d1);
            src = fbase + static_cast<std::size_t>(i) +
                  static_cast<std::size_t>(sj) * static_cast<std::size_t>(d0) +
                  static_cast<std::size_t>(k) * static_cast<std::size_t>(d0 * d1);
          } else {
            // Z-axis right-face reflection using plane stride `d0 * d1`.
            const int kg = rem / (d0 * d1);
            const int rem2 = rem - kg * d0 * d1;
            const int j = rem2 / d0;
            const int i = rem2 - j * d0;
            const int k = d2 - 1 - kg;
            const int sk = 2 * e_d + 1 - k;
            if (sk < 0 || sk >= d2) {
              return;
            }
            dst = fbase + static_cast<std::size_t>(i) +
                  static_cast<std::size_t>(j) * static_cast<std::size_t>(d0) +
                  static_cast<std::size_t>(k) * static_cast<std::size_t>(d0 * d1);
            src = fbase + static_cast<std::size_t>(i) +
                  static_cast<std::size_t>(j) * static_cast<std::size_t>(d0) +
                  static_cast<std::size_t>(sk) * static_cast<std::size_t>(d0 * d1);
          }
          s0[dst] = sgn * s0[src];
          s1[dst] = sgn * s1[src];
        });
      }
    }
  }
}

}  // namespace

// Populates ghost zones of parent dense-output slope slabs `(S0, S1)` (and staggered CT
// magnetic slopes `(S0_B, S1_B)` when MHD-CT is active) across sibling, periodic, and reflecting
// boundaries using rank-symmetric coalesced MPI transfers. Outer non-periodic non-reflecting
// ghosts and fallback grids default to `New - Old`.
// Entered unconditionally by all MPI ranks even when a rank owns 0 grids on `level`.
int ExchangeLevelDenseOutputSlopes(HierarchyEntry *Grids[], int NumberOfGrids,
                                   SiblingGridList SiblingList[], TopGridData *MetaData,
                                   int level) {
  if (NumberOfGrids <= 0 || Grids == nullptr || SiblingList == nullptr || MetaData == nullptr) {
    return SUCCESS;
  }
  const bool on_dev = enzo::target::gpu_active();
  const bool is_ct = enzo::hydro::is_mhd_ct(HydroMethod);

  // Step 1: Ensure every local grid has initialized dense-output slope slabs and ghost defaults.
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    grid *g = Grids[g1]->GridData;
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber ||
        g->ReturnNumberOfBaryonFields() == 0) {
      continue;
    }
    const bool was_valid = g->HasValidDenseOutputSlopes();
    const bool was_mag_valid = is_ct && g->HasValidDenseMagSlopes();
    if (!was_valid || (is_ct && !was_mag_valid)) {
      g->AllocateDenseOutputSlopes(on_dev, /*zero_init=*/false);
    }
    init_grid_dense_slope_boundaries(g, /*fill_all_cells=*/!was_valid, on_dev);
    if (is_ct) {
      init_grid_dense_mag_slope_boundaries(g, /*fill_all_faces=*/!was_mag_valid, on_dev);
    }
  }

  // Step 2: Discover sibling + periodic overlaps and emit paired `(S0, S1)` (and staggered CT)
  // halo copy blocks.
  const int nranks = std::max(1, NumberOfProcessors);
  std::vector<HaloCopyBlock> local_blocks;
  std::vector<std::vector<HaloCopyBlock>> send_by_peer(static_cast<std::size_t>(nranks));
  std::vector<std::vector<HaloCopyBlock>> recv_by_peer(static_cast<std::size_t>(nranks));

  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    grid *dst = Grids[g1]->GridData;
    const int dst_proc = dst->ReturnProcessorNumber();
    const bool dst_local = (dst_proc == MyProcessorNumber);
    const int nsib = SiblingList[g1].NumberOfSiblings;
    for (int g2 = 0; g2 < nsib; ++g2) {
      grid *src = SiblingList[g1].GridList[g2];
      const int src_proc = src->ReturnProcessorNumber();
      const bool src_local = (src_proc == MyProcessorNumber);
      if (!dst_local && !src_local) {
        continue;
      }
      enumerate_periodic_overlaps(
          dst, src, MetaData->LeftFaceBoundaryCondition, MetaData->RightFaceBoundaryCondition,
          BoundaryFieldTarget::Baryons, [&](const HaloCopyBlock &base_blk) {
            auto push_pair = [&](const HaloCopyBlock &b0, const HaloCopyBlock &b1) {
              if (dst_local && src_local) {
                if (b0.src_slab != nullptr && b0.dst_slab != nullptr) {
                  local_blocks.push_back(b0);
                }
                if (b1.src_slab != nullptr && b1.dst_slab != nullptr) {
                  local_blocks.push_back(b1);
                }
              } else if (src_local) {
                send_by_peer[static_cast<std::size_t>(dst_proc)].push_back(b0);
                send_by_peer[static_cast<std::size_t>(dst_proc)].push_back(b1);
              } else if (dst_local) {
                recv_by_peer[static_cast<std::size_t>(src_proc)].push_back(b0);
                recv_by_peer[static_cast<std::size_t>(src_proc)].push_back(b1);
              }
            };

            // Emit baryon (S0, S1) halo copy pair for this overlap box.
            HaloCopyBlock b0 = base_blk;
            HaloCopyBlock b1 = base_blk;
            if (src_local) {
              b0.src_slab =
                  on_dev ? src->GetDeviceDenseOutputSlope0() : src->GetDenseOutputSlope0Host();
              b1.src_slab =
                  on_dev ? src->GetDeviceDenseOutputSlope1() : src->GetDenseOutputSlope1Host();
              b0.src_stride = src->GetDenseOutputSlopeStride();
              b1.src_stride = src->GetDenseOutputSlopeStride();
            }
            if (dst_local) {
              b0.dst_slab =
                  on_dev ? dst->GetDeviceDenseOutputSlope0() : dst->GetDenseOutputSlope0Host();
              b1.dst_slab =
                  on_dev ? dst->GetDeviceDenseOutputSlope1() : dst->GetDenseOutputSlope1Host();
              b0.dst_stride = dst->GetDenseOutputSlopeStride();
              b1.dst_stride = dst->GetDenseOutputSlopeStride();
            }
            push_pair(b0, b1);

            // Emit staggered MHD-CT magnetic slope pairs `(S0_B[0..2], S1_B[0..2])`.
            if (is_ct) {
              for (int mf = 0; mf < 3; ++mf) {
                HaloCopyBlock mb0 = base_blk;
                mb0.num_fields = 1;
                mb0.src_dim0 = src->GetGridDimension(0) + ((mf == 0) ? 1 : 0);
                mb0.src_dim1 = src->GetGridDimension(1) + ((mf == 1) ? 1 : 0);
                mb0.dst_dim0 = dst->GetGridDimension(0) + ((mf == 0) ? 1 : 0);
                mb0.dst_dim1 = dst->GetGridDimension(1) + ((mf == 1) ? 1 : 0);
                mb0.dim0 = base_blk.dim0 + ((mf == 0) ? 1 : 0);
                mb0.dim1 = base_blk.dim1 + ((mf == 1) ? 1 : 0);
                mb0.dim2 = base_blk.dim2 + ((mf == 2) ? 1 : 0);
                mb0.total_elems = static_cast<std::size_t>(mb0.dim0) *
                                  static_cast<std::size_t>(mb0.dim1) *
                                  static_cast<std::size_t>(mb0.dim2);
                HaloCopyBlock mb1 = mb0;
                if (src_local) {
                  mb0.src_slab =
                      on_dev ? src->GetDeviceDenseMagSlope0(mf) : src->GetDenseMagSlope0Host(mf);
                  mb1.src_slab =
                      on_dev ? src->GetDeviceDenseMagSlope1(mf) : src->GetDenseMagSlope1Host(mf);
                  mb0.src_stride = src->GetMagneticSize(mf);
                  mb1.src_stride = src->GetMagneticSize(mf);
                }
                if (dst_local) {
                  mb0.dst_slab =
                      on_dev ? dst->GetDeviceDenseMagSlope0(mf) : dst->GetDenseMagSlope0Host(mf);
                  mb1.dst_slab =
                      on_dev ? dst->GetDeviceDenseMagSlope1(mf) : dst->GetDenseMagSlope1Host(mf);
                  mb0.dst_stride = dst->GetMagneticSize(mf);
                  mb1.dst_stride = dst->GetMagneticSize(mf);
                }
                push_pair(mb0, mb1);
              }
            }
          });
    }
  }

  // Step 3: Execute coalesced MPI exchange (when multi-rank) and local D2D/host copies.
#ifdef USE_MPI
  std::vector<HaloCopyBlock> send_blocks;
  std::vector<HaloCopyBlock> recv_blocks;
  struct PeerRange {
    int peer;
    std::size_t off;
    std::size_t cnt;
  };
  std::vector<PeerRange> send_ranges;
  std::vector<PeerRange> recv_ranges;
  std::size_t total_send = 0;
  std::size_t total_recv = 0;
  for (int p = 0; p < nranks; ++p) {
    const auto pu = static_cast<std::size_t>(p);
    if (!send_by_peer[pu].empty()) {
      const std::size_t off = total_send;
      for (auto &blk : send_by_peer[pu]) {
        blk.buf_offset = total_send;
        total_send += blk.total_elems;
        send_blocks.push_back(blk);
      }
      send_ranges.push_back({p, off, total_send - off});
    }
    if (!recv_by_peer[pu].empty()) {
      const std::size_t off = total_recv;
      for (auto &blk : recv_by_peer[pu]) {
        blk.buf_offset = total_recv;
        total_recv += blk.total_elems;
        recv_blocks.push_back(blk);
      }
      recv_ranges.push_back({p, off, total_recv - off});
    }
  }

  // Post receives, pack and send outgoing slope slabs, and overlap rank-local halo copies.
  std::vector<MPI_Request> reqs;
  enzo::mpi::SendRecvSlabPair<Real> send_slab(total_send, on_dev);
  enzo::mpi::SendRecvSlabPair<Real> recv_slab(total_recv, on_dev);
  const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
  constexpr int kTag = enzo::mpi::Tag::kCoalescedHalo;
  for (const auto &rr : recv_ranges) {
    enzo::mpi::irecv_large(recv_slab.mpi_ptr() + rr.off, rr.cnt, mpi_real, rr.peer, kTag,
                           MPI_COMM_WORLD, reqs);
  }
  if (!send_blocks.empty()) {
    PackHaloBlocks(send_blocks.data(), static_cast<int>(send_blocks.size()),
                   on_dev ? send_slab.device_ptr() : send_slab.mpi_ptr(), on_dev);
    if (on_dev) {
      send_slab.sync_d2h(level, enzo::target::FieldGroupIndex::kOldBaryons);
    }
    for (const auto &sr : send_ranges) {
      enzo::mpi::isend_large(send_slab.mpi_ptr() + sr.off, sr.cnt, mpi_real, sr.peer, kTag,
                             MPI_COMM_WORLD, reqs);
    }
  }
#endif

  if (!local_blocks.empty()) {
    ExecuteLocalHaloCopies(local_blocks.data(), static_cast<int>(local_blocks.size()), on_dev);
  }

  // Complete MPI receives, unpack incoming slope slabs, and mark local slopes modified.
#ifdef USE_MPI
  if (!reqs.empty()) {
    MPI_Waitall(static_cast<int>(reqs.size()), reqs.data(), MPI_STATUSES_IGNORE);
  }
  if (!recv_blocks.empty()) {
    if (on_dev) {
      recv_slab.sync_h2d(level, enzo::target::FieldGroupIndex::kOldBaryons);
    }
    UnpackHaloBlocks(recv_blocks.data(), static_cast<int>(recv_blocks.size()),
                     on_dev ? recv_slab.device_ptr() : recv_slab.mpi_ptr(), on_dev);
  }
#endif

  // Step 4: Mirror reflecting external boundaries, re-center MHD-CT cell slopes, and mark dirty.
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    grid *g = Grids[g1]->GridData;
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber ||
        !g->HasValidDenseOutputSlopes()) {
      continue;
    }
    if (is_ct && g->HasValidDenseMagSlopes()) {
      mirror_grid_dense_mag_slopes_reflecting(g, MetaData->LeftFaceBoundaryCondition,
                                              MetaData->RightFaceBoundaryCondition, on_dev);
      recenter_mhd_ct_dense_slopes(g, on_dev);
    }
    mirror_grid_dense_slopes_reflecting(g, MetaData->LeftFaceBoundaryCondition,
                                        MetaData->RightFaceBoundaryCondition, on_dev);
    if (on_dev) {
      g->MarkDenseOutputSlopesDeviceModified();
      if (is_ct && g->HasValidDenseMagSlopes()) {
        g->MarkDenseMagSlopesDeviceModified();
      }
    } else {
      g->MarkDenseOutputSlopesHostModified();
      if (is_ct && g->HasValidDenseMagSlopes()) {
        g->MarkDenseMagSlopesHostModified();
      }
    }
  }
  return SUCCESS;
}

}  // namespace enzo::amr

namespace enzo::graph {

bool get_cached_sib_halo_level(int level, int num_grids, const grid *first_grid,
                               bool accel_target, SibHaloCacheSnap &out) noexcept {
  out = SibHaloCacheSnap{};
#if !defined(_OPENMP) || !defined(ENZO_OMP_OFFLOAD) || !defined(ENZO_GPU_GRAPHS)
  (void)level;
  (void)num_grids;
  (void)first_grid;
  (void)accel_target;
  return false;
#else
  if (level < 0 || num_grids <= 0 || first_grid == nullptr) {
    return false;
  }
  const int dev = enzo::target::target_device();
  const std::uint64_t cur_gen = enzo::device_pool::level_epoch_cache_generation(level);
  const std::uint64_t cur_sib_ep = GetLevelSiblingEpoch(level);
  const std::uint64_t fg_id = first_grid->GetGridInstanceID();
  const enzo::amr::BoundaryFieldTarget tgt = accel_target
                                                 ? enzo::amr::BoundaryFieldTarget::Acceleration
                                                 : enzo::amr::BoundaryFieldTarget::Baryons;
  const int active_slots = enzo::device_pool::vram_cache_max_slots(enzo::amr::kSibHaloCacheSlots);
  for (int si = 0; si < active_slots; ++si) {
    const auto &c = enzo::amr::g_sib_halo_cache[si];
    if (c.valid && c.dev == dev && c.cache_gen == cur_gen && c.sib_epoch == cur_sib_ep &&
        c.level == level && c.ngrids == num_grids && c.target == tgt &&
        c.first_grid == first_grid && c.first_grid_id == fg_id) {
      out.valid = true;
      out.d_blocks = c.d_blocks;
      out.d_toffs = c.d_toffs;
      out.nblk = static_cast<std::int32_t>(c.nblk);
      out.total_tiles = c.total_tiles;
      return true;
    }
  }
  return false;
#endif
}

}  // namespace enzo::graph
