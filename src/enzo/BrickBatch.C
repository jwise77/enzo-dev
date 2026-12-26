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
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "FastSiblingLocator.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "BrickBatch.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiNeighborhood.h"

namespace enzo::amr {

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

void BrickBatch::build_from_grids(grid *const *grids, int num_grids, std::uint32_t read_mask,
                                  std::uint32_t write_mask, enzo::target::AccessMode write_mode,
                                  BrickShape shape, bool allow_gpu, bool include_ghosts) {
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

    const int patch_id = static_cast<int>(patches.size());
    patches.push_back(pd);

    const int k_start = include_ghosts ? int(0) : pd.start[2];
    const int k_end = include_ghosts ? (pd.dims[2] - 1) : pd.end[2];
    const int j_start = include_ghosts ? int(0) : pd.start[1];
    const int j_end = include_ghosts ? (pd.dims[1] - 1) : pd.end[1];
    const int i_start = include_ghosts ? int(0) : pd.start[0];
    const int i_end = include_ghosts ? (pd.dims[0] - 1) : pd.end[0];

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

bool compute_sibling_halo_block(grid *dst, grid *src, const FLOAT EdgeOffset[MAX_DIMENSION],
                                BoundaryFieldTarget target, HaloCopyBlock &out) {
  const int rank = dst->GetGridRank();
  const int nbf = dst->GetBoundaryTargetNumFields(target);
  if (nbf <= 0) {
    return false;
  }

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

enum class HaloTransferMode { kPack, kUnpack, kLocalD2D };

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
    blk_pack.upload(0, enzo::target::FieldGroupIndex::kCount);
    const HaloCopyBlock *d_blocks = blk_pack.device_ptr(s_blocks);
    const std::int32_t *d_toffs = blk_pack.device_ptr(s_toffs);
    if constexpr (Mode == HaloTransferMode::kLocalD2D) {
      enzo::batch::for_each_tile_offsets_batch<256>(
          d_toffs, nblk, h_toffs.back(),
          [d_blocks](std::int32_t b, std::int32_t elem_i32) noexcept {
            const HaloCopyBlock blk = d_blocks[b];
            const std::uint32_t d0 = static_cast<std::uint32_t>(blk.dim0);
            const std::uint32_t plane = d0 * static_cast<std::uint32_t>(blk.dim1);
            const std::uint32_t reg_sz = plane * static_cast<std::uint32_t>(blk.dim2);
            const std::uint32_t total = reg_sz * static_cast<std::uint32_t>(blk.num_fields);
            const std::uint32_t elem = static_cast<std::uint32_t>(elem_i32);
            if (elem >= total) {
              return;
            }
            const std::uint32_t f = elem / reg_sz;
            const std::uint32_t cell = elem - f * reg_sz;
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
            const std::size_t sstride = static_cast<std::size_t>(blk.src_stride);
            const std::size_t dstride = static_cast<std::size_t>(blk.dst_stride);
            blk.dst_slab[static_cast<std::size_t>(f) * dstride + dcell] =
                blk.src_slab[static_cast<std::size_t>(f) * sstride + scell];
          });
    } else {
      Real *sbuf = super_buf_ptr;
      enzo::batch::for_each_tile_offsets_batch<256>(
          d_toffs, nblk, h_toffs.back(),
          [d_blocks, sbuf](std::int32_t b, std::int32_t elem_i32) noexcept {
            const HaloCopyBlock blk = d_blocks[b];
            const std::uint32_t d0 = static_cast<std::uint32_t>(blk.dim0);
            const std::uint32_t plane = d0 * static_cast<std::uint32_t>(blk.dim1);
            const std::uint32_t reg_sz = plane * static_cast<std::uint32_t>(blk.dim2);
            const std::uint32_t total = reg_sz * static_cast<std::uint32_t>(blk.num_fields);
            const std::uint32_t elem = static_cast<std::uint32_t>(elem_i32);
            if (elem >= total) {
              return;
            }
            const std::uint32_t f = elem / reg_sz;
            const std::uint32_t cell = elem - f * reg_sz;
            std::uint32_t i = 0;
            std::uint32_t j = 0;
            std::uint32_t k = 0;
            enzo::geo::unflatten_3d_plane(cell, d0, plane, i, j, k);
            if constexpr (Mode == HaloTransferMode::kPack) {
              const std::size_t scell = enzo::geo::grid_offset_3d(
                  static_cast<int>(i) + blk.src_start0, static_cast<int>(j) + blk.src_start1,
                  static_cast<int>(k) + blk.src_start2, blk.src_dim0, blk.src_dim1);
              const std::size_t sstride = static_cast<std::size_t>(blk.src_stride);
              sbuf[blk.buf_offset + static_cast<std::size_t>(elem)] =
                  blk.src_slab[static_cast<std::size_t>(f) * sstride + scell];
            } else {
              const std::size_t dcell = enzo::geo::grid_offset_3d(
                  static_cast<int>(i) + blk.dst_start0, static_cast<int>(j) + blk.dst_start1,
                  static_cast<int>(k) + blk.dst_start2, blk.dst_dim0, blk.dst_dim1);
              const std::size_t dstride = static_cast<std::size_t>(blk.dst_stride);
              blk.dst_slab[static_cast<std::size_t>(f) * dstride + dcell] =
                  sbuf[blk.buf_offset + static_cast<std::size_t>(elem)];
            }
          });
    }
    return;
  }
#endif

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
#endif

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
    recv_blocks.clear();
    requests.clear();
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

void SiblingHaloSession::release() noexcept {
  if (impl_ != nullptr) {
    auto *p = static_cast<SiblingHaloSessionImpl *>(impl_);
    p->release();
    delete p;
    impl_ = nullptr;
  }
}

bool SiblingHaloSession::has_inflight_mpi() const noexcept {
#ifdef USE_MPI
  if (impl_ != nullptr) {
    const auto *p = static_cast<const SiblingHaloSessionImpl *>(impl_);
    return p->active && !p->requests.empty();
  }
#endif
  return false;
}

int SiblingHaloSession::begin(HierarchyEntry *Grids[], int StartGrid, int EndGrid,
                              SiblingGridList SiblingList[], TopGridData *MetaData, int level,
                              [[maybe_unused]] bool async_local_d2d, BoundaryFieldTarget target) {
  release();
  auto *st = new SiblingHaloSessionImpl();
  impl_ = st;
  st->active = true;
  st->on_dev = enzo::target::gpu_active();
  st->level = level;

  const bool on_dev = st->on_dev;
  const bool accel_mode = is_accel_target(target);
  const std::uint32_t fg_mask = accel_mode ? enzo::target::kAccel : enzo::target::kBaryons;
  st->xfer_grp =
      accel_mode ? enzo::target::FieldGroupIndex::kAccel : enzo::target::FieldGroupIndex::kBaryons;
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
    if (nranks > 1) {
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

      if (total_send_elems > 0 || total_recv_elems > 0) {
        st->send_slab = enzo::mpi::SendRecvSlabPair<Real>(total_send_elems, true);
        st->recv_slab = enzo::mpi::SendRecvSlabPair<Real>(total_recv_elems, true);

        const bool use_direct_p2p = (nranks <= 4);
        if (use_direct_p2p) {
          st->requests.reserve(send_spans.size() + recv_spans.size());
          for (const PeerSpan &rs : recv_spans) {
            enzo::mpi::irecv_large(st->recv_slab.mpi_ptr() + rs.offset, rs.count, mpi_real, rs.peer,
                                   kCoalescedHaloTag, MPI_COMM_WORLD, st->requests);
          }
        }

        if (!send_blocks.empty()) {
          PackHaloBlocks(send_blocks.data(), static_cast<int>(send_blocks.size()),
                         st->send_slab.device_ptr(), true);
          st->send_slab.sync_d2h(level, st->xfer_grp);
        }

        if (use_direct_p2p) {
          for (const PeerSpan &ss : send_spans) {
            enzo::mpi::isend_large(st->send_slab.mpi_ptr() + ss.offset, ss.count, mpi_real, ss.peer,
                                   kCoalescedHaloTag, MPI_COMM_WORLD, st->requests);
          }
        } else {
          const auto slot_kind = accel_mode ? enzo::mpi::NeighborhoodSlot::kSiblingHaloAccel
                                            : enzo::mpi::NeighborhoodSlot::kSiblingHaloBaryon;
          const int key_nfields =
              (StartGrid < EndGrid && Grids[StartGrid] != NULL &&
               Grids[StartGrid]->GridData != NULL)
                  ? Grids[StartGrid]->GridData->GetBoundaryTargetNumFields(target)
                  : 0;
          const int key_gz = (StartGrid < EndGrid && Grids[StartGrid] != NULL &&
                              Grids[StartGrid]->GridData != NULL)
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
    st->send_slab = enzo::mpi::SendRecvSlabPair<Real>(total_send_elems, on_dev);
    st->recv_slab = enzo::mpi::SendRecvSlabPair<Real>(total_recv_elems, on_dev);
  }

  if (!on_dev) {
    // Post non-blocking P2P receives before packing so inbound messages match immediately
    // with zero collective/neighborhood overhead on empty ranks.
    st->requests.reserve(send_spans.size() + recv_spans.size());
    for (const PeerSpan &rs : recv_spans) {
      enzo::mpi::irecv_large(st->recv_slab.mpi_ptr() + rs.offset, rs.count, mpi_real, rs.peer,
                             kCoalescedHaloTag, MPI_COMM_WORLD, st->requests);
    }
    if (!send_blocks.empty()) {
      PackHaloBlocks(send_blocks.data(), static_cast<int>(send_blocks.size()),
                     st->send_slab.device_ptr(), false);
    }
    for (const PeerSpan &ss : send_spans) {
      enzo::mpi::isend_large(st->send_slab.mpi_ptr() + ss.offset, ss.count, mpi_real, ss.peer,
                             kCoalescedHaloTag, MPI_COMM_WORLD, st->requests);
    }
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
  if (!st->requests.empty()) {
    MPI_Waitall(static_cast<int>(st->requests.size()), st->requests.data(), MPI_STATUSES_IGNORE);
    st->requests.clear();
  }
  if (!st->recv_blocks.empty()) {
    st->recv_slab.sync_h2d(0, st->xfer_grp);
    UnpackHaloBlocks(st->recv_blocks.data(), static_cast<int>(st->recv_blocks.size()),
                     st->recv_slab.device_ptr(), st->on_dev);
  }
#endif

  release();
  return SUCCESS;
}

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

}  // namespace enzo::amr
