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
#include "EnzoDevicePool.h"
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
  num_patches_ = static_cast<Eint>(patches.size());
  num_bricks_ = static_cast<Eint>(bricks.size());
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

void BrickBatch::build_from_grids(grid *const *grids, Eint num_grids, std::uint32_t read_mask,
                                  std::uint32_t write_mask, enzo::target::AccessMode write_mode,
                                  BrickShape shape, bool allow_gpu, bool include_ghosts) {
  const bool use_dev = allow_gpu && enzo::target::gpu_active();
  const Eint bx = enzo::max(shape.bx, Eint(1));
  const Eint by = enzo::max(shape.by, Eint(1));
  const Eint bz = enzo::max(shape.bz, Eint(1));

  std::vector<PatchDescriptor> patches;
  std::vector<enzo::exec::BrickDescriptor> bricks;
  patches.reserve(static_cast<std::size_t>(enzo::max(num_grids, Eint(0))));
  Eint tot_cells = 0;
  Eint max_bc = 0;

  for (Eint gidx = 0; gidx < num_grids; ++gidx) {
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

    for (Eint d = 0; d < 3; ++d) {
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
      Eint d_num = 0, ge_num = 0, v1_num = 0, v2_num = 0, v3_num = 0, te_num = 0;
      Eint b1_num = 0, b2_num = 0, b3_num = 0, phi_num = 0;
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
        Eint cr_num = 0;
        if (g->IdentifyPhysicalQuantities(d_num, ge_num, v1_num, v2_num, v3_num, te_num, cr_num) ==
            SUCCESS) {
          pd.fields.cr = cr_num;
        }
      }
      if (MultiSpecies > 1) {
        Eint de = 0, hi = 0, hii = 0, hei = 0, heii = 0, heiii = 0;
        Eint hm = 0, h2i = 0, h2ii = 0, di = 0, dii = 0, hdi = 0;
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

    const Eint patch_id = static_cast<Eint>(patches.size());
    patches.push_back(pd);

    const Eint k_start = include_ghosts ? Eint(0) : pd.start[2];
    const Eint k_end = include_ghosts ? (pd.dims[2] - 1) : pd.end[2];
    const Eint j_start = include_ghosts ? Eint(0) : pd.start[1];
    const Eint j_end = include_ghosts ? (pd.dims[1] - 1) : pd.end[1];
    const Eint i_start = include_ghosts ? Eint(0) : pd.start[0];
    const Eint i_end = include_ghosts ? (pd.dims[0] - 1) : pd.end[0];

    for (Eint k0 = k_start; k0 <= k_end; k0 += bz) {
      const Eint nk = enzo::min(bz, k_end - k0 + 1);
      for (Eint j0 = j_start; j0 <= j_end; j0 += by) {
        const Eint nj = enzo::min(by, j_end - j0 + 1);
        for (Eint i0 = i_start; i0 <= i_end; i0 += bx) {
          const Eint ni = enzo::min(bx, i_end - i0 + 1);
          enzo::exec::BrickDescriptor bd;
          bd.patch_id = patch_id;
          bd.i0 = i0;
          bd.j0 = j0;
          bd.k0 = k0;
          bd.ni = ni;
          bd.nj = nj;
          bd.nk = nk;
          bricks.push_back(bd);
          const Eint bcells = ni * nj * nk;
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

void BrickBatch::build_from_hierarchy(HierarchyEntry *const *entries, Eint num_grids,
                                      std::uint32_t read_mask, std::uint32_t write_mask,
                                      enzo::target::AccessMode write_mode, BrickShape shape,
                                      bool allow_gpu, bool include_ghosts) {
  std::vector<grid *> ptrs;
  ptrs.reserve(static_cast<std::size_t>(enzo::max(num_grids, Eint(0))));
  for (Eint i = 0; i < num_grids; ++i) {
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
                                HaloCopyBlock &out) {
  const Eint rank = dst->GetGridRank();
  const Eint nbf = dst->ReturnNumberOfBaryonFields();
  if (nbf <= 0) {
    return false;
  }

  FLOAT grid_left[MAX_DIMENSION];
  FLOAT grid_right[MAX_DIMENSION];
  for (Eint dim = 0; dim < rank; ++dim) {
    const Eint gdim = dst->GetGridDimension(dim);
    grid_left[dim] = dst->GetCellLeftEdge(dim, 0) + EdgeOffset[dim];
    grid_right[dim] =
        dst->GetCellLeftEdge(dim, gdim - 1) + dst->GetCellWidth(dim, gdim - 1) + EdgeOffset[dim];
    if (grid_left[dim] >= src->GetGridRightEdge(dim) ||
        grid_right[dim] <= src->GetGridLeftEdge(dim)) {
      return false;
    }
  }

  Eint start[3] = {0, 0, 0};
  Eint start_other[3] = {0, 0, 0};
  Eint dim_box[3] = {1, 1, 1};
  Eint src_dims[3] = {1, 1, 1};
  Eint dst_dims[3] = {1, 1, 1};

  for (Eint dim = 0; dim < rank; ++dim) {
    dst_dims[dim] = dst->GetGridDimension(dim);
    src_dims[dim] = src->GetGridDimension(dim);
    if (dst_dims[dim] > 1) {
      const FLOAT left = enzo::max(grid_left[dim], src->GetGridLeftEdge(dim));
      const FLOAT right = enzo::min(grid_right[dim], src->GetGridRightEdge(dim));
      const FLOAT dx = dst->GetCellWidth(dim, 0);
      const Eint s0 = enzo::nint((left - grid_left[dim]) / dx);
      const Eint e0 = enzo::nint((right - grid_left[dim]) / dx) - 1;
      if (e0 - s0 < 0) {
        return false;
      }
      start[dim] = s0;
      dim_box[dim] = e0 - s0 + 1;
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
                                 const boundary_type RightFaceBoundaryCondition[], CallbackT &&cb) {
  const Eint rank = dst->GetGridRank();
  FLOAT offset[MAX_DIMENSION] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};

  if (dst != src) {
    HaloCopyBlock blk;
    if (compute_sibling_halo_block(dst, src, offset, blk)) {
      cb(blk);
    }
  }

  bool bcheck[2 * MAX_DIMENSION];
  FLOAT domain_w[MAX_DIMENSION];
  for (Eint dim = 0; dim < rank; ++dim) {
    const Eint gdim = dst->GetGridDimension(dim);
    bcheck[2 * dim] = (LeftFaceBoundaryCondition[dim] == periodic &&
                       dst->GetCellLeftEdge(dim, 0) < DomainLeftEdge[dim]);
    bcheck[2 * dim + 1] = (RightFaceBoundaryCondition[dim] == periodic &&
                           dst->GetCellLeftEdge(dim, gdim - 1) > DomainRightEdge[dim]);
    domain_w[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
  }
  for (Eint dim = rank; dim < MAX_DIMENSION; ++dim) {
    bcheck[2 * dim] = true;
    bcheck[2 * dim + 1] = true;
    domain_w[dim] = FLOAT(0.0);
  }

  const Eint kdim = (rank > 2) ? 1 : 0;
  const Eint jdim = (rank > 1) ? 1 : 0;
  for (Eint k = -kdim; k <= kdim; ++k) {
    offset[2] = FLOAT(k) * domain_w[2];
    const bool zcheck = (k != 1 || bcheck[4]) && (k != -1 || bcheck[5]);
    for (Eint j = -jdim; j <= jdim; ++j) {
      offset[1] = FLOAT(j) * domain_w[1];
      const bool ycheck = (j != 1 || bcheck[2]) && (j != -1 || bcheck[3]);
      for (Eint i = -1; i <= 1; ++i) {
        if (i == 0 && j == 0 && k == 0) {
          continue;
        }
        offset[0] = FLOAT(i) * domain_w[0];
        if ((i != 1 || bcheck[0]) && (i != -1 || bcheck[1]) && ycheck && zcheck) {
          HaloCopyBlock blk;
          if (compute_sibling_halo_block(dst, src, offset, blk)) {
            cb(blk);
          }
        }
      }
    }
  }
}

}  // namespace

void PackHaloBlocks(const HaloCopyBlock *h_blocks, Eint num_blocks, Real *super_buf_ptr,
                    bool on_device) {
  if (num_blocks <= 0 || h_blocks == nullptr || super_buf_ptr == nullptr) {
    return;
  }

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (on_device && enzo::target::gpu_active()) {
    const std::size_t blk_bytes = static_cast<std::size_t>(num_blocks) * sizeof(HaloCopyBlock);
    enzo::device_pool::ScopedStagingBuffer blk_stage(
        enzo::target::unified_memory_compiled() ? 0 : blk_bytes);
    HaloCopyBlock *d_blocks = nullptr;
    if (enzo::target::unified_memory_compiled()) {
      d_blocks = const_cast<HaloCopyBlock *>(h_blocks);
    } else {
      std::memcpy(blk_stage.host(), h_blocks, blk_bytes);
      blk_stage.upload(blk_bytes, 0, enzo::target::FieldGroupIndex::kCount);
      d_blocks = reinterpret_cast<HaloCopyBlock *>(blk_stage.device());
    }
    const int dev = enzo::target::target_device();
#pragma omp target teams distribute thread_limit(256) device(dev) \
    is_device_ptr(d_blocks, super_buf_ptr) firstprivate(num_blocks)
    for (Eint b = 0; b < num_blocks; ++b) {
      const HaloCopyBlock blk = d_blocks[b];
      const std::uint32_t d0 = static_cast<std::uint32_t>(blk.dim0);
      const std::uint32_t plane = d0 * static_cast<std::uint32_t>(blk.dim1);
      const std::uint32_t reg_sz = plane * static_cast<std::uint32_t>(blk.dim2);
      const Eint nf = blk.num_fields;
      const std::size_t sstride = static_cast<std::size_t>(blk.src_stride);
      const Real *src_slab = blk.src_slab;
      Real *dst_buf = super_buf_ptr + blk.buf_offset;
#pragma omp parallel for
      for (std::uint32_t cell = 0; cell < reg_sz; ++cell) {
        const std::uint32_t k = cell / plane;
        const std::uint32_t rem = cell - k * plane;
        const std::uint32_t j = rem / d0;
        const std::uint32_t i = rem - j * d0;
        const std::size_t scell =
            ((static_cast<std::size_t>(k) + static_cast<std::size_t>(blk.src_start2)) *
                 static_cast<std::size_t>(blk.src_dim1) +
             (static_cast<std::size_t>(j) + static_cast<std::size_t>(blk.src_start1))) *
                static_cast<std::size_t>(blk.src_dim0) +
            (static_cast<std::size_t>(i) + static_cast<std::size_t>(blk.src_start0));
        for (Eint f = 0; f < nf; ++f) {
          dst_buf[static_cast<std::size_t>(f) * static_cast<std::size_t>(reg_sz) + cell] =
              src_slab[static_cast<std::size_t>(f) * sstride + scell];
        }
      }
    }
    return;
  }
#endif

#ifdef _OPENMP
#pragma omp parallel for if (num_blocks > 1) schedule(dynamic, 1)
#endif
  for (Eint b = 0; b < num_blocks; ++b) {
    const HaloCopyBlock &blk = h_blocks[b];
    Real *dst_buf = super_buf_ptr + blk.buf_offset;
    std::size_t out_idx = 0;
    for (Eint f = 0; f < blk.num_fields; ++f) {
      const Real *sfield =
          blk.src_slab + static_cast<std::size_t>(f) * static_cast<std::size_t>(blk.src_stride);
      for (Eint k = 0; k < blk.dim2; ++k) {
        for (Eint j = 0; j < blk.dim1; ++j) {
          const std::size_t sbase = (static_cast<std::size_t>(k + blk.src_start2) *
                                         static_cast<std::size_t>(blk.src_dim1) +
                                     static_cast<std::size_t>(j + blk.src_start1)) *
                                        static_cast<std::size_t>(blk.src_dim0) +
                                    static_cast<std::size_t>(blk.src_start0);
          std::memcpy(dst_buf + out_idx, sfield + sbase,
                      static_cast<std::size_t>(blk.dim0) * sizeof(Real));
          out_idx += static_cast<std::size_t>(blk.dim0);
        }
      }
    }
  }
}

void UnpackHaloBlocks(const HaloCopyBlock *h_blocks, Eint num_blocks, const Real *super_buf_ptr,
                      bool on_device) {
  if (num_blocks <= 0 || h_blocks == nullptr || super_buf_ptr == nullptr) {
    return;
  }

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (on_device && enzo::target::gpu_active()) {
    const std::size_t blk_bytes = static_cast<std::size_t>(num_blocks) * sizeof(HaloCopyBlock);
    enzo::device_pool::ScopedStagingBuffer blk_stage(
        enzo::target::unified_memory_compiled() ? 0 : blk_bytes);
    HaloCopyBlock *d_blocks = nullptr;
    if (enzo::target::unified_memory_compiled()) {
      d_blocks = const_cast<HaloCopyBlock *>(h_blocks);
    } else {
      std::memcpy(blk_stage.host(), h_blocks, blk_bytes);
      blk_stage.upload(blk_bytes, 0, enzo::target::FieldGroupIndex::kCount);
      d_blocks = reinterpret_cast<HaloCopyBlock *>(blk_stage.device());
    }
    const int dev = enzo::target::target_device();
#pragma omp target teams distribute thread_limit(256) device(dev) \
    is_device_ptr(d_blocks, super_buf_ptr) firstprivate(num_blocks)
    for (Eint b = 0; b < num_blocks; ++b) {
      const HaloCopyBlock blk = d_blocks[b];
      const std::uint32_t d0 = static_cast<std::uint32_t>(blk.dim0);
      const std::uint32_t plane = d0 * static_cast<std::uint32_t>(blk.dim1);
      const std::uint32_t reg_sz = plane * static_cast<std::uint32_t>(blk.dim2);
      const Eint nf = blk.num_fields;
      const std::size_t dstride = static_cast<std::size_t>(blk.dst_stride);
      Real *dst_slab = blk.dst_slab;
      const Real *src_buf = super_buf_ptr + blk.buf_offset;
#pragma omp parallel for
      for (std::uint32_t cell = 0; cell < reg_sz; ++cell) {
        const std::uint32_t k = cell / plane;
        const std::uint32_t rem = cell - k * plane;
        const std::uint32_t j = rem / d0;
        const std::uint32_t i = rem - j * d0;
        const std::size_t dcell =
            ((static_cast<std::size_t>(k) + static_cast<std::size_t>(blk.dst_start2)) *
                 static_cast<std::size_t>(blk.dst_dim1) +
             (static_cast<std::size_t>(j) + static_cast<std::size_t>(blk.dst_start1))) *
                static_cast<std::size_t>(blk.dst_dim0) +
            (static_cast<std::size_t>(i) + static_cast<std::size_t>(blk.dst_start0));
        for (Eint f = 0; f < nf; ++f) {
          dst_slab[static_cast<std::size_t>(f) * dstride + dcell] =
              src_buf[static_cast<std::size_t>(f) * static_cast<std::size_t>(reg_sz) + cell];
        }
      }
    }
    return;
  }
#endif

#ifdef _OPENMP
#pragma omp parallel for if (num_blocks > 1) schedule(dynamic, 1)
#endif
  for (Eint b = 0; b < num_blocks; ++b) {
    const HaloCopyBlock &blk = h_blocks[b];
    const Real *src_buf = super_buf_ptr + blk.buf_offset;
    std::size_t in_idx = 0;
    for (Eint f = 0; f < blk.num_fields; ++f) {
      Real *dfield =
          blk.dst_slab + static_cast<std::size_t>(f) * static_cast<std::size_t>(blk.dst_stride);
      for (Eint k = 0; k < blk.dim2; ++k) {
        for (Eint j = 0; j < blk.dim1; ++j) {
          const std::size_t dbase = (static_cast<std::size_t>(k + blk.dst_start2) *
                                         static_cast<std::size_t>(blk.dst_dim1) +
                                     static_cast<std::size_t>(j + blk.dst_start1)) *
                                        static_cast<std::size_t>(blk.dst_dim0) +
                                    static_cast<std::size_t>(blk.dst_start0);
          std::memcpy(dfield + dbase, src_buf + in_idx,
                      static_cast<std::size_t>(blk.dim0) * sizeof(Real));
          in_idx += static_cast<std::size_t>(blk.dim0);
        }
      }
    }
  }
}

void ExecuteLocalHaloCopies(const HaloCopyBlock *h_blocks, Eint num_blocks, bool on_device) {
  if (num_blocks <= 0 || h_blocks == nullptr) {
    return;
  }

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (on_device && enzo::target::gpu_active()) {
    const std::size_t blk_bytes = static_cast<std::size_t>(num_blocks) * sizeof(HaloCopyBlock);
    enzo::device_pool::ScopedStagingBuffer blk_stage(
        enzo::target::unified_memory_compiled() ? 0 : blk_bytes);
    HaloCopyBlock *d_blocks = nullptr;
    if (enzo::target::unified_memory_compiled()) {
      d_blocks = const_cast<HaloCopyBlock *>(h_blocks);
    } else {
      std::memcpy(blk_stage.host(), h_blocks, blk_bytes);
      blk_stage.upload(blk_bytes, 0, enzo::target::FieldGroupIndex::kCount);
      d_blocks = reinterpret_cast<HaloCopyBlock *>(blk_stage.device());
    }
    const int dev = enzo::target::target_device();
#pragma omp target teams distribute thread_limit(256) device(dev) is_device_ptr(d_blocks) \
    firstprivate(num_blocks)
    for (Eint b = 0; b < num_blocks; ++b) {
      const HaloCopyBlock blk = d_blocks[b];
      const std::uint32_t d0 = static_cast<std::uint32_t>(blk.dim0);
      const std::uint32_t plane = d0 * static_cast<std::uint32_t>(blk.dim1);
      const std::uint32_t reg_sz = plane * static_cast<std::uint32_t>(blk.dim2);
      const Eint nf = blk.num_fields;
      const std::size_t sstride = static_cast<std::size_t>(blk.src_stride);
      const std::size_t dstride = static_cast<std::size_t>(blk.dst_stride);
      const Real *src_slab = blk.src_slab;
      Real *dst_slab = blk.dst_slab;
#pragma omp parallel for
      for (std::uint32_t cell = 0; cell < reg_sz; ++cell) {
        const std::uint32_t k = cell / plane;
        const std::uint32_t rem = cell - k * plane;
        const std::uint32_t j = rem / d0;
        const std::uint32_t i = rem - j * d0;
        const std::size_t scell =
            ((static_cast<std::size_t>(k) + static_cast<std::size_t>(blk.src_start2)) *
                 static_cast<std::size_t>(blk.src_dim1) +
             (static_cast<std::size_t>(j) + static_cast<std::size_t>(blk.src_start1))) *
                static_cast<std::size_t>(blk.src_dim0) +
            (static_cast<std::size_t>(i) + static_cast<std::size_t>(blk.src_start0));
        const std::size_t dcell =
            ((static_cast<std::size_t>(k) + static_cast<std::size_t>(blk.dst_start2)) *
                 static_cast<std::size_t>(blk.dst_dim1) +
             (static_cast<std::size_t>(j) + static_cast<std::size_t>(blk.dst_start1))) *
                static_cast<std::size_t>(blk.dst_dim0) +
            (static_cast<std::size_t>(i) + static_cast<std::size_t>(blk.dst_start0));
        for (Eint f = 0; f < nf; ++f) {
          dst_slab[static_cast<std::size_t>(f) * dstride + dcell] =
              src_slab[static_cast<std::size_t>(f) * sstride + scell];
        }
      }
    }
    return;
  }
#endif

#ifdef _OPENMP
#pragma omp parallel for if (num_blocks > 1) schedule(dynamic, 1)
#endif
  for (Eint b = 0; b < num_blocks; ++b) {
    const HaloCopyBlock &blk = h_blocks[b];
    for (Eint f = 0; f < blk.num_fields; ++f) {
      const Real *sfield =
          blk.src_slab + static_cast<std::size_t>(f) * static_cast<std::size_t>(blk.src_stride);
      Real *dfield =
          blk.dst_slab + static_cast<std::size_t>(f) * static_cast<std::size_t>(blk.dst_stride);
      for (Eint k = 0; k < blk.dim2; ++k) {
        for (Eint j = 0; j < blk.dim1; ++j) {
          const std::size_t sbase = (static_cast<std::size_t>(k + blk.src_start2) *
                                         static_cast<std::size_t>(blk.src_dim1) +
                                     static_cast<std::size_t>(j + blk.src_start1)) *
                                        static_cast<std::size_t>(blk.src_dim0) +
                                    static_cast<std::size_t>(blk.src_start0);
          const std::size_t dbase = (static_cast<std::size_t>(k + blk.dst_start2) *
                                         static_cast<std::size_t>(blk.dst_dim1) +
                                     static_cast<std::size_t>(j + blk.dst_start1)) *
                                        static_cast<std::size_t>(blk.dst_dim0) +
                                    static_cast<std::size_t>(blk.dst_start0);
          std::memcpy(dfield + dbase, sfield + sbase,
                      static_cast<std::size_t>(blk.dim0) * sizeof(Real));
        }
      }
    }
  }
}

Eint ExchangeSiblingHalosCoalesced(HierarchyEntry *Grids[], Eint StartGrid, Eint EndGrid,
                                   SiblingGridList SiblingList[], Eint NumberOfGrids,
                                   TopGridData *MetaData, bool use_fast_sib) {
  const bool on_dev = enzo::target::gpu_active();
  const bool accel_hack =
      (StartGrid < EndGrid && Grids[StartGrid] != NULL && Grids[StartGrid]->GridData != NULL &&
       Grids[StartGrid]->GridData->AccelerationHack != FALSE);
  const std::uint32_t fg_mask = accel_hack ? enzo::target::kAccel : enzo::target::kBaryons;
  [[maybe_unused]] const auto xfer_grp =
      accel_hack ? enzo::target::FieldGroupIndex::kAccel : enzo::target::FieldGroupIndex::kBaryons;
  auto get_slab = [&](grid *g) -> Real * {
    if (accel_hack) {
      return on_dev ? g->GetDeviceAccelSlab() : g->GetAccelSlabHost();
    }
    return on_dev ? g->GetDeviceBaryonSlab() : g->GetBaryonSlabHost();
  };
  auto get_stride = [&](grid *g) -> Eint {
    return accel_hack ? g->GetAccelFieldStride() : g->GetBaryonFieldStride();
  };

  struct PendingLocal {
    grid *dst;
    grid *src;
    HaloCopyBlock blk;
  };
  struct PendingRemote {
    grid *local_grid;
    HaloCopyBlock blk;
  };

  std::vector<PendingLocal> local_pending;
  std::map<Eint, std::vector<PendingRemote>> send_by_peer;
  std::map<Eint, std::vector<PendingRemote>> recv_by_peer;
  std::unordered_set<grid *> read_grids;
  std::unordered_set<grid *> write_grids;

  for (Eint g1 = StartGrid; g1 < EndGrid; ++g1) {
    grid *dst = Grids[g1]->GridData;
    const Eint dst_proc = dst->ReturnProcessorNumber();
    const Eint nsib = use_fast_sib ? SiblingList[g1].NumberOfSiblings : NumberOfGrids;
    for (Eint g2 = 0; g2 < nsib; ++g2) {
      grid *src = use_fast_sib ? SiblingList[g1].GridList[g2] : Grids[g2]->GridData;
      const Eint src_proc = src->ReturnProcessorNumber();
      if (dst_proc != MyProcessorNumber && src_proc != MyProcessorNumber) {
        continue;
      }

      enumerate_periodic_overlaps(
          dst, src, MetaData->LeftFaceBoundaryCondition, MetaData->RightFaceBoundaryCondition,
          [&](HaloCopyBlock &blk) {
            if (dst_proc == MyProcessorNumber && src_proc == MyProcessorNumber) {
              local_pending.push_back({dst, src, blk});
              read_grids.insert(src);
              write_grids.insert(dst);
#ifdef TRANSFER
              if (!accel_hack) {
                if (src->ReturnRTFieldsDirty() || src->RadiationPresent()) {
                  dst->MarkRTFieldsDirty();
                }
                if (src->ReturnKdissH2IDirty()) {
                  dst->MarkKdissH2IDirty();
                }
              }
#endif
            } else if (src_proc == MyProcessorNumber) {
              send_by_peer[dst_proc].push_back({src, blk});
              read_grids.insert(src);
            } else {
              recv_by_peer[src_proc].push_back({dst, blk});
              write_grids.insert(dst);
#ifdef TRANSFER
              if (!accel_hack) {
                dst->MarkRTFieldsDirty();
                dst->MarkKdissH2IDirty();
              }
#endif
            }
          });
    }
  }

  // Ensure all participating local grids have valid slab residency before packing/copying.
  for (grid *g : read_grids) {
    if (write_grids.find(g) != write_grids.end()) {
      continue;
    }
    if (on_dev) {
      g->RequireOnDevice(fg_mask, enzo::target::AccessMode::kReadOnly);
    } else {
      g->RequireOnHost(fg_mask, enzo::target::AccessMode::kReadOnly);
    }
  }
  for (grid *g : write_grids) {
    if (on_dev) {
      g->RequireOnDevice(fg_mask, enzo::target::AccessMode::kReadWrite);
    } else {
      g->RequireOnHost(fg_mask, enzo::target::AccessMode::kReadWrite);
    }
  }

  // Bind final slab pointers for local D2D blocks.
  std::vector<HaloCopyBlock> local_blocks;
  local_blocks.reserve(local_pending.size());
  for (auto &pl : local_pending) {
    pl.blk.src_slab = get_slab(pl.src);
    pl.blk.dst_slab = get_slab(pl.dst);
    pl.blk.src_stride = get_stride(pl.src);
    pl.blk.dst_stride = get_stride(pl.dst);
    if (pl.blk.src_slab != nullptr && pl.blk.dst_slab != nullptr) {
      local_blocks.push_back(pl.blk);
    }
  }

#ifdef USE_MPI
  constexpr int kCoalescedHaloTag = MPI_SENDREGION_TAG + 73;
  const MPI_Datatype mpi_real = enzo::mpi_type<Real>();

  // Build flat peer super-buffer layouts.
  struct PeerSpan {
    int peer = 0;
    std::size_t offset = 0;
    std::size_t count = 0;
  };

  std::vector<PeerSpan> send_spans;
  std::vector<HaloCopyBlock> send_blocks;
  std::size_t total_send_elems = 0;
  for (auto &kv : send_by_peer) {
    const std::size_t peer_off = total_send_elems;
    for (auto &pr : kv.second) {
      pr.blk.src_slab = get_slab(pr.local_grid);
      pr.blk.src_stride = get_stride(pr.local_grid);
      pr.blk.buf_offset = total_send_elems;
      total_send_elems += pr.blk.total_elems;
      send_blocks.push_back(pr.blk);
    }
    send_spans.push_back({static_cast<int>(kv.first), peer_off, total_send_elems - peer_off});
  }

  std::vector<PeerSpan> recv_spans;
  std::vector<HaloCopyBlock> recv_blocks;
  std::size_t total_recv_elems = 0;
  for (auto &kv : recv_by_peer) {
    const std::size_t peer_off = total_recv_elems;
    for (auto &pr : kv.second) {
      pr.blk.dst_slab = get_slab(pr.local_grid);
      pr.blk.dst_stride = get_stride(pr.local_grid);
      pr.blk.buf_offset = total_recv_elems;
      total_recv_elems += pr.blk.total_elems;
      recv_blocks.push_back(pr.blk);
    }
    recv_spans.push_back({static_cast<int>(kv.first), peer_off, total_recv_elems - peer_off});
  }

  const std::size_t send_bytes = total_send_elems * sizeof(Real);
  const std::size_t recv_bytes = total_recv_elems * sizeof(Real);

  Real *h_send = (send_bytes > 0)
                     ? static_cast<Real *>(enzo::device_pool::alloc_host_slab(send_bytes))
                     : nullptr;
  Real *h_recv = (recv_bytes > 0)
                     ? static_cast<Real *>(enzo::device_pool::alloc_host_slab(recv_bytes))
                     : nullptr;
  Real *d_send = nullptr;
  Real *d_recv = nullptr;
  if (on_dev) {
    if (enzo::target::unified_memory_compiled()) {
      d_send = h_send;
      d_recv = h_recv;
    } else {
      if (send_bytes > 0) {
        d_send = static_cast<Real *>(enzo::device_pool::alloc_device_slab(send_bytes));
      }
      if (recv_bytes > 0) {
        d_recv = static_cast<Real *>(enzo::device_pool::alloc_device_slab(recv_bytes));
      }
    }
  }

  std::vector<MPI_Request> requests;
  requests.reserve(send_spans.size() + recv_spans.size());

  // 1) Post 1 MPI_Irecv per incoming peer rank.
  for (const PeerSpan &sp : recv_spans) {
    if (sp.count == 0) {
      continue;
    }
    MPI_Request req = MPI_REQUEST_NULL;
#ifdef ENZO_GPU_AWARE_MPI
    Real *mpi_recv_ptr =
        (on_dev && d_recv != nullptr) ? (d_recv + sp.offset) : (h_recv + sp.offset);
#else
    Real *mpi_recv_ptr = h_recv + sp.offset;
#endif
    MPI_Irecv(mpi_recv_ptr, enzo::mpi_count(sp.count), mpi_real, sp.peer, kCoalescedHaloTag,
              MPI_COMM_WORLD, &req);
    requests.push_back(req);
  }

  // 2) Pack all outgoing O(n_cell^2) surface halos in 1 batched launch, stage D2H if needed,
  //    and post 1 MPI_Isend per outgoing peer rank.
  if (!send_blocks.empty()) {
    PackHaloBlocks(send_blocks.data(), static_cast<Eint>(send_blocks.size()),
                   on_dev ? d_send : h_send, on_dev);
#ifndef ENZO_GPU_AWARE_MPI
    if (on_dev && !enzo::target::unified_memory_compiled() && send_bytes > 0) {
      enzo::device_pool::memcpy_d2h(h_send, d_send, send_bytes, 0, xfer_grp);
    }
#endif
    for (const PeerSpan &sp : send_spans) {
      if (sp.count == 0) {
        continue;
      }
      MPI_Request req = MPI_REQUEST_NULL;
#ifdef ENZO_GPU_AWARE_MPI
      Real *mpi_send_ptr =
          (on_dev && d_send != nullptr) ? (d_send + sp.offset) : (h_send + sp.offset);
#else
      Real *mpi_send_ptr = h_send + sp.offset;
#endif
      MPI_Isend(mpi_send_ptr, enzo::mpi_count(sp.count), mpi_real, sp.peer, kCoalescedHaloTag,
                MPI_COMM_WORLD, &req);
      requests.push_back(req);
    }
  }

  // 3) Overlap batched local D2D sibling halo copies while MPI super-buffers are in flight.
  if (!local_blocks.empty()) {
    ExecuteLocalHaloCopies(local_blocks.data(), static_cast<Eint>(local_blocks.size()), on_dev);
  }

  // 4) Wait for all peer super-buffers, upload only O(n_cell^2) received halos H2D, and unpack in 1 launch.
  if (!requests.empty()) {
    MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
  }

  if (!recv_blocks.empty()) {
#ifndef ENZO_GPU_AWARE_MPI
    if (on_dev && !enzo::target::unified_memory_compiled() && recv_bytes > 0) {
      enzo::device_pool::memcpy_h2d(d_recv, h_recv, recv_bytes, 0, xfer_grp);
    }
#endif
    UnpackHaloBlocks(recv_blocks.data(), static_cast<Eint>(recv_blocks.size()),
                     on_dev ? d_recv : h_recv, on_dev);
  }

  if (on_dev && !enzo::target::unified_memory_compiled()) {
    if (d_send != nullptr) {
      enzo::device_pool::free_device_slab(d_send, send_bytes);
    }
    if (d_recv != nullptr) {
      enzo::device_pool::free_device_slab(d_recv, recv_bytes);
    }
  }
  if (h_send != nullptr) {
    enzo::device_pool::free_host_slab(h_send, send_bytes);
  }
  if (h_recv != nullptr) {
    enzo::device_pool::free_host_slab(h_recv, recv_bytes);
  }
#else
  if (!local_blocks.empty()) {
    ExecuteLocalHaloCopies(local_blocks.data(), static_cast<Eint>(local_blocks.size()), on_dev);
  }
#endif

  return SUCCESS;
}

}  // namespace enzo::amr
