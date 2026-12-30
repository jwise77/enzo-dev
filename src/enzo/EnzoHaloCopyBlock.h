/***********************************************************************
/
/  SINGLE-SOURCE HALO COPY BLOCK DESCRIPTOR (CPU / OPENMP / GPU GRAPH)
/
/  PURPOSE:
/    Pure-POD descriptor for 3D sibling halo copy overlaps shared between
/    BrickBatch (`BrickBatch.h` / `BrickBatch.C`) and offline GPU graph
/    modules (`EnzoGraphKernels_SBC_Impl.h`).
/
************************************************************************/

#ifndef ENZO_HALO_COPY_BLOCK_H_
#define ENZO_HALO_COPY_BLOCK_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cstddef>
#include <cstdint>
#endif

#include "EnzoBoxGeometry.h"
#include "EnzoTarget.h"
#include "EnzoTypes.h"

namespace enzo::amr {

struct HaloCopyBlock {
  Real *src_slab = nullptr;
  Real *dst_slab = nullptr;
  int src_stride = 0;
  int dst_stride = 0;
  int src_dim0 = 1;
  int src_dim1 = 1;
  int dst_dim0 = 1;
  int dst_dim1 = 1;
  int src_start0 = 0;
  int src_start1 = 0;
  int src_start2 = 0;
  int dst_start0 = 0;
  int dst_start1 = 0;
  int dst_start2 = 0;
  int dim0 = 1;
  int dim1 = 1;
  int dim2 = 1;
  int num_fields = 0;
  std::size_t buf_offset = 0;
  std::size_t total_elems = 0;
};

ENZO_BEGIN_DECLARE_TARGET

// Single-source per-element local sibling D2D halo copy item.
ENZO_HD inline void sib_halo_d2d_item(const HaloCopyBlock *d_blocks, std::int32_t b,
                                      std::int32_t elem_i32) noexcept {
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
  const std::size_t scell =
      enzo::geo::grid_offset_3d(static_cast<int>(i) + blk.src_start0,
                                static_cast<int>(j) + blk.src_start1,
                                static_cast<int>(k) + blk.src_start2, blk.src_dim0, blk.src_dim1);
  const std::size_t dcell =
      enzo::geo::grid_offset_3d(static_cast<int>(i) + blk.dst_start0,
                                static_cast<int>(j) + blk.dst_start1,
                                static_cast<int>(k) + blk.dst_start2, blk.dst_dim0, blk.dst_dim1);
  const std::size_t sstride = static_cast<std::size_t>(blk.src_stride);
  const std::size_t dstride = static_cast<std::size_t>(blk.dst_stride);
  blk.dst_slab[static_cast<std::size_t>(f) * dstride + dcell] =
      blk.src_slab[static_cast<std::size_t>(f) * sstride + scell];
}

// Single-source per-element cross-rank sibling halo pack item (`src_slab` -> `sbuf`).
ENZO_HD inline void sib_halo_pack_item(const HaloCopyBlock *d_blocks, Real *sbuf, std::int32_t b,
                                       std::int32_t elem_i32) noexcept {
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
  const std::size_t scell =
      enzo::geo::grid_offset_3d(static_cast<int>(i) + blk.src_start0,
                                static_cast<int>(j) + blk.src_start1,
                                static_cast<int>(k) + blk.src_start2, blk.src_dim0, blk.src_dim1);
  const std::size_t sstride = static_cast<std::size_t>(blk.src_stride);
  sbuf[blk.buf_offset + static_cast<std::size_t>(elem)] =
      blk.src_slab[static_cast<std::size_t>(f) * sstride + scell];
}

// Single-source per-element cross-rank sibling halo unpack item (`sbuf` -> `dst_slab`).
ENZO_HD inline void sib_halo_unpack_item(const HaloCopyBlock *d_blocks, const Real *sbuf,
                                         std::int32_t b, std::int32_t elem_i32) noexcept {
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
  const std::size_t dcell =
      enzo::geo::grid_offset_3d(static_cast<int>(i) + blk.dst_start0,
                                static_cast<int>(j) + blk.dst_start1,
                                static_cast<int>(k) + blk.dst_start2, blk.dst_dim0, blk.dst_dim1);
  const std::size_t dstride = static_cast<std::size_t>(blk.dst_stride);
  blk.dst_slab[static_cast<std::size_t>(f) * dstride + dcell] =
      sbuf[blk.buf_offset + static_cast<std::size_t>(elem)];
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::amr

#endif  // ENZO_HALO_COPY_BLOCK_H_
