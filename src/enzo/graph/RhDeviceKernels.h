/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU REBUILD-HIERARCHY KERNEL PRIMITIVES
/
/  PURPOSE:
/    Pure-POD descriptors and single-source device helpers shared
/    verbatim between:
/      - `Grid_CopyZonesFromGrid.C` (`CopyZonesFromOldGridsBatchDevice`)
/      - `FindSubgridsDevice.C` (`run_gpu_separable_dilation_3d`)
/      - `graph/EnzoGraphKernels_SBC_Impl.h` (CUDA / HIP / Level Zero)
/
************************************************************************/

#ifndef ENZO_GRAPH_RH_DEVICE_KERNELS_H_
#define ENZO_GRAPH_RH_DEVICE_KERNELS_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cstddef>
#include <cstdint>
#endif

#include "EnzoBoxGeometry.h"
#include "EnzoTarget.h"
#include "EnzoTypes.h"

namespace enzo::rh_dev {

struct CopyZoneBoxDesc {
  const Real *src_slab;
  Real *dst_slab;
  std::size_t src_stride;
  std::size_t dst_stride;
  int sdim0, sdim1;
  int ddim0, ddim1;
  int s0, s1, s2;
  int ds0, ds1, ds2;
  int d0, d1, d2;
  int plane, box;
  int nbf, total;
};

struct FlagGridDesc {
  const Real *d_baryon = nullptr;
  std::size_t bstride = 0;
  std::size_t raw_off = 0;
  std::size_t act_off = 0;
  std::int64_t pmff_word_off = -1;
  int gd0 = 1, gd1 = 1, gd2 = 1;
  int gplane = 1;
  int gs0 = 0, gs1 = 0, gs2 = 0;
  int nx = 1, ny = 1, nz = 1;
  int aplane = 1, nact = 1;
  int r0_lo = 0, r1_lo = 0, r2_lo = 0;
  int rx = 1, rplane = 1, rsize = 1;
  int static_off = 0, n_static = 0;
  int forb_off = 0, n_forb = 0;
  std::size_t pad_off = 0;
  std::size_t tx_off = 0;
  std::size_t ty_off = 0;
  std::uint8_t has_inbound_halo = 0;
  std::uint8_t skip_k1 = 0;
  std::uint8_t pad[2] = {0, 0};
  Real cell_vol = Real(1.0);
  Real temp_units = Real(1.0);
  Coord dx2 = Coord(0.0);
  Coord jl_sq = Coord(0.0);
  Coord cle0 = Coord(0.0), cle1 = Coord(0.0), cle2 = Coord(0.0);
  Coord cw0 = Coord(1.0), cw1 = Coord(1.0), cw2 = Coord(1.0);
  std::int16_t dens_f = -1, ge_f = -1, te_f = -1;
  std::int16_t v1_f = -1, v2_f = -1, v3_f = -1;
  std::int16_t de_f = -1, hi_f = -1, hii_f = -1;
  std::int16_t hei_f = -1, heii_f = -1, heiii_f = -1;
  std::int16_t hm_f = -1, h2i_f = -1, h2ii_f = -1;
  std::int16_t metal_f = -1;
};

ENZO_BEGIN_DECLARE_TARGET

#if defined(__clang__) || defined(__GNUC__)
#define ENZO_RH_ALWAYS_INLINE [[gnu::always_inline]] ENZO_HD inline
#else
#define ENZO_RH_ALWAYS_INLINE ENZO_HD inline
#endif

ENZO_RH_ALWAYS_INLINE void copy_zone_box_item(const CopyZoneBoxDesc *d_boxes, std::int32_t box_idx,
                                              std::int32_t cell_idx_i32) noexcept {
  const CopyZoneBoxDesc bd = d_boxes[box_idx];
  const int cell_idx = static_cast<int>(cell_idx_i32);
  if (cell_idx >= bd.box) {
    return;
  }
  int i = 0, j = 0, k = 0;
  enzo::geo::unflatten_3d_plane(cell_idx, bd.d0, bd.plane, i, j, k);
  const std::size_t si0 =
      enzo::geo::grid_offset_3d(i + bd.s0, j + bd.s1, k + bd.s2, bd.sdim0, bd.sdim1);
  const std::size_t di0 =
      enzo::geo::grid_offset_3d(i + bd.ds0, j + bd.ds1, k + bd.ds2, bd.ddim0, bd.ddim1);
  for (int f = 0; f < bd.nbf; ++f) {
    bd.dst_slab[static_cast<std::size_t>(f) * bd.dst_stride + di0] =
        bd.src_slab[static_cast<std::size_t>(f) * bd.src_stride + si0];
  }
}

ENZO_RH_ALWAYS_INLINE void dilate_strided_1d(const std::uint8_t *in, std::ptrdiff_t in_stride,
                                             int in_len, std::uint8_t *out,
                                             std::ptrdiff_t out_stride, int b) noexcept {
  const int out_len = in_len - 2 * b;
  const int hi_init = (2 * b < in_len - 1) ? (2 * b) : (in_len - 1);
  int win_sum = 0;
  for (int j = 0; j <= hi_init; ++j) {
    win_sum += (in[static_cast<std::ptrdiff_t>(j) * in_stride] != 0) ? 1 : 0;
  }
  for (int i = 0; i < out_len; ++i) {
    out[static_cast<std::ptrdiff_t>(i) * out_stride] =
        (win_sum != 0) ? std::uint8_t(1) : std::uint8_t(0);
    win_sum -= (in[static_cast<std::ptrdiff_t>(i) * in_stride] != 0) ? 1 : 0;
    const int add = i + 2 * b + 1;
    if (add < in_len) {
      win_sum += (in[static_cast<std::ptrdiff_t>(add) * in_stride] != 0) ? 1 : 0;
    }
  }
}

ENZO_RH_ALWAYS_INLINE void dilate_x_line_item(const FlagGridDesc *d_gp, std::int32_t grid_idx,
                                              std::int32_t line_i32, int b,
                                              const std::uint8_t *d_pad,
                                              std::uint8_t *d_tx) noexcept {
  const FlagGridDesc &gd = d_gp[grid_idx];
  const int px = gd.nx + 2 * b;
  const int py = gd.ny + 2 * b;
  const int pz = gd.nz + 2 * b;
  const int nlines = py * pz;
  if (line_i32 >= nlines) {
    return;
  }
  const int k = static_cast<int>(line_i32) / py;
  const int j = static_cast<int>(line_i32) - k * py;
  const std::uint8_t *in_ptr = d_pad + gd.pad_off + static_cast<std::size_t>((k * py + j) * px);
  std::uint8_t *out_ptr = d_tx + gd.tx_off + static_cast<std::size_t>((k * py + j) * gd.nx);
  dilate_strided_1d(in_ptr, 1, px, out_ptr, 1, b);
}

ENZO_RH_ALWAYS_INLINE void dilate_y_line_item(const FlagGridDesc *d_gp, std::int32_t grid_idx,
                                              std::int32_t line_i32, int b,
                                              const std::uint8_t *d_tx,
                                              std::uint8_t *d_ty) noexcept {
  const FlagGridDesc &gd = d_gp[grid_idx];
  const int py = gd.ny + 2 * b;
  const int pz = gd.nz + 2 * b;
  const int nlines = gd.nx * pz;
  if (line_i32 >= nlines) {
    return;
  }
  const int k = static_cast<int>(line_i32) / gd.nx;
  const int i = static_cast<int>(line_i32) - k * gd.nx;
  const std::uint8_t *in_ptr = d_tx + gd.tx_off + static_cast<std::size_t>(k * py * gd.nx + i);
  std::uint8_t *out_ptr = d_ty + gd.ty_off + static_cast<std::size_t>(k * gd.ny * gd.nx + i);
  dilate_strided_1d(in_ptr, gd.nx, py, out_ptr, gd.nx, b);
}

ENZO_RH_ALWAYS_INLINE void dilate_z_line_item(const FlagGridDesc *d_gp, std::int32_t grid_idx,
                                              std::int32_t line_i32, int b,
                                              const std::uint8_t *d_ty,
                                              std::uint8_t *d_dilated) noexcept {
  const FlagGridDesc &gd = d_gp[grid_idx];
  const int pz = gd.nz + 2 * b;
  if (line_i32 >= gd.aplane) {
    return;
  }
  const std::uint8_t *in_ptr = d_ty + gd.ty_off + static_cast<std::size_t>(line_i32);
  std::uint8_t *out_ptr = d_dilated + gd.act_off + static_cast<std::size_t>(line_i32);
  dilate_strided_1d(in_ptr, gd.aplane, pz, out_ptr, gd.aplane, b);
}

#undef ENZO_RH_ALWAYS_INLINE

ENZO_END_DECLARE_TARGET

}  // namespace enzo::rh_dev

#endif  // ENZO_GRAPH_RH_DEVICE_KERNELS_H_
