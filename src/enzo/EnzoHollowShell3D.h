/***********************************************************************
/
/  SINGLE-SOURCE 3D HOLLOW-BOX SHELL GEOMETRY & INDEX DECODER
/
/  PURPOSE:
/    Bijectively maps a compact linear index `idx in [0, count())` onto
/    every cell in the outer box `[0, dim0) x [0, dim1) x [0, dim2)`
/    that lies outside the interior hole
/    `[hx0, hx1] x [hy0, hy1] x [hz0, hz1]` (inclusive).
/
/  SLAB DECOMPOSITION (zero overlap, full coverage):
/
/       +-----------------------------+  k in [0, hz0) or (hz1, dim2)
/       |  1. Z slabs (full x, y)     |  size = (nz_lo + nz_hi) * dim0 * dim1
/       +-----------------------------+
/       |  2. Y slabs (full x, mid z) |  j in [0, hy0) or (hy1, dim1), k in [hz0, hz1]
/       |     size = (ny_lo+ny_hi)*   |
/       |            dim0 * nz_mid    |
/       +-----------------------------+
/       |  3. X pillars (mid y, z)    |  i in [0, hx0) or (hx1, dim0),
/       |     size = (nx_lo+nx_hi)*   |  j in [hy0, hy1], k in [hz0, hz1]
/       |            ny_mid * nz_mid  |
/       +-----------------------------+
/
/    If the hole is empty (`hx0 > hx1 || hy0 > hy1 || hz0 > hz1`), the
/    mapping degenerates cleanly to standard row-major 3D unflattening
/    over all `dim0 * dim1 * dim2` cells.
/
/  NOTE:
/    Unifies coarse parent boundary shells, conservative fine boundary
/    shells, and symmetric ghost-thickness potential boundary shells.
/
************************************************************************/

#ifndef ENZO_HOLLOW_SHELL_3D_H_
#define ENZO_HOLLOW_SHELL_3D_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cstdint>
#endif

#include "EnzoBoxGeometry.h"
#include "EnzoTarget.h"

namespace enzo::shell3d {

struct HollowShell3D {
  int dim0 = 0;
  int dim1 = 0;
  int dim2 = 0;
  // Inclusive interior hole bounds; empty hole when any h*0 > h*1.
  int hx0 = 1;
  int hx1 = 0;
  int hy0 = 1;
  int hy1 = 0;
  int hz0 = 1;
  int hz1 = 0;

  ENZO_BEGIN_DECLARE_TARGET

  ENZO_HD constexpr bool has_hole() const noexcept {
    return (hx0 <= hx1) && (hy0 <= hy1) && (hz0 <= hz1);
  }

  // Returns total number of cells in the outer box minus the inclusive interior hole
  // (0 if any outer dimension is non-positive).
  ENZO_HD constexpr std::int32_t count() const noexcept {
    if (dim0 <= 0 || dim1 <= 0 || dim2 <= 0) {
      return 0;
    }
    const std::int64_t total = static_cast<std::int64_t>(dim0) * static_cast<std::int64_t>(dim1) *
                               static_cast<std::int64_t>(dim2);
    if (!has_hole()) {
      return static_cast<std::int32_t>(total);
    }
    const std::int64_t hole = static_cast<std::int64_t>(hx1 - hx0 + 1) *
                              static_cast<std::int64_t>(hy1 - hy0 + 1) *
                              static_cast<std::int64_t>(hz1 - hz0 + 1);
    return static_cast<std::int32_t>(total - hole);
  }

  // Decodes a compact shell index into `(i, j, k)` and returns the 6-bit face
  // mask identifying which outer slab owns the cell:
  //   bit 0 (1): -z, bit 1 (2): +z, bit 2 (4): -y,
  //   bit 3 (8): +y, bit 4 (16): -x, bit 5 (32): +x.
  // When `!has_hole()`, sets `fbit = 0x3F`.
  ENZO_HD inline void decode_with_face(std::int32_t idx, int &i, int &j, int &k,
                                       int &fbit) const noexcept {
    const int plane = dim0 * dim1;
    if (!has_hole()) {
      enzo::geo::unflatten_3d_plane(static_cast<int>(idx), dim0, plane, i, j, k);
      fbit = 0x3F;
      return;
    }
    const int nz_lo = hz0;
    const int nz_hi = dim2 - 1 - hz1;
    const int nz_mid = hz1 - hz0 + 1;
    const int ny_lo = hy0;
    const int ny_hi = dim1 - 1 - hy1;
    const int ny_mid = hy1 - hy0 + 1;
    const int nx_lo = hx0;

    const int n_z = (nz_lo + nz_hi) * plane;
    const int n_y = (ny_lo + ny_hi) * dim0 * nz_mid;
    const int s = static_cast<int>(idx);

    if (s < n_z) {
      // 1. Z slabs: full (x, y) planes outside k in [hz0, hz1].
      int kz = 0;
      enzo::geo::unflatten_3d_plane(s, dim0, plane, i, j, kz);
      const bool lo = (kz < nz_lo);
      k = lo ? kz : (hz1 + 1 + (kz - nz_lo));
      fbit = lo ? 1 : 2;
    } else if (s < n_z + n_y) {
      // 2. Y slabs: full x rows outside j in [hy0, hy1] within interior k in [hz0, hz1].
      const int r = s - n_z;
      const int slab_y = dim0 * nz_mid;
      int jy = 0;
      int kk = 0;
      enzo::geo::unflatten_3d_plane(r, dim0, slab_y, i, kk, jy);
      k = hz0 + kk;
      const bool lo = (jy < ny_lo);
      j = lo ? jy : (hy1 + 1 + (jy - ny_lo));
      fbit = lo ? 4 : 8;
    } else {
      // 3. X pillars: remaining x strips outside i in [hx0, hx1] in interior (y, z).
      const int r = s - n_z - n_y;
      const int slab_x = ny_mid * nz_mid;
      int ix = 0;
      int jj = 0;
      int kk = 0;
      enzo::geo::unflatten_3d_plane(r, ny_mid, slab_x, jj, kk, ix);
      k = hz0 + kk;
      j = hy0 + jj;
      const bool lo = (ix < nx_lo);
      i = lo ? ix : (hx1 + 1 + (ix - nx_lo));
      fbit = lo ? 16 : 32;
    }
  }

  ENZO_HD inline void decode(std::int32_t idx, int &i, int &j, int &k) const noexcept {
    int fbit = 0;
    decode_with_face(idx, i, j, k, fbit);
  }

  ENZO_END_DECLARE_TARGET

  // Builds a shell covering the outermost `ghost` layers on all 6 faces of
  // `[0, dim0) x [0, dim1) x [0, dim2)`.
  ENZO_HD static constexpr HollowShell3D make_symmetric(int d0, int d1, int d2,
                                                        int ghost = 1) noexcept {
    return HollowShell3D{
        d0, d1, d2, ghost, d0 - 1 - ghost, ghost, d1 - 1 - ghost, ghost, d2 - 1 - ghost};
  }

  // Builds a shell with explicit inclusive interior hole bounds.
  ENZO_HD static constexpr HollowShell3D make_with_hole(int d0, int d1, int d2, int hole_i0,
                                                        int hole_i1, int hole_j0, int hole_j1,
                                                        int hole_k0, int hole_k1) noexcept {
    return HollowShell3D{d0, d1, d2, hole_i0, hole_i1, hole_j0, hole_j1, hole_k0, hole_k1};
  }
};

}  // namespace enzo::shell3d

#endif  // ENZO_HOLLOW_SHELL_3D_H_
