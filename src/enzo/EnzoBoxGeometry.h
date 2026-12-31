/***********************************************************************
/
/  SHARED 3D INDEXING, BOX OVERLAP, & PERIODIC IMAGE GEOMETRY
/
/  PURPOSE:
/    Single-source target-offloadable 3D unflatten/flatten/grid-offset
/    helpers and 27-image periodic shift enumeration shared across halo
/    exchanges, sibling copies, baryon/particle deposition, and AMR
/    prolongation kernels.
/
************************************************************************/

#ifndef ENZO_BOX_GEOMETRY_H_
#define ENZO_BOX_GEOMETRY_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cmath>
#include <cstddef>
#include <cstdint>
#endif

#include "EnzoTarget.h"
#include "EnzoTypes.h"
#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include "macros_and_parameters.h"
#include "typedefs.h"
#endif

namespace enzo::geo {

// Device-callable 3D indexing, periodic wrapping, and box-intersection helpers.
ENZO_BEGIN_DECLARE_TARGET

// Decodes a flat row-major index `flat` into `(i, j, k)` using precomputed row extent `nx`
// and plane area `nxy = nx * ny` to avoid redundant multiplication in device inner loops.
template <typename IntT, typename OutI, typename OutJ, typename OutK>
ENZO_HD inline void unflatten_3d_plane(IntT flat, IntT nx, IntT nxy, OutI &i, OutJ &j,
                                       OutK &k) noexcept {
  k = flat / nxy;
  const IntT rem = flat - k * nxy;
  j = rem / nx;
  i = rem - j * nx;
}

template <typename IntT, typename OutI, typename OutJ, typename OutK>
ENZO_HD inline void unflatten_3d(IntT flat, IntT nx, IntT ny, OutI &i, OutJ &j, OutK &k) noexcept {
  unflatten_3d_plane(flat, nx, nx * ny, i, j, k);
}

template <typename IntT>
ENZO_HD inline std::size_t grid_offset_3d(IntT i, IntT j, IntT k, IntT dim0, IntT dim1) noexcept {
  return (static_cast<std::size_t>(k) * static_cast<std::size_t>(dim1) +
          static_cast<std::size_t>(j)) *
             static_cast<std::size_t>(dim0) +
         static_cast<std::size_t>(i);
}

// Wraps `x` into `[dom_lo, dom_hi)` for a periodic axis of width `width = dom_hi - dom_lo`.
template <typename CoordT>
inline CoordT wrap_domain_coord(CoordT x, CoordT dom_lo, CoordT dom_hi, CoordT width) noexcept {
  if (!(width > CoordT(0))) {
    return x;
  }
  while (x < dom_lo) {
    x += width;
  }
  while (x >= dom_hi) {
    x -= width;
  }
  return x;
}

// Shifts `x` by an integer multiple of `width` so it lies in the nearest periodic image
// to `anchor`.
template <typename CoordT>
inline CoordT unwrap_near_anchor(CoordT x, CoordT anchor, CoordT width) noexcept {
  if (!(width > CoordT(0))) {
    return x;
  }
  const CoordT half_w = CoordT(0.5) * width;
  CoordT dx = x - anchor;
  while (dx > half_w) {
    x -= width;
    dx -= width;
  }
  while (dx < -half_w) {
    x += width;
    dx += width;
  }
  return x;
}

// Wraps signed displacement `dx` into `[-0.5 * width, +0.5 * width]` when `is_periodic`
// holds and `width > 0`; otherwise returns `dx` unchanged.
template <typename CoordT>
ENZO_HD inline CoordT signed_min_image(CoordT dx, CoordT width, bool is_periodic) noexcept {
  if (!is_periodic || !(width > CoordT(0))) {
    return dx;
  }
  const CoordT half_w = CoordT(0.5) * width;
  if (dx > half_w) {
    dx -= width;
  } else if (dx < -half_w) {
    dx += width;
  }
  return dx;
}

// Minimum squared distance between point `p[3]` and axis-aligned box `[b_lo[3], b_hi[3]]`
// under optional per-axis periodicity (`is_periodic[d]`).
template <typename CoordT>
inline CoordT min_periodic_dist_sq_point_box(const CoordT p[3], const CoordT b_lo[3],
                                             const CoordT b_hi[3], const CoordT dom_w[3],
                                             const bool is_periodic[3]) noexcept {
  CoordT d2 = CoordT(0);
  for (int d = 0; d < 3; ++d) {
    CoordT delta = CoordT(0);
    if (is_periodic[d] && dom_w[d] > CoordT(0)) {
      const CoordT half_w = CoordT(0.5) * dom_w[d];
      const CoordT c = CoordT(0.5) * (b_lo[d] + b_hi[d]);
      const CoordT hw = CoordT(0.5) * (b_hi[d] - b_lo[d]);
      CoordT dc = p[d] - c;
      if (dc > half_w) {
        dc -= dom_w[d];
      } else if (dc < -half_w) {
        dc += dom_w[d];
      }
      const CoordT adc = (dc >= CoordT(0)) ? dc : -dc;
      delta = (adc > hw) ? (adc - hw) : CoordT(0);
    } else if (p[d] < b_lo[d]) {
      delta = b_lo[d] - p[d];
    } else if (p[d] > b_hi[d]) {
      delta = p[d] - b_hi[d];
    }
    d2 += delta * delta;
  }
  return d2;
}

// Inclusive 3D intersection of `[a_lo, a_hi]` and `[b_lo, b_hi]`; returns false if empty.
template <typename CoordT>
inline bool intersect_boxes_3d(const CoordT a_lo[3], const CoordT a_hi[3], const CoordT b_lo[3],
                               const CoordT b_hi[3], CoordT out_lo[3], CoordT out_hi[3]) noexcept {
  for (int d = 0; d < 3; ++d) {
    const CoordT lo = (a_lo[d] > b_lo[d]) ? a_lo[d] : b_lo[d];
    const CoordT hi = (a_hi[d] < b_hi[d]) ? a_hi[d] : b_hi[d];
    if (lo > hi) {
      return false;
    }
    out_lo[d] = lo;
    out_hi[d] = hi;
  }
  return true;
}

// End device-callable 3D geometry helper region.
ENZO_END_DECLARE_TARGET

#if !defined(ENZO_GPU_GRAPH_DEVICE)
// Enumerates periodic domain shifts (up to 27 images in 3D, 9 in 2D, 3 in 1D) for a
// destination box `[dst_left, dst_right]` extending beyond `[dom_left, dom_right]` (all in
// code length units) along periodic axes. Invokes `cb(const FLOAT offset[MAX_DIMENSION])`
// on host for each active shift, emitting the zero shift first if `include_zero_shift`.
template <typename CallbackT>
inline void enumerate_periodic_images_3d(int rank, const FLOAT dst_left[], const FLOAT dst_right[],
                                         const boundary_type left_bc[],
                                         const boundary_type right_bc[], const FLOAT dom_left[],
                                         const FLOAT dom_right[], bool include_zero_shift,
                                         CallbackT &&cb) {
  FLOAT offset[MAX_DIMENSION] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  if (include_zero_shift) {
    cb(offset);
  }

  // Record periodic face crossings: `2*dim` enables `+L` shift, `2*dim + 1` enables `-L`.
  bool bcheck[2 * MAX_DIMENSION];
  FLOAT domain_w[MAX_DIMENSION];
  for (int dim = 0; dim < rank; ++dim) {
    bcheck[2 * dim] = (left_bc[dim] == periodic && dst_left[dim] < dom_left[dim]);
    bcheck[2 * dim + 1] = (right_bc[dim] == periodic && dst_right[dim] > dom_right[dim]);
    domain_w[dim] = dom_right[dim] - dom_left[dim];
  }
  for (int dim = rank; dim < MAX_DIMENSION; ++dim) {
    bcheck[2 * dim] = true;
    bcheck[2 * dim + 1] = true;
    domain_w[dim] = FLOAT(0.0);
  }

  // Scan `[-1, 1]^rank` neighbor shifts, skipping `(0, 0, 0)` (already emitted if enabled).
  const int kdim = (rank > 2) ? 1 : 0;
  const int jdim = (rank > 1) ? 1 : 0;
  for (int k = -kdim; k <= kdim; ++k) {
    offset[2] = FLOAT(k) * domain_w[2];
    const bool zcheck = (k != 1 || bcheck[4]) && (k != -1 || bcheck[5]);
    for (int j = -jdim; j <= jdim; ++j) {
      offset[1] = FLOAT(j) * domain_w[1];
      const bool ycheck = (j != 1 || bcheck[2]) && (j != -1 || bcheck[3]);
      for (int i = -1; i <= 1; ++i) {
        if (i == 0 && j == 0 && k == 0) {
          continue;
        }
        offset[0] = FLOAT(i) * domain_w[0];
        if ((i != 1 || bcheck[0]) && (i != -1 || bcheck[1]) && ycheck && zcheck) {
          cb(offset);
        }
      }
    }
  }
}
#endif  // !defined(ENZO_GPU_GRAPH_DEVICE)

}  // namespace enzo::geo

#endif  // ENZO_BOX_GEOMETRY_H_
