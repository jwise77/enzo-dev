/***********************************************************************
/
/  SHARED 3D INDEXING, BOX OVERLAP, & PERIODIC IMAGE GEOMETRY (LAYER 3)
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

#include <cstddef>
#include <cstdint>

#include "EnzoTarget.h"
#include "EnzoTypes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"

namespace enzo::geo {

ENZO_BEGIN_DECLARE_TARGET

template <typename IntT>
inline void unflatten_3d_plane(IntT flat, IntT nx, IntT nxy, IntT &i, IntT &j, IntT &k) noexcept {
  k = flat / nxy;
  const IntT rem = flat - k * nxy;
  j = rem / nx;
  i = rem - j * nx;
}

template <typename IntT>
inline void unflatten_3d(IntT flat, IntT nx, IntT ny, IntT &i, IntT &j, IntT &k) noexcept {
  unflatten_3d_plane(flat, nx, nx * ny, i, j, k);
}

template <typename IntT>
inline std::size_t grid_offset_3d(IntT i, IntT j, IntT k, IntT dim0, IntT dim1) noexcept {
  return (static_cast<std::size_t>(k) * static_cast<std::size_t>(dim1) +
          static_cast<std::size_t>(j)) *
             static_cast<std::size_t>(dim0) +
         static_cast<std::size_t>(i);
}

ENZO_END_DECLARE_TARGET

// Enumerates periodic domain shifts (up to 27 images in 3D, 9 in 2D, 3 in 1D)
// for a destination box `[dst_left, dst_right]` that extends outside the domain
// along periodic axes. Invokes `cb(const FLOAT offset[MAX_DIMENSION])` for each
// active shift (and for zero shift first when `include_zero_shift == true`).
template <typename CallbackT>
inline void enumerate_periodic_images_3d(Eint rank, const FLOAT dst_left[], const FLOAT dst_right[],
                                         const boundary_type left_bc[],
                                         const boundary_type right_bc[], const FLOAT dom_left[],
                                         const FLOAT dom_right[], bool include_zero_shift,
                                         CallbackT &&cb) {
  FLOAT offset[MAX_DIMENSION] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  if (include_zero_shift) {
    cb(offset);
  }

  bool bcheck[2 * MAX_DIMENSION];
  FLOAT domain_w[MAX_DIMENSION];
  for (Eint dim = 0; dim < rank; ++dim) {
    bcheck[2 * dim] = (left_bc[dim] == periodic && dst_left[dim] < dom_left[dim]);
    bcheck[2 * dim + 1] = (right_bc[dim] == periodic && dst_right[dim] > dom_right[dim]);
    domain_w[dim] = dom_right[dim] - dom_left[dim];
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
          cb(offset);
        }
      }
    }
  }
}

}  // namespace enzo::geo

#endif  // ENZO_BOX_GEOMETRY_H_
