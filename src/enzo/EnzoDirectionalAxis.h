#ifndef ENZO_ENZO_DIRECTIONAL_AXIS_H_
#define ENZO_ENZO_DIRECTIONAL_AXIS_H_

#include <array>
#include <cstddef>

#include "EnzoTypes.h"

namespace enzo {
namespace axis {

// Cyclic coordinate permutations for 1D directional sweeps along Axis in {0, 1, 2}:
//   Axis 0 (X): (x, y, z) -> (0, 1, 2)
//   Axis 1 (Y): (y, z, x) -> (1, 2, 0)
//   Axis 2 (Z): (z, x, y) -> (2, 0, 1)
inline constexpr std::array<std::array<int, 3>, 3> kCyclicMap = {{
    {{0, 1, 2}},
    {{1, 2, 0}},
    {{2, 0, 1}},
}};

// Inverse cyclic permutation mapping swept-frame components back to global (x, y, z):
//   kCyclicMap[Axis][kInvCyclicMap[Axis][c]] == c
inline constexpr std::array<std::array<int, 3>, 3> kInvCyclicMap = {{
    {{0, 1, 2}},
    {{2, 0, 1}},
    {{1, 2, 0}},
}};

// Canonical ascending transverse face axes for face normal Axis:
//   Axis 0 -> (1, 2), Axis 1 -> (0, 2), Axis 2 -> (0, 1)
inline constexpr std::array<std::array<int, 2>, 3> kFaceTransverseAxes = {{
    {{1, 2}},
    {{0, 2}},
    {{0, 1}},
}};

inline constexpr std::array<char, 3> kDirChar = {'x', 'y', 'z'};

inline constexpr Int cell_index_3d(Int i, Int j, Int k, Int nx, Int ny) noexcept {
  return i + (j + k * ny) * nx;
}

inline constexpr std::array<Int, 3> strides_3d(Int nx, Int ny, Int rank) noexcept {
  return {
      static_cast<Int>(1),
      (rank > 1) ? nx : static_cast<Int>(0),
      (rank > 2) ? static_cast<Int>(nx * ny) : static_cast<Int>(0),
  };
}

// Pure-core strided 2nd-order discrete Laplacian stencil matching Grid_PoissonSolverCGA.C
// (step = 1 for standard 7-point stencil; step = 2 for wide 2h stencil with 1/(4*h^2) weights).
template <typename T, typename CoordT>
inline void apply_strided_laplacian(const T *input, T *output, const Int dims[3], Int rank,
                                    const CoordT cell_width[3], const Int start[3],
                                    const Int end[3], Int step) noexcept {
  const std::array<Int, 3> diff = strides_3d(dims[0], dims[1], rank);
  const CoordT inv_step2 = static_cast<CoordT>(1) / static_cast<CoordT>(step * step);
  CoordT dx_inv2[3] = {static_cast<CoordT>(0), static_cast<CoordT>(0), static_cast<CoordT>(0)};
  dx_inv2[0] = (static_cast<CoordT>(1) / cell_width[0]) * (static_cast<CoordT>(1) / cell_width[0]) *
               inv_step2;
  if (rank > 1) {
    dx_inv2[1] = (static_cast<CoordT>(1) / cell_width[1]) *
                 (static_cast<CoordT>(1) / cell_width[1]) * inv_step2;
  }
  if (rank > 2) {
    dx_inv2[2] = (static_cast<CoordT>(1) / cell_width[2]) *
                 (static_cast<CoordT>(1) / cell_width[2]) * inv_step2;
  }

  const Int s0 = step * diff[0];
  const Int s1 = step * diff[1];
  const Int s2 = step * diff[2];

  for (Int k = start[2]; k <= end[2]; ++k) {
    for (Int j = start[1]; j <= end[1]; ++j) {
      for (Int i = start[0]; i <= end[0]; ++i) {
        const Int idx = cell_index_3d(i, j, k, dims[0], dims[1]);
        T val = static_cast<T>(0);
        val += input[idx + s0] * dx_inv2[0];
        val += input[idx - s0] * dx_inv2[0];
        val += input[idx + s1] * dx_inv2[1];
        val += input[idx - s1] * dx_inv2[1];
        val -= static_cast<T>(2.0) * input[idx] * dx_inv2[0];
        val -= static_cast<T>(2.0) * input[idx] * dx_inv2[1];
        if (rank > 2) {
          val += input[idx + s2] * dx_inv2[2];
          val += input[idx - s2] * dx_inv2[2];
          val -= static_cast<T>(2.0) * input[idx] * dx_inv2[2];
        }
        output[idx] = val;
      }
    }
  }
}

}  // namespace axis
}  // namespace enzo

#endif  // ENZO_ENZO_DIRECTIONAL_AXIS_H_
