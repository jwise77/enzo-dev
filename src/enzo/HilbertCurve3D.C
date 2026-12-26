/***********************************************************************
/
/  3D HILBERT CURVE (57-BIT LEGACY DOUBLE & 63-BIT EXACT DOMAIN-NORMALIZED U64)
/
/  written by: John Wise
/  date:       April, 2010
/  modified1:  63-bit (21 bits/axis) domain-normalized key HilbertKey3D_U64
/
/  NOTES: Based on the Zoltan library
/         http://www.cs.sandia.gov/Zoltan/
/
************************************************************************/

#include "HilbertCurve3D.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <algorithm>
#include <cstdint>

#include "ErrorExceptions.h"
#include "global_data.h"
#include "macros_and_parameters.h"
#include "typedefs.h"

namespace {

inline constexpr std::uint8_t kHilbertData3D[192] = {
    0, 7, 3, 4, 1, 6, 2, 5, 0, 1, 3, 2, 7, 6, 4, 5, 0, 3, 7, 4, 1, 2, 6, 5, 2, 3, 5, 4, 1, 0, 6, 7,
    4, 5, 3, 2, 7, 6, 0, 1, 4, 7, 3, 0, 5, 6, 2, 1, 6, 7, 5, 4, 1, 0, 2, 3, 0, 1, 7, 6, 3, 2, 4, 5,
    2, 1, 5, 6, 3, 0, 4, 7, 6, 1, 5, 2, 7, 0, 4, 3, 0, 7, 1, 6, 3, 4, 2, 5, 2, 1, 3, 0, 5, 6, 4, 7,
    4, 7, 5, 6, 3, 0, 2, 1, 4, 5, 7, 6, 3, 2, 0, 1, 6, 1, 7, 0, 5, 2, 4, 3, 0, 3, 1, 2, 7, 4, 6, 5,
    2, 3, 1, 0, 5, 4, 6, 7, 6, 7, 1, 0, 5, 4, 2, 3, 2, 5, 1, 6, 3, 4, 0, 7, 4, 3, 7, 0, 5, 2, 6, 1,
    4, 3, 5, 2, 7, 0, 6, 1, 6, 5, 1, 2, 7, 4, 0, 3, 2, 5, 3, 4, 1, 6, 0, 7, 6, 5, 7, 4, 1, 2, 0, 3};

inline constexpr std::uint8_t kHilbertState3D[192] = {
    1,  6,  3,  4,  2,  5,  0,  0,  0,  7,  8,  1,  9,  4,  5,  1,  15, 22, 23, 20, 0,  2,  19, 2,
    3,  23, 3,  15, 6,  20, 16, 22, 11, 4,  12, 4,  20, 1,  22, 13, 22, 12, 20, 11, 5,  0,  5,  19,
    17, 0,  6,  21, 3,  9,  6,  2,  10, 1,  14, 13, 11, 7,  12, 7,  8,  9,  8,  18, 14, 12, 10, 11,
    21, 8,  9,  9,  1,  6,  17, 7,  7,  17, 15, 12, 16, 13, 10, 10, 11, 14, 9,  5,  11, 22, 0,  8,
    18, 5,  12, 10, 19, 8,  12, 20, 8,  13, 19, 7,  5,  13, 18, 4,  23, 11, 7,  17, 14, 14, 6,  1,
    2,  18, 10, 15, 21, 19, 20, 15, 16, 21, 17, 19, 16, 2,  3,  18, 6,  10, 16, 14, 17, 23, 17, 15,
    18, 18, 21, 8,  17, 7,  13, 16, 3,  4,  13, 16, 19, 19, 2,  5,  16, 13, 20, 20, 4,  3,  15, 12,
    9,  21, 18, 21, 15, 14, 23, 10, 22, 22, 6,  1,  23, 11, 4,  3,  14, 23, 2,  9,  22, 23, 21, 0};

}  // namespace

// Computes an exact 63-bit (21 bits/axis) 3D Hilbert curve key from unit
// coordinates in [0, 1]^3 using the 24-state Zoltan octree state machine.
// Non-finite inputs map to 0.0; values are clamped to [0, 1] and packed
// MSB-first across 21 levels (host-only, noexcept).
std::uint64_t HilbertKey3D_UnitU64(const double unit_coord[3]) noexcept {
  constexpr int kBitsPerAxis = 21;
  constexpr std::uint32_t kMaxCoord = (1u << kBitsPerAxis) - 1u;
  constexpr double kScale = static_cast<double>(1u << kBitsPerAxis);

  std::uint32_t c[3] = {0u, 0u, 0u};
  for (int dim = 0; dim < 3; ++dim) {
    const double raw = std::isfinite(unit_coord[dim]) ? unit_coord[dim] : 0.0;
    const double u = std::clamp(raw, 0.0, 1.0);
    const double scaled = u * kScale;
    c[dim] =
        (scaled >= static_cast<double>(kMaxCoord)) ? kMaxCoord : static_cast<std::uint32_t>(scaled);
  }

  std::uint32_t state = 0u;
  std::uint64_t key = 0ull;
  for (int level = 0; level < kBitsPerAxis; ++level) {
    const int shift = (kBitsPerAxis - 1) - level;
    const std::uint32_t octant =
        (((c[0] >> shift) & 1u) << 2) | (((c[1] >> shift) & 1u) << 1) | ((c[2] >> shift) & 1u);
    const std::uint32_t idx = 8u * state + octant;
    key = (key << 3) | static_cast<std::uint64_t>(kHilbertData3D[idx]);
    state = kHilbertState3D[idx];
  }
  return key;
}

// Maps simulation coordinates `coord[0..rank-1]` onto [0, 1]^3 over
// [dom_left, dom_right] (defaulting to DomainLeftEdge/DomainRightEdge;
// zero-width axes map to 0.5, inactive dims >= rank to 0.0) and returns the
// exact 63-bit Hilbert key from HilbertKey3D_UnitU64.
std::uint64_t HilbertKey3D_U64(const FLOAT coord[MAX_DIMENSION], int rank, const FLOAT *dom_left,
                               const FLOAT *dom_right) {
  const FLOAT *dleft = (dom_left != nullptr) ? dom_left : DomainLeftEdge;
  const FLOAT *dright = (dom_right != nullptr) ? dom_right : DomainRightEdge;
  const int eff_rank = std::clamp(rank, 1, 3);

  double unit[3] = {0.0, 0.0, 0.0};
  for (int dim = 0; dim < eff_rank; ++dim) {
    const double width = static_cast<double>(dright[dim] - dleft[dim]);
    if (width > 0.0) {
      unit[dim] = std::clamp(static_cast<double>(coord[dim] - dleft[dim]) / width, 0.0, 1.0);
    } else {
      unit[dim] = 0.5;
    }
  }
  return HilbertKey3D_UnitU64(unit);
}

// Legacy 57-bit (19 bits/axis) 3D Hilbert curve index returned as a unit
// double in [0, 1) via ldexp. Normalizes `coord` against [DomainLeftEdge,
// DomainRightEdge] when outside [0, 1], enforces a [-1e-6, 1 + 1e-6] bounds
// tolerance (raising ENZO_VFAIL otherwise), and packs 3 bits per level.
double HilbertCurve3D(FLOAT *coord) {
  const int MAXLEVEL = 19;
  const unsigned int IMAX = ~0u;

  int dim, level, idx;
  unsigned int temp, state, c[3], key[2];

  /* Normalize against [DomainLeftEdge, DomainRightEdge] when DomainRightEdge > DomainLeftEdge,
     or clamp safely if caller passed raw domain coordinates outside [0, 1]. */
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    double u = static_cast<double>(coord[dim]);
    const double width = static_cast<double>(DomainRightEdge[dim] - DomainLeftEdge[dim]);
    if ((u < 0.0 || u > 1.0) && width > 0.0) {
      u = static_cast<double>(coord[dim] - DomainLeftEdge[dim]) / width;
    }
    if (u < -1.0e-6 || u > 1.0 + 1.0e-6) {
      ENZO_VFAIL("Coordinates must be between 0 and 1.  coord[{}] = {:f}", dim, coord[dim]);
    }
    u = std::clamp(u, 0.0, 1.0);
    c[dim] = static_cast<unsigned int>(u * static_cast<double>(IMAX));
  }

  state = 0;
  key[0] = key[1] = 0;
  for (level = 0; level < MAXLEVEL; level++) {
    temp = ((c[0] >> (29 - level)) & 4u) | ((c[1] >> (30 - level)) & 2u) |
           ((c[2] >> (31 - level)) & 1u);
    idx = static_cast<int>(8u * state + temp);

    key[0] = (key[0] << 3) | (key[1] >> 29);
    key[1] = (key[1] << 3) | kHilbertData3D[idx];

    state = kHilbertState3D[idx];
  }

  return ldexp(static_cast<double>(key[0]), -25) + ldexp(static_cast<double>(key[1]), -57);
}
