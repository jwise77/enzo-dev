#ifndef ENZO_GEOMETRY_H_
#define ENZO_GEOMETRY_H_

#include "EnzoTraits.h"
#include "EnzoTypes.h"

#include <cmath>

namespace enzo::geo {

// Shortest unsigned periodic separation along one axis in a box of length `period`.
inline Coord periodic_delta(Coord a, Coord b, Coord period) noexcept {
  const Coord d = std::abs(a - b);
  return enzo::min(d, period - d);
}

// Squared periodic minimum-image distance in 3D.
inline Coord periodic_dist2(Coord x1, Coord y1, Coord z1, Coord x2, Coord y2, Coord z2,
                            const Coord period[3]) noexcept {
  const Coord dx = periodic_delta(x1, x2, period[0]);
  const Coord dy = periodic_delta(y1, y2, period[1]);
  const Coord dz = periodic_delta(z1, z2, period[2]);
  return dx * dx + dy * dy + dz * dz;
}

// Non-periodic 3D Euclidean distance.
inline Coord euclidean_dist(const Coord a[3], const Coord b[3]) noexcept {
  const Coord dx = a[0] - b[0];
  const Coord dy = a[1] - b[1];
  const Coord dz = a[2] - b[2];
  return std::sqrt(dx * dx + dy * dy + dz * dz);
}

}  // namespace enzo::geo

#endif  // ENZO_GEOMETRY_H_
