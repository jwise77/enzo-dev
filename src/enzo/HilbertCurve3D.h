/***********************************************************************
/
/  63-BIT DOMAIN-NORMALIZED 3D HILBERT CURVE KEYS
/
************************************************************************/

#ifndef ENZO_HILBERT_CURVE_3D_H_
#define ENZO_HILBERT_CURVE_3D_H_

#include <cmath>
#include <cstdint>

#include "macros_and_parameters.h"

// Legacy [0, 1]^3 double Hilbert key (preserved for external callers expecting unit coordinates).
double HilbertCurve3D(FLOAT *coord);

// Exact 63-bit (21 bits/axis) 3D Hilbert key normalizing active axes [0, rank) against
// [DomainLeftEdge, DomainRightEdge] (or custom bounds if non-null) and safely zeroing
// inactive dimensions dim >= rank.
std::uint64_t HilbertKey3D_U64(const FLOAT coord[MAX_DIMENSION], int rank,
                               const FLOAT *dom_left = nullptr, const FLOAT *dom_right = nullptr);

// Exact 63-bit 3D Hilbert key from already-normalized [0, 1] unit coordinates.
std::uint64_t HilbertKey3D_UnitU64(const double unit_coord[3]) noexcept;

inline double HilbertKeyU64ToUnitDouble(std::uint64_t hkey_u64) noexcept {
  return std::ldexp(static_cast<double>(hkey_u64), -63);
}

#endif  // ENZO_HILBERT_CURVE_3D_H_
