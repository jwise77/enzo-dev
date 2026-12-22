#ifndef ENZO_BOUNDARY_TARGET_H_
#define ENZO_BOUNDARY_TARGET_H_

#include <cstdint>
#include "typedefs.h"

namespace enzo::amr {

enum class BoundaryFieldTarget : std::uint8_t {
  Baryons = 0,
  Acceleration = 1,
};

inline constexpr bool is_accel_target(BoundaryFieldTarget t) noexcept {
  return t == BoundaryFieldTarget::Acceleration;
}

inline constexpr field_type accel_component_field_type(int axis) noexcept {
  return (axis >= 0 && axis < 3) ? static_cast<field_type>(Acceleration0 + axis) : FieldUndefined;
}

/* Face-staggered CIC shift flag (1=x, 2=y, 3=z, 0=cell-centered) for Zeus_Hydro. */
inline constexpr int zeus_stagger_shift_flag(field_type ft) noexcept {
  if (ft >= Velocity1 && ft <= Velocity3) {
    return ft - Velocity1 + 1;
  }
  if (ft >= Acceleration0 && ft <= Acceleration2) {
    return ft - Acceleration0 + 1;
  }
  return 0;
}

/* Normal vector component field_type to negate across a reflecting boundary on axis `dim`. */
inline constexpr field_type reflecting_normal_field_type(BoundaryFieldTarget t, int dim) noexcept {
  return is_accel_target(t) ? static_cast<field_type>(Acceleration0 + dim)
                            : static_cast<field_type>(Velocity1 + dim);
}

}  // namespace enzo::amr

#endif  // ENZO_BOUNDARY_TARGET_H_
