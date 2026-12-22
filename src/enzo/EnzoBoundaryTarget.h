#ifndef ENZO_BOUNDARY_TARGET_H_
#define ENZO_BOUNDARY_TARGET_H_

#include <cstdint>
#include "macros_and_parameters.h"
#include "typedefs.h"

struct HierarchyEntry;
struct SiblingGridList;
struct TopGridData;
class ExternalBoundary;
struct LevelHierarchyEntry;

namespace enzo::amr {

class SiblingHaloSession;

ENZO_BEGIN_DECLARE_TARGET

enum class BoundaryFieldTarget : std::uint8_t {
  Baryons = 0,
  Acceleration = 1,
};

inline constexpr bool is_accel_target(BoundaryFieldTarget t) noexcept {
  return t == BoundaryFieldTarget::Acceleration;
}

inline constexpr bool any_gravity_source_active(int self_grav, int uniform_grav,
                                                int point_source_grav, int disk_grav,
                                                int external_grav) noexcept {
  return (self_grav != 0) || (uniform_grav != 0) || (point_source_grav != 0) || (disk_grav != 0) ||
         (external_grav != 0);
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

ENZO_END_DECLARE_TARGET

}  // namespace enzo::amr

int SetBoundaryConditions(
    HierarchyEntry *Grids[], int NumberOfGrids, SiblingGridList SiblingList[], int level,
    TopGridData *MetaData, ExternalBoundary *Exterior, LevelHierarchyEntry *Level,
    enzo::amr::BoundaryFieldTarget target = enzo::amr::BoundaryFieldTarget::Baryons);

int SetBoundaryConditionsDeferred(
    HierarchyEntry *Grids[], int NumberOfGrids, SiblingGridList SiblingList[], int level,
    TopGridData *MetaData, ExternalBoundary *Exterior, LevelHierarchyEntry *Level,
    enzo::amr::SiblingHaloSession *defer_sibling_session,
    enzo::amr::BoundaryFieldTarget target = enzo::amr::BoundaryFieldTarget::Baryons);

int SetAccelerationBoundary(HierarchyEntry *Grids[], int NumberOfGrids,
                            SiblingGridList SiblingList[], int level, TopGridData *MetaData,
                            ExternalBoundary *Exterior, LevelHierarchyEntry *Level,
                            int CycleNumber);

#endif  // ENZO_BOUNDARY_TARGET_H_
