/***********************************************************************
/
/  SHARED LYMAN-WERNER (H2 / H2II) OPTICALLY-THIN PHYSICS CONSTANTS
/
/  PURPOSE:
/    Centralizes Lyman-Werner H2I photodissociation cross-section and
/    near-source dilution-radius constants shared across host and device
/    loops in Grid_AddH2DissociationFromSources.C.
/
************************************************************************/

#ifndef ENZO_RT_LW_PHYSICS_H_
#define ENZO_RT_LW_PHYSICS_H_

#include "phys_constants.h"

namespace enzo::rt {

// Average Lyman-Werner photodissociation cross-section for H2I [cm^2]
// (Abel et al. 1997, effective LW band average used by Enzo).
inline constexpr double kH2ILWCrossSectionCgs = 3.71e-18;

// 1 AU expressed in parsecs (1 / 206264.806) used as the near-source
// geometric dilution floor radius in optically-thin 1/r^2 LW profiles.
inline constexpr double kOneAUInPc = 4.848e-6;

inline double lw_dilution_radius_code(double length_units_cgs) noexcept {
  return kOneAUInPc * pc_cm / length_units_cgs;
}

}  // namespace enzo::rt

#endif  // ENZO_RT_LW_PHYSICS_H_
