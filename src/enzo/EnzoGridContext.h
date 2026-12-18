/***********************************************************************
/
/  PRE-LOOP GRID PHYSICS CONTEXT & FIELD-INDEX BUNDLES
/
/  PURPOSE:
/    Zero-initialized POD bundles and time-evaluation policies shared
/    across Grid_*.C routines to eliminate repeated Identify*(),
/    GetUnits(), and CosmologyComputeExpansionFactor() preambles.
/
************************************************************************/

#ifndef ENZO_GRID_CONTEXT_DEFINED__
#define ENZO_GRID_CONTEXT_DEFINED__

#include "EnzoTypes.h"

namespace enzo {
namespace ctx {

enum class TimeEvalPolicy {
  AtGridTime,
  AtHalfStep,
  AtCustomTime,
};

inline constexpr enzo::Coord compute_eval_time(TimeEvalPolicy policy, enzo::Coord grid_time,
                                               enzo::Real dt,
                                               enzo::Coord custom_time = enzo::Coord(0)) noexcept {
  switch (policy) {
    case TimeEvalPolicy::AtGridTime:
      return grid_time;
    case TimeEvalPolicy::AtHalfStep:
      return grid_time + static_cast<enzo::Coord>(0.5) * static_cast<enzo::Coord>(dt);
    case TimeEvalPolicy::AtCustomTime:
      return custom_time;
  }
  return grid_time;
}

struct HydroFieldIndices {
  enzo::Int Dens = 0;
  enzo::Int GE = 0;
  enzo::Int Vel1 = 0;
  enzo::Int Vel2 = 0;
  enzo::Int Vel3 = 0;
  enzo::Int TE = 0;
  enzo::Int CR = 0;
};

struct MHDFieldIndices {
  enzo::Int B1 = 0;
  enzo::Int B2 = 0;
  enzo::Int B3 = 0;
  enzo::Int Phi = 0;
  bool active = false;
};

struct SpeciesFieldIndices {
  enzo::Int De = 0;
  enzo::Int HI = 0;
  enzo::Int HII = 0;
  enzo::Int HeI = 0;
  enzo::Int HeII = 0;
  enzo::Int HeIII = 0;
  enzo::Int HM = 0;
  enzo::Int H2I = 0;
  enzo::Int H2II = 0;
  enzo::Int DI = 0;
  enzo::Int DII = 0;
  enzo::Int HDI = 0;
};

struct ColourFieldIndices {
  enzo::Int SNColour = -1;
  enzo::Int Metal = -1;
  enzo::Int MetalIa = -1;
  enzo::Int MetalII = -1;
  enzo::Int MBHColour = -1;
  enzo::Int Galaxy1Colour = -1;
  enzo::Int Galaxy2Colour = -1;

  constexpr bool has_metals() const noexcept { return (Metal != -1) || (SNColour != -1); }

  constexpr enzo::Int primary_metal() const noexcept { return (Metal != -1) ? Metal : SNColour; }
};

struct RTFieldIndices {
  enzo::Int kphHI = 0;
  enzo::Int gamma = 0;
  enzo::Int kphHeI = 0;
  enzo::Int kphHeII = 0;
  enzo::Int kdissH2I = 0;
  enzo::Int kphHM = 0;
  enzo::Int kdissH2II = 0;
};

struct CosmoUnitContext {
  enzo::Real DensityUnits = enzo::Real(1);
  enzo::Real LengthUnits = enzo::Real(1);
  enzo::Real TemperatureUnits = enzo::Real(1);
  enzo::Real TimeUnits = enzo::Real(1);
  enzo::Real VelocityUnits = enzo::Real(1);
  enzo::Real aUnits = enzo::Real(1);
  double MassUnits = 1.0;
  enzo::Coord a = enzo::Coord(1);
  enzo::Coord dadt = enzo::Coord(0);
  enzo::Coord unit_time = enzo::Coord(0);
  enzo::Coord expansion_time = enzo::Coord(0);

  constexpr enzo::Real afloat() const noexcept { return static_cast<enzo::Real>(a); }

  // Grackle expects a_value = 1 / (1 + RadiationFieldRedshift) when
  // ComovingCoordinates == 0 and RadiationFieldRedshift > -1, whereas native
  // Enzo Fortran cooling keeps a = 1 and passes RadiationFieldRedshift separately.
  constexpr double grackle_a_value(bool comoving, enzo::Real rad_field_redshift) const noexcept {
    if (comoving) {
      return static_cast<double>(a);
    }
    if (rad_field_redshift > enzo::Real(-1)) {
      return 1.0 / (1.0 + static_cast<double>(rad_field_redshift));
    }
    return 1.0;
  }
};

struct PhysicsContextOptions {
  bool include_hydro = true;
  bool include_mhd = false;
  bool require_phi_for_mhd_rk = false;
  bool include_cr = false;
  bool include_species = false;
  bool require_species = false;
  bool include_colours = false;
  bool include_rt = false;
  bool include_units = true;
  TimeEvalPolicy unit_time_policy = TimeEvalPolicy::AtGridTime;
  TimeEvalPolicy expansion_time_policy = TimeEvalPolicy::AtGridTime;
  enzo::Real dt_override = enzo::Real(-1);
  enzo::Coord custom_time = enzo::Coord(0);

  static constexpr PhysicsContextOptions Cooling(enzo::Real dt_override_val = enzo::Real(-1)) {
    PhysicsContextOptions opts;
    opts.include_hydro = true;
    opts.include_mhd = true;
    opts.include_species = true;
    opts.include_colours = true;
    opts.include_rt = true;
    opts.include_units = true;
    opts.unit_time_policy = TimeEvalPolicy::AtGridTime;
    opts.expansion_time_policy = TimeEvalPolicy::AtHalfStep;
    opts.dt_override = dt_override_val;
    return opts;
  }

  static constexpr PhysicsContextOptions Hydro(bool with_mhd = false, bool with_cr = false,
                                               bool with_units = true) {
    PhysicsContextOptions opts;
    opts.include_hydro = true;
    opts.include_mhd = with_mhd;
    opts.include_cr = with_cr;
    opts.include_units = with_units;
    return opts;
  }

  static constexpr PhysicsContextOptions AtTime(enzo::Coord t, bool with_mhd = true,
                                                bool with_cr = false) {
    PhysicsContextOptions opts;
    opts.include_hydro = true;
    opts.include_mhd = with_mhd;
    opts.include_cr = with_cr;
    opts.include_units = true;
    opts.unit_time_policy = TimeEvalPolicy::AtCustomTime;
    opts.expansion_time_policy = TimeEvalPolicy::AtCustomTime;
    opts.custom_time = t;
    return opts;
  }
};

struct GridPhysicsContext {
  enzo::Int size = 1;
  HydroFieldIndices hydro;
  MHDFieldIndices mhd;
  SpeciesFieldIndices species;
  ColourFieldIndices colours;
  RTFieldIndices rt;
  CosmoUnitContext units;
};

}  // namespace ctx
}  // namespace enzo

#endif  // ENZO_GRID_CONTEXT_DEFINED__
