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

#include <cstring>

#include "EnzoGridContextFwd.h"
#include "EnzoTypes.h"

namespace enzo {
namespace ctx {

// Resolves the evaluation epoch (AtGridTime, AtHalfStep = grid_time + 0.5*dt, or
// AtCustomTime) in code time units.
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
  int Dens = 0;
  int GE = 0;
  int Vel1 = 0;
  int Vel2 = 0;
  int Vel3 = 0;
  int TE = 0;
  int CR = 0;
};

struct MHDFieldIndices {
  int B1 = 0;
  int B2 = 0;
  int B3 = 0;
  int Phi = 0;
  bool active = false;
};

struct SpeciesFieldIndices {
  int De = 0;
  int HI = 0;
  int HII = 0;
  int HeI = 0;
  int HeII = 0;
  int HeIII = 0;
  int HM = 0;
  int H2I = 0;
  int H2II = 0;
  int DI = 0;
  int DII = 0;
  int HDI = 0;
};

struct ColourFieldIndices {
  int SNColour = -1;
  int Metal = -1;
  int MetalIa = -1;
  int MetalII = -1;
  int MBHColour = -1;
  int Galaxy1Colour = -1;
  int Galaxy2Colour = -1;

  constexpr bool has_metals() const noexcept { return (Metal != -1) || (SNColour != -1); }

  constexpr int primary_metal() const noexcept { return (Metal != -1) ? Metal : SNColour; }
};

struct RTFieldIndices {
  int kphHI = 0;
  int gamma = 0;
  int kphHeI = 0;
  int kphHeII = 0;
  int kdissH2I = 0;
  int kphHM = 0;
  int kdissH2II = 0;
  int fuvRate = -1;
  int peHeating = -1;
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

  // Preset for cooling/chemistry loops: units at AtGridTime, expansion at AtHalfStep,
  // enabling hydro, MHD, primordial species, metal colours, and RT rate fields.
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

  // Preset for hydro/MHD step setup at AtGridTime with optional MHD, CR, and units.
  static constexpr PhysicsContextOptions Hydro(bool with_mhd = false, bool with_cr = false,
                                               bool with_units = true) {
    PhysicsContextOptions opts;
    opts.include_hydro = true;
    opts.include_mhd = with_mhd;
    opts.include_cr = with_cr;
    opts.include_units = with_units;
    return opts;
  }

  // Preset evaluating both unit factors and cosmological expansion at code time t.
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
  int size = 1;
  HydroFieldIndices hydro;
  MHDFieldIndices mhd;
  SpeciesFieldIndices species;
  ColourFieldIndices colours;
  RTFieldIndices rt;
  CosmoUnitContext units;
};

// Reusable memo cache keyed on a grid's `(num_fields, FieldType[0..num_fields))`
// layout. Eliminates ad-hoc per-file `std::memcmp(g->FieldType, cached_ft, ...)`
// boilerplate across batched level loops.
template <typename MetaT, int kMaxFields = 64>
struct FieldLayoutMemo {
  bool valid = false;
  int num_fields = 0;
  int field_types[kMaxFields]{};
  MetaT meta{};

  bool matches(int nf, const int *ft) const noexcept {
    return valid && nf == num_fields && nf >= 0 && nf <= kMaxFields &&
           std::memcmp(ft, field_types, static_cast<std::size_t>(nf) * sizeof(int)) == 0;
  }

  void store(int nf, const int *ft, const MetaT &m) noexcept {
    meta = m;
    if (nf >= 0 && nf <= kMaxFields) {
      num_fields = nf;
      std::memcpy(field_types, ft, static_cast<std::size_t>(nf) * sizeof(int));
      valid = true;
    } else {
      valid = false;
    }
  }
};

}  // namespace ctx
}  // namespace enzo

#endif  // ENZO_GRID_CONTEXT_DEFINED__
