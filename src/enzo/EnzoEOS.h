/***********************************************************************
/
/  CENTRALIZED EOS, DUAL-ENERGY, & FIXED-B MHD ENERGY PRIMITIVES
/
/  Single-source physics helpers for:
/    - Equations of state (EOSType 0..7) with precomputed per-grid units
/    - NaN-safe floors
/    - Hydro / DualEnergyFormalism / ZEUS / MHD internal & total energy
/    - Fixed-B mass & thermal energy updates (preserving volumetric 0.5*B^2)
/    - Minimum pressure support coefficient
/
/  Define ENZO_EOS_PURE_CORE before including this header to compile the
/  pure C++ kernels without Enzo global_data.h / units.h dependencies
/  (used by standalone unit tests linked only against enzo_core).
/
************************************************************************/

#ifndef ENZO_EOS_H_
#define ENZO_EOS_H_

#include <cmath>

#include "EnzoPhysConstants.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"

#ifndef ENZO_EOS_PURE_CORE
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "units.h"
#endif

namespace enzo::eos {

enum class Mode : enzo::Int {
  Barotropic = 0,
  FromPressureRho = 1,
  FromInternalEnergyRho = 2,
};

struct UnitScale {
  double density_units = 1.0;
  double velocity_units = 1.0;
};

struct Params {
  enzo::Int eos_type = 0;
  Real gamma = static_cast<Real>(5.0 / 3.0);
  double eos_gamma = 1.0;
  double eos_cs = 0.0;
  double eos_critical_density = 0.0;
  UnitScale units{};
};

constexpr bool is_barotropic(enzo::Int eos_type) noexcept {
  return (eos_type >= 1 && eos_type <= 5) || (eos_type == 7);
}

constexpr bool needs_units(enzo::Int eos_type) noexcept {
  return (eos_type == 1) || (eos_type == 2) || (eos_type == 6) || (eos_type == 7);
}

// NaN-safe floor: if val is NaN or < floor_val, returns floor_val.
constexpr Real apply_floor(Real val, Real floor_val) noexcept {
  return !(val >= floor_val) ? floor_val : val;
}

constexpr Real kinetic_specific(Real vx, Real vy = static_cast<Real>(0),
                                Real vz = static_cast<Real>(0)) noexcept {
  return static_cast<Real>(0.5) * (vx * vx + vy * vy + vz * vz);
}

constexpr Real magnetic_specific(Real rho, Real bx, Real by, Real bz, bool is_mhd) noexcept {
  return is_mhd ? (static_cast<Real>(0.5) * (bx * bx + by * by + bz * bz) / rho)
                : static_cast<Real>(0);
}

constexpr Real extract_internal_energy(Real total_or_gas_energy, Real gas_energy_field, Real rho,
                                       Real vx, Real vy, Real vz, Real bx, Real by, Real bz,
                                       bool dual_energy, bool is_mhd,
                                       bool is_zeus = false) noexcept {
  if (is_zeus) {
    return total_or_gas_energy;
  }
  if (dual_energy) {
    return gas_energy_field;
  }
  return total_or_gas_energy - kinetic_specific(vx, vy, vz) -
         magnetic_specific(rho, bx, by, bz, is_mhd);
}

constexpr Real compose_total_energy(Real internal_energy, Real rho, Real vx, Real vy, Real vz,
                                    Real bx, Real by, Real bz, bool is_mhd,
                                    bool is_zeus = false) noexcept {
  if (is_zeus) {
    return internal_energy;
  }
  return internal_energy + kinetic_specific(vx, vy, vz) +
         magnetic_specific(rho, bx, by, bz, is_mhd);
}

// Reconstructs TotalEnergy (and co-updates GasEnergy under DualEnergyFormalism)
// after gas mass, velocity, or thermal energy changes while holding volumetric
// magnetic energy density 0.5*B^2 fixed.
inline void update_mass_and_thermal_at_fixed_B(Real rho_new, Real vx_new, Real vy_new, Real vz_new,
                                               Real bx, Real by, Real bz, Real ge_new,
                                               Real &te_inout, Real *ge_ptr, bool dual_energy,
                                               bool is_mhd, bool is_zeus = false) noexcept {
  if (dual_energy && ge_ptr != nullptr && !is_zeus) {
    *ge_ptr = ge_new;
  }
  te_inout =
      compose_total_energy(ge_new, rho_new, vx_new, vy_new, vz_new, bx, by, bz, is_mhd, is_zeus);
}

inline Real barotropic_internal_energy(Real poverrho, Real gamma_eff) noexcept {
  const Real gm1 = gamma_eff - static_cast<Real>(1.0);
  return (enzo::abs(gm1) > static_cast<Real>(10.0) * enzo::real_epsilon) ? (poverrho / gm1)
                                                                         : poverrho;
}

inline Real minimum_support_energy_coeff(Real grav_const_code, Real gamma, Real cosmo_a,
                                         Real support_param, Coord cell_width) noexcept {
  const Real gm1 = gamma - static_cast<Real>(1.0);
  if (enzo::abs(gm1) <= static_cast<Real>(10.0) * enzo::real_epsilon) {
    return static_cast<Real>(0.0);
  }
  const Real cosmo_factor = static_cast<Real>(1.0) / cosmo_a;
  const Real dx = static_cast<Real>(cell_width);
  const Real pi_r = static_cast<Real>(enzo::phys::pi);
  return grav_const_code / (static_cast<Real>(4.0) * pi_r) / (pi_r * (gamma * gm1)) * cosmo_factor *
         support_param * dx * dx;
}

inline void eval(Real &p, Real rho, Real &e, Real &h, Real &cs, Real &dpdrho, Real &dpde, Mode mode,
                 const Params &params) noexcept {
  Real poverrho = static_cast<Real>(0.0);
  const enzo::Int eostype = params.eos_type;

  if (eostype == 0) {
    if (mode == Mode::FromPressureRho) {
      poverrho = p / rho;
      e = barotropic_internal_energy(poverrho, params.gamma);
    } else {
      p = (params.gamma - static_cast<Real>(1.0)) * rho * e;
      poverrho = p / rho;
    }

    dpdrho = poverrho;
    dpde = (params.gamma - static_cast<Real>(1.0)) * rho;
    h = e + poverrho;
    cs = std::sqrt(params.gamma * poverrho);
    return;
  }

  if (eostype == 1) {
    const double c_s = params.eos_cs;
    const double rho_cr = params.eos_critical_density / params.units.density_units;
    const double ratio_pow = std::pow(static_cast<double>(rho) / rho_cr, params.eos_gamma - 1.0);

    cs = static_cast<Real>(c_s * std::sqrt(1.0 + params.eos_gamma * ratio_pow));
    p = static_cast<Real>(static_cast<double>(rho) * c_s * c_s * (1.0 + ratio_pow));

    poverrho = p / rho;
    e = barotropic_internal_energy(poverrho, params.gamma);
    dpdrho = static_cast<Real>(1.0);
    dpde = static_cast<Real>(1.0);
    h = e + poverrho;
    return;
  }

  if (eostype == 2) {
    const double c_s = params.eos_cs;
    const double rho_cr = params.eos_critical_density / params.units.density_units;
    const double exp_idx = (static_cast<double>(rho) <= rho_cr) ? -0.125 : 0.05;

    cs = static_cast<Real>(c_s * std::pow(static_cast<double>(rho) / rho_cr, exp_idx));
    p = rho * cs * cs;

    poverrho = p / rho;
    e = barotropic_internal_energy(poverrho, params.gamma);
    dpdrho = static_cast<Real>(1.0);
    dpde = static_cast<Real>(1.0);
    h = e + poverrho;
    return;
  }

  if (eostype == 3) {
    cs = static_cast<Real>(params.eos_cs);
    p = rho * cs * cs;
    poverrho = p / rho;
    e = barotropic_internal_energy(poverrho, params.gamma);
    dpdrho = static_cast<Real>(1.0);
    dpde = static_cast<Real>(1.0);
    h = e + poverrho;
    return;
  }

  if (eostype == 4) {
    const double rho_d = static_cast<double>(rho);
    cs = static_cast<Real>(params.eos_cs * std::sqrt(params.eos_critical_density +
                                                     1.0 / (1.0 + rho_d * std::sqrt(rho_d))));
    p = rho * cs * cs;
    poverrho = p / rho;
    e = barotropic_internal_energy(poverrho, params.gamma);
    dpdrho = static_cast<Real>(1.0);
    dpde = static_cast<Real>(1.0);
    h = e + poverrho;
    return;
  }

  if (eostype == 5) {
    const double c_s = params.eos_cs;
    const double rho_d = static_cast<double>(rho);
    cs = (rho > static_cast<Real>(1.0))
             ? static_cast<Real>(c_s *
                                 std::sqrt(enzo::max(1.0 / (rho_d * std::sqrt(rho_d)), 1.0e-3)))
             : static_cast<Real>(c_s);
    p = rho * cs * cs;
    poverrho = p / rho;
    e = barotropic_internal_energy(poverrho, params.gamma);
    dpdrho = static_cast<Real>(1.0);
    dpde = static_cast<Real>(1.0);
    h = e + poverrho;
    return;
  }

  if (eostype == 6) {
    const double rho_cr = params.eos_critical_density / params.units.density_units;
    const double velu = params.units.velocity_units;
    double pmin = 1.0e4 * rho_cr / enzo::phys::mh * enzo::phys::kboltz / (velu * velu);
    const double r_ratio = static_cast<double>(rho) / rho_cr;
    pmin *= r_ratio * r_ratio;  // effective gamma = 2 at high density

    if (mode == Mode::FromPressureRho) {
      poverrho = p / rho;
      e = barotropic_internal_energy(poverrho, params.gamma);
    } else {
      p = (params.gamma - static_cast<Real>(1.0)) * rho * e + static_cast<Real>(pmin);
      poverrho = p / rho;
    }

    dpdrho = poverrho;
    dpde = (params.gamma - static_cast<Real>(1.0)) * rho;
    h = e + poverrho;
    cs = std::sqrt(params.gamma * poverrho);
    return;
  }

  if (eostype == 7) {
    const double rho_cr = 1.0e-15 / params.units.density_units;
    const double c_s = params.eos_cs;
    const double ratio = static_cast<double>(rho) / rho_cr;
    double new_gamma = 0.0;

    if (ratio <= 0.25) {
      new_gamma = static_cast<double>(params.gamma);
    } else if (ratio <= 5.0) {
      new_gamma = 1.1;
    } else {
      new_gamma = 4.0 / 3.0;
    }
    cs = static_cast<Real>(c_s * std::pow(ratio, new_gamma));

    p = rho * cs * cs;
    poverrho = p / rho;
    e = barotropic_internal_energy(poverrho, static_cast<Real>(new_gamma));
    dpdrho = static_cast<Real>(1.0);
    dpde = static_cast<Real>(1.0);
    h = e + poverrho;
    return;
  }

  // Fallback for unrecognized eostype: ensure all output parameters are defined.
  if (mode == Mode::FromPressureRho) {
    e = static_cast<Real>(0.0);
  } else {
    p = static_cast<Real>(0.0);
  }
  h = static_cast<Real>(0.0);
  cs = static_cast<Real>(0.0);
  dpdrho = static_cast<Real>(0.0);
  dpde = static_cast<Real>(0.0);
}

#ifndef ENZO_EOS_PURE_CORE

inline bool is_mhd_active() noexcept {
  return (UseMHD != 0) || (UseMHDCT != 0) || (HydroMethod == MHD_RK) || (HydroMethod == MHD_Li);
}

inline bool is_zeus_hydro() noexcept {
  return HydroMethod == Zeus_Hydro;
}

inline UnitScale make_unit_scale(FLOAT time) {
  UnitScale u{};
  if (ComovingCoordinates) {
    Real denu = static_cast<Real>(1.0), lenu = static_cast<Real>(1.0);
    Real tempu = static_cast<Real>(1.0), tu = static_cast<Real>(1.0);
    Real velu = static_cast<Real>(1.0);
    GetUnits(&denu, &lenu, &tempu, &tu, &velu, time);
    u.density_units = static_cast<double>(denu);
    u.velocity_units = static_cast<double>(velu);
  } else {
    u.density_units = static_cast<double>(GlobalDensityUnits);
    u.velocity_units =
        static_cast<double>(GlobalLengthUnits) / static_cast<double>(GlobalTimeUnits);
  }
  return u;
}

inline Params make_params(Eint eos_type, const UnitScale &units) noexcept {
  Params params{};
  params.eos_type = eos_type;
  params.gamma = Gamma;
  params.eos_gamma = static_cast<double>(EOSGamma);
  params.eos_cs = static_cast<double>(EOSSoundSpeed);
  params.eos_critical_density = static_cast<double>(EOSCriticalDensity);
  params.units = units;
  return params;
}

inline Params make_params_at_time(Eint eos_type, FLOAT time) {
  UnitScale units{};
  if (needs_units(eos_type)) {
    units = make_unit_scale(time);
  }
  return make_params(eos_type, units);
}

#endif  // ENZO_EOS_PURE_CORE

}  // namespace enzo::eos

#endif  // ENZO_EOS_H_
