/***********************************************************************
/
/  CENTRALIZED SINGLE-SOURCE CPU/GPU EOS, DUAL-ENERGY, & MHD PRIMITIVES
/
/  Single-source target-offloadable physics helpers for:
/    - Equations of state (EOSType 0..7) with precomputed per-grid units
/    - NaN-safe floors
/    - Hydro / DualEnergyFormalism / ZEUS / MHD internal & total energy
/    - Fixed-B mass & thermal energy updates (preserving volumetric 0.5*B^2)
/    - H2 rotational-vibrational effective gamma (MultiSpecies > 1)
/    - Cell pressure & sound-speed evaluation (with CR and min support)
/    - Minimum pressure support coefficient
/
/  Define ENZO_EOS_PURE_CORE before including this header to compile the
/  pure C++ kernels without Enzo global_data.h / units.h dependencies
/  (used by standalone unit tests linked only against enzo_core).
/
************************************************************************/

#ifndef ENZO_EOS_H_
#define ENZO_EOS_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cmath>
#endif

#include "EnzoPhysConstants.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"

#if !defined(ENZO_EOS_PURE_CORE) && !defined(ENZO_GPU_GRAPH_DEVICE)
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "units.h"
#endif

namespace enzo::eos {

enum class Mode : int {
  Barotropic = 0,
  FromPressureRho = 1,
  FromInternalEnergyRho = 2,
};

#if !(defined(ENZO_GRAPH_OPENCL_CPP) && defined(CONFIG_BFLOAT_4))
struct UnitScale {
  double density_units = 1.0;
  double velocity_units = 1.0;
};

struct Params {
  int eos_type = 0;
  Real gamma = static_cast<Real>(5.0 / 3.0);
  double eos_gamma = 1.0;
  double eos_cs = 0.0;
  double eos_critical_density = 0.0;
  UnitScale units{};
};
#endif

struct FieldIndexBundle {
  int dens = -1;
  int ge = -1;
  int te = -1;
  int vel1 = -1;
  int vel2 = -1;
  int vel3 = -1;
  int b1 = -1;
  int b2 = -1;
  int b3 = -1;
  int cr = -1;
  int de = -1;
  int hi = -1;
  int hii = -1;
  int hei = -1;
  int heii = -1;
  int heiii = -1;
  int h2i = -1;
  int h2ii = -1;
};

struct EOSParams {
  int rank = 3;
  int max_vel_index = 3;
  int hydro_method = 0;
  int equation_of_state = 0;
  int eos_type = 0;
  int dual_energy = 0;
  int use_mhd = 0;
  int use_mhd_ct = 0;
  int pressure_free = 0;
  int multi_species = 0;
  int cr_model = 0;
  int include_crs = 0;
  Real gamma = static_cast<Real>(5.0 / 3.0);
  Real cr_gamma = static_cast<Real>(4.0 / 3.0);
  Real iso_cs = static_cast<Real>(1.0);
  Real eos_cs = static_cast<Real>(1.0);
  Real eos_gamma = static_cast<Real>(1.4);
  Real eos_rho_cr = static_cast<Real>(1.0);
#if defined(ENZO_GRAPH_OPENCL_CPP) && defined(CONFIG_BFLOAT_4)
  std::uint64_t eos_pmin_coeff_bits = 0;
#else
  double eos_pmin_coeff = 0.0;
#endif
  Real min_support_coeff = static_cast<Real>(0.0);
  Real temp_units = static_cast<Real>(1.0);
  Real tiny_val = static_cast<Real>(1.0e-20);
};

struct RKEOSResult {
  Real pressure;
  Real cs;
};

ENZO_BEGIN_DECLARE_TARGET

inline constexpr int kHydroMethodZeus = 2;
inline constexpr int kHydroMethodHdRk = 3;
inline constexpr int kHydroMethodMhdRk = 4;

#if !defined(ENZO_EOS_PURE_CORE) && !defined(ENZO_GPU_GRAPH_DEVICE)
static_assert(static_cast<int>(Zeus_Hydro) == kHydroMethodZeus,
              "kHydroMethodZeus must match Zeus_Hydro enum value");
static_assert(static_cast<int>(HD_RK) == kHydroMethodHdRk,
              "kHydroMethodHdRk must match HD_RK enum value");
static_assert(static_cast<int>(MHD_RK) == kHydroMethodMhdRk,
              "kHydroMethodMhdRk must match MHD_RK enum value");
#endif

ENZO_HD constexpr bool is_barotropic(int eos_type) noexcept {
  return (eos_type >= 1 && eos_type <= 5) || (eos_type == 7);
}

ENZO_HD constexpr bool needs_units(int eos_type) noexcept {
  return (eos_type == 1) || (eos_type == 2) || (eos_type == 6) || (eos_type == 7);
}

// NaN-safe floor: if val is NaN or < floor_val, returns floor_val.
ENZO_HD constexpr Real apply_floor(Real val, Real floor_val) noexcept {
  return !(val >= floor_val) ? floor_val : val;
}

ENZO_HD constexpr Real kinetic_specific(Real vx, Real vy = static_cast<Real>(0),
                                        Real vz = static_cast<Real>(0)) noexcept {
  return static_cast<Real>(0.5) * (vx * vx + vy * vy + vz * vz);
}

// Specific kinetic energy 0.5 * |v|^2 over max_vel_idx dimensions (0 for ZEUS hydro,
// where TotalEnergy directly stores internal energy).
ENZO_HD constexpr Real kinetic_energy_spec(Real vx, Real vy, Real vz, int max_vel_idx,
                                           bool zeus_hydro) noexcept {
  if (zeus_hydro) {
    return static_cast<Real>(0.0);
  }
  Real v2 = vx * vx;
  if (max_vel_idx > 1) {
    v2 += vy * vy;
  }
  if (max_vel_idx > 2) {
    v2 += vz * vz;
  }
  return static_cast<Real>(0.5) * v2;
}

ENZO_HD constexpr Real magnetic_specific(Real rho, Real bx, Real by, Real bz,
                                         bool is_mhd) noexcept {
  return is_mhd ? (static_cast<Real>(0.5) * (bx * bx + by * by + bz * bz) / rho)
                : static_cast<Real>(0);
}

// Extracts specific internal energy e (code velocity^2) from total_or_gas_energy and
// gas_energy_field, accounting for ZEUS, DualEnergyFormalism, and 0.5*B^2/rho subtraction.
ENZO_HD constexpr Real extract_internal_energy(Real total_or_gas_energy, Real gas_energy_field,
                                               Real rho, Real vx, Real vy, Real vz, Real bx,
                                               Real by, Real bz, bool dual_energy, bool is_mhd,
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

// Composes specific total energy e + 0.5*v^2 + (0.5*B^2/rho if is_mhd) in code velocity^2,
// returning internal_energy directly for ZEUS hydro.
ENZO_HD constexpr Real compose_total_energy(Real internal_energy, Real rho, Real vx, Real vy,
                                            Real vz, Real bx, Real by, Real bz, bool is_mhd,
                                            bool is_zeus = false) noexcept {
  if (is_zeus) {
    return internal_energy;
  }
  return internal_energy + kinetic_specific(vx, vy, vz) +
         magnetic_specific(rho, bx, by, bz, is_mhd);
}

// Updates TotalEnergy incrementally by the radiative cooling/heating change
// in GasEnergy so pure-hydro DualEnergyFormalism runs do not implicitly force
// an Eta1 = 1 resynchronization (TotalEnergy = GasEnergy + E_kin) on every
// cooling step (matching native Enzo solve_rate_cool / RateCoolKernels).
ENZO_HD constexpr Real apply_dual_energy_cooling_delta(Real total_energy_old, Real gas_energy_old,
                                                       Real gas_energy_new) noexcept {
  return total_energy_old + (gas_energy_new - gas_energy_old);
}

// Reconstructs specific total energy from ge by adding rank-dimensional specific kinetic
// energy and optional specific MHD magnetic energy.
ENZO_HD inline Real restore_total_energy(Real ge, Real rho, Real vx, Real vy, Real vz, Real bx,
                                         Real by, Real bz, int rank, bool include_mhd) noexcept {
  Real etot = ge + static_cast<Real>(0.5) * vx * vx;
  if (rank > 1) {
    etot += static_cast<Real>(0.5) * vy * vy;
  }
  if (rank > 2) {
    etot += static_cast<Real>(0.5) * vz * vz;
  }
  if (include_mhd) {
    etot += magnetic_specific(rho, bx, by, bz, true);
  }
  return etot;
}

// Reconstructs TotalEnergy (and co-updates GasEnergy under DualEnergyFormalism)
// after gas mass, velocity, or thermal energy changes while holding volumetric
// magnetic energy density 0.5*B^2 fixed.
ENZO_HD inline void update_mass_and_thermal_at_fixed_B(Real rho_new, Real vx_new, Real vy_new,
                                                       Real vz_new, Real bx, Real by, Real bz,
                                                       Real ge_new, Real &te_inout, Real *ge_ptr,
                                                       bool dual_energy, bool is_mhd,
                                                       bool is_zeus = false) noexcept {
  if (dual_energy && ge_ptr != nullptr && !is_zeus) {
    *ge_ptr = ge_new;
  }
  te_inout =
      compose_total_energy(ge_new, rho_new, vx_new, vy_new, vz_new, bx, by, bz, is_mhd, is_zeus);
}

ENZO_HD inline Real barotropic_internal_energy(Real poverrho, Real gamma_eff) noexcept {
  const Real gm1 = gamma_eff - static_cast<Real>(1.0);
  return (enzo::abs(gm1) > static_cast<Real>(10.0) * enzo::real_epsilon) ? (poverrho / gm1)
                                                                         : poverrho;
}

// Computes code-unit Jeans minimum-pressure-support energy coefficient
// G/(4*pi^2 * gamma*(gamma-1)) * (support_param / a) * dx^2 (0 when gamma == 1), where
// cell_width matches the coordinate frame of grav_const_code.
ENZO_HD inline Real minimum_support_energy_coeff(Real grav_const_code, Real gamma, Real cosmo_a,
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

// Effective adiabatic index gamma1 accounting for H2 rotational-vibrational excitation.
ENZO_HD inline Real compute_h2_gamma_eff(Real temp, Real num_dens, Real n_h2, Real gamma) noexcept {
  const Real gm1 = gamma - static_cast<Real>(1.0);
  if (enzo::abs(gm1) <= static_cast<Real>(10.0) * enzo::real_epsilon) {
    return static_cast<Real>(1.0);
  }
  if (num_dens <= static_cast<Real>(0.0)) {
    return gamma;
  }
  Real gamma_h2_inv = static_cast<Real>(2.5);
  if (temp > static_cast<Real>(0.0) && n_h2 / num_dens > static_cast<Real>(1.0e-3)) {
    const Real x = static_cast<Real>(6100.0) / temp;
    if (x < static_cast<Real>(1.0e-3)) {
      gamma_h2_inv = static_cast<Real>(3.5);
    } else if (x < static_cast<Real>(10.0)) {
      const Real ex = enzo::exp(x);
      const Real exm1 = ex - static_cast<Real>(1.0);
      gamma_h2_inv = static_cast<Real>(0.5) *
                     (static_cast<Real>(5.0) + static_cast<Real>(2.0) * x * x * ex / (exm1 * exm1));
    }
  }
  const Real gamma_inv = static_cast<Real>(1.0) / gm1;
  return static_cast<Real>(1.0) + (n_h2 + num_dens) / (n_h2 * gamma_h2_inv + num_dens * gamma_inv);
}

// Evaluates H2 rovibrational (gamma1 - 1) given pre-floored ideal pressure p,
// non-H2 number density nd, H2 number density nh2, inv_gm1 = 1 / (gamma - 1), and temp_units.
ENZO_HD inline Real compute_h2_gamma1_m1(Real p, Real nd, Real nh2, Real inv_gm1,
                                         Real temp_units) noexcept {
  Real gh2_inv = static_cast<Real>(2.5);
  if (nh2 / nd > static_cast<Real>(1.0e-3)) {
    const Real temp = enzo::max(temp_units * p / (nd + nh2), static_cast<Real>(1.0));
    const Real x = static_cast<Real>(6100.0) / temp;
    if (x < static_cast<Real>(1.0e-3)) {
      gh2_inv = static_cast<Real>(3.5);
    } else if (x < static_cast<Real>(10.0)) {
      const Real ex = enzo::exp(x);
      const Real exm1 = ex - static_cast<Real>(1.0);
      gh2_inv = static_cast<Real>(0.5) *
                (static_cast<Real>(5.0) + static_cast<Real>(2.0) * x * x * ex / (exm1 * exm1));
    }
  }
  const Real gamma1 = static_cast<Real>(1.0) + (nh2 + nd) / (nh2 * gh2_inv + nd * inv_gm1);
  return gamma1 - static_cast<Real>(1.0);
}

// Evaluates Enzo's ideal-gas and barotropic equations of state (EOSType 0..7) in code
// units for pressure p, specific internal energy e, enthalpy h, sound speed cs, and
// derivatives dpdrho, dpde. Invoked by EOS() wrappers and Riemann/hydro solvers.
//
// Physics: Ideal gamma-law (0), Machacek/Abel/Li polytropes (1, 2), isothermal (3),
// two-phase ISM and Bonnor-Ebert curves (4, 5), ideal gas with a 10^4 K rho^2 floor (6),
// and piecewise collapse polytrope (7).
//
// Step 1: Evaluate ideal gamma-law (eostype == 0) in FromPressureRho or energy mode.
// Step 2: Dispatch barotropic and floor-augmented eostype 1..7 curves using params.units.
// Step 3: Zero-initialize outputs for unrecognized eostype values.
//
// Target-offloadable pure-value kernel (ENZO_BEGIN_DECLARE_TARGET); reads no globals.
#if !(defined(ENZO_GRAPH_OPENCL_CPP) && defined(CONFIG_BFLOAT_4))
ENZO_HD inline void eval(Real &p, Real rho, Real &e, Real &h, Real &cs, Real &dpdrho, Real &dpde,
                         Mode mode, const Params &params) noexcept {
  Real poverrho = static_cast<Real>(0.0);
  const int eostype = params.eos_type;

  // Step 1: Ideal gamma-law EOS (eostype == 0).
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
    cs = enzo::sqrt(params.gamma * poverrho);
    return;
  }

  // Step 2: Polytropic, isothermal, and pressure-floor EOS variants (eostype 1..7).
  // Type 1: Machacek et al. (2001) stiffened polytrope above critical density rho_cr.
  if (eostype == 1) {
    const double c_s = params.eos_cs;
    const double rho_cr = params.eos_critical_density / params.units.density_units;
    const double ratio_pow = enzo::pow(static_cast<double>(rho) / rho_cr, params.eos_gamma - 1.0);

    cs = static_cast<Real>(c_s * enzo::sqrt(1.0 + params.eos_gamma * ratio_pow));
    p = static_cast<Real>(static_cast<double>(rho) * c_s * c_s * (1.0 + ratio_pow));

    poverrho = p / rho;
    e = barotropic_internal_energy(poverrho, params.gamma);
    dpdrho = static_cast<Real>(1.0);
    dpde = static_cast<Real>(1.0);
    h = e + poverrho;
    return;
  }

  // Type 2: Piecewise barotropic polytrope (softened index -0.125 below rho_cr, 0.05 above).
  if (eostype == 2) {
    const double c_s = params.eos_cs;
    const double rho_cr = params.eos_critical_density / params.units.density_units;
    const double exp_idx = (static_cast<double>(rho) <= rho_cr) ? -0.125 : 0.05;

    cs = static_cast<Real>(c_s * enzo::pow(static_cast<double>(rho) / rho_cr, exp_idx));
    p = rho * cs * cs;

    poverrho = p / rho;
    e = barotropic_internal_energy(poverrho, params.gamma);
    dpdrho = static_cast<Real>(1.0);
    dpde = static_cast<Real>(1.0);
    h = e + poverrho;
    return;
  }

  // Type 3: Purely isothermal EOS with constant sound speed eos_cs.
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

  // Type 4: Density-softened Bonnor-Ebert / ISM sound-speed curve.
  if (eostype == 4) {
    const double rho_d = static_cast<double>(rho);
    cs = static_cast<Real>(params.eos_cs * enzo::sqrt(params.eos_critical_density +
                                                      1.0 / (1.0 + rho_d * enzo::sqrt(rho_d))));
    p = rho * cs * cs;
    poverrho = p / rho;
    e = barotropic_internal_energy(poverrho, params.gamma);
    dpdrho = static_cast<Real>(1.0);
    dpde = static_cast<Real>(1.0);
    h = e + poverrho;
    return;
  }

  // Type 5: Clamped power-law sound-speed drop above unit density.
  if (eostype == 5) {
    const double c_s = params.eos_cs;
    const double rho_d = static_cast<double>(rho);
    cs = (rho > static_cast<Real>(1.0))
             ? static_cast<Real>(c_s *
                                 enzo::sqrt(enzo::max(1.0 / (rho_d * enzo::sqrt(rho_d)), 1.0e-3)))
             : static_cast<Real>(c_s);
    p = rho * cs * cs;
    poverrho = p / rho;
    e = barotropic_internal_energy(poverrho, params.gamma);
    dpdrho = static_cast<Real>(1.0);
    dpde = static_cast<Real>(1.0);
    h = e + poverrho;
    return;
  }

  // Type 6: Ideal gamma-law plus a 10^4 K (rho/rho_cr)^2 pressure floor (gamma_eff = 2).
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
    cs = enzo::sqrt(params.gamma * poverrho);
    return;
  }

  // Type 7: Three-segment collapse polytrope around 1e-15 g/cm^3 critical density.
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
    cs = static_cast<Real>(c_s * enzo::pow(ratio, new_gamma));

    p = rho * cs * cs;
    poverrho = p / rho;
    e = barotropic_internal_energy(poverrho, static_cast<Real>(new_gamma));
    dpdrho = static_cast<Real>(1.0);
    dpde = static_cast<Real>(1.0);
    h = e + poverrho;
    return;
  }

  // Step 3: Fallback for unrecognized eostype: ensure all output parameters are defined.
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
#endif  // !(defined(ENZO_GRAPH_OPENCL_CPP) && defined(CONFIG_BFLOAT_4))

// Evaluates code-unit pressure and sound speed from (rho, eint) for RK hydro/MHD solvers
// across eos_type 0..7 using pre-normalized EOSParams (eos_rho_cr, eos_pmin_coeff).
// Target-offloadable pure kernel (ENZO_BEGIN_DECLARE_TARGET); reads no globals.
ENZO_HD inline RKEOSResult compute_rk_eos_mode2(Real rho, Real eint, EOSParams p) noexcept {
  RKEOSResult res{static_cast<Real>(0.0), static_cast<Real>(0.0)};
  const Real gm1 = enzo::max(p.gamma - static_cast<Real>(1.0), p.tiny_val);
  if (p.eos_type == 0) {
    res.pressure = gm1 * rho * eint;
    const Real poverrho = res.pressure / rho;
    res.cs = enzo::sqrt(p.gamma * poverrho);
    return res;
  }
  // Barotropic polytropes (types 1..2) and constant-cs isothermal curve (type 3).
  if (p.eos_type == 1) {
    const Real ratio = enzo::max(rho / p.eos_rho_cr, p.tiny_val);
    const Real term = enzo::pow(ratio, p.eos_gamma - static_cast<Real>(1.0));
    res.cs = p.eos_cs * enzo::sqrt(static_cast<Real>(1.0) + p.eos_gamma * term);
    res.pressure = rho * p.eos_cs * p.eos_cs * (static_cast<Real>(1.0) + term);
    return res;
  }
  if (p.eos_type == 2) {
    const Real ratio = enzo::max(rho / p.eos_rho_cr, p.tiny_val);
    const Real expnt = (rho <= p.eos_rho_cr) ? static_cast<Real>(-0.125) : static_cast<Real>(0.05);
    res.cs = p.eos_cs * enzo::pow(ratio, expnt);
    res.pressure = rho * res.cs * res.cs;
    return res;
  }
  if (p.eos_type == 3) {
    res.cs = p.eos_cs;
    res.pressure = rho * res.cs * res.cs;
    return res;
  }
  // Density-softened ISM/collapse barotropic curves (types 4..5).
  if (p.eos_type == 4) {
    res.cs = p.eos_cs * enzo::sqrt(p.eos_rho_cr +
                                   static_cast<Real>(1.0) /
                                       (static_cast<Real>(1.0) +
                                        rho * enzo::sqrt(enzo::max(rho, static_cast<Real>(0.0)))));
    res.pressure = rho * res.cs * res.cs;
    return res;
  }
  if (p.eos_type == 5) {
    res.cs = (rho > static_cast<Real>(1.0))
                 ? p.eos_cs * enzo::sqrt(enzo::max(static_cast<Real>(1.0) / (rho * enzo::sqrt(rho)),
                                                   static_cast<Real>(1.0e-3)))
                 : p.eos_cs;
    res.pressure = rho * res.cs * res.cs;
    return res;
  }
  // Ideal gas with 10^4 K rho^2 floor (type 6) and piecewise collapse polytrope (type 7).
  if (p.eos_type == 6) {
#if defined(ENZO_GRAPH_OPENCL_CPP) && defined(CONFIG_BFLOAT_4)
    res.pressure = gm1 * rho * eint;
#else
    const double ratio_d = static_cast<double>(rho) / static_cast<double>(p.eos_rho_cr);
    const double pmin_d = p.eos_pmin_coeff * ratio_d * ratio_d;
    res.pressure = gm1 * rho * eint + static_cast<Real>(pmin_d);
#endif
    const Real poverrho = enzo::max(res.pressure / rho, p.tiny_val);
    res.cs = enzo::sqrt(p.gamma * poverrho);
    return res;
  }
  if (p.eos_type == 7) {
    const Real ratio = rho / enzo::max(p.eos_rho_cr, p.tiny_val);
    Real new_gamma = p.gamma;
    if (ratio > static_cast<Real>(0.25)) {
      new_gamma =
          (ratio <= static_cast<Real>(5.0)) ? static_cast<Real>(1.1) : static_cast<Real>(4.0 / 3.0);
    }
    res.cs = p.eos_cs * enzo::pow(enzo::max(ratio, p.tiny_val), new_gamma);
    res.pressure = rho * res.cs * res.cs;
    return res;
  }
  res.pressure = gm1 * rho * eint;
  res.cs = enzo::sqrt(p.gamma * enzo::max(res.pressure / rho, p.tiny_val));
  return res;
}

ENZO_HD inline void eval_rk_eos_mode2(Real rho, Real eint, const EOSParams &p, Real &pressure,
                                      Real &cs) noexcept {
  const RKEOSResult res = compute_rk_eos_mode2(rho, eint, p);
  pressure = res.pressure;
  cs = res.cs;
}

#ifndef ENZO_EOS_PURE_CORE
// Extracts specific internal energy from (etot, ge) using EOSParams flags (dual_energy,
// Zeus_Hydro, and MHD magnetic energy subtraction). Target-offloadable pure kernel.
ENZO_HD inline Real extract_gas_energy(Real etot, Real ge, Real rho, Real vx, Real vy, Real vz,
                                       Real bx, Real by, Real bz, EOSParams p) noexcept {
  if (p.dual_energy != 0) {
    return ge;
  }
  const bool is_zeus = (p.hydro_method == kHydroMethodZeus);
  Real eint = etot - kinetic_energy_spec(vx, vy, vz, p.max_vel_index, is_zeus);
  if (p.use_mhd != 0 || p.hydro_method == kHydroMethodMhdRk || p.use_mhd_ct != 0) {
    eint -= magnetic_specific(rho, bx, by, bz, true);
  }
  return eint;
}

// Computes total cell pressure in code units from conservative state and EOSParams,
// handling isothermal EOS, barotropic eos_type, Jeans minimum support, MultiSpecies > 1
// H2 rotational-vibrational gamma1, and cosmic-ray pressure. Target-offloadable kernel.
ENZO_HD inline Real compute_cell_pressure(Real rho, Real etot, Real ge, Real vx, Real vy, Real vz,
                                          Real bx, Real by, Real bz, Real cr_dens, Real num_dens,
                                          Real n_h2, EOSParams p) noexcept {
  Real pres = p.tiny_val;
  if (p.equation_of_state == 1) {
    pres = p.iso_cs * p.iso_cs * rho;
  } else if (p.eos_type > 0) {
    const Real eint = extract_gas_energy(etot, ge, rho, vx, vy, vz, bx, by, bz, p);
    pres = compute_rk_eos_mode2(rho, eint, p).pressure;
  } else {
    const Real eint = extract_gas_energy(etot, ge, rho, vx, vy, vz, bx, by, bz, p);
    const Real gm1 = p.gamma - static_cast<Real>(1.0);
    pres = gm1 * rho * eint;
    pres = apply_floor(pres, p.tiny_val);
    const Real min_p = p.min_support_coeff * gm1 * rho * rho;
    if (pres < min_p) {
      pres = min_p;
    }
  }

  const Real gm1_h2 = p.gamma - static_cast<Real>(1.0);
  if (p.multi_species > 1 && p.equation_of_state == 0 &&
      enzo::abs(gm1_h2) > static_cast<Real>(10.0) * enzo::real_epsilon) {
    const Real nd = (num_dens == static_cast<Real>(0.0)) ? p.tiny_val : num_dens;
    const Real temp = enzo::max(p.temp_units * pres / (nd + n_h2), static_cast<Real>(1.0));
    const Real gamma1 = compute_h2_gamma_eff(temp, nd, n_h2, p.gamma);
    pres *= (gamma1 - static_cast<Real>(1.0)) / gm1_h2;
  }

  if (p.cr_model != 0 && p.include_crs != 0) {
    pres += enzo::max((p.cr_gamma - static_cast<Real>(1.0)) * cr_dens, static_cast<Real>(0.0));
  }
  return pres;
}
#endif  // ENZO_EOS_PURE_CORE

ENZO_HD inline Real volumetric_pressure_mhd(Real rho, Real etot_vol, Real ge, Real vx, Real vy,
                                            Real vz, Real bx, Real by, Real bz, Real gamma,
                                            Real iso_cs, int eos_eq, bool dual_energy) noexcept {
  if (eos_eq != 0) {
    return rho * iso_cs * iso_cs;
  }
  const Real gm1 = gamma - static_cast<Real>(1.0);
  if (dual_energy) {
    return ge * rho * gm1;
  }
  const Real ke_vol = static_cast<Real>(0.5) * (vx * vx + vy * vy + vz * vz) * rho;
  const Real me_vol = static_cast<Real>(0.5) * (bx * bx + by * by + bz * bz);
  return gm1 * (etot_vol - ke_vol - me_vol);
}

ENZO_HD inline Real compute_cell_sound_speed(Real rho, Real pres, EOSParams p) noexcept {
  if (p.pressure_free != 0) {
    return p.tiny_val;
  }
  return enzo::max(enzo::sqrt(enzo::max(p.gamma * pres / rho, static_cast<Real>(0.0))), p.tiny_val);
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::eos

namespace enzo::mhd {

// Target-offloadable MHD fast magnetosonic wave-speed helpers.
ENZO_BEGIN_DECLARE_TARGET

// Squared fast magnetosonic speed c_f^2 from squared directional Alfven speed va_comp2,
// total (v_A^2 + c_s^2), and squared adiabatic sound speed cs2.
ENZO_HD inline Real fast_magnetosonic_speed2_from_va2(Real va_comp2, Real total_va2_plus_cs2,
                                                      Real cs2) noexcept {
  const Real disc =
      enzo::max(total_va2_plus_cs2 * total_va2_plus_cs2 - static_cast<Real>(4.0) * cs2 * va_comp2,
                static_cast<Real>(0.0));
  return static_cast<Real>(0.5) * (total_va2_plus_cs2 + enzo::sqrt(disc));
}

ENZO_HD inline Real fast_magnetosonic_speed2(Real bcomp, Real b2, Real rho, Real cs2) noexcept {
  return fast_magnetosonic_speed2_from_va2(bcomp * bcomp / rho, cs2 + b2 / rho, cs2);
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::mhd

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#ifndef ENZO_EOS_PURE_CORE
#include "EnzoHydroConfig.h"
#endif

namespace enzo::eos {

// Vectorized chunked DualEnergyFormalism ideal-gas + MultiSpecies > 1 H2 rovibrational
// pressure kernel shared by grid::ComputePressure and PPM CPU batch pressure evaluation.
// Pass 1 stays branchless/SIMD for the common non-vibrational regime (gamma_H2_inv = 2.5);
// Pass 2 refines cells with n_H2 > 1e-3 * n_nonH2 using compute_h2_gamma1_m1. Host-only.
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
__attribute__((noinline, min_vector_width(512)))
#endif
inline void compute_pressure_dual_h2_chunk(
    int n, enzo::RestrictPtr<Real> pressure, enzo::RestrictPtr<const Real> dens,
    enzo::RestrictPtr<const Real> ge, enzo::RestrictPtr<const Real> de,
    enzo::RestrictPtr<const Real> hi, enzo::RestrictPtr<const Real> hii,
    enzo::RestrictPtr<const Real> he1, enzo::RestrictPtr<const Real> he2,
    enzo::RestrictPtr<const Real> he3, enzo::RestrictPtr<const Real> h2i,
    enzo::RestrictPtr<const Real> h2ii, Real gm1, Real inv_gm1, Real tiny_v, Real min_sup_gm1,
    Real temp_units) noexcept {
  // Pass 1: SIMD evaluation assuming rigid-rotor H2 (gh2_inv = 2.5), flagging warm H2 cells.
  int any_vib = 0;
  for (int i = 0; i < n; ++i) {
    const Real d = dens[i];
    Real p = gm1 * d * ge[i];
    if (!(p >= tiny_v)) {
      p = tiny_v;
    }
    const Real min_p = min_sup_gm1 * d * d;
    if (!(p >= min_p)) {
      p = min_p;
    }
    const Real nd_raw = Real(0.25) * (he1[i] + he2[i] + he3[i]) + hi[i] + hii[i] + de[i];
    const Real nd = (nd_raw == Real(0.0)) ? tiny_v : nd_raw;
    const Real nh2 = Real(0.5) * (h2i[i] + h2ii[i]);
    if (nh2 > Real(0.999e-3) * nd) {
      any_vib = 1;
    }
    const Real gamma1 = Real(1.0) + (nh2 + nd) / (nh2 * Real(2.5) + nd * inv_gm1);
    pressure[i] = p * ((gamma1 - Real(1.0)) / gm1);
  }
  // Pass 2: Scalar vibrational correction for chunks containing significant H2 fraction.
  if (any_vib) {
    for (int i = 0; i < n; ++i) {
      const Real nd_raw = Real(0.25) * (he1[i] + he2[i] + he3[i]) + hi[i] + hii[i] + de[i];
      const Real nd = (nd_raw == Real(0.0)) ? tiny_v : nd_raw;
      const Real nh2 = Real(0.5) * (h2i[i] + h2ii[i]);
      if (nh2 / nd > Real(1.0e-3)) {
        const Real d = dens[i];
        Real p = gm1 * d * ge[i];
        if (!(p >= tiny_v)) {
          p = tiny_v;
        }
        const Real min_p = min_sup_gm1 * d * d;
        if (!(p >= min_p)) {
          p = min_p;
        }
        const Real gamma1_m1 = compute_h2_gamma1_m1(p, nd, nh2, inv_gm1, temp_units);
        pressure[i] = p * (gamma1_m1 / gm1);
      }
    }
  }
}

// Vectorized chunked DualEnergyFormalism ideal-gas pressure kernel (MultiSpecies <= 1)
// with NaN-safe tiny_v and Jeans minimum-support pressure floors. Host-only.
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
__attribute__((noinline, min_vector_width(512)))
#endif
inline void compute_pressure_dual_ideal_chunk(int n, enzo::RestrictPtr<Real> pressure,
                                              enzo::RestrictPtr<const Real> dens,
                                              enzo::RestrictPtr<const Real> ge, Real gm1,
                                              Real tiny_v, Real min_sup_gm1) noexcept {
  for (int i = 0; i < n; ++i) {
    const Real d = dens[i];
    Real p = gm1 * d * ge[i];
    if (!(p >= tiny_v)) {
      p = tiny_v;
    }
    const Real min_p = min_sup_gm1 * d * d;
    if (!(p >= min_p)) {
      p = min_p;
    }
    pressure[i] = p;
  }
}

#ifndef ENZO_EOS_PURE_CORE

inline bool is_mhd_active() noexcept {
  return enzo::hydro::is_mhd(HydroMethod);
}

inline bool is_zeus_hydro() noexcept {
  return HydroMethod == Zeus_Hydro;
}

// Builds a UnitScale (code-to-CGS density and velocity conversion factors) at code time
// for comoving coordinates or from global static units otherwise. Host-only.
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

// Populates Params from global EOS parameters (Gamma, EOSGamma, IsothermalSoundSpeed,
// EOSCriticalDensity) and precomputed CGS unit factors. Host-only.
inline Params make_params(int eos_type, const UnitScale &units) noexcept {
  Params params{};
  params.eos_type = eos_type;
  params.gamma = Gamma;
  params.eos_gamma = static_cast<double>(EOSGamma);
  params.eos_cs = static_cast<double>(IsothermalSoundSpeed);
  params.eos_critical_density = static_cast<double>(EOSCriticalDensity);
  params.units = units;
  return params;
}

inline Params make_params_at_time(int eos_type, FLOAT time) {
  UnitScale units{};
  if (needs_units(eos_type)) {
    units = make_unit_scale(time);
  }
  return make_params(eos_type, units);
}

// Constructs an EOSParams POD bundle on host from global hydro/MHD/CR/species settings and
// precomputed CGS unit scales (denu, velu), normalizing eos_rho_cr and eos_pmin_coeff into
// code units for CPU/GPU cell kernels.
inline EOSParams make_cell_eos_params_with_units(int grid_rank, double denu, double velu,
                                                 Real temp_units = static_cast<Real>(1.0),
                                                 Real min_support_coeff = static_cast<Real>(0.0),
                                                 int include_crs = -1) noexcept {
  EOSParams ep{};
  ep.rank = grid_rank;
  ep.max_vel_index = (MaxVelocityIndex >= grid_rank) ? MaxVelocityIndex : grid_rank;
  if (enzo::hydro::is_mhd(HydroMethod)) {
    ep.max_vel_index = 3;
  }
  ep.hydro_method = static_cast<int>(HydroMethod);
  ep.equation_of_state = (enzo::hydro::is_mhd_ct(HydroMethod) && EOSType == 3) ? 1 : 0;
  ep.eos_type = EOSType;
  ep.dual_energy = DualEnergyFormalism;
  ep.use_mhd = enzo::hydro::is_mhd(HydroMethod) ? 1 : 0;
  ep.use_mhd_ct = enzo::hydro::is_mhd_ct(HydroMethod) ? 1 : 0;
  ep.pressure_free = PressureFree;
  ep.multi_species = MultiSpecies;
  ep.cr_model = CRModel;
  ep.include_crs = (include_crs >= 0) ? include_crs : CRModel;
  ep.gamma = Gamma;
  ep.cr_gamma = CRgamma;
  ep.iso_cs = IsothermalSoundSpeed;
  ep.eos_cs = IsothermalSoundSpeed;
  ep.eos_gamma = EOSGamma;
  // Normalize critical density and type-6 10^4 K pressure-floor coefficient into code units.
  if (EOSType == 4) {
    ep.eos_rho_cr = EOSCriticalDensity;
  } else if (EOSType == 7) {
    ep.eos_rho_cr = (denu > 0.0) ? static_cast<Real>(1.0e-15 / denu) : static_cast<Real>(1.0e-15);
  } else {
    const double rho_cr_code =
        (denu > 0.0) ? (static_cast<double>(EOSCriticalDensity) / denu) : 1.0;
    ep.eos_rho_cr = static_cast<Real>(rho_cr_code);
    if (EOSType == 6 && denu > 0.0 && velu > 0.0) {
      ep.eos_pmin_coeff = 1.0e4 * rho_cr_code / enzo::phys::mh * enzo::phys::kboltz / (velu * velu);
    }
  }
  ep.min_support_coeff = min_support_coeff;
  ep.temp_units = temp_units;
  ep.tiny_val = tiny_number;
  return ep;
}

// Host convenience builder that computes UnitScale at time when needs_units(EOSType) is
// true and delegates to make_cell_eos_params_with_units.
inline EOSParams make_cell_eos_params(int grid_rank, Real temp_units = static_cast<Real>(1.0),
                                      Real min_support_coeff = static_cast<Real>(0.0),
                                      int include_crs = -1, FLOAT time = static_cast<FLOAT>(1.0)) {
  UnitScale u{};
  if (needs_units(EOSType)) {
    u = make_unit_scale(time);
  }
  return make_cell_eos_params_with_units(grid_rank, u.density_units, u.velocity_units, temp_units,
                                         min_support_coeff, include_crs);
}

#endif  // ENZO_EOS_PURE_CORE

}  // namespace enzo::eos

#ifndef ENZO_EOS_PURE_CORE
inline void EOS(Real &p, Real &rho, Real &e, Real &h, Real &cs, Real &dpdrho, Real &dpde,
                int eostype, int mode, const enzo::eos::Params &params) {
  enzo::eos::Params local_params = params;
  local_params.eos_type = eostype;
  enzo::eos::eval(p, rho, e, h, cs, dpdrho, dpde, static_cast<enzo::eos::Mode>(mode), local_params);
}

inline void EOS(Real &p, Real &rho, Real &e, Real &h, Real &cs, Real &dpdrho, Real &dpde,
                int eostype, int mode, FLOAT eos_time = 1) {
  const enzo::eos::Params params = enzo::eos::make_params_at_time(eostype, eos_time);
  enzo::eos::eval(p, rho, e, h, cs, dpdrho, dpde, static_cast<enzo::eos::Mode>(mode), params);
}
#endif  // ENZO_EOS_PURE_CORE
#endif  // !defined(ENZO_GPU_GRAPH_DEVICE)

#endif  // ENZO_EOS_H_
