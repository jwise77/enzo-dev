#ifndef ENZO_MOLECULAR_CLOUD_PARAMETERS_H_
#define ENZO_MOLECULAR_CLOUD_PARAMETERS_H_

/***********************************************************************
/
/  TURBULENT MOLECULAR CLOUD INITIALIZER CONFIGURATION & PURE MATH CORE
/
/  PURPOSE:
/    Self-contained parameter struct and pure-math helpers for
/    ProblemType = 261 (MolecularCloudInitialize), reproducing MakeCloud
/    and Pasta's AMR-ready turbulent molecular cloud initializer without
/    external FFT turbulence caches or global_data.h dependencies.
/
/  REFERENCES:
/    Federrath et al. (2010), A&A 512, A81 (Helmholtz projection)
/    Bertoldi & McKee (1992), ApJ 395, 140 (virial parameter alpha_turb)
/    Grudic et al. (2021), MNRAS 506, 2199 (MakeCloud / STARFORGE)
/
************************************************************************/

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>

#include "EnzoPhysConstants.h"
#include "EnzoTypes.h"

namespace enzo::mc {

using Real = enzo::Real;
using FLOAT = enzo::Coord;

// Dimensional input unit convention for MolecularCloud* parameters.
enum class UnitSystem : int {
  kCode = 0,              // Already in Enzo code units (temperature in K if UsePhysicalUnit=1)
  kAstro = 1,             // pc, Msun, km/s, Myr, Gauss, Msun/pc^3 (requires UsePhysicalUnit=1)
  kStarforgeClassic = 2,  // pc, Msun, m/s, pc/(m/s), Gauss, Msun/pc^3 (MakeCloud/Pasta)
};

// Cropped (or full) 3D real-space turbulent velocity lookup table generated
// via Enzo's built-in FastFourierTransform solver and interpolated onto AMR grids.
struct TurbulenceCube {
  int n_grid = 0;       // Side length of cubic lookup table
  double x_min = 0.0;   // Cloud-relative coordinate of cell center 0 along each axis
  double inv_dx = 1.0;  // 1 / dx_fft where dx_fft = (4 * radius) / turb_res
  std::vector<Real> vel[3];
};

// Synthesizes a dense 3D turbulent velocity field matching MakeCloud.py via
// Enzo's built-in FastFourierTransform (implemented in MolecularCloudInitialize.C).
int SynthesizeFFTTurbulenceCube(int turb_res, int seed, int minmode, int maxmode, double radius,
                                double edge_width, double turb_slope, double turb_sol,
                                TurbulenceCube &out, bool crop_central = true);

// Embedded initial star or sink particle record (converted to code units before
// deposition onto finest enclosing leaf grids).
struct StarRecord {
  Real mass = Real(0.0);
  Real age = Real(0.0);
  FLOAT pos[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  Real vel[3] = {Real(0.0), Real(0.0), Real(0.0)};
  Real metallicity_solar = Real(1.0);
  int particle_type = -1;  // <0: auto-select enabled ActiveParticle or MUST_REFINE
};

// Input parameters and derived thermodynamic/kinematic state for ProblemType=261.
struct MolecularCloudConfig {
  UnitSystem unit_system = UnitSystem::kCode;

  bool has_explicit_center = false;
  FLOAT center[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  Real radius = Real(3.0);
  bool has_explicit_radius = false;
  Real mass = Real(3.5e4);
  bool has_explicit_mass = false;
  Real nH = Real(-1.0);
  Real edge_width = Real(-1.0);
  bool has_explicit_edge_width = false;
  Real core_radius = Real(-1.0);
  bool has_explicit_core_radius = false;
  Real density_exponent = Real(0.0);
  Real phimode = Real(0.0);

  Real density_contrast = Real(200.0);
  Real ambient_density_exponent = Real(0.0);
  Real cloud_temp = Real(1000.0);
  bool has_explicit_temp = false;
  Real ambient_temp = Real(-1.0);
  Real mu = Real(-1.0);
  bool has_explicit_mu = false;

  Real spin = Real(0.0);
  Real f_kepler = Real(-1.0);
  Real omega_exponent = Real(0.0);
  int rot_axis = 2;

  Real alpha_turb = Real(2.0);
  Real mach_turb = Real(-1.0);
  Real turb_slope = Real(2.0);
  Real turb_sol = Real(0.5);
  int minmode = 2;
  int maxmode = 64;
  int turb_res = 256;
  int turb_seed = 42;

  Real bturb = Real(0.0);
  bool has_b_fixed = false;
  Real b_fixed[3] = {Real(0.0), Real(0.0), Real(0.0)};
  int b_axis = 2;

  // Pasta/MakeCloud convention: f_H2 = n_H2 / n_H in [0, 0.5] (mass = 2*f_H2*rho_H).
  Real chem_f_H2 = Real(1.0e-3);
  Real chem_f_HII = Real(1.0e-4);
  Real amb_chem_f_HII = Real(0.9999);
  int use_metals = 0;
  Real metallicity = Real(1.0);

  Real star_mass = Real(0.0);
  bool has_explicit_star_pos = false;
  FLOAT star_pos[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  Real star_vel[3] = {Real(0.0), Real(0.0), Real(0.0)};
  Real star_age = Real(0.0);
  int star_type = -1;
  std::string star_file;

  int refine_at_start = 1;
  int min_refinement_level = 0;
  int amr_jeans_cells = 0;
  Real amr_thresh = Real(-1.0);
  int stop_at_max_level = 0;

  // Derived quantities populated in code units by ResolveDerivedCloudState.
  double G_code = 1.0;
  Real rho_avg = Real(1.0);
  Real rho_cloud_norm = Real(1.0);
  Real rho_ambient = Real(1.0e-3);
  double Egrav = 1.0;
  Real mu_cloud = Real(2.33);
  Real mu_ambient = Real(2.33);
  Real c_iso_sq = Real(1.0);
  Real cs_cloud = Real(1.0);
  Real gm1 = Real(2.0 / 3.0);
  Real pres_cloud = Real(1.0);
  Real pres_ambient = Real(1.0);
  Real vrms = Real(0.0);
  Real b_vec[3] = {Real(0.0), Real(0.0), Real(0.0)};
};

// Lowercases and trims ASCII whitespace around a parameter token.
inline std::string NormalizeToken(const char *val) {
  if (val == nullptr) {
    return {};
  }
  std::string s(val);
  const auto not_space = [](unsigned char c) { return !std::isspace(c); };
  s.erase(s.begin(), std::find_if(s.begin(), s.end(), not_space));
  s.erase(std::find_if(s.rbegin(), s.rend(), not_space).base(), s.end());
  for (char &ch : s) {
    ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
  }
  return s;
}

// Parses MolecularCloudUnitSystem from integer or string names.
inline bool ParseUnitSystem(const char *val, UnitSystem &out) {
  const std::string s = NormalizeToken(val);
  if (s == "0" || s == "code") {
    out = UnitSystem::kCode;
    return true;
  }
  if (s == "1" || s == "astro") {
    out = UnitSystem::kAstro;
    return true;
  }
  if (s == "2" || s == "starforge_classic" || s == "starforge") {
    out = UnitSystem::kStarforgeClassic;
    return true;
  }
  return false;
}

// Parses a 3D Cartesian axis token ("0"/"x", "1"/"y", "2"/"z").
inline bool ParseAxis3D(const char *val, int &out) {
  const std::string s = NormalizeToken(val);
  if (s == "0" || s == "x") {
    out = 0;
    return true;
  }
  if (s == "1" || s == "y") {
    out = 1;
    return true;
  }
  if (s == "2" || s == "z") {
    out = 2;
    return true;
  }
  return false;
}

// Portable 64-bit SplitMix64 PRNG step for deterministic cross-platform turbulence.
inline std::uint64_t SplitMix64Next(std::uint64_t *state) noexcept {
  std::uint64_t z = (*state += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

// Uniform deviate in [0, 1) using the top 53 mantissa bits of SplitMix64.
inline double HostUniform01(std::uint64_t *state) noexcept {
  return static_cast<double>(SplitMix64Next(state) >> 11) * (1.0 / 9007199254740992.0);
}

// Standard normal deviate via Box-Muller transform in double precision.
inline double HostNormal01(std::uint64_t *state) noexcept {
  const double u1 = std::max(1.0e-15, HostUniform01(state));
  const double u2 = 2.0 * enzo::phys::pi * HostUniform01(state);
  return std::sqrt(-2.0 * std::log(u1)) * std::cos(u2);
}

// Trilinearly interpolates a 3D FFT-synthesized turbulent velocity cube at
// cloud-centered offset (rx, ry, rz) in double precision.
inline void EvaluateFFTCubeVelocity(const TurbulenceCube &cube, double rx, double ry, double rz,
                                    double &vx, double &vy, double &vz) noexcept {
  if (cube.n_grid <= 0 || cube.vel[0].empty()) {
    vx = 0.0;
    vy = 0.0;
    vz = 0.0;
    return;
  }
  const int n = cube.n_grid;
  const double max_idx = static_cast<double>(n - 1);
  const double fx = std::clamp((rx - cube.x_min) * cube.inv_dx, 0.0, max_idx);
  const double fy = std::clamp((ry - cube.x_min) * cube.inv_dx, 0.0, max_idx);
  const double fz = std::clamp((rz - cube.x_min) * cube.inv_dx, 0.0, max_idx);

  // Compute lower-corner indices and normalized fractional trilinear weights.
  const int i0 = std::min(static_cast<int>(fx), std::max(0, n - 2));
  const int j0 = std::min(static_cast<int>(fy), std::max(0, n - 2));
  const int k0 = std::min(static_cast<int>(fz), std::max(0, n - 2));
  const int i1 = std::min(i0 + 1, n - 1);
  const int j1 = std::min(j0 + 1, n - 1);
  const int k1 = std::min(k0 + 1, n - 1);

  const double tx = fx - static_cast<double>(i0);
  const double ty = fy - static_cast<double>(j0);
  const double tz = fz - static_cast<double>(k0);
  const double wx0 = 1.0 - tx, wx1 = tx;
  const double wy0 = 1.0 - ty, wy1 = ty;
  const double wz0 = 1.0 - tz, wz1 = tz;

  const std::size_t s_j = static_cast<std::size_t>(n);
  const std::size_t s_k = static_cast<std::size_t>(n) * static_cast<std::size_t>(n);
  const std::size_t p000 = k0 * s_k + j0 * s_j + i0;
  const std::size_t p100 = k0 * s_k + j0 * s_j + i1;
  const std::size_t p010 = k0 * s_k + j1 * s_j + i0;
  const std::size_t p110 = k0 * s_k + j1 * s_j + i1;
  const std::size_t p001 = k1 * s_k + j0 * s_j + i0;
  const std::size_t p101 = k1 * s_k + j0 * s_j + i1;
  const std::size_t p011 = k1 * s_k + j1 * s_j + i0;
  const std::size_t p111 = k1 * s_k + j1 * s_j + i1;

  auto interp = [&](const std::vector<Real> &f) -> double {
    const double c00 = wx0 * static_cast<double>(f[p000]) + wx1 * static_cast<double>(f[p100]);
    const double c10 = wx0 * static_cast<double>(f[p010]) + wx1 * static_cast<double>(f[p110]);
    const double c01 = wx0 * static_cast<double>(f[p001]) + wx1 * static_cast<double>(f[p101]);
    const double c11 = wx0 * static_cast<double>(f[p011]) + wx1 * static_cast<double>(f[p111]);
    const double c0 = wy0 * c00 + wy1 * c10;
    const double c1 = wy0 * c01 + wy1 * c11;
    return wz0 * c0 + wz1 * c1;
  };
  vx = interp(cube.vel[0]);
  vy = interp(cube.vel[1]);
  vz = interp(cube.vel[2]);
}

// Evaluates cloud-centered offsets, spherical radius r, azimuthal angle phi, and
// smooth tanh membership ramp in [0, 1] (sharp step when edge_width == 0).
inline void SphericalGeometryPoint(const MolecularCloudConfig &cfg, double x, double y, double z,
                                   double &r_out, double &phi_out, double &ramp_out, double &rel_x,
                                   double &rel_y, double &rel_z) noexcept {
  rel_x = x - static_cast<double>(cfg.center[0]);
  rel_y = y - static_cast<double>(cfg.center[1]);
  rel_z = z - static_cast<double>(cfg.center[2]);
  r_out = std::sqrt(rel_x * rel_x + rel_y * rel_y + rel_z * rel_z);
  phi_out = (cfg.phimode != Real(0.0)) ? std::atan2(rel_y, rel_x) : 0.0;

  const double ew = static_cast<double>(cfg.edge_width);
  const double rad = static_cast<double>(cfg.radius);
  if (ew > 0.0) {
    ramp_out = 0.5 * (1.0 - std::tanh((r_out - rad) / ew));
  } else {
    ramp_out = (r_out <= rad) ? 1.0 : 0.0;
  }
}

// Evaluates radial ambient envelope scaling factor (max(r, R) / R)^alpha_amb.
// Returns 1.0 when ambient_density_exponent == 0 (uniform ambient medium) or r <= R.
inline double EvaluateAmbientProfileFactor(const MolecularCloudConfig &cfg, double r) noexcept {
  const double alpha_amb = static_cast<double>(cfg.ambient_density_exponent);
  if (alpha_amb == 0.0) {
    return 1.0;
  }
  const double rad = static_cast<double>(cfg.radius);
  return (r > rad && rad > 0.0) ? std::pow(r / rad, alpha_amb) : 1.0;
}

// Evaluates unblended cloud profile rho_cloud(r, phi) and ramp-blended total density.
inline double EvaluateCloudDensity(const MolecularCloudConfig &cfg, double r, double phi,
                                   double ramp, double &rho_cloud_out) noexcept {
  const double rad = static_cast<double>(cfg.radius);
  const double rc_eff = std::min(rad, static_cast<double>(cfg.core_radius));
  const double r_core = std::max(r, rc_eff);
  const double alpha = static_cast<double>(cfg.density_exponent);
  const double radial_factor = (alpha == 0.0) ? 1.0 : std::pow(r_core / rad, alpha);
  rho_cloud_out = static_cast<double>(cfg.rho_cloud_norm) * radial_factor;
  if (cfg.phimode != Real(0.0)) {
    rho_cloud_out *= (1.0 + static_cast<double>(cfg.phimode) * std::cos(2.0 * phi));
  }
  const double rho_amb =
      static_cast<double>(cfg.rho_ambient) * EvaluateAmbientProfileFactor(cfg, r);
  return rho_amb + (rho_cloud_out - rho_amb) * ramp;
}

// Evaluates unnormalized core-softened differential rotation velocity Omega x r
// around rot_axis (0: x, 1: y, 2: z) with Omega(R) = 1.
inline void EvaluateRotationalVelocity(const MolecularCloudConfig &cfg, double rel_x, double rel_y,
                                       double rel_z, double &vx, double &vy, double &vz) noexcept {
  double r_cyl = 0.0;
  double rx = 0.0, ry = 0.0, rz = 0.0;
  double ax = 0.0, ay = 0.0, az = 0.0;

  if (cfg.rot_axis == 0) {
    r_cyl = std::sqrt(rel_y * rel_y + rel_z * rel_z);
    ax = 1.0;
    ry = rel_y;
    rz = rel_z;
  } else if (cfg.rot_axis == 1) {
    r_cyl = std::sqrt(rel_x * rel_x + rel_z * rel_z);
    ay = 1.0;
    rx = rel_x;
    rz = rel_z;
  } else {
    r_cyl = std::sqrt(rel_x * rel_x + rel_y * rel_y);
    az = 1.0;
    rx = rel_x;
    ry = rel_y;
  }

  const double rc = static_cast<double>(cfg.core_radius);
  const double rad = static_cast<double>(cfg.radius);
  const double rc2 = rc * rc;
  const double r_denom = std::sqrt(rad * rad + rc2);
  const double r_eff = std::sqrt(r_cyl * r_cyl + rc2);
  const double r_scaled = (r_denom > 0.0) ? (r_eff / r_denom) : 1.0;
  const double beta = static_cast<double>(cfg.omega_exponent);
  const double omega = (beta == 0.0) ? 1.0 : std::pow(r_scaled, beta);

  vx = omega * (ay * rz - az * ry);
  vy = omega * (az * rx - ax * rz);
  vz = omega * (ax * ry - ay * rx);
}

// Primordial species mass densities and matching Enzo mean molecular weight mu.
struct PrimordialSpeciesState {
  double de = 0.0;
  double hi = 0.0;
  double hii = 0.0;
  double hei = 0.0;
  double heii = 0.0;
  double heiii = 0.0;
  double hm = 0.0;
  double h2i = 0.0;
  double h2ii = 0.0;
  double di = 0.0;
  double dii = 0.0;
  double hdi = 0.0;
  double mu_enzo = 1.0;
};

// Single-source Enzo primordial species partitioning and mu calculation matching
// Grid_ComputeTemperatureField.C (including the optional Metal_Density / 16 term).
// f_h2_ratio uses the molecular number convention n_H2 / n_H in [0, 0.5], so
// H2I mass density is 2 * f_h2_ratio * rho_H.
inline PrimordialSpeciesState ComputeEnzoPrimordialSpeciesAndMu(
    double rho, double x_h, double d_to_h, int multi_species, bool has_metal_field,
    double z_mass_frac, double f_hii, double f_h2_ratio, double tiny_floor = 1.0e-20) noexcept {
  PrimordialSpeciesState out{};
  const double rho_safe = std::max(rho, 1.0e-99);
  const double flr = tiny_floor * rho_safe;
  const double x_h_clamped = std::max(0.0, std::min(1.0, x_h));
  const double rho_h = rho_safe * x_h_clamped;
  const double rho_he = rho_safe * std::max(0.0, 1.0 - x_h_clamped);
  const double f_hii_c = std::max(0.0, std::min(1.0, f_hii));

  out.hii = std::max(rho_h * f_hii_c, flr);
  out.heii = flr;
  out.heiii = flr;
  out.hei = std::max(rho_he - out.heii - out.heiii, flr);

  if (multi_species > 1) {
    out.hm = flr;
    out.h2ii = flr;
    const double h_avail = std::max(0.0, rho_h - out.hii - out.hm - out.h2ii);
    const double f_h2_cap = 0.5 * ((rho_h > 0.0) ? (h_avail / rho_h) : 0.0);
    const double f_h2_eff = std::min(std::max(0.0, f_h2_ratio), f_h2_cap);
    // H2I_Density stores mass density: rho_H2 = 2 * (n_H2 / n_H) * rho_H.
    out.h2i = std::max(2.0 * f_h2_eff * rho_h, flr);
    out.hi = std::max(rho_h - out.hii - out.hm - out.h2i - out.h2ii, flr);
  } else {
    out.hi = std::max(rho_h - out.hii, flr);
  }

  double de_val = out.hii + 0.25 * out.heii + 0.5 * out.heiii;
  if (multi_species > 1) {
    de_val += 0.5 * out.h2ii - out.hm;
  }
  out.de = std::max(de_val, flr);

  if (multi_species > 2) {
    out.di = std::max(d_to_h * out.hi, flr);
    out.dii = std::max(d_to_h * out.hii, flr);
    out.hdi = std::max(0.75 * d_to_h * out.h2i, flr);
  }

  // Exact match to Grid::ComputeTemperatureField() number-density denominator.
  double n_over_rho =
      (out.hi + out.hii + out.de + 0.25 * (out.hei + out.heii + out.heiii)) / rho_safe;
  if (multi_species > 1) {
    n_over_rho += (out.hm + 0.5 * (out.h2i + out.h2ii)) / rho_safe;
  }
  if (has_metal_field && z_mass_frac > 0.0) {
    n_over_rho += z_mass_frac / 16.0;
  }
  out.mu_enzo = (n_over_rho > 0.0) ? (1.0 / n_over_rho) : 1.0;
  return out;
}

// Convenience wrapper returning Enzo's exact mean molecular weight mu for a given
// primordial composition and metallicity.
inline double ComputeEnzoPrimordialMu(double x_h, double d_to_h, int multi_species,
                                      bool has_metal_field, double z_mass_frac, double f_hii,
                                      double f_h2_ratio, double tiny_floor = 1.0e-20) noexcept {
  return ComputeEnzoPrimordialSpeciesAndMu(1.0, x_h, d_to_h, multi_species, has_metal_field,
                                           z_mass_frac, f_hii, f_h2_ratio, tiny_floor)
      .mu_enzo;
}

// Evaluates unit-conversion factors from MolecularCloudUnitSystem into Enzo code units.
struct UnitScaleFactors {
  double len_to_code = 1.0;
  double mass_to_code = 1.0;
  double vel_to_code = 1.0;
  double time_to_code = 1.0;
  double rho_to_code = 1.0;
  double b_to_code = 1.0;
};

// Computes multiplicative factors converting user-unit inputs (code, astro,
// or starforge_classic) into Enzo code units.
inline UnitScaleFactors ComputeUnitScaleFactors(UnitSystem sys, double length_units_cgs,
                                                double mass_units_cgs, double density_units_cgs,
                                                double time_units_cgs,
                                                double velocity_units_cgs) noexcept {
  UnitScaleFactors s{};
  if (sys == UnitSystem::kCode) {
    return s;
  }
  const double pc_d = enzo::phys::pc_cm;
  const double msun_d = enzo::phys::SolarMass;
  const double vel_cgs = (sys == UnitSystem::kAstro) ? enzo::phys::km_cm : 100.0;
  const double time_cgs = (sys == UnitSystem::kAstro) ? enzo::phys::Myr_s : (pc_d / 100.0);

  s.len_to_code = pc_d / length_units_cgs;
  s.mass_to_code = msun_d / mass_units_cgs;
  s.vel_to_code = vel_cgs / velocity_units_cgs;
  s.time_to_code = time_cgs / time_units_cgs;
  s.rho_to_code = (msun_d / (pc_d * pc_d * pc_d)) / density_units_cgs;
  s.b_to_code = 1.0 / (std::sqrt(4.0 * enzo::phys::pi * density_units_cgs) * velocity_units_cgs);
  return s;
}

// Computes core-softened power-law density normalization factor and gravitational
// binding energy |E_grav| = ((3+alpha)/(5+2*alpha)) * G_code * M^2 / R.
inline void ComputeCloudBulkNormalization(MolecularCloudConfig &cfg) noexcept {
  const double r = static_cast<double>(cfg.radius);
  const double m = static_cast<double>(cfg.mass);
  const double alpha = static_cast<double>(cfg.density_exponent);
  const double vol_cloud = (4.0 / 3.0) * enzo::phys::pi * r * r * r;
  const double rho_avg = m / vol_cloud;

  const double rc_rat = std::min(1.0, static_cast<double>(cfg.core_radius) / r);
  const double core_corr =
      (rc_rat > 0.0 && alpha != 0.0) ? (1.0 + (alpha / 3.0) * std::pow(rc_rat, 3.0 + alpha)) : 1.0;

  cfg.rho_avg = static_cast<Real>(rho_avg);
  cfg.rho_cloud_norm = static_cast<Real>(rho_avg * ((3.0 + alpha) / 3.0) / core_corr);
  cfg.rho_ambient = static_cast<Real>(rho_avg / static_cast<double>(cfg.density_contrast));
  const double alpha_factor = (3.0 + alpha) / (5.0 + 2.0 * alpha);
  const double egrav = alpha_factor * cfg.G_code * m * m / r;
  cfg.Egrav = (egrav > 0.0) ? egrav : 1.0;
}

}  // namespace enzo::mc

#endif  // ENZO_MOLECULAR_CLOUD_PARAMETERS_H_
