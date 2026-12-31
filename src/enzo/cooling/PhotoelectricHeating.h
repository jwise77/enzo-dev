/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU FUV PHOTOELECTRIC HEATING & DUST ATTENUATION
/
/  PURPOSE:
/    Pure-value, target-offloadable single-source C++ implementation of:
/      1. Remy-Ruyer et al. (2014) broken power-law dust-to-gas ratio
/         normalized to Milky Way solar metallicity (Z_sun = 0.014,
/         D_MW = 10^-2.21 so D(Z_sun) == 1.0 identically).
/      2. Bakes & Tielens (1994) / Wolfire et al. (2003) photoelectric
/         heating rate Gamma_PE [erg s^-1 cm^-3] with Hu et al. (2016) /
/         Bergin et al. (2004) local cell dust self-shielding
/         exp(-1.33e-21 * D(Z) * n_H * dx) and temperature cutoff.
/      3. Microscopic FUV dust absorption cross-section per H nucleon
/         sigma_dust,FUV = 1.87e-21 cm^2 for Moray FUVPEHEATING ray
/         tracing: dimensionless optical depth
/           tau_FUV = (n_H [cm^-3] * ddr * LengthUnits [cm])
/                     * (1.87e-21 cm^2) * D(Z).
/      4. Haardt & Madau (2012) integrated 5.6 - 11.2 eV FUV background
/         flux density G_bg(z) [erg s^-1 cm^-2] over 0 <= z <= 14.849.
/      5. Zero-allocation single-cell H nucleon density n_H [cm^-3],
/         gas temperature T [K], unit conversion context, and Moray ray
/         segment FUV deposition helpers callable inside GPU/CPU kernels.
/
/  EMERICK ET AL. (2019) OPTICALLY-THIN VS. RAY-TRACED FUV CONVENTIONS:
/    Enzo preserves the two intentional FUV transport approximations of
/    Emerick et al. (2019, MNRAS, 482, 1304):
/      - Optically-thin mode (`RadiativeTransferOpticallyThinFUV = 1`,
/        default; also active when `RadiativeTransfer = 0`):
/          * Evaluates 1/r^2 5.6 - 11.2 eV stellar FUV flux via the
/            distributed Barnes-Hut LET plus the HM2012 5.6 - 11.2 eV
/            metagalactic background G_bg(z).
/          * Couples stellar FUV photons to H^- photodetachment (`kphHM`)
/            and H_2^+ photodissociation (`kdissH2II`) when MultiSpecies > 1.
/          * Applies local cell-scale dust self-shielding (`dx * LengthUnits`,
/            cross-section 1.33e-21 cm^2) to the combined stellar + G_bg flux.
/      - Ray-traced Moray mode (`RadiativeTransfer = 1` and
/        `RadiativeTransferOpticallyThinFUV = 0`):
/          * Transports 5.6 - 11.2 eV stellar `FUVPEHEATING` photon packages
/            with microscopic dust optical depth (`sigma_dust,FUV = 1.87e-21
/            cm^2 * D(Z)`) and adds unabsorbed 11.2 - 13.6 eV LW segment
/            photons into `FUVRate` so the full non-ionizing 5.6 - 13.6 eV
/            Habing band contributes to grain heating.
/          * Adds the isotropic HM2012 background `G_bg(z)` unshielded at
/            `FinalizeRadiationFields` and omits local cell self-shielding
/            (`dx_shield_cm <= 0`) to avoid double-attenuating ray-traced
/            stellar flux; `FUVPEHEATING` rays do not drive `kphHM`/`kdissH2II`.
/      - Both modes normalize `G_0 = F_FUV / kHabingFluxCgs` using the
/        Habing (1968) 6 - 13.6 eV ISRF flux (`1.59e-3` erg s^-1 cm^-2)
/        matched to the Wolfire et al. (2003) Fig. 10b efficiency conversion.
/
************************************************************************/

#ifndef ENZO_COOLING_PHOTOELECTRIC_HEATING_H_
#define ENZO_COOLING_PHOTOELECTRIC_HEATING_H_

#include <cmath>
#include <cstdint>

#include "EnzoEOS.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"
#include "cooling/CoupledDust.h"
#include "phys_constants.h"

namespace enzo::pe {

ENZO_BEGIN_DECLARE_TARGET

// Microscopic FUV (5.6 - 11.2 eV) dust absorption cross-section per H nucleon [cm^2].
inline constexpr double kSigmaDustFUV_cm2 = enzo::phys::sigma_dust_fuv_cm2;

// Local cell FUV self-shielding cross-section per H nucleon [cm^2] (Bergin+2004; Hu+2016).
inline constexpr double kSigmaCellShieldFUV_cm2 = enzo::phys::sigma_dust_pe_cell_cm2;

// Habing (1968) ISRF FUV energy flux normalization: 5.29e-14 erg cm^-3 * c [erg s^-1 cm^-2].
inline constexpr double kHabingFluxCgs = 1.59e-3;

// Remy-Ruyer et al. (2014) reference solar metallicity and MW dust-to-gas ratio 10^-2.21.
inline constexpr double kRemyRuyerZSun = 0.014;
inline constexpr double kRemyRuyerLogXt = -0.73;               // 7.96 - 8.69
inline constexpr double kRemyRuyerDmw = 6.165950018614822e-3;  // 10^-2.21 => D(0.014) == 1.0

// Linear-model reference solar metallicity (Forbes et al. 2016).
inline constexpr double kLinearDustZSun = 0.02;

// Remy-Ruyer et al. (2014) broken power-law dust-to-gas ratio in Milky Way units D / D_MW.
inline double NormalizedDustToGasRatio(double metallicity) noexcept {
  if (!(metallicity > 0.0)) {
    return 0.0;
  }
  const double x = std::log10(metallicity / kRemyRuyerZSun);
  const double log10_g_to_d = (x <= kRemyRuyerLogXt) ? (0.68 - 3.08 * x) : (2.21 - 1.00 * x);
  // Clamp extreme underflow/overflow exponents cleanly
  if (log10_g_to_d > 80.0) {
    return 0.0;
  }
  const double d_to_g = std::pow(10.0, -log10_g_to_d);
  return d_to_g / kRemyRuyerDmw;
}

// Dimensionless Moray ray-segment FUV dust optical depth:
//   tau_FUV = (n_H_cm3 * ddr_code * length_units_cm) * (1.87e-21 cm^2) * D(Z)
inline double ComputeRaySegmentFUVOpticalDepth(double n_h_cm3, double ddr_code,
                                               double length_units_cm,
                                               double metallicity) noexcept {
  if (!(n_h_cm3 > 0.0) || !(ddr_code > 0.0) || !(metallicity > 0.0)) {
    return 0.0;
  }
  const double d_norm = NormalizedDustToGasRatio(metallicity);
  return (n_h_cm3 * ddr_code * length_units_cm) * kSigmaDustFUV_cm2 * d_norm;
}

// Dimensionless Moray ray-segment FUV dust optical depth using live two-size dust
// cross-section per unit volume n_d * sigma_d [cm^-1]:
//   tau_FUV = Q_abs,FUV * (n_d * sigma_d) * (ddr_code * length_units_cm)
inline double ComputeRaySegmentFUVOpticalDepthLiveDust(double n_d_sigma_d_cm_inv, double ddr_code,
                                                       double length_units_cm) noexcept {
  if (!(n_d_sigma_d_cm_inv > 0.0) || !(ddr_code > 0.0) || !(length_units_cm > 0.0)) {
    return 0.0;
  }
  return enzo::dust::kQAbsFUV * n_d_sigma_d_cm_inv * (ddr_code * length_units_cm);
}

// Path-averaged survival factor (1 - exp(-tau)) / tau along a ray segment of optical depth tau.
inline double PathAverageAttenuationFactor(double tau) noexcept {
  if (tau <= 1.0e-5) {
    return 1.0 - 0.5 * tau;
  }
  if (tau >= 50.0) {
    return 1.0 / tau;
  }
  return -std::expm1(-tau) / tau;
}

// Wolfire et al. (2003) / Bakes & Tielens (1994) volumetric photoelectric heating rate
// Gamma_PE [erg s^-1 cm^-3]. Pass dx_shield_cm <= 0.0 when FUV flux was already attenuated by
// Moray FUVPEHEATING ray tracing so local cell self-shielding is not applied twice.
inline double ComputePhotoelectricHeatingRateCgs(double n_h_cm3, double metallicity,
                                                 double fuv_flux_cgs, double dx_shield_cm,
                                                 int dust_model,
                                                 double fixed_efficiency = 0.0) noexcept {
  if (!(n_h_cm3 > 0.0) || !(metallicity > 0.0) || !(fuv_flux_cgs > 0.0)) {
    return 0.0;
  }
  const double g0 = fuv_flux_cgs / kHabingFluxCgs;
  double epsilon = 0.0;
  if (fixed_efficiency > 0.0) {
    epsilon = fixed_efficiency;
  } else {
    // Wolfire et al. (2003) Fig. 10b power-law fit converted from Draine (1.7 G0) to Habing G0.
    epsilon = (0.01488637246 / 1.7) * std::pow(n_h_cm3, 0.235269059);
    if (epsilon > 1.0) {
      epsilon = 1.0;
    }
  }

  if (dust_model == 0) {
    return 1.3e-24 * n_h_cm3 * epsilon * g0 * (metallicity / kLinearDustZSun);
  }
  const double d_norm = NormalizedDustToGasRatio(metallicity);
  if (!(d_norm > 0.0)) {
    return 0.0;
  }
  const double atten = (dx_shield_cm > 0.0)
                           ? std::exp(-kSigmaCellShieldFUV_cm2 * d_norm * dx_shield_cm * n_h_cm3)
                           : 1.0;
  return 1.3e-24 * n_h_cm3 * epsilon * g0 * d_norm * atten;
}

// Haardt & Madau (2012) 5.6 - 11.2 eV FUV background energy flux density [erg s^-1 cm^-2].
inline double EvaluateHM2012FUVBackgroundCgs(double redshift, bool enabled) noexcept {
  if (!enabled) {
    return 0.0;
  }
  constexpr int kNumBins = 25;
  constexpr double kZ[kNumBins] = {0.00000e0,  1.22020e-1, 2.58930e-1, 4.42540e-1, 5.84890e-1,
                                   7.78280e-1, 9.95260e-1, 1.23870e0,  1.51190e0,  1.81840e0,
                                   2.16230e0,  2.54810e0,  2.98110e0,  3.46680e0,  4.01190e0,
                                   4.62340e0,  5.30960e0,  6.07950e0,  6.94330e0,  7.91250e0,
                                   9.00000e0,  1.02200e1,  1.15890e1,  1.31250e1,  1.48490e1};
  constexpr double kG[kNumBins] = {3.15769e-6, 5.72059e-6, 1.02168e-5, 1.76486e-5, 2.93557e-5,
                                   4.71664e-5, 7.27080e-5, 1.07841e-4, 1.52265e-4, 2.05013e-4,
                                   2.63426e-4, 3.06212e-4, 3.24639e-4, 3.19161e-4, 2.97805e-4,
                                   2.69064e-4, 2.37392e-4, 2.06384e-4, 1.79090e-4, 1.54363e-4,
                                   1.31442e-4, 1.09434e-4, 8.71460e-5, 6.04930e-5, 2.42234e-5};

  if (redshift > kZ[kNumBins - 1]) {
    return 0.0;
  }
  if (redshift <= kZ[0]) {
    return kG[0];
  }
  int lo = 0;
  int hi = kNumBins - 1;
  while (hi - lo > 1) {
    const int mid = (lo + hi) >> 1;
    if (redshift >= kZ[mid]) {
      lo = mid;
    } else {
      hi = mid;
    }
  }
  const double t = (redshift - kZ[lo]) / (kZ[lo + 1] - kZ[lo]);
  return (1.0 - t) * kG[lo] + t * kG[lo + 1];
}

// Computes total H nucleon number density n_H [cm^-3] in a cell from Enzo mass-density fields.
// Note: BaryonField[H2I] and BaryonField[H2II] store mass densities (2 * m_H * n_H2), so
// dividing (rho_HI + rho_HII + rho_HM + rho_H2I + rho_H2II) by m_H directly yields
// n_HI + n_HII + n_HM + 2*n_H2I + 2*n_H2II without spurious 0.5x or 2.0x factors.
inline double ComputeCellHNumberDensityCgs(enzo::Real rho, enzo::Real hi, enzo::Real hii,
                                           enzo::Real hm, enzo::Real h2i, enzo::Real h2ii,
                                           int multi_species, double h_mass_frac,
                                           double dens_units_cgs) noexcept {
  double rho_h_code = 0.0;
  if (multi_species >= 1) {
    rho_h_code = static_cast<double>(hi) + static_cast<double>(hii);
    if (multi_species > 1) {
      rho_h_code += static_cast<double>(hm) + static_cast<double>(h2i) + static_cast<double>(h2ii);
    }
  } else {
    rho_h_code = h_mass_frac * static_cast<double>(rho);
  }
  return (rho_h_code > 0.0) ? (rho_h_code * dens_units_cgs / static_cast<double>(mh)) : 0.0;
}

// Device-safe single-cell gas temperature [K] for the IndividualStarFUVTemperatureCutoff gate.
inline double ComputeCellTemperatureK(enzo::Real rho, enzo::Real te, enzo::Real ge, enzo::Real vx,
                                      enzo::Real vy, enzo::Real vz, enzo::Real bx, enzo::Real by,
                                      enzo::Real bz, enzo::Real hi, enzo::Real hii, enzo::Real hei,
                                      enzo::Real heii, enzo::Real heiii, enzo::Real hm,
                                      enzo::Real h2i, enzo::Real h2ii, enzo::Real de,
                                      enzo::Real metal, int multi_species, bool dual_energy,
                                      bool is_mhd, bool is_zeus, enzo::Real gamma_gas,
                                      enzo::Real mu_const, double temp_units_k) noexcept {
  if (!(rho > enzo::Real(0.0))) {
    return 0.0;
  }
  const enzo::Real eint = enzo::eos::extract_internal_energy(te, ge, rho, vx, vy, vz, bx, by, bz,
                                                             dual_energy, is_mhd, is_zeus);
  const double gm1 = static_cast<double>(gamma_gas) - 1.0;
  if (!(eint > enzo::Real(0.0)) || !(gm1 > 1.0e-12)) {
    return 0.0;
  }
  double mu = (mu_const > enzo::Real(0.0)) ? static_cast<double>(mu_const) : 0.6;
  if (multi_species >= 1) {
    // n_tot * m_H / DensityUnits =
    //   de + HI + HII + 0.25*(HeI + HeII + HeIII) + HM + 0.5*(H2I + H2II) + Z/16
    double n_sum =
        static_cast<double>(de) + static_cast<double>(hi) + static_cast<double>(hii) +
        0.25 * (static_cast<double>(hei) + static_cast<double>(heii) + static_cast<double>(heiii));
    if (multi_species > 1) {
      n_sum +=
          static_cast<double>(hm) + 0.5 * (static_cast<double>(h2i) + static_cast<double>(h2ii));
    }
    if (metal > enzo::Real(0.0)) {
      n_sum += static_cast<double>(metal) / 16.0;
    }
    if (n_sum > 0.0) {
      mu = static_cast<double>(rho) / n_sum;
    }
  }
  return gm1 * static_cast<double>(eint) * mu * temp_units_k;
}

// Single-source volumetric heating & FUV energy-flux unit conversion factors:
//   pe_conv   = DensityUnits * VelocityUnits^2 / TimeUnits [erg s^-1 cm^-3 per code PeHeatingRate]
//   flux_conv = pe_conv * LengthUnits                      [erg s^-1 cm^-2 per code FUVRate]
inline constexpr double VolumetricHeatingCodeToCgs(double dens_units, double vel_units,
                                                   double time_units) noexcept {
  return (time_units > 0.0) ? (dens_units * vel_units * vel_units / time_units) : 1.0;
}

inline constexpr double FUVPhotonEnergyToCodeFactor(double dens_units, double vel_units) noexcept {
  const double edens_u = dens_units * vel_units * vel_units;
  return (edens_u > 0.0) ? (enzo::phys::erg_eV / edens_u) : 0.0;
}

struct PEUnitContext {
  double dens_units = 1.0;
  double len_units = 1.0;
  double temp_units = 1.0;
  double time_units = 1.0;
  double vel_units = 1.0;
  double pe_conv = 1.0;
  double inv_pe_conv = 1.0;
  double flux_conv = 1.0;
  double inv_flux_conv = 1.0;
  double fuv_temp_cutoff = 2.0e4;
  double pe_fixed_eff = 0.0;
  double h_mass_frac = 0.76;
  enzo::Real gamma_gas = enzo::Real(5.0 / 3.0);
  enzo::Real mu_const = enzo::Real(0.6);
  std::int32_t multi_species = 0;
  std::int32_t pe_dust_model = 1;
  std::uint8_t dual_energy = 0;
  std::uint8_t is_mhd = 0;
  std::uint8_t is_zeus = 0;
  std::uint8_t use_live_dust = 0;
  enzo::dust::CoupledDustDerived dust_derived{};
};

// Builds a device-copyable PEUnitContext pairing Enzo CGS unit factors (dens [g cm^-3],
// len [cm], temp [K], time [s], vel [cm s^-1]) with photoelectric heating parameters and
// hydro mode flags. Precomputes pe_conv [erg s^-1 cm^-3 per code rate], flux_conv
// [erg s^-1 cm^-2 per code FUVRate], and safe reciprocals (0 if denominator <= 0).
// Defaults h_mass_frac <= 0 to 0.76. Pure constexpr noexcept inside ENZO_DECLARE_TARGET.
inline constexpr PEUnitContext MakePEUnitContext(
    double dens_units, double len_units, double temp_units, double time_units, double vel_units,
    double fuv_temp_cutoff, double pe_fixed_eff, double h_mass_frac, enzo::Real gamma_gas,
    enzo::Real mu_const, std::int32_t multi_species, std::int32_t pe_dust_model, bool dual_energy,
    bool is_mhd, bool is_zeus) noexcept {
  PEUnitContext u{};
  u.dens_units = dens_units;
  u.len_units = len_units;
  u.temp_units = temp_units;
  u.time_units = time_units;
  u.vel_units = vel_units;
  u.pe_conv = VolumetricHeatingCodeToCgs(dens_units, vel_units, time_units);
  u.inv_pe_conv = (u.pe_conv > 0.0) ? (1.0 / u.pe_conv) : 0.0;
  u.flux_conv = u.pe_conv * len_units;
  u.inv_flux_conv = (u.flux_conv > 0.0) ? (1.0 / u.flux_conv) : 0.0;
  u.fuv_temp_cutoff = fuv_temp_cutoff;
  u.pe_fixed_eff = pe_fixed_eff;
  u.h_mass_frac = (h_mass_frac > 0.0) ? h_mass_frac : 0.76;
  u.gamma_gas = gamma_gas;
  u.mu_const = mu_const;
  u.multi_species = multi_species;
  u.pe_dust_model = pe_dust_model;
  u.dual_energy = dual_energy ? 1U : 0U;
  u.is_mhd = is_mhd ? 1U : 0U;
  u.is_zeus = is_zeus ? 1U : 0U;
  return u;
}

// Single-source device-safe cell photoelectric heating evaluator shared by
// Grid_FinalizeRadiationFields (ray mode, dx_shield_cm <= 0) and
// Grid_AddH2DissociationFromSources (optically-thin mode, dx_shield_cm = dx * LengthUnits).
inline enzo::Real EvaluateCellPEHeatingCode(
    const PEUnitContext &u, double fuv_flux_cgs, double dx_shield_cm, enzo::Real rho, enzo::Real te,
    enzo::Real ge, enzo::Real vx, enzo::Real vy, enzo::Real vz, enzo::Real bx, enzo::Real by,
    enzo::Real bz, enzo::Real hi, enzo::Real hii, enzo::Real hei, enzo::Real heii, enzo::Real heiii,
    enzo::Real hm, enzo::Real h2i, enzo::Real h2ii, enzo::Real de, enzo::Real met) noexcept {
  if (!(fuv_flux_cgs > 0.0) || !(rho > enzo::Real(0.0)) || !(met > enzo::Real(0.0))) {
    return enzo::Real(0.0);
  }
  const double z_gas = static_cast<double>(met) / static_cast<double>(rho);
  if (!(z_gas > 0.0)) {
    return enzo::Real(0.0);
  }
  const double t_cell = ComputeCellTemperatureK(
      rho, te, ge, vx, vy, vz, bx, by, bz, hi, hii, hei, heii, heiii, hm, h2i, h2ii, de, met,
      static_cast<int>(u.multi_species), u.dual_energy != 0, u.is_mhd != 0, u.is_zeus != 0,
      u.gamma_gas, u.mu_const, u.temp_units);
  if (!(t_cell < u.fuv_temp_cutoff)) {
    return enzo::Real(0.0);
  }
  const double n_h_cgs = ComputeCellHNumberDensityCgs(
      rho, hi, hii, hm, h2i, h2ii, static_cast<int>(u.multi_species), u.h_mass_frac, u.dens_units);
  const double q_pe_cgs =
      ComputePhotoelectricHeatingRateCgs(n_h_cgs, z_gas, fuv_flux_cgs, dx_shield_cm,
                                         static_cast<int>(u.pe_dust_model), u.pe_fixed_eff);
  return static_cast<enzo::Real>(q_pe_cgs * u.inv_pe_conv);
}

// Live two-size dust photoelectric heating evaluator (Bakes & Tielens 1994) for diagnostic
// PeHeatingRate output when CoupledDust and CoupledDustCouplePEHeat are active.
inline enzo::Real EvaluateCellPEHeatingCodeLiveDust(
    const PEUnitContext &u, double fuv_flux_cgs, double dx_shield_cm, enzo::Real rho, enzo::Real te,
    enzo::Real ge, enzo::Real vx, enzo::Real vy, enzo::Real vz, enzo::Real bx, enzo::Real by,
    enzo::Real bz, enzo::Real hi, enzo::Real hii, enzo::Real hei, enzo::Real heii, enzo::Real heiii,
    enzo::Real hm, enzo::Real h2i, enzo::Real h2ii, enzo::Real de, enzo::Real met, enzo::Real d_c_s,
    enzo::Real d_c_l, enzo::Real d_mg_s, enzo::Real d_mg_l, enzo::Real d_fe_s,
    enzo::Real d_fe_l) noexcept {
  if (!(fuv_flux_cgs > 0.0) || !(rho > enzo::Real(0.0))) {
    return enzo::Real(0.0);
  }
  const enzo::Real z_tot = (met > enzo::Real(0.0)) ? (met / rho) : enzo::Real(0.0);
  const enzo::dust::DustDiagnostics diag =
      enzo::dust::ComputeDustDiagnostics(d_c_s, d_c_l, d_mg_s, d_mg_l, d_fe_s, d_fe_l, z_tot, rho,
                                         static_cast<enzo::Real>(u.dens_units), u.dust_derived);
  if (!(diag.n_d_sigma_d > enzo::Real(0.0))) {
    return enzo::Real(0.0);
  }
  const enzo::Real met_gas = (u.dust_derived.couple_depletion != 0)
                                 ? enzo::max(enzo::Real(0.0), met - rho * diag.d_to_g)
                                 : met;
  const double t_cell = ComputeCellTemperatureK(
      rho, te, ge, vx, vy, vz, bx, by, bz, hi, hii, hei, heii, heiii, hm, h2i, h2ii, de, met_gas,
      static_cast<int>(u.multi_species), u.dual_energy != 0, u.is_mhd != 0, u.is_zeus != 0,
      u.gamma_gas, u.mu_const, u.temp_units);
  if (u.fuv_temp_cutoff > 0.0 && !(t_cell < u.fuv_temp_cutoff)) {
    return enzo::Real(0.0);
  }
  const double n_h_cgs = ComputeCellHNumberDensityCgs(
      rho, hi, hii, hm, h2i, h2ii, static_cast<int>(u.multi_species), u.h_mass_frac, u.dens_units);
  const double n_e_cgs = (u.multi_species >= 1 && de > enzo::Real(0.0))
                             ? (static_cast<double>(de) * u.dens_units / static_cast<double>(mh))
                             : 0.0;
  double g0 = fuv_flux_cgs / kHabingFluxCgs;
  if (dx_shield_cm > 0.0) {
    const double tau_cell =
        enzo::dust::kQAbsFUV * static_cast<double>(diag.n_d_sigma_d) * dx_shield_cm;
    g0 *= std::exp(-tau_cell);
  }
  const enzo::Real q_pe_cgs = enzo::dust::DustPhotoelectricHeatingCgs(
      static_cast<enzo::Real>(t_cell), static_cast<enzo::Real>(n_h_cgs),
      static_cast<enzo::Real>(n_e_cgs), diag.n_d_sigma_d, static_cast<enzo::Real>(g0));
  return static_cast<enzo::Real>(static_cast<double>(q_pe_cgs) * u.inv_pe_conv);
}

struct RaySegmentFUVResult {
  double tau_fuv = 0.0;
  enzo::Real dfuv_rate = enzo::Real(0.0);
};

// Single-source Lucy (1999) path-length FUV energy-flux estimator shared by both 5.6 - 11.2 eV
// FUV rays and unabsorbed 11.2 - 13.6 eV LW segment flux contributing to the 5.6 - 13.6 eV
// Habing photoelectric band. Unlike species-ionizing/dissociating rays (HI, HeI, HeII, IR, LW),
// which deposit absorbed photon counts dP (damped by Wise & Abel 2011's I-front corner factor
// sf2 in [0.25, 1]) later divided by n_species * V_cell, Lucy's path-length estimator integrates
// exact geometric chord lengths sum_c ddr = dr so spherical shells conserve L_FUV / (4*pi*r^2)
// even when dust optical depth tau_FUV -> 0.
inline enzo::Real EvaluatePathSegmentFUVRateIncrement(double path_avg_photons, enzo::Coord ddr,
                                                      enzo::Real volume_inv, enzo::Real factor1,
                                                      enzo::Real ray_energy_ev,
                                                      double fuv_code_factor) noexcept {
  if (!(path_avg_photons > 0.0) || !(fuv_code_factor > 0.0)) {
    return enzo::Real(0.0);
  }
  return static_cast<enzo::Real>((path_avg_photons * static_cast<double>(factor1)) *
                                 static_cast<double>(ddr * volume_inv) *
                                 (static_cast<double>(ray_energy_ev) * fuv_code_factor));
}

// Single-source Moray ray-segment FUV optical-depth & path-averaged flux deposition helper shared
// across CPU Grid_WalkPhotonPackage.C and GPU rt/MorayDeviceKernels.h.
inline RaySegmentFUVResult EvaluateRaySegmentFUV(
    enzo::Real rho, enzo::Real hi, enzo::Real hii, enzo::Real hm, enzo::Real h2i, enzo::Real h2ii,
    enzo::Real met, int multi_species, double h_mass_frac, double dens_units_cgs,
    double len_units_cm, enzo::Coord ddr, enzo::Real volume_inv, enzo::Real factor1,
    enzo::Real ray_photons, enzo::Real ray_energy_ev, double fuv_code_factor) noexcept {
  RaySegmentFUVResult res{};
  const double n_h_cgs = ComputeCellHNumberDensityCgs(rho, hi, hii, hm, h2i, h2ii, multi_species,
                                                      h_mass_frac, dens_units_cgs);
  const double z_gas =
      (rho > enzo::Real(0.0)) ? (static_cast<double>(met) / static_cast<double>(rho)) : 0.0;
  res.tau_fuv =
      ComputeRaySegmentFUVOpticalDepth(n_h_cgs, static_cast<double>(ddr), len_units_cm, z_gas);
  const double p_avg = static_cast<double>(ray_photons) * PathAverageAttenuationFactor(res.tau_fuv);
  res.dfuv_rate = EvaluatePathSegmentFUVRateIncrement(p_avg, ddr, volume_inv, factor1,
                                                      ray_energy_ev, fuv_code_factor);
  return res;
}

// Single-source Moray ray-segment FUV evaluator using live two-size dust cross-sections.
inline RaySegmentFUVResult EvaluateRaySegmentFUVLiveDust(
    enzo::Real rho, enzo::Real d_c_s, enzo::Real d_c_l, enzo::Real d_mg_s, enzo::Real d_mg_l,
    enzo::Real d_fe_s, enzo::Real d_fe_l, double dens_units_cgs, double len_units_cm,
    const enzo::dust::CoupledDustDerived &dust_derived, enzo::Coord ddr, enzo::Real volume_inv,
    enzo::Real factor1, enzo::Real ray_photons, enzo::Real ray_energy_ev,
    double fuv_code_factor) noexcept {
  RaySegmentFUVResult res{};
  const enzo::dust::DustDiagnostics diag = enzo::dust::ComputeDustDiagnostics(
      d_c_s, d_c_l, d_mg_s, d_mg_l, d_fe_s, d_fe_l, enzo::Real(0.0), rho,
      static_cast<enzo::Real>(dens_units_cgs), dust_derived);
  res.tau_fuv = ComputeRaySegmentFUVOpticalDepthLiveDust(static_cast<double>(diag.n_d_sigma_d),
                                                         static_cast<double>(ddr), len_units_cm);
  const double p_avg = static_cast<double>(ray_photons) * PathAverageAttenuationFactor(res.tau_fuv);
  res.dfuv_rate = EvaluatePathSegmentFUVRateIncrement(p_avg, ddr, volume_inv, factor1,
                                                      ray_energy_ev, fuv_code_factor);
  return res;
}

// Computes the code-unit FUVRate increment from the unabsorbed portion of an 11.2-13.6 eV
// LW ray segment (max(0, ray_photons - absorbed_dp_unscaled)) for the 5.6-13.6 eV Habing
// photoelectric band. absorbed_dp_unscaled shares ray_photons' unscaled units (pre-factor1);
// fuv_code_factor is erg_eV / (dens_units * vel_units^2). Pure host/device noexcept helper.
inline enzo::Real EvaluateUnabsorbedLWFUVIncrement(enzo::Real ray_photons,
                                                   enzo::Real absorbed_dp_unscaled, enzo::Coord ddr,
                                                   enzo::Real volume_inv, enzo::Real factor1,
                                                   enzo::Real ray_energy_ev,
                                                   double fuv_code_factor) noexcept {
  const double p_unabs =
      enzo::max(0.0, static_cast<double>(ray_photons) - static_cast<double>(absorbed_dp_unscaled));
  return EvaluatePathSegmentFUVRateIncrement(p_unabs, ddr, volume_inv, factor1, ray_energy_ev,
                                             fuv_code_factor);
}

// Converts code-unit FUVRate into attenuated Habing ISRF G_0 = (F_FUV / 1.59e-3) * atten for
// Grackle grain charging and dust temperature (use_isrf_field = 1). Pass dx_shield_cm > 0 in
// optically-thin FUV mode (dust_model == 1 applies exp(-1.33e-21 * D(Z) * dx * n_H)) and
// dx_shield_cm <= 0 in ray-traced Moray FUV mode where FUVRate is already dust-attenuated.
inline enzo::Real ComputeCellGrackleISRFHabing(enzo::Real fuv_code, enzo::Real rho, enzo::Real met,
                                               enzo::Real hi, enzo::Real hii, enzo::Real hm,
                                               enzo::Real h2i, enzo::Real h2ii, int multi_species,
                                               double h_mass_frac, int pe_dust_model,
                                               double dens_units_cgs, double vel_units_cgs,
                                               double len_units_cgs, double time_units_cgs,
                                               double dx_shield_cm) noexcept {
  const double fuv_d = static_cast<double>(fuv_code);
  if (!(fuv_d > 0.0)) {
    return enzo::Real(0.0);
  }
  const double flux_conv =
      VolumetricHeatingCodeToCgs(dens_units_cgs, vel_units_cgs, time_units_cgs) * len_units_cgs;
  double atten = 1.0;
  if (dx_shield_cm > 0.0 && pe_dust_model == 1 && rho > enzo::Real(0.0) && met > enzo::Real(0.0)) {
    const double z_gas = static_cast<double>(met) / static_cast<double>(rho);
    const double d_norm = NormalizedDustToGasRatio(z_gas);
    if (d_norm > 0.0) {
      const double n_h_cgs = ComputeCellHNumberDensityCgs(
          rho, hi, hii, hm, h2i, h2ii, multi_species, h_mass_frac, dens_units_cgs);
      if (n_h_cgs > 0.0) {
        atten = std::exp(-kSigmaCellShieldFUV_cm2 * d_norm * dx_shield_cm * n_h_cgs);
      }
    }
  }
  return static_cast<enzo::Real>((fuv_d * flux_conv / kHabingFluxCgs) * atten);
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::pe

#endif  // ENZO_COOLING_PHOTOELECTRIC_HEATING_H_
