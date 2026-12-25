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
/      5. Zero-allocation single-cell H nucleon density n_H [cm^-3] and
/         gas temperature T [K] helpers callable inside GPU/CPU kernels.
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
#include "phys_constants.h"

namespace enzo::pe {

ENZO_BEGIN_DECLARE_TARGET

// Microscopic FUV (5.6 - 11.2 eV) dust absorption cross-section per H nucleon [cm^2].
inline constexpr double kSigmaDustFUV_cm2 = 1.87e-21;

// Local cell FUV self-shielding cross-section per H nucleon [cm^2] (Bergin+2004; Hu+2016).
inline constexpr double kSigmaCellShieldFUV_cm2 = 1.33e-21;

// Habing (1968) ISRF FUV energy flux normalization: 5.29e-14 erg cm^-3 * c [erg s^-1 cm^-2].
inline constexpr double kHabingFluxCgs = 1.59e-3;

// Remy-Ruyer et al. (2014) reference solar metallicity and MW dust-to-gas ratio 10^-2.21.
inline constexpr double kRemyRuyerZSun = 0.014;
inline constexpr double kRemyRuyerLogXt = -0.73;             // 7.96 - 8.69
inline constexpr double kRemyRuyerDmw = 6.165950018614822e-3; // 10^-2.21 => D(0.014) == 1.0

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
  const double atten =
      (dx_shield_cm > 0.0) ? std::exp(-kSigmaCellShieldFUV_cm2 * d_norm * dx_shield_cm * n_h_cm3)
                           : 1.0;
  return 1.3e-24 * n_h_cm3 * epsilon * g0 * d_norm * atten;
}

// Haardt & Madau (2012) 5.6 - 11.2 eV FUV background energy flux density [erg s^-1 cm^-2].
inline double EvaluateHM2012FUVBackgroundCgs(double redshift, bool enabled) noexcept {
  if (!enabled) {
    return 0.0;
  }
  constexpr int kNumBins = 25;
  constexpr double kZ[kNumBins] = {
      0.00000e0, 1.22020e-1, 2.58930e-1, 4.42540e-1, 5.84890e-1, 7.78280e-1, 9.95260e-1,
      1.23870e0, 1.51190e0,  1.81840e0,  2.16230e0,  2.54810e0,  2.98110e0,  3.46680e0,
      4.01190e0, 4.62340e0,  5.30960e0,  6.07950e0,  6.94330e0,  7.91250e0,  9.00000e0,
      1.02200e1, 1.15890e1,  1.31250e1,  1.48490e1};
  constexpr double kG[kNumBins] = {
      3.15769e-6, 5.72059e-6, 1.02168e-5, 1.76486e-5, 2.93557e-5, 4.71664e-5, 7.27080e-5,
      1.07841e-4, 1.52265e-4, 2.05013e-4, 2.63426e-4, 3.06212e-4, 3.24639e-4, 3.19161e-4,
      2.97805e-4, 2.69064e-4, 2.37392e-4, 2.06384e-4, 1.79090e-4, 1.54363e-4, 1.31442e-4,
      1.09434e-4, 8.71460e-5, 6.04930e-5, 2.42234e-5};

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
      rho_h_code +=
          static_cast<double>(hm) + static_cast<double>(h2i) + static_cast<double>(h2ii);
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
  const enzo::Real eint = enzo::eos::extract_internal_energy(
      te, ge, rho, vx, vy, vz, bx, by, bz, dual_energy, is_mhd, is_zeus);
  const double gm1 = static_cast<double>(gamma_gas) - 1.0;
  if (!(eint > enzo::Real(0.0)) || !(gm1 > 1.0e-12)) {
    return 0.0;
  }
  double mu = (mu_const > enzo::Real(0.0)) ? static_cast<double>(mu_const) : 0.6;
  if (multi_species >= 1) {
    // n_tot * m_H / DensityUnits = de + HI + HII + 0.25*(HeI + HeII + HeIII) + HM + 0.5*(H2I+H2II) + Z/16
    double n_sum = static_cast<double>(de) + static_cast<double>(hi) + static_cast<double>(hii) +
                   0.25 * (static_cast<double>(hei) + static_cast<double>(heii) +
                           static_cast<double>(heiii));
    if (multi_species > 1) {
      n_sum += static_cast<double>(hm) +
               0.5 * (static_cast<double>(h2i) + static_cast<double>(h2ii));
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

ENZO_END_DECLARE_TARGET

}  // namespace enzo::pe

#endif  // ENZO_COOLING_PHOTOELECTRIC_HEATING_H_
