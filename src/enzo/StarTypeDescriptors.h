/***********************************************************************
/
/  CENTRALIZED STAR TYPE MASS BOUNDS, PISN FORMULAS, AND SED HELPERS
/
/  Header-only single source of truth shared across Star_*.C,
/  Grid_StarParticleHandler.C, ActiveParticle_SmartStar.C, and unit tests.
/
************************************************************************/

#ifndef ENZO_STAR_TYPE_DESCRIPTORS_H_
#define ENZO_STAR_TYPE_DESCRIPTORS_H_

#include <cmath>
#include "macros_and_parameters.h"

namespace enzo {
namespace star {

/* Pop III supernova mass windows (solar masses) and Pop II cluster SNe window (Myr). */
inline constexpr double kTypeIILowerMass = 11.0;
inline constexpr double kTypeIIUpperMass = 40.1;
inline constexpr double kPISNLowerMass = 140.0;
inline constexpr double kPISNUpperMass = 260.0;
inline constexpr double kStarClusterSNeStartMyr = 4.0;
inline constexpr double kStarClusterSNeEndMyr = 20.0;

inline constexpr bool IsTypeIIMass(double mass_msun) {
  return mass_msun >= kTypeIILowerMass && mass_msun <= kTypeIIUpperMass;
}

inline constexpr bool IsPISNMass(double mass_msun) {
  return mass_msun >= kPISNLowerMass && mass_msun <= kPISNUpperMass;
}

inline constexpr bool WillPopIIIExplode(double mass_msun, bool explosions_enabled) {
  return explosions_enabled && (IsPISNMass(mass_msun) || IsTypeIIMass(mass_msun));
}

/* Pair-instability supernova helium core mass (solar masses) and explosion energy (erg). */
inline constexpr double ComputePISNHeliumCoreMass(double mass_msun) {
  return (13.0 / 24.0) * (mass_msun - 20.0);
}

inline constexpr double ComputePISNEnergyErgs(double mass_msun) {
  return (5.0 + 1.304 * (ComputePISNHeliumCoreMass(mass_msun) - 64.0)) * 1.0e51;
}

/* Broken power-law ionizing luminosity normalized to 10^49 photon/s
   (Parravano et al. 2003, ApJ 584, 797). */
inline Real LookupParravanoS49(Real mass_msun) {
  if (mass_msun < static_cast<Real>(5.0)) {
    return static_cast<Real>(0.0);
  }
  if (mass_msun < static_cast<Real>(7.0)) {
    return static_cast<Real>(2.23e-15 * std::pow(static_cast<double>(mass_msun), 11.5));
  }
  if (mass_msun < static_cast<Real>(12.0)) {
    return static_cast<Real>(3.69e-13 * std::pow(static_cast<double>(mass_msun), 8.87));
  }
  if (mass_msun < static_cast<Real>(20.0)) {
    return static_cast<Real>(4.8e-12 * std::pow(static_cast<double>(mass_msun), 7.85));
  }
  if (mass_msun < static_cast<Real>(30.0)) {
    return static_cast<Real>(3.12e-8 * std::pow(static_cast<double>(mass_msun), 4.91));
  }
  if (mass_msun < static_cast<Real>(40.0)) {
    return static_cast<Real>(2.8e-5 * std::pow(static_cast<double>(mass_msun), 2.91));
  }
  if (mass_msun < static_cast<Real>(60.0)) {
    return static_cast<Real>(3.49e-4 * std::pow(static_cast<double>(mass_msun), 2.23));
  }
  return static_cast<Real>(2.39e-3 * std::pow(static_cast<double>(mass_msun), 1.76));
}

/* Non-rotating Pop III ionizing & Lyman-Werner photon rates (photons/s)
   from Schaerer (2002): Q[0]=HI, Q[1]=HeI, Q[2]=HeII, Q[3]=LW. */
inline void ComputePopIIISchaererRates(double mass_clamped, Real log10_mass, Real log10_mass_sq,
                                       double q_out[4]) {
  if (mass_clamped > 9.0 && mass_clamped <= 500.0) {
    q_out[0] = std::pow(10.0, 43.61 + 4.9 * log10_mass - 0.83 * log10_mass_sq);
    q_out[1] = std::pow(10.0, 42.51 + 5.69 * log10_mass - 1.01 * log10_mass_sq);
    q_out[2] = std::pow(10.0, 26.71 + 18.14 * log10_mass - 3.58 * log10_mass_sq);
    q_out[3] = std::pow(10.0, 44.03 + 4.59 * log10_mass - 0.77 * log10_mass_sq);
  } else if (mass_clamped > 5.0 && mass_clamped <= 9.0) {
    q_out[0] = std::pow(10.0, 39.29 + 8.55 * log10_mass);
    q_out[1] = std::pow(10.0, 29.24 + 18.49 * log10_mass);
    q_out[2] = std::pow(10.0, 26.71 + 18.14 * log10_mass - 3.58 * log10_mass_sq);
    q_out[3] = std::pow(10.0, 44.03 + 4.59 * log10_mass - 0.77 * log10_mass_sq);
  }
}

/* Non-rotating Pop III ionizing & Lyman-Werner photon rates (photons/s) for any stellar mass.
   For M <= 5 Msun rates are zero; for 5 < M <= 500 Msun uses Schaerer (2002);
   for M > 500 Msun scales linearly at constant specific luminosity Q_b(M) = Q_b(500) * (M / 500). */
inline void ComputePopIIISchaererRatesForMass(double mass_msun, double q_out[4]) {
  q_out[0] = 0.0;
  q_out[1] = 0.0;
  q_out[2] = 0.0;
  q_out[3] = 0.0;
  if (mass_msun <= 5.0) {
    return;
  }
  const double m_eval = (mass_msun > 500.0) ? 500.0 : mass_msun;
  const Real logm = static_cast<Real>(std::log10(m_eval));
  ComputePopIIISchaererRates(m_eval, logm, logm * logm, q_out);
  if (mass_msun > 500.0) {
    const double scale = mass_msun / 500.0;
    for (int b = 0; b < 4; b++) {
      q_out[b] *= scale;
    }
  }
}

/* Non-rotating Pop III main-sequence lifetime in years (Schaerer 2002),
   clamped to the valid fit interval [5, 500] Msun so very massive stars
   above 500 Msun asymptote to ~1.9 Myr instead of extrapolating the cubic. */
inline double ComputePopIIISchaererLifetimeYears(double mass_msun) {
  const double m_clamped = (mass_msun < 5.0) ? 5.0 : ((mass_msun > 500.0) ? 500.0 : mass_msun);
  const double logm = std::log10(m_clamped);
  return std::pow(10.0, 9.785 - 3.759 * logm + 1.413 * logm * logm - 0.186 * logm * logm * logm);
}

}  // namespace star
}  // namespace enzo

#endif  // ENZO_STAR_TYPE_DESCRIPTORS_H_
