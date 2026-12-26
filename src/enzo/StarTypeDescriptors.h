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
#include "EnzoTarget.h"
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

/* Active radiative/feedback horizon multiplier applied to ParticleAttribute[1]
   when converting a particle into an active Star / StarRecordPOD:
   - Radiative NormalStar (PARTICLE_TYPE_STAR without magnetic SN feedback) stores
     t_dyn in ParticleAttribute[1] and shines/loses mass over 12 * t_dyn.
   - All other star types store their explicit active LifeTime in ParticleAttribute[1]. */
inline constexpr Real kNormalStarLifetimeInTdyn = static_cast<Real>(12.0);

inline constexpr Real ActiveStarLifetimeFactor(int particle_type,
                                               bool use_magnetic_sn_feedback = false) noexcept {
  const int abs_t = (particle_type < 0) ? -particle_type : particle_type;
  return (abs_t == PARTICLE_TYPE_STAR && !use_magnetic_sn_feedback) ? kNormalStarLifetimeInTdyn
                                                                    : static_cast<Real>(1.0);
}

/* Canonical end-of-active-window code time unified across runtime endpoint demotion
   and checkpoint-restart active-star reconstruction. */
inline constexpr Coord ActiveStarEndTime(int particle_type, Coord birth_time, Real attr_lifetime,
                                         bool use_magnetic_sn_feedback = false) noexcept {
  return birth_time +
         static_cast<Coord>(ActiveStarLifetimeFactor(particle_type, use_magnetic_sn_feedback)) *
             static_cast<Coord>(attr_lifetime);
}

inline constexpr bool IsIndividualStarFamilyType(int particle_type) noexcept {
  const int abs_t = (particle_type < 0) ? -particle_type : particle_type;
  return abs_t >= PARTICLE_TYPE_INDIVIDUAL_STAR &&
         abs_t <= PARTICLE_TYPE_INDIVIDUAL_STAR_UNRESOLVED;
}

inline constexpr bool IsMultiElementStarFeedbackFlag(int fb) noexcept {
  return (fb >= INDIVIDUAL_STAR_STELLAR_WIND && fb <= INDIVIDUAL_STAR_POPIIISN) ||
         fb == INDIVIDUAL_STAR_NSM;
}

/* Device-callable star-type classification helpers for GPU/host particle filters. */
ENZO_BEGIN_DECLARE_TARGET

/* Coarse type-only pre-filter for positive-type particles that could require a StarRecordPOD
   on restart or step-0 initial-condition enrollment. */
inline constexpr bool IsRestartStarCandidateType(int particle_type,
                                                 bool rad_feedback_enabled) noexcept {
  return particle_type == PARTICLE_TYPE_INDIVIDUAL_STAR ||
         particle_type == PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII ||
         particle_type == PARTICLE_TYPE_INDIVIDUAL_STAR_WD ||
         particle_type == PARTICLE_TYPE_NEUTRON_STAR_BINARY ||
         particle_type == PARTICLE_TYPE_SINGLE_STAR || particle_type == PARTICLE_TYPE_BLACK_HOLE ||
         particle_type == PARTICLE_TYPE_CLUSTER || particle_type == PARTICLE_TYPE_COLOR_STAR ||
         particle_type == PARTICLE_TYPE_MBH || particle_type == PARTICLE_TYPE_SIMPLE_SOURCE ||
         (rad_feedback_enabled && particle_type == PARTICLE_TYPE_STAR);
}

/* Coarse type-only pre-filter for mid-run new-star discovery (unborn negative-type candidates,
   pre-placed classic PopIII binary, MBH, or active radiative NormalStar). Positive
   PARTICLE_TYPE_INDIVIDUAL_STAR (12), PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII (15), and
   PARTICLE_TYPE_NEUTRON_STAR_BINARY (17) are already tracked in RankStarTable after birth/init
   and are excluded here unless scan_pop3_binaries is active so existing active stars never
   trigger redundant every-step GPU-to-host particle downloads. */
inline constexpr bool IsNewStarCandidateType(int particle_type, bool rad_feedback_enabled,
                                             bool scan_pop3_binaries = false) noexcept {
  return particle_type == -PARTICLE_TYPE_SINGLE_STAR ||
         particle_type == -PARTICLE_TYPE_BLACK_HOLE || particle_type == -PARTICLE_TYPE_CLUSTER ||
         particle_type == -PARTICLE_TYPE_COLOR_STAR ||
         particle_type == -PARTICLE_TYPE_SIMPLE_SOURCE || particle_type == -PARTICLE_TYPE_MBH ||
         particle_type == PARTICLE_TYPE_MBH || particle_type == -PARTICLE_TYPE_INDIVIDUAL_STAR ||
         particle_type == -PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII ||
         particle_type == -PARTICLE_TYPE_INDIVIDUAL_STAR_WD ||
         particle_type == -PARTICLE_TYPE_NEUTRON_STAR_BINARY ||
         (scan_pop3_binaries && particle_type == PARTICLE_TYPE_SINGLE_STAR) ||
         (rad_feedback_enabled && particle_type == PARTICLE_TYPE_STAR);
}

/* End device-callable star-type filters; host-only restart/runtime predicates follow. */
ENZO_END_DECLARE_TARGET
/* True if a positive-type particle in RankParticleStore requires an active StarRecordPOD
   on checkpoint restart at simulation time `now`.
   - Active main-sequence / AGB IndividualStar (12), IndividualStarPopIII (15), and
     NSBinary (17) always stay in RankStarTable until they demote (or truly delete on PISN).
   - Classic PopIII (5) binaries in an active binary stage (kBothAlive / kSecondaryAlive) also
     stay active even if now > birth_time + attr_lifetime (e.g., equal-mass or coarse-step
     checkpoint immediately after primary explosion).
   - IndividualStarWD (13) stays in RankStarTable ONLY when destined to explode as SNIa
     (now <= birth_time + attr_lifetime or snia_destined_wd == true); the ~95.7% non-SNIa WDs,
     dead remnants (14), and unresolved low-mass stars (16) remain strictly passive! */
inline constexpr bool IsRestartActiveStarCandidate(int particle_type, Coord now, Coord birth_time,
                                                   Real attr_lifetime, bool rad_feedback_enabled,
                                                   bool use_magnetic_sn_feedback,
                                                   bool snia_destined_wd = false,
                                                   bool active_pop3_binary = false) noexcept {
  if (!IsRestartStarCandidateType(particle_type, rad_feedback_enabled)) {
    return false;
  }
  if (particle_type == PARTICLE_TYPE_INDIVIDUAL_STAR ||
      particle_type == PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII ||
      particle_type == PARTICLE_TYPE_NEUTRON_STAR_BINARY) {
    return true;
  }
  if (particle_type == PARTICLE_TYPE_SINGLE_STAR && active_pop3_binary) {
    return true;
  }
  if (particle_type == PARTICLE_TYPE_INDIVIDUAL_STAR_WD) {
    return snia_destined_wd || ((now >= birth_time) &&
                                (now <= ActiveStarEndTime(particle_type, birth_time, attr_lifetime,
                                                          use_magnetic_sn_feedback)));
  }
  const Real eff_attr_life =
      (particle_type == PARTICLE_TYPE_BLACK_HOLE && attr_lifetime < static_cast<Real>(1.0))
          ? static_cast<Real>(1.0e20)
          : attr_lifetime;
  return (now >= birth_time) && (now <= ActiveStarEndTime(particle_type, birth_time, eff_attr_life,
                                                          use_magnetic_sn_feedback));
}

/* True if a particle in RankParticleStore should be enrolled into RankStarTable during
   mid-run new-star discovery (unborn negative-type candidates, pre-placed classic PopIII binary,
   MBH, or active radiative NormalStar within its 12 * t_dyn horizon). */
inline constexpr bool IsRuntimeNewStarCandidate(int particle_type, Coord now, Coord birth_time,
                                                Real attr_lifetime, bool rad_feedback_enabled,
                                                bool use_magnetic_sn_feedback,
                                                bool active_pop3_binary = false) noexcept {
  if (!IsNewStarCandidateType(particle_type, rad_feedback_enabled, active_pop3_binary)) {
    return false;
  }
  if (particle_type == PARTICLE_TYPE_STAR) {
    return (now >= birth_time) &&
           (now <=
            ActiveStarEndTime(particle_type, birth_time, attr_lifetime, use_magnetic_sn_feedback));
  }
  return true;
}

/* Stateless SplitMix64 hash mapping (star_id, cycle_number, stream) -> [-1, 1]
   for reproducible MBHFeedback = 4 / 5 jet direction jitter (replaces srand(time(NULL))). */
inline Real DeterministicJetNoiseUniform(PINT star_id, std::int64_t cycle_number,
                                         std::uint32_t stream) noexcept {
  std::uint64_t z = static_cast<std::uint64_t>(star_id) * 0x9E3779B97F4A7C15ULL;
  z ^= static_cast<std::uint64_t>(cycle_number) * 0xBF58476D1CE4E5B9ULL;
  z ^= static_cast<std::uint64_t>(stream + 1U) * 0x94D049BB133111EBULL;
  z = (z ^ (z >> 30U)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27U)) * 0x94D049BB133111EBULL;
  z = z ^ (z >> 31U);
  // Top 53 bits -> uniform [0, 1) -> [-1, 1)
  const double u01 = static_cast<double>(z >> 11U) * (1.0 / 9007199254740992.0);
  return static_cast<Real>(2.0 * u01 - 1.0);
}

}  // namespace star
}  // namespace enzo

#endif  // ENZO_STAR_TYPE_DESCRIPTORS_H_
