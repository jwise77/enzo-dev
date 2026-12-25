/***********************************************************************
/
/  POP III BINARY EVOLUTION & NEUTRON STAR MERGER (NSM) PHYSICS MODULE
/
/  PURPOSE:
/    Single source of truth for Pop III binary-companion sampling,
/    remnant mass relations (NS & BH), analytic Pop III CCSN/PISN
/    fallback energetics, power-law / fixed inspiral delay-time
/    distributions, kick survival draws, validated NSM runtime
/    parameters, and normalized solar r-process abundance fractions
/    (Z = 38..92) built on EnzoChemicalRegistry.
/
************************************************************************/

#ifndef ENZO_STAR_POP3_NSM_PHYSICS_H_
#define ENZO_STAR_POP3_NSM_PHYSICS_H_

#include <cstdio>
#include <cstdint>

#include "macros_and_parameters.h"

namespace enzo::star {

// Lifecycle stage of a Pop III binary system stored in IndividualStarSidecarPOD
// and StarChemicalEntryHeaderPOD.
enum class PopIIIBinaryStage : std::uint8_t {
  kSingle = 0,          // Single star (not a binary)
  kBothAlive = 1,       // Primary M1 and secondary M2 both on main sequence
  kSecondaryAlive = 2,  // Primary evolved to remnant1; secondary M2 still alive
  kNSBinary = 3,        // Bound NS+NS binary inspiraling toward merger
  kMergedOrDead = 4,    // Post-merger or terminal non-NSM remnant
};

// Compact-object outcome of a Pop III stellar component.
enum class PopIIIRemnantKind : std::uint8_t {
  kNone = 0,  // Completely disrupted (PISN)
  kNS = 1,    // Neutron star remnant
  kBH = 2,    // Black hole / direct-collapse / non-NS remnant
};

struct PopIIINSMParams {
  int enabled = 0;  // PopIIINeutronStarMergers (legacy alias: PopIII_NeutronStarMergers)
  Real binary_fraction = static_cast<Real>(0.5);           // PopIIIBinaryFraction in [0, 1]
  Real mass_ratio_min = static_cast<Real>(0.1);            // PopIIIBinaryMassRatioMin in (0, 1]
  Real mass_ratio_slope = static_cast<Real>(0.0);          // PopIIIBinaryMassRatioSlope gamma_q
  Real ns_progenitor_min_mass = static_cast<Real>(11.0);   // PopIIINSMProgenitorMinMass [Msun]
  Real ns_progenitor_max_mass = static_cast<Real>(20.0);   // PopIIINSMProgenitorMaxMass [Msun]
  Real binary_survival_fraction = static_cast<Real>(1.0);  // PopIIINSMBinarySurvivalFraction
  Real delay_time_myr = static_cast<Real>(-1.0);           // >0 fixed delay [Myr]; <=0 DTD
  Real delay_min_myr = static_cast<Real>(10.0);            // PopIIINSMDelayMinMyr [Myr]
  Real delay_max_myr = static_cast<Real>(13800.0);         // PopIIINSMDelayMaxMyr [Myr]
  Real dtd_slope = static_cast<Real>(1.0);                 // PopIIINSMDtdSlope beta > 0
  double explosion_energy_erg = 1.0e50;                    // PopIIINSMExplosionEnergy [erg]
  Real ejecta_mass_msun = static_cast<Real>(0.025);        // PopIIINSMMetalMass [Msun]
  int rng_seed = INT_UNDEFINED;                            // PopIIINSMSeed

  void reset_defaults() noexcept { *this = PopIIINSMParams{}; }

  std::uint64_t effective_seed() const noexcept {
    return (rng_seed != INT_UNDEFINED && rng_seed >= 0) ? static_cast<std::uint64_t>(rng_seed)
                                                        : 0x20261225B1A49F07ULL;
  }
};

PopIIINSMParams &GlobalPopIIINSMParams() noexcept;

void ResetPopIIINSMParamsDefaults() noexcept;
int ReadPopIIINSMParam(const char *line, PopIIINSMParams &p = GlobalPopIIINSMParams());
void FinalizePopIIINSMParams(PopIIINSMParams &p = GlobalPopIIINSMParams());
void WritePopIIINSMParams(std::FILE *fptr, const PopIIINSMParams &p = GlobalPopIIINSMParams());

// Pop III main-sequence lifetime in seconds (from Enzo's Schaerer 2002 lookup table).
double ComputePopIIILifetimeSeconds(double mass_msun) noexcept;

// Exact inverse-CDF sample of binary mass ratio q = M2 / M1 ~ q^(gamma_q) on [q_eff_min, 1],
// where q_eff_min = max(p.mass_ratio_min, min_component_mass_msun / primary_mass_msun).
double SamplePopIIIBinaryMassRatio(double u01, double primary_mass_msun,
                                   double min_component_mass_msun,
                                   const PopIIINSMParams &p) noexcept;

// Stateless SplitMix64 draw determining whether a Pop III star is a binary and its companion
// mass M2 <= M1. Returns true and sets secondary_mass_out > 0 if binary; false otherwise.
bool DrawPopIIIBinaryCompanion(PINT key_a, std::int64_t key_b, std::int64_t cycle,
                               double primary_mass_msun, double min_component_mass_msun,
                               const PopIIINSMParams &p, double &secondary_mass_out) noexcept;

// True if ZAMS mass lies in the Pop III neutron-star progenitor window [min, max].
bool IsPopIIINSProgenitor(double mass_msun, const PopIIINSMParams &p) noexcept;

// Smooth monotonic analytic neutron-star remnant mass [Msun] bounded below TOV limit (~2.1 Msun).
double ComputePopIIINSRemnantMassMsun(double prog_mass_msun) noexcept;

// Smooth monotonic analytic compact BH remnant mass [Msun] for (20, 40] Msun Pop III CCSN/HN.
double ComputePopIIIBHRemnantMassMsun(double prog_mass_msun) noexcept;

// Single-source analytic Pop III CCSN/hypernova/PISN energetics, metal yield, ejecta mass,
// and remnant classification (Nomoto+06 / Heger+02).
// When subtract_remnant_mass == false, ejecta_mass_msun_out = prog_mass_msun (preserving
// legacy single-star classic PopIII EjectaDensity = Mass / V).
// When subtract_remnant_mass == true, ejecta_mass_msun_out + remnant_mass_msun_out == prog_mass.
void ComputeClassicPopIIISNAnalytic(double prog_mass_msun, bool use_hypernova,
                                    bool subtract_remnant_mass, double &energy_erg_out,
                                    double &metal_mass_msun_out, double &ejecta_mass_msun_out,
                                    double &remnant_mass_msun_out,
                                    PopIIIRemnantKind &remnant_kind_out, bool &is_pisn_out,
                                    const PopIIINSMParams &nsm_p) noexcept;

// Inspiral delay time [Myr]: returns p.delay_time_myr if > 0; otherwise inverse-CDF sample
// from p(t) ~ t^(-beta) on [delay_min_myr, delay_max_myr] using stateless SplitMix64.
double SampleNSMDelayTimeMyr(PINT star_id, const PopIIINSMParams &p) noexcept;

// Deterministic SplitMix64 draw for binary survival against natal SN kicks.
bool DrawNSMBinarySurvivesKicks(PINT star_id, const PopIIINSMParams &p) noexcept;

// Normalized solar r-process mass fraction f_r(Z) for Z in [38, 92] (Sr through U),
// summing to 1.0 across all stable/long-lived elements in [38, 92] (0.0 for Z < 38 or
// short-lived radioactive elements with HasSolarAbundance(Z, 0) == false).
double NSMRProcessYieldFraction(int atomic_number) noexcept;

}  // namespace enzo::star

#endif  // ENZO_STAR_POP3_NSM_PHYSICS_H_
