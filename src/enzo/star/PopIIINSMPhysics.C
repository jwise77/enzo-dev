/***********************************************************************
/
/  POP III BINARY EVOLUTION & NEUTRON STAR MERGER (NSM) PHYSICS MODULE
/
************************************************************************/

#include "star/PopIIINSMPhysics.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

#include "EnzoChemicalRegistry.h"
#include "EnzoFormat.h"
#include "EnzoParamIO.h"
#include "ErrorExceptions.h"
#include "StarTypeDescriptors.h"
#include "phys_constants.h"
#include "star/IndividualStarTables.h"

Real CalculatePopIIILifetime(Real Mass);

namespace enzo::star {

namespace {

constexpr std::uint32_t kStreamBinaryDraw = 0x4E534D01u;
constexpr std::uint32_t kStreamMassRatio = 0x4E534D02u;
constexpr std::uint32_t kStreamNSMDelay = 0x4E534D03u;
constexpr std::uint32_t kStreamKickSurvival = 0x4E534D04u;

// Solar r-process residual fractions r_sun(Z) for Z = 38..92 (Sr through U), compiled from
// Bisterzo et al. (2014, ApJ 787, 10, Table 1) and Prantzos et al. (2020, MNRAS 491, 1832).
// Short-lived radioactive elements without natural solar abundances (Tc=43, Pm=61, Po..Ac=84..89,
// Pa=91) have 0.0 and are also gated on enzo::chem::HasSolarAbundance(Z, 0).
// Note: Th (Z=90) and U (Z=92) use EnzoChemicalRegistry's present-day Asplund (2009)
// eps_asplund09 values directly (so actinide fractions reflect present-day solar ratios rather
// than decay-corrected zero-age r-process ratios).
constexpr std::array<double, enzo::chem::kMaxAtomicNumber + 1> kSolarRProcessFrac = []() {
  std::array<double, enzo::chem::kMaxAtomicNumber + 1> r{};
  r[38] = 0.15;  // Sr (weak+main s-dominated; ~15% r-process residual)
  r[39] = 0.28;  // Y
  r[40] = 0.18;  // Zr
  r[41] = 0.15;  // Nb
  r[42] = 0.50;  // Mo
  r[43] = 0.00;  // Tc (short-lived)
  r[44] = 0.68;  // Ru
  r[45] = 0.86;  // Rh
  r[46] = 0.54;  // Pd
  r[47] = 0.80;  // Ag
  r[48] = 0.48;  // Cd
  r[49] = 0.65;  // In
  r[50] = 0.35;  // Sn
  r[51] = 0.75;  // Sb
  r[52] = 0.81;  // Te (2nd r-process peak)
  r[53] = 0.94;  // I  (2nd r-process peak)
  r[54] = 0.83;  // Xe (2nd r-process peak)
  r[55] = 0.85;  // Cs
  r[56] = 0.15;  // Ba (s-dominated; ~15% r-process)
  r[57] = 0.25;  // La
  r[58] = 0.19;  // Ce
  r[59] = 0.51;  // Pr
  r[60] = 0.42;  // Nd
  r[61] = 0.00;  // Pm (short-lived)
  r[62] = 0.69;  // Sm
  r[63] = 0.94;  // Eu (canonical r-process tracer)
  r[64] = 0.85;  // Gd
  r[65] = 0.93;  // Tb
  r[66] = 0.85;  // Dy
  r[67] = 0.92;  // Ho
  r[68] = 0.83;  // Er
  r[69] = 0.87;  // Tm
  r[70] = 0.67;  // Yb
  r[71] = 0.80;  // Lu
  r[72] = 0.44;  // Hf
  r[73] = 0.59;  // Ta
  r[74] = 0.44;  // W
  r[75] = 0.91;  // Re
  r[76] = 0.91;  // Os (3rd r-process peak)
  r[77] = 0.98;  // Ir (3rd r-process peak)
  r[78] = 0.95;  // Pt (3rd r-process peak)
  r[79] = 0.94;  // Au (3rd r-process peak)
  r[80] = 0.39;  // Hg
  r[81] = 0.24;  // Tl
  r[82] = 0.15;  // Pb
  r[83] = 0.70;  // Bi
  r[84] = 0.00;  // Po (short-lived)
  r[85] = 0.00;  // At (short-lived)
  r[86] = 0.00;  // Rn (short-lived)
  r[87] = 0.00;  // Fr (short-lived)
  r[88] = 0.00;  // Ra (short-lived)
  r[89] = 0.00;  // Ac (short-lived)
  r[90] = 1.00;  // Th (pure r-process)
  r[91] = 0.00;  // Pa (short-lived)
  r[92] = 1.00;  // U  (pure r-process)
  return r;
}();

// Builds the normalized r-process ejecta mass-fraction table for Z = 38..92 by weighting each
// stable element's Asplund (2009) solar abundance, atomic weight, and r-process residual.
// Short-lived radioactive nuclides lacking solar abundances remain zero. Pure host helper.
std::array<double, enzo::chem::kMaxAtomicNumber + 1> BuildNSMRProcessTable() noexcept {
  std::array<double, enzo::chem::kMaxAtomicNumber + 1> frac{};
  double sum = 0.0;
  for (int z = 38; z <= enzo::chem::kMaxAtomicNumber; ++z) {
    if (kSolarRProcessFrac[z] <= 0.0 || !enzo::chem::HasSolarAbundance(z, 0)) {
      continue;
    }
    const auto &desc = enzo::chem::GetElementDescriptor(z);
    const double weight =
        std::pow(10.0, desc.eps_asplund09 - 12.0) * desc.atomic_weight_amu * kSolarRProcessFrac[z];
    if (weight > 0.0) {
      frac[z] = weight;
      sum += weight;
    }
  }
  if (sum > 0.0) {
    const double inv_sum = 1.0 / sum;
    for (int z = 38; z <= enzo::chem::kMaxAtomicNumber; ++z) {
      frac[z] *= inv_sum;
    }
  }
  return frac;
}

}  // namespace

PopIIINSMParams &GlobalPopIIINSMParams() noexcept {
  static PopIIINSMParams instance;
  return instance;
}

void ResetPopIIINSMParamsDefaults() noexcept {
  GlobalPopIIINSMParams().reset_defaults();
}

// Parses one parameter-file line into PopIIINSMParams, accepting canonical keys and legacy
// underscore aliases. Returns the number of matched parameters. Host-only startup parser.
int ReadPopIIINSMParam(const char *line, PopIIINSMParams &p) {
  int ret = 0;
  // Canonical names + legacy drenniks/NSM aliases for seamless migration.
  ret += enzo::read_param(line, "PopIIINeutronStarMergers", p.enabled);
  ret += enzo::read_param(line, "PopIII_NeutronStarMergers", p.enabled);
  ret += enzo::read_param(line, "PopIIIBinaryFraction", p.binary_fraction);
  ret += enzo::read_param(line, "PopIIIBinaryMassRatioMin", p.mass_ratio_min);
  ret += enzo::read_param(line, "PopIIIBinaryMassRatioSlope", p.mass_ratio_slope);
  ret += enzo::read_param(line, "PopIIINSMProgenitorMinMass", p.ns_progenitor_min_mass);
  ret += enzo::read_param(line, "PopIIINSMProgenitorMaxMass", p.ns_progenitor_max_mass);
  ret += enzo::read_param(line, "PopIIINSMBinarySurvivalFraction", p.binary_survival_fraction);
  ret += enzo::read_param(line, "PopIIINSMDelayTime", p.delay_time_myr);
  ret += enzo::read_param(line, "PopIII_NSMDelayTime", p.delay_time_myr);
  ret += enzo::read_param(line, "PopIIINSMDelayMinMyr", p.delay_min_myr);
  ret += enzo::read_param(line, "PopIIINSMDelayMaxMyr", p.delay_max_myr);
  ret += enzo::read_param(line, "PopIIINSMDtdSlope", p.dtd_slope);
  ret += enzo::read_param(line, "PopIIINSMExplosionEnergy", p.explosion_energy_erg);
  ret += enzo::read_param(line, "PopIII_NSMExplosionEnergy", p.explosion_energy_erg);
  ret += enzo::read_param(line, "PopIIINSMMetalMass", p.ejecta_mass_msun);
  ret += enzo::read_param(line, "PopIII_NSMMetalMass", p.ejecta_mass_msun);
  ret += enzo::read_param(line, "PopIIINSMSeed", p.rng_seed);
  return ret;
}

// Validates finiteness, probability bounds, ordering, and non-negativity across all
// PopIIINSMParams fields at startup, aborting via ENZO_VFAIL on invalid input. Host-only check.
void FinalizePopIIINSMParams(PopIIINSMParams &p) {
  // Validate binary fraction, mass-ratio power law, NS progenitor window, and survival rate.
  if (p.binary_fraction < static_cast<Real>(0) || p.binary_fraction > static_cast<Real>(1) ||
      !std::isfinite(static_cast<double>(p.binary_fraction))) {
    ENZO_VFAIL("PopIIIBinaryFraction = {} must lie in [0, 1].\n", p.binary_fraction);
  }
  if (!(p.mass_ratio_min > static_cast<Real>(0)) || p.mass_ratio_min > static_cast<Real>(1) ||
      !std::isfinite(static_cast<double>(p.mass_ratio_min))) {
    ENZO_VFAIL("PopIIIBinaryMassRatioMin = {} must lie in (0, 1].\n", p.mass_ratio_min);
  }
  if (!std::isfinite(static_cast<double>(p.mass_ratio_slope))) {
    ENZO_VFAIL("PopIIIBinaryMassRatioSlope = {} must be finite.\n", p.mass_ratio_slope);
  }
  if (!(p.ns_progenitor_min_mass > static_cast<Real>(0)) ||
      !(p.ns_progenitor_min_mass <= p.ns_progenitor_max_mass) ||
      !std::isfinite(static_cast<double>(p.ns_progenitor_min_mass)) ||
      !std::isfinite(static_cast<double>(p.ns_progenitor_max_mass))) {
    ENZO_VFAIL("Invalid Pop III NS progenitor window: [{}, {}] Msun (require 0 < min <= max).\n",
               p.ns_progenitor_min_mass, p.ns_progenitor_max_mass);
  }
  if (p.binary_survival_fraction < static_cast<Real>(0) ||
      p.binary_survival_fraction > static_cast<Real>(1) ||
      !std::isfinite(static_cast<double>(p.binary_survival_fraction))) {
    ENZO_VFAIL("PopIIINSMBinarySurvivalFraction = {} must lie in [0, 1].\n",
               p.binary_survival_fraction);
  }
  // Validate delay-time window, power-law DTD slope, explosion energy [erg], and ejecta [Msun].
  if (!std::isfinite(static_cast<double>(p.delay_time_myr))) {
    ENZO_VFAIL("PopIIINSMDelayTime = {} must be finite.\n", p.delay_time_myr);
  }
  if (!(p.delay_min_myr > static_cast<Real>(0)) || !(p.delay_min_myr <= p.delay_max_myr) ||
      !std::isfinite(static_cast<double>(p.delay_min_myr)) ||
      !std::isfinite(static_cast<double>(p.delay_max_myr))) {
    ENZO_VFAIL("Invalid NSM DTD range: [{}, {}] Myr (require 0 < min <= max).\n", p.delay_min_myr,
               p.delay_max_myr);
  }
  if (!(p.dtd_slope > static_cast<Real>(0)) || !std::isfinite(static_cast<double>(p.dtd_slope))) {
    ENZO_VFAIL("PopIIINSMDtdSlope = {} must be strictly positive.\n", p.dtd_slope);
  }
  if (p.explosion_energy_erg < 0.0 || !std::isfinite(p.explosion_energy_erg)) {
    ENZO_VFAIL("PopIIINSMExplosionEnergy = {} must be >= 0.\n", p.explosion_energy_erg);
  }
  if (p.ejecta_mass_msun < static_cast<Real>(0) ||
      !std::isfinite(static_cast<double>(p.ejecta_mass_msun))) {
    ENZO_VFAIL("PopIIINSMMetalMass = {} must be >= 0.\n", p.ejecta_mass_msun);
  }
}

// Writes canonical PopIIINSMParams keys to parameter stream fptr (no-op if null). Host-only
// checkpoint/output routine.
void WritePopIIINSMParams(std::FILE *fptr, const PopIIINSMParams &p) {
  if (fptr == nullptr) {
    return;
  }
  enzo::ParamSection sec(fptr, "Pop III Binaries & Neutron Star Mergers");
  sec.write("PopIIINeutronStarMergers", p.enabled);
  sec.write("PopIIIBinaryFraction", p.binary_fraction);
  sec.write("PopIIIBinaryMassRatioMin", p.mass_ratio_min);
  sec.write("PopIIIBinaryMassRatioSlope", p.mass_ratio_slope);
  sec.write("PopIIINSMProgenitorMinMass", p.ns_progenitor_min_mass);
  sec.write("PopIIINSMProgenitorMaxMass", p.ns_progenitor_max_mass);
  sec.write("PopIIINSMBinarySurvivalFraction", p.binary_survival_fraction);
  sec.write("PopIIINSMDelayTime", p.delay_time_myr);
  sec.write("PopIIINSMDelayMinMyr", p.delay_min_myr);
  sec.write("PopIIINSMDelayMaxMyr", p.delay_max_myr);
  sec.write("PopIIINSMDtdSlope", p.dtd_slope);
  sec.write("PopIIINSMExplosionEnergy", p.explosion_energy_erg);
  sec.write("PopIIINSMMetalMass", p.ejecta_mass_msun);
  sec.write("PopIIINSMSeed", p.rng_seed);
}

double ComputePopIIILifetimeSeconds(double mass_msun) noexcept {
  const double life_yr = static_cast<double>(CalculatePopIIILifetime(static_cast<Real>(mass_msun)));
  if (!(life_yr > 0.0)) {
    return 2.5e6 * yr_s;
  }
  return life_yr * yr_s;
}

// Maps uniform deviate u01 in [0, 1] to binary mass ratio q = M2 / M1 from p(q) ~ q^slope over
// [max(mass_ratio_min, min_component_mass_msun / primary_mass_msun), 1], using the log-uniform
// limit near slope == -1. Masses are in Msun. Pure stateless host helper.
double SamplePopIIIBinaryMassRatio(double u01, double primary_mass_msun,
                                   double min_component_mass_msun,
                                   const PopIIINSMParams &p) noexcept {
  const double q_floor_imf = (primary_mass_msun > 0.0 && min_component_mass_msun > 0.0)
                                 ? (min_component_mass_msun / primary_mass_msun)
                                 : 0.0;
  const double q_min = std::max(static_cast<double>(p.mass_ratio_min), q_floor_imf);
  if (q_min >= 1.0) {
    return 1.0;
  }
  const double u = std::clamp(u01, 0.0, 1.0);
  const double gamma = static_cast<double>(p.mass_ratio_slope);
  double q = 1.0;
  if (std::abs(gamma + 1.0) < 1.0e-8) {
    q = q_min * std::pow(1.0 / q_min, u);
  } else {
    const double a = gamma + 1.0;
    const double q_min_a = std::pow(q_min, a);
    q = std::pow(q_min_a + u * (1.0 - q_min_a), 1.0 / a);
  }
  return std::clamp(q, q_min, 1.0);
}

// Draws whether a Pop III primary of mass primary_mass_msun [Msun] hosts a binary companion
// using stateless SplitMix64 streams keyed by (key_a, key_b, cycle). Sets secondary_mass_out
// [Msun] and returns true when a companion forms. Rank-invariant and thread-safe.
bool DrawPopIIIBinaryCompanion(PINT key_a, std::int64_t key_b, std::int64_t cycle,
                               double primary_mass_msun, double min_component_mass_msun,
                               const PopIIINSMParams &p, double &secondary_mass_out) noexcept {
  secondary_mass_out = 0.0;
  if (p.enabled == 0 || p.binary_fraction <= static_cast<Real>(0) || !(primary_mass_msun > 0.0)) {
    return false;
  }
  const std::uint64_t seed = p.effective_seed();
  const double u_bin =
      SplitMix64Uniform01(seed, static_cast<std::int64_t>(key_a), key_b, cycle, kStreamBinaryDraw);
  if (u_bin >= static_cast<double>(p.binary_fraction)) {
    return false;
  }
  const double u_q =
      SplitMix64Uniform01(seed, static_cast<std::int64_t>(key_a), key_b, cycle, kStreamMassRatio);
  const double q = SamplePopIIIBinaryMassRatio(u_q, primary_mass_msun, min_component_mass_msun, p);
  secondary_mass_out = primary_mass_msun * q;
  return secondary_mass_out > 0.0;
}

bool IsPopIIINSProgenitor(double mass_msun, const PopIIINSMParams &p) noexcept {
  return mass_msun >= static_cast<double>(p.ns_progenitor_min_mass) &&
         mass_msun <= static_cast<double>(p.ns_progenitor_max_mass);
}

double ComputePopIIINSRemnantMassMsun(double prog_mass_msun) noexcept {
  return std::clamp(1.25 + 0.08 * (prog_mass_msun - 10.0), 1.15, 2.10);
}

double ComputePopIIIBHRemnantMassMsun(double prog_mass_msun) noexcept {
  const double hi = std::max(0.0, 0.5 * prog_mass_msun);
  const double lo = std::min(2.1, hi);
  return std::clamp(2.1 + 0.35 * (prog_mass_msun - 20.0), lo, hi);
}

// Evaluates analytic classic Pop III supernova yields and remnant class from progenitor mass
// prog_mass_msun [Msun]: PISN (Heger & Woosley 2002) or core-collapse / hypernova (Nomoto
// et al. 2006, linearly interpolated on 20-40 Msun). Outputs explosion energy [erg], metal and
// ejecta masses [Msun], remnant mass [Msun], remnant kind, and PISN flag. Pure host helper.
void ComputeClassicPopIIISNAnalytic(double prog_mass_msun, bool use_hypernova,
                                    bool subtract_remnant_mass, double &energy_erg_out,
                                    double &metal_mass_msun_out, double &ejecta_mass_msun_out,
                                    double &remnant_mass_msun_out,
                                    PopIIIRemnantKind &remnant_kind_out, bool &is_pisn_out,
                                    const PopIIINSMParams &nsm_p) noexcept {
  energy_erg_out = 0.0;
  metal_mass_msun_out = 0.0;
  ejecta_mass_msun_out = 0.0;
  remnant_mass_msun_out = std::max(0.0, prog_mass_msun);
  remnant_kind_out = PopIIIRemnantKind::kBH;
  is_pisn_out = false;

  if (!(prog_mass_msun > 0.0)) {
    remnant_mass_msun_out = 0.0;
    remnant_kind_out = PopIIIRemnantKind::kNone;
    return;
  }

  if (IsPISNMass(prog_mass_msun)) {
    is_pisn_out = true;
    energy_erg_out = ComputePISNEnergyErgs(prog_mass_msun);
    metal_mass_msun_out = ComputePISNHeliumCoreMass(prog_mass_msun);
    ejecta_mass_msun_out = prog_mass_msun;
    remnant_mass_msun_out = 0.0;
    remnant_kind_out = PopIIIRemnantKind::kNone;
    return;
  }

  if (IsTypeIIMass(prog_mass_msun)) {
    // Nomoto et al. (2006) core-collapse and hypernova tables.
    static constexpr double kSNMass[5] = {19.99, 25.0, 30.0, 35.0, 40.01};
    static constexpr double kHNMetals[5] = {3.36, 3.53, 5.48, 7.03, 8.59};
    static constexpr double kHNEnergy[5] = {10.0, 10.0, 20.0, 25.0, 30.0};
    static constexpr double kCCMetals[5] = {3.63, 4.41, 6.71, 8.95, 11.19};
    static constexpr double kCCEnergy[5] = {1.0, 1.0, 1.0, 1.0, 1.0};

    if (prog_mass_msun < 20.0) {
      energy_erg_out = 1.0e51;
      metal_mass_msun_out = 0.1077 + 0.3383 * (prog_mass_msun - 11.0);
    } else {
      const double *metals_tbl = use_hypernova ? kHNMetals : kCCMetals;
      const double *energy_tbl = use_hypernova ? kHNEnergy : kCCEnergy;
      int bin = 0;
      for (int i = 0; i < 4; ++i) {
        if (prog_mass_msun >= kSNMass[i]) {
          bin = i;
        }
      }
      const double frac =
          std::clamp((prog_mass_msun - kSNMass[bin]) / (kSNMass[bin + 1] - kSNMass[bin]), 0.0, 1.0);
      energy_erg_out = 1.0e51 * (energy_tbl[bin] + frac * (energy_tbl[bin + 1] - energy_tbl[bin]));
      metal_mass_msun_out = metals_tbl[bin] + frac * (metals_tbl[bin + 1] - metals_tbl[bin]);
    }

    // Classify NS vs BH remnant and clamp remnant mass to progenitor birth mass.
    if (IsPopIIINSProgenitor(prog_mass_msun, nsm_p)) {
      remnant_kind_out = PopIIIRemnantKind::kNS;
      remnant_mass_msun_out =
          std::min(ComputePopIIINSRemnantMassMsun(prog_mass_msun), prog_mass_msun);
    } else {
      remnant_kind_out = PopIIIRemnantKind::kBH;
      remnant_mass_msun_out =
          std::min(ComputePopIIIBHRemnantMassMsun(prog_mass_msun), prog_mass_msun);
    }

    // Optionally subtract compact-remnant mass from ejecta and cap metal yield accordingly.
    if (subtract_remnant_mass) {
      ejecta_mass_msun_out = std::max(0.0, prog_mass_msun - remnant_mass_msun_out);
      metal_mass_msun_out = std::min(metal_mass_msun_out, ejecta_mass_msun_out);
    } else {
      ejecta_mass_msun_out = prog_mass_msun;
    }
    return;
  }
}

// Samples the neutron star merger delay time [Myr] for star_id: returns delay_time_myr directly
// if positive; else draws from dP/dt ~ t^-dtd_slope on [delay_min_myr, delay_max_myr] via
// stateless SplitMix64 stream kStreamNSMDelay (log-uniform near dtd_slope == 1).
double SampleNSMDelayTimeMyr(PINT star_id, const PopIIINSMParams &p) noexcept {
  if (p.delay_time_myr > static_cast<Real>(0)) {
    return static_cast<double>(p.delay_time_myr);
  }
  const double t_min = static_cast<double>(p.delay_min_myr);
  const double t_max = static_cast<double>(p.delay_max_myr);
  if (!(t_max > t_min)) {
    return t_min;
  }
  const double u =
      std::clamp(SplitMix64Uniform01(p.effective_seed(), static_cast<std::int64_t>(star_id), 0, 0,
                                     kStreamNSMDelay),
                 0.0, 1.0);
  const double beta = static_cast<double>(p.dtd_slope);
  double t_myr = t_min;
  if (std::abs(beta - 1.0) < 1.0e-8) {
    t_myr = t_min * std::pow(t_max / t_min, u);
  } else {
    const double a = 1.0 - beta;
    const double t_min_a = std::pow(t_min, a);
    const double t_max_a = std::pow(t_max, a);
    t_myr = std::pow(t_min_a + u * (t_max_a - t_min_a), 1.0 / a);
  }
  return std::clamp(t_myr, t_min, t_max);
}

// Draws whether a double-NS binary survives both supernova natal kicks using SplitMix64
// stream kStreamKickSurvival against binary_survival_fraction. Rank-invariant and thread-safe.
bool DrawNSMBinarySurvivesKicks(PINT star_id, const PopIIINSMParams &p) noexcept {
  if (p.binary_survival_fraction >= static_cast<Real>(1.0)) {
    return true;
  }
  if (p.binary_survival_fraction <= static_cast<Real>(0.0)) {
    return false;
  }
  const double u = SplitMix64Uniform01(p.effective_seed(), static_cast<std::int64_t>(star_id), 0, 0,
                                       kStreamKickSurvival);
  return u < static_cast<double>(p.binary_survival_fraction);
}

// Returns the normalized r-process ejecta mass fraction for element atomic_number (Z = 38..92),
// or 0 outside that range. Magic-static initialization of kFractions is OpenMP thread-safe.
double NSMRProcessYieldFraction(int atomic_number) noexcept {
  if (atomic_number < 38 || atomic_number > enzo::chem::kMaxAtomicNumber) {
    return 0.0;
  }
  // C++11 magic-static initialization is thread-safe under OpenMP parallel regions.
  static const std::array<double, enzo::chem::kMaxAtomicNumber + 1> kFractions =
      BuildNSMRProcessTable();
  return kFractions[atomic_number];
}

}  // namespace enzo::star
