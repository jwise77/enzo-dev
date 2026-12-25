/***********************************************************************
/
/  PARSEC ZAMS, OSTAR2002 RADIATION, IMF, WIND, WD & SNIa PHYSICS TABLES
/
/  PURPOSE:
/    Rank-0 table loaders + flat contiguous MPI_Bcast for PARSEC ZAMS
/    stellar evolution (`parsec_zams.in`) and OSTAR2002 multi-band
/    atmospheres (`*_rates.in`), plus bug-fixed Salpeter / Chabrier /
/    Kroupa / Pop III IMF lookup tables, stateless SplitMix64 RNG,
/    Chiaki et al. (2017) Pop III C/Fe criterion, Cummings et al. (2019)
/    MIST WD IFMR, Leitherer et al. (1992) wind fits, and Ruiter et al.
/    (2011) 4-channel / Maoz et al. (2012) power-law Type Ia SN DTDs.
/
************************************************************************/

#ifndef ENZO_STAR_INDIVIDUAL_STAR_TABLES_H_
#define ENZO_STAR_INDIVIDUAL_STAR_TABLES_H_

#include <cstdint>
#include <string>
#include <vector>

#include "macros_and_parameters.h"
#include "star/IndividualStarParams.h"

namespace enzo::star {

// Resolves a stellar data filename against ./, IndividualStarTableDirectory,
// and ENZO_DEFAULT_INPUT_DIR.
std::string ResolveIndividualStarTablePath(const std::string &filename,
                                           const std::string &preferred_dir = "");

// =====================================================================
// Stateless Rank-Invariant SplitMix64 RNG
// =====================================================================

std::uint64_t SplitMix64Hash(std::uint64_t seed, std::int64_t key_a, std::int64_t key_b,
                             std::int64_t cycle, std::uint32_t stream) noexcept;

// Uniform double in [0, 1) with full 53-bit IEEE significand precision.
double SplitMix64Uniform01(std::uint64_t seed, std::int64_t key_a, std::int64_t key_b,
                           std::int64_t cycle, std::uint32_t stream) noexcept;

// Standard normal N(0, 1) variate via Box-Muller using streams (stream, stream + 0x80000000u).
double SplitMix64Normal01(std::uint64_t seed, std::int64_t key_a, std::int64_t key_b,
                          std::int64_t cycle, std::uint32_t stream) noexcept;

// =====================================================================
// PARSEC ZAMS Stellar Evolution Table (`parsec_zams.in`)
// =====================================================================

struct ParsecStellarPoint {
  double luminosity_lsun = 0.0;
  double teff_k = 0.0;
  double radius_cm = 0.0;
  double surface_gravity_cgs = 0.0;
  double lifetime_s = 0.0;
  double agb_start_s = 0.0;
};

class ParsecZamsTable {
 public:
  static ParsecZamsTable &instance() noexcept;

  bool is_loaded() const noexcept { return loaded_; }
  void clear() noexcept;

  // Loads on ROOT_PROCESSOR and broadcasts flat arrays across MPI_COMM_WORLD.
  int ensure_loaded(const std::string &preferred_dir = "");

  int num_mass_bins() const noexcept { return nm_; }
  int num_z_bins() const noexcept { return nz_; }
  const std::vector<double> &mass_grid() const noexcept { return m_grid_; }
  const std::vector<double> &z_grid() const noexcept { return z_grid_; }

  // Bilinearly interpolates ZAMS properties; clamps Z to [Z_min, Z_max] and
  // clamps/scales M smoothly if allow_extrapolation is true.
  ParsecStellarPoint interpolate(double mass_msun, double metallicity,
                                 bool allow_extrapolation = true) const;

 private:
  bool loaded_ = false;
  int nm_ = 0;
  int nz_ = 0;
  std::vector<double> m_grid_;
  std::vector<double> z_grid_;
  std::vector<double> lum_lsun_;     // [nm_ * nz_], row-major (im * nz_ + iz)
  std::vector<double> teff_k_;       // [nm_ * nz_]
  std::vector<double> radius_cm_;    // [nm_ * nz_]
  std::vector<double> lifetime_s_;   // [nm_ * nz_]
  std::vector<double> agb_start_s_;  // [nm_ * nz_]
};

// =====================================================================
// OSTAR2002 Multi-Band Stellar Atmosphere Table (`*_rates.in`) + Planck
// =====================================================================

enum class OstarBand : int {
  kQ0HI = 0,       // HI ionizing photon surface flux [photons s^-1 cm^-2]
  kQ1HeI = 1,      // HeI ionizing photon surface flux [photons s^-1 cm^-2]
  kQ2HeII = 2,     // HeII ionizing photon surface flux [photons s^-1 cm^-2]
  kLWEnergy = 3,   // LW (11.2 - 13.6 eV) energy surface flux [erg s^-1 cm^-2]
  kFUVEnergy = 4,  // FUV (5.6 - 11.2 eV) energy surface flux [erg s^-1 cm^-2]
  kIREnergy = 5,   // IR (0.76 - 5.6 eV) energy surface flux [erg s^-1 cm^-2]
};

struct MultiBandStarRates {
  double q_hi_photons_s = 0.0;
  double q_hei_photons_s = 0.0;
  double q_heii_photons_s = 0.0;
  double e_hi_ev = 0.0;
  double e_hei_ev = 0.0;
  double e_heii_ev = 0.0;
  double l_lw_erg_s = 0.0;
  double l_fuv_erg_s = 0.0;
  double l_ir_erg_s = 0.0;
  double q_lw_photons_s = 0.0;
  double q_fuv_photons_s = 0.0;
  double q_ir_photons_s = 0.0;
};

class Ostar2002Table {
 public:
  static Ostar2002Table &instance() noexcept;

  bool is_loaded() const noexcept { return loaded_; }
  void clear() noexcept;

  // Loads all 6 OSTAR2002 rate files on ROOT_PROCESSOR and broadcasts across MPI_COMM_WORLD.
  int ensure_loaded(const std::string &preferred_dir = "");

  int num_teff_bins() const noexcept { return nt_; }
  int num_g_bins() const noexcept { return ng_; }
  int num_z_bins() const noexcept { return nz_; }
  double min_teff_k() const noexcept { return teff_grid_.empty() ? 27500.0 : teff_grid_.front(); }
  double max_teff_k() const noexcept { return teff_grid_.empty() ? 55000.0 : teff_grid_.back(); }

  // 3D trilinear interpolation in (Teff, g, Z / 0.017). Returns false if (Teff, g) lies outside
  // the grid OR if any of the 8 surrounding grid nodes is <= 0 (unpopulated Eddington corner).
  bool try_interpolate_surface_flux(OstarBand band, double teff_k, double g_cgs, double metallicity,
                                    double &flux_out) const noexcept;

  // Evaluates full multi-band photon & energy luminosities using OSTAR2002 with bounded Planck
  // blackbody fallback (+ continuity factors when blackbody_only == false).
  MultiBandStarRates evaluate_bands(double teff_k, double radius_cm, double g_cgs,
                                    double metallicity, const IndividualStarParams &params) const;

 private:
  bool loaded_ = false;
  int nt_ = 0;
  int ng_ = 0;
  int nz_ = 0;
  std::vector<double> teff_grid_;
  std::vector<double> g_grid_;
  std::vector<double> z_solar_grid_;
  std::vector<double> band_flux_[6];  // each [nt_ * ng_ * nz_], ((it * ng_ + ig) * nz_ + iz)
};

// Planck blackbody series integrals (double precision, fast convergence for all x > 0):
//   - BlackBodyPhotonSurfaceFlux: photons s^-1 cm^-2 above threshold e_min_ev
//   - BlackBodyAveragePhotonEnergyEv: mean photon energy [eV] above threshold e_min_ev
//   - BlackBodyBandSurfaceFlux: erg s^-1 cm^-2 integrated strictly over [e_min_ev, e_max_ev]
double BlackBodyPhotonSurfaceFlux(double teff_k, double e_min_ev) noexcept;
double BlackBodyAveragePhotonEnergyEv(double teff_k, double e_min_ev) noexcept;
double BlackBodyBandSurfaceFlux(double teff_k, double e_min_ev, double e_max_ev) noexcept;

// Heger & Woosley (2010) Pop III multi-band photon & energy rates (`PopIIIRadiationModel == 1`).
MultiBandStarRates ComputePopIIIHegerWoosley2010Rates(double birth_mass_msun,
                                                      double lifetime_s) noexcept;

// =====================================================================
// Bug-Fixed IMF Lookup Table (Salpeter / Chabrier / Kroupa / Pop III)
// =====================================================================

class ImfLookupTable {
 public:
  static constexpr int kNumEntries = 2000;

  bool is_initialized() const noexcept { return initialized_; }
  void clear() noexcept;

  // Builds composite-Simpson cumulative distribution over [lower_mass, upper_mass]:
  //   imf_type = 0: Salpeter (dN/dlog10M ~ M^salpeter_slope)
  //   imf_type = 1: Chabrier 2003 (log-normal <= 1 Msun + continuous M^-1.3 power-law > 1 Msun)
  //   imf_type = 2: Kroupa 2001 (dN/dM ~ M^alpha_i with M*ln(10) Jacobian & 0.08/0.5 continuity)
  //   imf_type = 3: Pop III Larson-power-law (dN/dlog10M ~ M^pop3_slope * exp(-(M_char/M)^1.6))
  void initialize(int imf_type, double lower_mass_msun, double upper_mass_msun,
                  const IndividualStarParams &params, double pop3_char_mass_msun = 20.0,
                  double pop3_slope = -1.3);

  // Continuous piecewise-linear log10(M) inversion of CDF at u01 in [0, 1].
  double sample_mass_msun(double u01) const noexcept;

  // Unnormalized dN / d(log10 M) weight at mass m_msun.
  static double evaluate_dn_dlog10m(int imf_type, double m_msun, const IndividualStarParams &params,
                                    double pop3_char_mass_msun = 20.0,
                                    double pop3_slope = -1.3) noexcept;

 private:
  bool initialized_ = false;
  double log10_m_min_ = 0.0;
  double d_log10_m_ = 0.0;
  double m_min_ = 0.0;
  double m_max_ = 0.0;
  std::vector<double> cdf_;  // length kNumEntries, cdf_[0] == 0.0, cdf_[kNumEntries - 1] == 1.0
};

ImfLookupTable &PrimaryImfTable() noexcept;
ImfLookupTable &PopIIIImfTable() noexcept;

// =====================================================================
// Pop III C/Fe Threshold, Cummings+2019 WD IFMR, Winds, & SNIa DTD
// =====================================================================

// Chiaki, Susa & Hirano (2017) Pop III -> Pop II transition criterion:
// Returns true if gas/star is Pop II (10^([C/H] - 2.30) + 10^([Fe/H]) >= 10^-5.07),
// false if metal-poor Pop III. Safe when C_frac <= 0 or Fe_frac <= 0.
bool IsAbovePopIIIChiakiThreshold(double c_mass_frac, double fe_mass_frac,
                                  double h_mass_frac) noexcept;

// Cummings et al. (2019) MIST initial-to-final white-dwarf mass relation [Msun]
// with closed continuity across the M = 3.60 Msun piecewise boundary.
double ComputeCummings2019WDMassMsun(double birth_mass_msun) noexcept;

// Leitherer et al. (1992) stellar wind terminal velocity [km/s] and mass-loss rate [Msun/s].
double ComputeLeitherer1992WindVelocityKms(double birth_mass_msun, double lum_lsun, double teff_k,
                                           double metallicity) noexcept;
double ComputeLeitherer1992WindMassLossMsunPerSec(double birth_mass_msun, double lum_lsun,
                                                  double teff_k, double metallicity) noexcept;

// Ruiter et al. (2011) Model A1 SNIa delay-time distribution [SNIa yr^-1 Msun^-1]:
//   channel = 0: total rate
//   channel = 1: DDS (double degenerate)
//   channel = 2: sCh (sub-Chandrasekhar)
//   channel = 3: SDS (single degenerate)
//   channel = 4: HeRS (helium-rich donor)
double Ruiter2011SNIaDTD(double age_yr, int channel) noexcept;

struct WhiteDwarfSNIaDraw {
  bool will_explode = false;
  std::int8_t snia_channel = -1;  // -1 = none, 0 = DDS, 1 = sCh, 2 = SDS, 3 = HeRS
  double total_lifetime_code =
      0.0;  // From MS birth! Explosion occurs at BirthTime + total_lifetime_code
};

// Deterministic SplitMix64 draw of WD fate and explosion time conditioned on
// t_explode > current_age.
// Never double-adds BirthTime onto LifeTime!
WhiteDwarfSNIaDraw SampleWhiteDwarfSNIaFate(PINT star_id, double birth_mass_msun,
                                            double current_age_code, double dt_code,
                                            double time_units_s, int snia_model,
                                            const IndividualStarParams &params);

// Initializes all active individual-star lookup tables (IMF, PARSEC, OSTAR2002 if needed).
int EnsureIndividualStarTablesInitialized(bool need_radiation_tables);

}  // namespace enzo::star

#endif  // ENZO_STAR_INDIVIDUAL_STAR_TABLES_H_
