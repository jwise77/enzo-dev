/***********************************************************************
/
/  VALIDATED SINGLE-POINT INDIVIDUAL-STAR & FUV PARAMETER CONFIGURATION
/
/  PURPOSE:
/    Groups all runtime configuration parameters for individual star
/    formation, IMF sampling, stellar winds, core-collapse & 4-channel
/    Type Ia supernovae, yield tables, multi-band radiation, FUV
/    photoelectric heating, and AMR must-refine flagging into a single
/    validated struct parsed and serialized via EnzoParamIO.h.
/
************************************************************************/

#ifndef ENZO_STAR_INDIVIDUAL_STAR_PARAMS_H_
#define ENZO_STAR_INDIVIDUAL_STAR_PARAMS_H_

#include <cstdio>
#include <string>

#include "macros_and_parameters.h"

namespace enzo::star {

// Feedback injection kinematics mode in DistributedSphereEngine:
//   0 = Pure thermal energy + exact star-frame momentum dm * v_star (donor default)
//   1 = Resolution-adaptive Simpson et al. (2015) terminal momentum for SNe + radial kinetic winds
//   2 = Fixed kinetic fraction IndividualStarFeedbackKineticFraction in [0, 1]
enum class IndividualStarFeedbackKinematics : int {
  kThermalStarFrame = 0,
  kSimpson2015TerminalMomentum = 1,
  kFixedKineticFraction = 2,
};

struct IndividualStarParams {
  // --- IMF & Star Formation ---
  int imf_type = 0;  // 0 = Salpeter (1955), 1 = Chabrier (2003), 2 = Kroupa (2001)
  Real imf_lower_mass_cutoff = static_cast<Real>(1.0);    // [Msun]
  Real imf_upper_mass_cutoff = static_cast<Real>(100.0);  // [Msun]
  Real imf_mass_floor = static_cast<Real>(-1.0);  // [Msun]; < 0 defaults to lower_mass_cutoff
  int imf_seed = INT_UNDEFINED;                   // Stateless SplitMix64 base seed
  Real salpeter_slope =
      static_cast<Real>(-1.35);                  // dN / d(log10 M) slope (-1.35 -> dN/dM ~ M^-2.35)
  Real kroupa_alpha1 = static_cast<Real>(-0.3);  // dN / dM slope for M < 0.08 Msun
  Real kroupa_alpha2 = static_cast<Real>(-1.3);  // dN / dM slope for 0.08 <= M < 0.5 Msun
  Real kroupa_alpha3 = static_cast<Real>(-2.3);  // dN / dM slope for M >= 0.5 Msun
  Real mass_fraction = static_cast<Real>(0.5);   // Max stencil gas fraction converted per step
  Real sf_gas_mass_threshold = static_cast<Real>(200.0);  // [Msun]
  Real temperature_threshold = static_cast<Real>(1.0e4);  // [K]
  Real secondary_overdensity_threshold =
      static_cast<Real>(-1.0);  // < 0 -> StarMakerOverDensityThreshold
  int check_velocity_div = 1;
  int creation_stencil_size = 3;  // Odd stencil width (cells per axis, e.g. 3 -> 3^3)
  Real velocity_dispersion_kms = static_cast<Real>(1.0);  // 1D stellar birth sigma_v [km/s]

  // --- Stellar Evolution, Winds, & Supernovae ---
  Real agb_threshold = static_cast<Real>(8.0);  // [Msun]
  Real wd_min_mass = static_cast<Real>(1.7);    // [Msun]
  Real wd_max_mass = static_cast<Real>(8.0);    // [Msun]
  Real snia_min_mass = static_cast<Real>(3.0);  // [Msun]
  Real snia_max_mass = static_cast<Real>(8.0);  // [Msun]
  Real snia_fraction =
      static_cast<Real>(0.043);  // Hubble-time integrated SNIa fraction per WD progenitor
  Real dtd_slope = static_cast<Real>(1.20);  // Maoz et al. (2012) power-law DTD beta (> 0)
  Real wd_fixed_lifetime_myr =
      static_cast<Real>(-1.0);  // [Myr]; > 0 forces deterministic WD delay for tests
  Real snii_mass_cutoff = static_cast<Real>(8.0);            // [Msun]
  Real direct_collapse_threshold = static_cast<Real>(25.0);  // [Msun]
  Real supernova_energy = static_cast<Real>(
      1.0);  // [10^51 erg] if > 0; < 0 uses StarEnergyToThermalFeedback * M_ej * c^2
  Real type2_lower_mass = static_cast<Real>(11.0);  // Pop III CCSN min mass [Msun]
  Real type2_upper_mass = static_cast<Real>(40.0);  // Pop III CCSN max mass [Msun]
  Real pisn_lower_mass = static_cast<Real>(140.0);  // Pop III PISN min mass [Msun]
  Real pisn_upper_mass = static_cast<Real>(260.0);  // Pop III PISN max mass [Msun]
  Real pop3_pisn_energy =
      static_cast<Real>(-1.0);  // [10^51 erg] if > 0; < 0 uses Heger & Woosley formula

  int stellar_winds = 1;
  Real stellar_wind_velocity_kms =
      static_cast<Real>(-1.0);  // [km/s]; < 0 uses Leitherer et al. (1992)
  Real max_stellar_wind_velocity_kms = static_cast<Real>(3000.0);  // [km/s]
  Real agb_wind_velocity_kms = static_cast<Real>(20.0);            // [km/s]
  Real feedback_radius_pc = static_cast<Real>(-1.0);  // [pc]; <= 0 uses feedback_stencil_size * dx
  Real feedback_stencil_size = static_cast<Real>(3.0);  // [cells]
  int feedback_overlap_sample = 16;
  int feedback_mode = 0;                                    // IndividualStarFeedbackKinematics
  Real feedback_kinetic_fraction = static_cast<Real>(0.0);  // Used when feedback_mode == 2
  int print_sn_stats = 0;
  Real temperature_limit = static_cast<Real>(-1.0);        // [K]; <= 0 disables mass-loading cap
  Real temperature_limit_factor = static_cast<Real>(2.0);  // Max per-step density multiplier (>= 1)

  // --- Yields & Abundances ---
  int surface_abundances = 0;
  int limongi_abundances = 0;
  int extrapolate_yields = 1;  // Default 1: smoothly bridges [6, 13] Msun FRUITY-LC18 mass gap
  int output_chemical_tags = 1;
  Real rprocess_min_mass = static_cast<Real>(24.37);  // [Msun]
  Real rprocess_max_mass = static_cast<Real>(25.00);  // [Msun]
  Real rprocess_mass = static_cast<Real>(1.0);  // [Msun] tracer yield injected per r-process SN
  std::string table_directory = "input";
  std::string stellar_yields_filename = "IndividualStarYields.h5";

  // --- Multi-Band Radiation & FUV Photoelectric Heating ---
  Real radiation_min_mass = static_cast<Real>(8.0);           // [Msun]
  Real ot_radiation_mass = static_cast<Real>(8.0);            // [Msun]
  Real ionizing_radiation_min_mass = static_cast<Real>(8.0);  // [Msun]
  int blackbody_only = 0;
  Real bb_q0_factors[2] = {static_cast<Real>(0.13422), static_cast<Real>(2.91754)};
  Real bb_q1_factors[2] = {static_cast<Real>(6.63647e-3), static_cast<Real>(5.10396)};
  Real bb_q2_factors[2] = {static_cast<Real>(2.87337e-5), static_cast<Real>(3.68749e-2)};
  Real bb_ir_factors[2] = {static_cast<Real>(2.32886), static_cast<Real>(2.38800)};
  Real bb_fuv_factors[2] = {static_cast<Real>(3.94039), static_cast<Real>(2.68280)};
  Real bb_lw_factors[2] = {static_cast<Real>(6.10441), static_cast<Real>(2.78500)};
  int lw_radiation = 0;
  int fuv_heating = 0;
  int ir_radiation = 0;
  Real fuv_temperature_cutoff = static_cast<Real>(2.0e4);  // [K]
  int pop3_radiation_model = 0;  // 0 = Schaerer (2002), 1 = Heger & Woosley (2010)
  int use_fuv_background = 1;    // Haardt & Madau (2012) redshift FUV floor
  int pe_dust_model = 1;         // 0 = linear Z, 1 = Remy-Ruyer+14 + Wolfire+03 + shielding
  Real pe_dust_efficiency =
      static_cast<Real>(0.0);  // <= 0 uses Wolfire et al. (2003); > 0 fixed epsilon
  int rt_optically_thin_fuv = TRUE;
  int rt_optically_thin_ir = TRUE;

  // --- AMR Must-Refine Flagging ---
  int refine_to_level = -1;    // < 0 -> MustRefineParticlesRefineToLevel
  int refine_buffer_size = 4;  // [cells] half-width
  Real refine_to_physical_radius_pc = static_cast<Real>(-1.0);  // [pc]
  Real refine_time_myr = static_cast<Real>(0.1);  // [Myr] pre-SN refinement lead window
  int refine_for_radiation = 0;
  Real max_refinement_physical_scale_pc = static_cast<Real>(-1.0);  // [pc]

  void reset_defaults() { *this = IndividualStarParams{}; }

  std::uint64_t effective_imf_seed() const noexcept {
    return (imf_seed != INT_UNDEFINED && imf_seed >= 0) ? static_cast<std::uint64_t>(imf_seed)
                                                        : 0x20260401A5EED123ULL;
  }
};

IndividualStarParams &GlobalIndividualStarParams() noexcept;

void ResetIndividualStarParamsDefaults() noexcept;
int ReadIndividualStarParam(const char *line,
                            IndividualStarParams &p = GlobalIndividualStarParams());
void FinalizeIndividualStarParams(IndividualStarParams &p = GlobalIndividualStarParams());
void WriteIndividualStarParams(std::FILE *fptr,
                               const IndividualStarParams &p = GlobalIndividualStarParams());

// Single-source startup/restart particle-attribute sizing & compatibility check across all star
// creation/feedback methods (replaces duplicated bumps in ReadParameterFile, InitializeNew,
// ReadAllData, Group_ReadAllData, and per-grid mutations in Grid_StarParticleHandler).
void EnsureParticleAttributeCountForStarMethods(bool set_default_when_unset,
                                                int *out_added_attributes_flag = nullptr);

}  // namespace enzo::star

#endif  // ENZO_STAR_INDIVIDUAL_STAR_PARAMS_H_
