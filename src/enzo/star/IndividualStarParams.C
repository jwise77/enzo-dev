/***********************************************************************
/
/  VALIDATED SINGLE-POINT INDIVIDUAL-STAR & FUV PARAMETER CONFIGURATION
/
************************************************************************/

#include "star/IndividualStarParams.h"

#include <cstdio>

#include "EnzoFormat.h"
#include "EnzoParamIO.h"
#include "ErrorExceptions.h"
#include "typedefs.h"
#include "global_data.h"
#include "StarParticleData.h"

namespace enzo::star {

IndividualStarParams &GlobalIndividualStarParams() noexcept {
  static IndividualStarParams instance;
  return instance;
}

void ResetIndividualStarParamsDefaults() noexcept {
  GlobalIndividualStarParams().reset_defaults();
}

// Parses one parameter-file line into IndividualStarParams via EnzoParamIO helpers.
//
// Purpose & Pipeline Role:
//   Called by ReadParameterFile on each line of a simulation or restart parameter file. Returns
//   the count of matched keys so callers can detect recognized individual-star parameters.
//
// Parameter Groups:
//   Step 1: IMF sampling and star-formation thresholds (absorbs legacy IndividualStarIMFCalls).
//   Step 2: Stellar evolution cutoffs, winds, supernovae, and feedback deposition controls.
//   Step 3: Chemical yields, surface abundances, r-process window, and table directory paths.
//   Step 4: Multi-band radiation, blackbody factors, FUV/PE heating, and Transfer-off RT flags.
//   Step 5: AMR must-refine flagging radii, levels, and lifetimes around active stars.
//
// Ownership & Build Invariants:
//   Host-only. RadiativeTransferOpticallyThin{FUV,IR} are parsed here only with TRANSFER off;
//   when TRANSFER is enabled they belong exclusively to RadiativeTransferReadParameters.
int ReadIndividualStarParam(const char *line, IndividualStarParams &p) {
  int ret = 0;
  char buf[MAX_LINE_LENGTH] = {};

  // Step 1: IMF & Star Formation
  ret += enzo::read_param(line, "IndividualStarIMF", p.imf_type);
  ret += enzo::read_param(line, "IndividualStarIMFLowerMassCutoff", p.imf_lower_mass_cutoff);
  ret += enzo::read_param(line, "IndividualStarIMFUpperMassCutoff", p.imf_upper_mass_cutoff);
  ret += enzo::read_param(line, "IndividualStarIMFMassFloor", p.imf_mass_floor);
  ret += enzo::read_param(line, "IndividualStarIMFSeed", p.imf_seed);
  int legacy_imf_calls = 0;
  ret += enzo::read_param(line, "IndividualStarIMFCalls", legacy_imf_calls);
  ret += enzo::read_param(line, "IndividualStarSalpeterSlope", p.salpeter_slope);
  ret += enzo::read_param(line, "IndividualStarKroupaAlpha1", p.kroupa_alpha1);
  ret += enzo::read_param(line, "IndividualStarKroupaAlpha2", p.kroupa_alpha2);
  ret += enzo::read_param(line, "IndividualStarKroupaAlpha3", p.kroupa_alpha3);
  ret += enzo::read_param(line, "IndividualStarMassFraction", p.mass_fraction);
  ret += enzo::read_param(line, "IndividualStarSFGasMassThreshold", p.sf_gas_mass_threshold);
  ret += enzo::read_param(line, "IndividualStarTemperatureThreshold", p.temperature_threshold);
  ret += enzo::read_param(line, "IndividualStarSecondaryOverDensityThreshold",
                          p.secondary_overdensity_threshold);
  ret += enzo::read_param(line, "IndividualStarCheckVelocityDiv", p.check_velocity_div);
  ret += enzo::read_param(line, "IndividualStarCreationStencilSize", p.creation_stencil_size);
  ret += enzo::read_param(line, "IndividualStarVelocityDispersion", p.velocity_dispersion_kms);

  // Step 2: Stellar Evolution, Winds, & Supernovae
  ret += enzo::read_param(line, "IndividualStarAGBThreshold", p.agb_threshold);
  ret += enzo::read_param(line, "IndividualStarWDMinimumMass", p.wd_min_mass);
  ret += enzo::read_param(line, "IndividualStarWDMaximumMass", p.wd_max_mass);
  ret += enzo::read_param(line, "IndividualStarSNIaMinimumMass", p.snia_min_mass);
  ret += enzo::read_param(line, "IndividualStarSNIaMaximumMass", p.snia_max_mass);
  ret += enzo::read_param(line, "IndividualStarSNIaFraction", p.snia_fraction);
  ret += enzo::read_param(line, "IndividualStarDTDSlope", p.dtd_slope);
  ret += enzo::read_param(line, "IndividualStarWDFixedLifetime", p.wd_fixed_lifetime_myr);
  ret += enzo::read_param(line, "IndividualStarSNIIMassCutoff", p.snii_mass_cutoff);
  ret +=
      enzo::read_param(line, "IndividualStarDirectCollapseThreshold", p.direct_collapse_threshold);
  ret += enzo::read_param(line, "IndividualStarSupernovaEnergy", p.supernova_energy);
  ret += enzo::read_param(line, "TypeIILowerMass", p.type2_lower_mass);
  ret += enzo::read_param(line, "TypeIIUpperMass", p.type2_upper_mass);
  ret += enzo::read_param(line, "PISNLowerMass", p.pisn_lower_mass);
  ret += enzo::read_param(line, "PISNUpperMass", p.pisn_upper_mass);
  ret += enzo::read_param(line, "PopIIIPISNEnergy", p.pop3_pisn_energy);

  ret += enzo::read_param(line, "IndividualStarStellarWinds", p.stellar_winds);
  ret += enzo::read_param(line, "IndividualStarStellarWindVelocity", p.stellar_wind_velocity_kms);
  ret += enzo::read_param(line, "IndividualStarMaximumStellarWindVelocity",
                          p.max_stellar_wind_velocity_kms);
  ret += enzo::read_param(line, "IndividualStarAGBWindVelocity", p.agb_wind_velocity_kms);
  ret += enzo::read_param(line, "IndividualStarFeedbackRadius", p.feedback_radius_pc);
  ret += enzo::read_param(line, "IndividualStarFeedbackStencilSize", p.feedback_stencil_size);
  ret += enzo::read_param(line, "IndividualStarFeedbackOverlapSample", p.feedback_overlap_sample);
  ret += enzo::read_param(line, "IndividualStarFeedbackMode", p.feedback_mode);
  ret +=
      enzo::read_param(line, "IndividualStarFeedbackKineticFraction", p.feedback_kinetic_fraction);
  ret += enzo::read_param(line, "IndividualStarPrintSNStats", p.print_sn_stats);
  ret += enzo::read_param(line, "IndividualStarTemperatureLimit", p.temperature_limit);
  ret += enzo::read_param(line, "IndividualStarTemperatureLimitFactor", p.temperature_limit_factor);

  // Step 3: Yields & Abundances
  ret += enzo::read_param(line, "IndividualStarSurfaceAbundances", p.surface_abundances);
  ret += enzo::read_param(line, "LimongiAbundances", p.limongi_abundances);
  ret += enzo::read_param(line, "IndividualStarExtrapolateYields", p.extrapolate_yields);
  ret += enzo::read_param(line, "IndividualStarOutputChemicalTags", p.output_chemical_tags);
  int legacy_save_table_positions = 0;
  ret += enzo::read_param(line, "IndividualStarSaveTablePositions", legacy_save_table_positions);
  ret += enzo::read_param(line, "IndividualStarRProcessMinMass", p.rprocess_min_mass);
  ret += enzo::read_param(line, "IndividualStarRProcessMaxMass", p.rprocess_max_mass);
  ret += enzo::read_param(line, "IndividualStarRProcessMass", p.rprocess_mass);
  if (enzo::read_param_str(line, "IndividualStarTableDirectory", buf, sizeof(buf)) == 1) {
    p.table_directory = buf;
    ++ret;
  }
  if (enzo::read_param_str(line, "StellarYieldsFilename", buf, sizeof(buf)) == 1) {
    p.stellar_yields_filename = buf;
    ++ret;
  }

  // Step 4: Multi-Band Radiation & FUV Photoelectric Heating
  ret += enzo::read_param(line, "IndividualStarRadiationMinimumMass", p.radiation_min_mass);
  ret += enzo::read_param(line, "IndividualStarOTRadiationMass", p.ot_radiation_mass);
  ret += enzo::read_param(line, "IndividualStarIonizingRadiationMinimumMass",
                          p.ionizing_radiation_min_mass);
  ret += enzo::read_param(line, "IndividualStarBlackBodyOnly", p.blackbody_only);
  ret += enzo::read_param_array(line, "IndividualStarBlackBodyq0Factors", p.bb_q0_factors, 2);
  ret += enzo::read_param_array(line, "IndividualStarBlackBodyq1Factors", p.bb_q1_factors, 2);
  ret += enzo::read_param_array(line, "IndividualStarBlackBodyq2Factors", p.bb_q2_factors, 2);
  ret += enzo::read_param_array(line, "IndividualStarBlackBodyIRFactors", p.bb_ir_factors, 2);
  ret += enzo::read_param_array(line, "IndividualStarBlackBodyFUVFactors", p.bb_fuv_factors, 2);
  ret += enzo::read_param_array(line, "IndividualStarBlackBodyLWFactors", p.bb_lw_factors, 2);
  ret += enzo::read_param(line, "IndividualStarLWRadiation", p.lw_radiation);
  ret += enzo::read_param(line, "IndividualStarFUVHeating", p.fuv_heating);
  ret += enzo::read_param(line, "IndividualStarIRRadiation", p.ir_radiation);
  ret += enzo::read_param(line, "IndividualStarFUVTemperatureCutoff", p.fuv_temperature_cutoff);
  ret += enzo::read_param(line, "PopIIIRadiationModel", p.pop3_radiation_model);
  ret += enzo::read_param(line, "UseFUVBackground", p.use_fuv_background);
  ret += enzo::read_param(line, "PhotoelectricHeatingDustModel", p.pe_dust_model);
  ret += enzo::read_param(line, "PhotoelectricHeatingDustModelEfficiency", p.pe_dust_efficiency);
  // Note: RadiativeTransferOpticallyThinFUV and RadiativeTransferOpticallyThinIR are owned by
  // RadiativeTransferReadParameters / RadiativeTransferWriteParameters when TRANSFER is compiled;
  // parse them here ONLY in -DENZO_TRANSFER=OFF builds so parameter files never warn
  // or double-write.
#ifndef TRANSFER
  ret += enzo::read_param(line, "RadiativeTransferOpticallyThinFUV", p.rt_optically_thin_fuv);
  ret += enzo::read_param(line, "RadiativeTransferOpticallyThinIR", p.rt_optically_thin_ir);
#endif

  // Step 5: AMR Must-Refine Flagging
  ret += enzo::read_param(line, "IndividualStarRefineToLevel", p.refine_to_level);
  ret += enzo::read_param(line, "IndividualStarRefineBufferSize", p.refine_buffer_size);
  ret += enzo::read_param(line, "IndividualStarRefineToPhysicalRadius",
                          p.refine_to_physical_radius_pc);
  ret += enzo::read_param(line, "IndividualStarRefineTime", p.refine_time_myr);
  ret += enzo::read_param(line, "IndividualStarRefineForRadiation", p.refine_for_radiation);
  ret += enzo::read_param(line, "MaximumRefinementLevelPhysicalScale",
                          p.max_refinement_physical_scale_pc);
  return ret;
}

// Resolves unset sentinel defaults in p and validates physical ordering/bounds once at startup.
// Preserves p.refine_to_level == -1 as a runtime sentinel, rejects FUV/IR heating when built
// with -DENZO_TRANSFER=OFF, and checks IMF, stencil, WD/SNIa, feedback, and radiation enums via
// ENZO_FAIL / ENZO_VFAIL before entering the simulation loop.
void FinalizeIndividualStarParams(IndividualStarParams &p) {
  if (p.imf_mass_floor < static_cast<Real>(0)) {
    p.imf_mass_floor = p.imf_lower_mass_cutoff;
  }
  if (p.secondary_overdensity_threshold < static_cast<Real>(0)) {
    p.secondary_overdensity_threshold = StarMakerOverDensityThreshold;
  }
  // Keep p.refine_to_level == -1 as a true runtime sentinel so MustRefineParticlesRefineToLevel
  // is never shadowed by a default 0 or corrupted across restart parameter round-trips.
  if (MultiSpecies == 0 && !p.fuv_heating) {
    p.rt_optically_thin_ir = FALSE;
  }

  if (p.fuv_heating != 0) {
#ifndef TRANSFER
    ENZO_FAIL(
        "IndividualStarFUVHeating = 1 requires adaptive ray tracing / optically-thin radiation "
        "fields (-DENZO_TRANSFER=ON); no PeHeatingRate producer exists in -DENZO_TRANSFER=OFF "
        "builds.\n");
#endif
    if (!(p.fuv_temperature_cutoff > static_cast<Real>(0))) {
      ENZO_VFAIL("IndividualStarFUVTemperatureCutoff = {} must be > 0 K.\n",
                 p.fuv_temperature_cutoff);
    }
  }
#ifndef TRANSFER
  if (p.ir_radiation != 0) {
    ENZO_FAIL(
        "IndividualStarIRRadiation = 1 requires radiative-transfer / optically-thin radiation "
        "fields (-DENZO_TRANSFER=ON).\n");
  }
#endif

  // Validate invariants once at startup when individual-star formation/feedback or FUV is active.
  if (STARMAKE_METHOD(INDIVIDUAL_STAR) || STARFEED_METHOD(INDIVIDUAL_STAR)) {
    if (p.imf_type < 0 || p.imf_type > 2) {
      ENZO_VFAIL("IndividualStarIMF = {} is invalid (expected 0=Salpeter, 1=Chabrier, 2=Kroupa).\n",
                 p.imf_type);
    }
    if (!(p.imf_lower_mass_cutoff > static_cast<Real>(0)) ||
        !(p.imf_upper_mass_cutoff > p.imf_lower_mass_cutoff)) {
      ENZO_VFAIL(
          "Invalid IMF mass cutoffs: IndividualStarIMFLowerMassCutoff = {}, "
          "IndividualStarIMFUpperMassCutoff = {}.\n",
          p.imf_lower_mass_cutoff, p.imf_upper_mass_cutoff);
    }
    if (p.imf_mass_floor < p.imf_lower_mass_cutoff || p.imf_mass_floor > p.imf_upper_mass_cutoff) {
      ENZO_VFAIL("IndividualStarIMFMassFloor = {} must lie within [{}, {}] Msun.\n",
                 p.imf_mass_floor, p.imf_lower_mass_cutoff, p.imf_upper_mass_cutoff);
    }
    if (!(p.mass_fraction > static_cast<Real>(0)) || p.mass_fraction > static_cast<Real>(1.0)) {
      ENZO_VFAIL("IndividualStarMassFraction = {} must lie in (0, 1].\n", p.mass_fraction);
    }
    if (p.creation_stencil_size < 1) {
      ENZO_VFAIL("IndividualStarCreationStencilSize = {} must be >= 1.\n", p.creation_stencil_size);
    }
    // Validate WD/SNIa mass windows, SNIa fraction, and feedback mode/kinetic/radius bounds.
    if (p.wd_min_mass > p.wd_max_mass || p.snia_min_mass > p.snia_max_mass) {
      ENZO_VFAIL("Invalid WD/SNIa mass windows: WD=[{}, {}], SNIa=[{}, {}].\n", p.wd_min_mass,
                 p.wd_max_mass, p.snia_min_mass, p.snia_max_mass);
    }
    if (p.snia_fraction < static_cast<Real>(0) || p.snia_fraction > static_cast<Real>(1)) {
      ENZO_VFAIL("IndividualStarSNIaFraction = {} must lie in [0, 1].\n", p.snia_fraction);
    }
    if (p.feedback_mode < 0 || p.feedback_mode > 2) {
      ENZO_VFAIL("IndividualStarFeedbackMode = {} is invalid (expected 0, 1, or 2).\n",
                 p.feedback_mode);
    }
    if (p.feedback_kinetic_fraction < static_cast<Real>(0) ||
        p.feedback_kinetic_fraction > static_cast<Real>(1)) {
      ENZO_VFAIL("IndividualStarFeedbackKineticFraction = {} must lie in [0, 1].\n",
                 p.feedback_kinetic_fraction);
    }
    if (p.feedback_radius_pc <= static_cast<Real>(0) &&
        p.feedback_stencil_size <= static_cast<Real>(0)) {
      ENZO_FAIL(
          "Either IndividualStarFeedbackRadius (>0 pc) or IndividualStarFeedbackStencilSize "
          "(>0 cells) must be positive.\n");
    }
  }
  if (p.pop3_radiation_model != 0 && p.pop3_radiation_model != 1) {
    ENZO_VFAIL(
        "PopIIIRadiationModel = {} is invalid (expected 0=Schaerer02 or 1=HegerWoosley10).\n",
        p.pop3_radiation_model);
  }
  if (p.pe_dust_model != 0 && p.pe_dust_model != 1) {
    ENZO_VFAIL("PhotoelectricHeatingDustModel = {} is invalid (expected 0 or 1).\n",
               p.pe_dust_model);
  }
  if (p.temperature_limit > static_cast<Real>(0) &&
      !(p.temperature_limit_factor >= static_cast<Real>(1.0))) {
    ENZO_VFAIL(
        "IndividualStarTemperatureLimitFactor = {} must be >= 1.0 when "
        "IndividualStarTemperatureLimit = {} > 0.\n",
        p.temperature_limit_factor, p.temperature_limit);
  }
}

// Serializes IndividualStarParams to parameter/checkpoint file fptr via enzo::ParamSection.
// No-op when fptr is null; omits deprecated read-only aliases and writes optically thin FUV/IR
// keys only when TRANSFER is disabled (owned by RadiativeTransferWriteParameters otherwise).
void WriteIndividualStarParams(std::FILE *fptr, const IndividualStarParams &p) {
  if (fptr == nullptr) {
    return;
  }
  enzo::ParamSection sec(fptr, "Individual Stars & Photoelectric Heating");
  // IMF & Star Formation
  sec.write("IndividualStarIMF", p.imf_type);
  sec.write("IndividualStarIMFLowerMassCutoff", p.imf_lower_mass_cutoff);
  sec.write("IndividualStarIMFUpperMassCutoff", p.imf_upper_mass_cutoff);
  sec.write("IndividualStarIMFMassFloor", p.imf_mass_floor);
  sec.write("IndividualStarIMFSeed", p.imf_seed);
  sec.write("IndividualStarSalpeterSlope", p.salpeter_slope);
  sec.write("IndividualStarKroupaAlpha1", p.kroupa_alpha1);
  sec.write("IndividualStarKroupaAlpha2", p.kroupa_alpha2);
  sec.write("IndividualStarKroupaAlpha3", p.kroupa_alpha3);
  sec.write("IndividualStarMassFraction", p.mass_fraction);
  sec.write("IndividualStarSFGasMassThreshold", p.sf_gas_mass_threshold);
  sec.write("IndividualStarTemperatureThreshold", p.temperature_threshold);
  sec.write("IndividualStarSecondaryOverDensityThreshold", p.secondary_overdensity_threshold);
  sec.write("IndividualStarCheckVelocityDiv", p.check_velocity_div);
  sec.write("IndividualStarCreationStencilSize", p.creation_stencil_size);
  sec.write("IndividualStarVelocityDispersion", p.velocity_dispersion_kms);

  // Stellar Evolution, Winds, & Supernovae
  sec.write("IndividualStarAGBThreshold", p.agb_threshold);
  sec.write("IndividualStarWDMinimumMass", p.wd_min_mass);
  sec.write("IndividualStarWDMaximumMass", p.wd_max_mass);
  sec.write("IndividualStarSNIaMinimumMass", p.snia_min_mass);
  sec.write("IndividualStarSNIaMaximumMass", p.snia_max_mass);
  sec.write("IndividualStarSNIaFraction", p.snia_fraction);
  sec.write("IndividualStarDTDSlope", p.dtd_slope);
  sec.write("IndividualStarWDFixedLifetime", p.wd_fixed_lifetime_myr);
  sec.write("IndividualStarSNIIMassCutoff", p.snii_mass_cutoff);
  sec.write("IndividualStarDirectCollapseThreshold", p.direct_collapse_threshold);
  sec.write("IndividualStarSupernovaEnergy", p.supernova_energy);
  sec.write("TypeIILowerMass", p.type2_lower_mass);
  sec.write("TypeIIUpperMass", p.type2_upper_mass);
  sec.write("PISNLowerMass", p.pisn_lower_mass);
  sec.write("PISNUpperMass", p.pisn_upper_mass);
  sec.write("PopIIIPISNEnergy", p.pop3_pisn_energy);

  sec.write("IndividualStarStellarWinds", p.stellar_winds);
  sec.write("IndividualStarStellarWindVelocity", p.stellar_wind_velocity_kms);
  sec.write("IndividualStarMaximumStellarWindVelocity", p.max_stellar_wind_velocity_kms);
  sec.write("IndividualStarAGBWindVelocity", p.agb_wind_velocity_kms);
  sec.write("IndividualStarFeedbackRadius", p.feedback_radius_pc);
  sec.write("IndividualStarFeedbackStencilSize", p.feedback_stencil_size);
  sec.write("IndividualStarFeedbackOverlapSample", p.feedback_overlap_sample);
  sec.write("IndividualStarFeedbackMode", p.feedback_mode);
  sec.write("IndividualStarFeedbackKineticFraction", p.feedback_kinetic_fraction);
  sec.write("IndividualStarPrintSNStats", p.print_sn_stats);
  sec.write("IndividualStarTemperatureLimit", p.temperature_limit);
  sec.write("IndividualStarTemperatureLimitFactor", p.temperature_limit_factor);

  // Yields, Abundances, & Table Paths
  sec.write("IndividualStarSurfaceAbundances", p.surface_abundances);
  sec.write("LimongiAbundances", p.limongi_abundances);
  sec.write("IndividualStarExtrapolateYields", p.extrapolate_yields);
  sec.write("IndividualStarOutputChemicalTags", p.output_chemical_tags);
  sec.write("IndividualStarRProcessMinMass", p.rprocess_min_mass);
  sec.write("IndividualStarRProcessMaxMass", p.rprocess_max_mass);
  sec.write("IndividualStarRProcessMass", p.rprocess_mass);
  sec.write("IndividualStarTableDirectory", p.table_directory.c_str());
  sec.write("StellarYieldsFilename", p.stellar_yields_filename.c_str());

  // Multi-Band Radiation & FUV Photoelectric Heating (RT flags written when TRANSFER is off)
  sec.write("IndividualStarRadiationMinimumMass", p.radiation_min_mass);
  sec.write("IndividualStarOTRadiationMass", p.ot_radiation_mass);
  sec.write("IndividualStarIonizingRadiationMinimumMass", p.ionizing_radiation_min_mass);
  sec.write("IndividualStarBlackBodyOnly", p.blackbody_only);
  sec.write_array("IndividualStarBlackBodyq0Factors", p.bb_q0_factors, 2);
  sec.write_array("IndividualStarBlackBodyq1Factors", p.bb_q1_factors, 2);
  sec.write_array("IndividualStarBlackBodyq2Factors", p.bb_q2_factors, 2);
  sec.write_array("IndividualStarBlackBodyIRFactors", p.bb_ir_factors, 2);
  sec.write_array("IndividualStarBlackBodyFUVFactors", p.bb_fuv_factors, 2);
  sec.write_array("IndividualStarBlackBodyLWFactors", p.bb_lw_factors, 2);
  sec.write("IndividualStarLWRadiation", p.lw_radiation);
  sec.write("IndividualStarFUVHeating", p.fuv_heating);
  sec.write("IndividualStarIRRadiation", p.ir_radiation);
  sec.write("IndividualStarFUVTemperatureCutoff", p.fuv_temperature_cutoff);
  sec.write("PopIIIRadiationModel", p.pop3_radiation_model);
  sec.write("UseFUVBackground", p.use_fuv_background);
  sec.write("PhotoelectricHeatingDustModel", p.pe_dust_model);
  sec.write("PhotoelectricHeatingDustModelEfficiency", p.pe_dust_efficiency);
#ifndef TRANSFER
  sec.write("RadiativeTransferOpticallyThinFUV", p.rt_optically_thin_fuv);
  sec.write("RadiativeTransferOpticallyThinIR", p.rt_optically_thin_ir);
#endif

  // AMR Must-Refine Flagging
  sec.write("IndividualStarRefineToLevel", p.refine_to_level);
  sec.write("IndividualStarRefineBufferSize", p.refine_buffer_size);
  sec.write("IndividualStarRefineToPhysicalRadius", p.refine_to_physical_radius_pc);
  sec.write("IndividualStarRefineTime", p.refine_time_myr);
  sec.write("IndividualStarRefineForRadiation", p.refine_for_radiation);
  sec.write("MaximumRefinementLevelPhysicalScale", p.max_refinement_physical_scale_pc);
}

// Validates star-method compatibility and ensures sufficient NumberOfParticleAttributes slots.
// Rejects combining INDIVIDUAL_STAR with legacy StarMakerTypeIaSNe (both claim attribute 3).
// When set_default_when_unset is true, initializes unset/zero counts for active star methods
// and optionally sets *out_added_attributes_flag = TRUE; enforces >= 4 slots for
// INDIVIDUAL_STAR.
void EnsureParticleAttributeCountForStarMethods(bool set_default_when_unset,
                                                int *out_added_attributes_flag) {
  const bool uses_indiv =
      (STARMAKE_METHOD(INDIVIDUAL_STAR) != 0) || (STARFEED_METHOD(INDIVIDUAL_STAR) != 0);
  if (uses_indiv && StarMakerTypeIaSNe != 0) {
    ENZO_FAIL(
        "INDIVIDUAL_STAR cannot be combined with legacy StarMakerTypeIaSNe (both store metadata "
        "in ParticleAttribute[3]); use IndividualStarSNIaModel instead.\n");
  }
  if (NumberOfParticleAttributes == INT_UNDEFINED || NumberOfParticleAttributes == 0) {
    if (!set_default_when_unset) {
      return;
    }
    if (StarParticleCreation || StarParticleFeedback) {
      NumberOfParticleAttributes = 3;
      if (StarMakerTypeIaSNe) {
        NumberOfParticleAttributes++;
      }
      if (StarMakerTypeIISNeMetalField) {
        NumberOfParticleAttributes++;
      }
      if (uses_indiv && NumberOfParticleAttributes < 4) {
        NumberOfParticleAttributes = 4;
      }
      if (out_added_attributes_flag != nullptr) {
        *out_added_attributes_flag = TRUE;
      }
    } else {
      NumberOfParticleAttributes = 0;
    }
  } else if (uses_indiv && NumberOfParticleAttributes < 4) {
    NumberOfParticleAttributes = 4;
  }
}

}  // namespace enzo::star
