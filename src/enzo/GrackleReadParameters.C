/***********************************************************************
/
/  READS GRACKLE PARAMETERS FROM INPUT FILE
/
/  written by: Andrew Emerick
/  date:       December, 2019
/  modified1:
/
/  PURPOSE:
/
/  NOTE: Handles reading of Grackle-specific parameters and mapping
/        shared parameters between Enzo and Grackle. Any new Grackle parameters
/        should be read in here.
/
************************************************************************/

#include "preincludes.h"
#include <string.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "GrackleSupport.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "CosmologyParameters.h"
#include "star/IndividualStarParams.h"

// Rewinds parameter stream fptr and scans for use_grackle; if compiled with USE_GRACKLE and
// enabled, initializes Grackle's chemistry_data defaults via set_default_chemistry_parameters
// and copies them into Enzo globals (Gamma, MultiSpecies, CoolData.*, RateData.*, etc.) so
// Grackle defaults override SetDefaultGlobalValues. Fails if use_grackle == TRUE in a build
// without USE_GRACKLE. Host-only; returns SUCCESS on completion.
int GrackleSetDefaultParameters(FILE *fptr) {
  // Check if Grackle is being used. If so, copy over Grackle's
  // default parameters to their Enzo equivalents

  char line[MAX_LINE_LENGTH];

  /* First, check if Grackle is actually being used in this problem */
  rewind(fptr);
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    enzo::read_param(line, "use_grackle", use_grackle);
  }

#ifndef USE_GRACKLE
  if (use_grackle == TRUE) {
    ENZO_FAIL(
        "Error: Enzo must be compiled with 'make grackle-yes' to run with use_grackle = 1.\n");
  }
#else

  // Construct the Grackle chemistry data structure
  //
  chemistry_data *my_chemistry;
  my_chemistry = new chemistry_data;
  if (set_default_chemistry_parameters(my_chemistry) == FAIL) {
    ENZO_FAIL("Error in grackle: set_default_chemistry_parameters\n");
  }

  grackle_data->use_grackle = use_grackle;

  /* If we are actually using Grackle, overwrite Enzo's default parameters with
     the Grackle quivalents. This overrides what is set in SetDefaultGlobalValues */
  if (use_grackle) {
    // Map Grackle defaults to corresponding Enzo parameters
    Gamma = (Real)grackle_data->Gamma;
    MultiSpecies = (int)grackle_data->primordial_chemistry;
    MetalCooling = (int)grackle_data->metal_cooling;
    H2FormationOnDust = (int)grackle_data->h2_on_dust;
    CloudyCoolingData.CMBTemperatureFloor = (int)grackle_data->cmb_temperature_floor;
    ThreeBodyRate = (int)grackle_data->three_body_rate;
    CIECooling = (int)grackle_data->cie_cooling;
    H2OpticalDepthApproximation = (int)grackle_data->h2_optical_depth_approximation;
    PhotoelectricHeating =
        enzo::max((int)grackle_data->photoelectric_heating, 0);  // Grackle default is < 0
    PhotoelectricHeatingRate = (Real)grackle_data->photoelectric_heating_rate;
    CoolData.NumberOfTemperatureBins = (int)grackle_data->NumberOfTemperatureBins;
    RateData.CaseBRecombination = (int)grackle_data->CaseBRecombination;
    CoolData.TemperatureStart = (Real)grackle_data->TemperatureStart;
    CoolData.TemperatureEnd = (Real)grackle_data->TemperatureEnd;
    RateData.NumberOfDustTemperatureBins = (int)grackle_data->NumberOfDustTemperatureBins;
    RateData.DustTemperatureStart = (Real)grackle_data->DustTemperatureStart;
    RateData.DustTemperatureEnd = (Real)grackle_data->DustTemperatureEnd;
    CoolData.HydrogenFractionByMass = (Real)grackle_data->HydrogenFractionByMass;
    CoolData.DeuteriumToHydrogenRatio = (Real)grackle_data->DeuteriumToHydrogenRatio;
    CoolData.SolarMetalFractionByMass = (Real)grackle_data->SolarMetalFractionByMass;
  }  // end use_grackle

#endif  // end USE_GRACKLE

  return SUCCESS;
}

// Reads Grackle-specific parameters without Enzo equivalents from stream fptr, mirrors
// parsed Enzo globals into grackle_data, initializes Grackle chemistry tables with units at
// InitTime, verifies header/library gr_float ABI consistency, and syncs post-init values
// back to Enzo.
//
// Parameter and unit conventions:
//   - Constructs code_units from GetUnits at InitTime (setting a_units = 1 / (1 + z_init)
//     and expansion factor a_value when ComovingCoordinates != 0).
//   - After initialize_chemistry_data completes, restores CoolData.HydrogenFractionByMass
//     from grackle_data and clamps UVbackground_redshift_off/drop to FinalRedshift.
//
// Algorithm steps:
//   Step 1: Early-return if use_grackle == FALSE; otherwise rewind fptr and parse Grackle-
//           only keys (including optional grackle_max_iterations when the struct has it).
//   Step 2: Map Enzo globals into grackle_data and reject unimplemented options
//           (photoelectric_heating == 2, use_isrf_field, use_dust_density_field).
//   Step 3: Build code_units at InitTime and call initialize_chemistry_data(&grackle_units).
//   Step 4: Run VerifyPrecisionConsistency, copy HydrogenFractionByMass back to CoolData,
//           and clamp UV background shutoff redshifts to FinalRedshift.
//
// MPI / OpenMP / GPU invariants:
//   - Host-only startup/restart routine; VerifyPrecisionConsistency prints mismatch
//     warnings from ROOT_PROCESSOR only. Heap buffers allocated for grackle_data_file stay
//     owned by grackle_data for the lifetime of the run.
int GrackleReadParameters(FILE *fptr, FLOAT InitTime) {
  /* Read Grackle specific parameters and copy over Enzo
     parameters to their Grackle equivalents. Concludes by
     setting up grackle_units */

  // Step 1: Skip Grackle setup if disabled; otherwise scan Grackle-only keys from fptr.
  if (use_grackle == FALSE) {
    return SUCCESS;
  }

  char *dummy = new char[MAX_LINE_LENGTH];
  dummy[0] = 0;

#ifdef USE_GRACKLE

  char line[MAX_LINE_LENGTH];
  int lw_background_model = 0;
  int explicit_h2_dust = -1;
  int removed_dust_param = 0;

  // Go back through parameter file to check for Grackle-specific
  // parameters that do not have Enzo equivalents
  rewind(fptr);
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    enzo::read_param(line, "with_radiative_cooling", grackle_data->with_radiative_cooling);
    enzo::read_param(line, "use_volumetric_heating_rate",
                     grackle_data->use_volumetric_heating_rate);
    enzo::read_param(line, "use_specific_heating_rate", grackle_data->use_specific_heating_rate);
    enzo::read_param(line, "self_shielding_method", grackle_data->self_shielding_method);
    enzo::read_param(line, "H2_self_shielding", grackle_data->H2_self_shielding);

    if (enzo::read_param_str(line, "grackle_data_file", dummy, MAX_LINE_LENGTH) == 1) {
      grackle_data->grackle_data_file = dummy;
    }
    enzo::read_param(line, "UVbackground", grackle_data->UVbackground);
    enzo::read_param(line, "Compton_xray_heating", grackle_data->Compton_xray_heating);
    enzo::read_param(line, "LWbackground_model", lw_background_model);
    enzo::read_param(line, "LWbackground_intensity", grackle_data->LWbackground_intensity);
    enzo::read_param(line, "LWbackground_sawtooth_suppression",
                     grackle_data->LWbackground_sawtooth_suppression);
    enzo::read_param(line, "H2FormationOnDust", explicit_h2_dust);
    if (enzo::read_param(line, "GrackleDustAbundanceModel", removed_dust_param) == 1) {
      ENZO_FAIL("GrackleDustAbundanceModel was removed. Use dust_chemistry = 1 or 5.\n");
    }

    enzo::read_param(line, "local_dust_to_gas_ratio", grackle_data->local_dust_to_gas_ratio);

    enzo::read_param(line, "dust_chemistry", grackle_data->dust_chemistry);
    [&](auto *gd) {
      if constexpr (enzo::grackle::has_max_iterations_v<std::remove_pointer_t<decltype(gd)>>) {
        enzo::read_param(line, "grackle_max_iterations", gd->max_iterations);
      }
    }(grackle_data);

    /* Read ISRF and dust-density flags for AEOS coupling and validation. */
    enzo::read_param(line, "use_isrf_field", grackle_data->use_isrf_field);
    enzo::read_param(line, "use_dust_density_field", grackle_data->use_dust_density_field);

    /* If the dummy char space was used, then make another. */
    if (*dummy != 0) {
      dummy = new char[MAX_LINE_LENGTH];
      dummy[0] = 0;
    }
  }
  /* clean up */
  rewind(fptr);

  // Step 2: Map Enzo parameters (parsed in ReadParameterFile) to grackle_data and
  // validate dust chemistry and AEOS ISRF coupling.
  grackle_data->use_grackle = (std::int32_t)use_grackle;
  grackle_data->Gamma = (double)Gamma;
  grackle_data->primordial_chemistry = (std::int32_t)MultiSpecies;
  grackle_data->metal_cooling = (std::int32_t)MetalCooling;
  const int dust_model = static_cast<int>(grackle_data->dust_chemistry);
  if (dust_model != 0 && dust_model != 1 && dust_model != 5) {
    ENZO_FAIL("Supported dust_chemistry values are 0, 1 (standard), and 5 (Remy-Ruyer).\n");
  }
  if (explicit_h2_dust == 0 && dust_model > 0 && MultiSpecies > 1) {
    ENZO_FAIL("Explicit H2FormationOnDust=0 conflicts with dust_chemistry > 0.\n");
  }
  if (H2FormationOnDust < 0 || H2FormationOnDust > 2) {
    ENZO_FAIL("Unsupported H2FormationOnDust value.\n");
  }
  if (H2FormationOnDust == 2 && dust_model != 5) {
    ENZO_FAIL("Legacy H2FormationOnDust=2 requires dust_chemistry=5.\n");
  }
  if (lw_background_model != 0) {
    ENZO_FAIL("Only LWbackground_model=0 is supported.\n");
  }
  H2FormationOnDust = ((dust_model > 0 && MultiSpecies > 1) || H2FormationOnDust > 0) ? 1 : 0;
  grackle_data->h2_on_dust = static_cast<std::int32_t>(H2FormationOnDust);
  grackle_data->cmb_temperature_floor = (std::int32_t)CloudyCoolingData.CMBTemperatureFloor;
  grackle_data->three_body_rate = (std::int32_t)ThreeBodyRate;
  grackle_data->cie_cooling = (std::int32_t)CIECooling;
  grackle_data->h2_optical_depth_approximation = (std::int32_t)H2OpticalDepthApproximation;
  grackle_data->photoelectric_heating = (std::int32_t)PhotoelectricHeating;
  grackle_data->photoelectric_heating_rate = (double)PhotoelectricHeatingRate;
  grackle_data->NumberOfTemperatureBins = (std::int32_t)CoolData.NumberOfTemperatureBins;
  grackle_data->CaseBRecombination = (std::int32_t)RateData.CaseBRecombination;
  grackle_data->TemperatureStart = (double)CoolData.TemperatureStart;
  grackle_data->TemperatureEnd = (double)CoolData.TemperatureEnd;
  grackle_data->NumberOfDustTemperatureBins = (std::int32_t)RateData.NumberOfDustTemperatureBins;
  grackle_data->DustTemperatureStart = (double)RateData.DustTemperatureStart;
  grackle_data->DustTemperatureEnd = (double)RateData.DustTemperatureEnd;
  grackle_data->HydrogenFractionByMass = (double)CoolData.HydrogenFractionByMass;
  grackle_data->DeuteriumToHydrogenRatio = (double)CoolData.DeuteriumToHydrogenRatio;
  grackle_data->SolarMetalFractionByMass = (double)CoolData.SolarMetalFractionByMass;
  grackle_data->UVbackground_redshift_on = (double)CoolData.RadiationRedshiftOn;
  grackle_data->UVbackground_redshift_off = (double)CoolData.RadiationRedshiftOff;
  grackle_data->UVbackground_redshift_fullon = (double)CoolData.RadiationRedshiftFullOn;
  grackle_data->UVbackground_redshift_drop = (double)CoolData.RadiationRedshiftDropOff;
  grackle_data->use_radiative_transfer = (std::int32_t)RadiativeTransfer;
  // grackle_data->radiative_transfer_coupled_rate_solver set in RadiativeTransferReadParameters
  // grackle_data->radiative_transfer_hydrogen_only set in RadiativeTransferReadParameters

  // AEOS owns PE heating; couple Grackle grain charging and dust temperature to AEOS FUVRate.
  const auto &indiv_p = enzo::star::GlobalIndividualStarParams();
  if (indiv_p.fuv_heating != 0 && grackle_data->use_grackle) {
    if ((!RadiativeTransfer && indiv_p.rt_optically_thin_fuv == 0) || MultiSpecies < 1) {
      ENZO_FAIL("AEOS Grackle ISRF requires FUV transport and MultiSpecies >= 1.\n");
    }
    if (grackle_data->photoelectric_heating != 0) {
      ENZO_FAIL("AEOS external PE heating requires PhotoelectricHeating = 0.\n");
    }
    if (!grackle_data->use_volumetric_heating_rate) {
      ENZO_FAIL("AEOS external PE heating requires use_volumetric_heating_rate = 1.\n");
    }
    grackle_data->use_isrf_field = 1;
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      grackle_version gv = get_grackle_version();
      enzo::print(stdout,
                  "AEOS Grackle ISRF enabled: version={} branch={} rev={}, "
                  "dust_chemistry={}, use_isrf_field=1\n",
                  gv.version ? gv.version : "?", gv.branch ? gv.branch : "?",
                  gv.revision ? gv.revision : "?", dust_model);
    }
  } else if (grackle_data->use_isrf_field) {
    ENZO_FAIL("use_isrf_field requires IndividualStarFUVHeating = 1.\n");
  }
  if (grackle_data->photoelectric_heating == 2) {
    ENZO_FAIL("Photoelectric heating model 2 in Grackle is not implemented.\n");
  }

  if (grackle_data->use_dust_density_field) {
    ENZO_FAIL(
        "Supplying dust density (use_dust_density_field) to Grackle is not yet implemented.\n");
  }

  // Step 3: Initialize Grackle code_units at InitTime and chemistry/cooling tables.
  FLOAT a_value, dadt;
  a_value = 1.0;
  code_units grackle_units;
  grackle_units.a_units = 1.0;
  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1.0, TimeUnits = 1.0,
       VelocityUnits = 1.0;
  double MassUnits = 1.0;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               &MassUnits, InitTime) == FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }
  if (ComovingCoordinates) {
    if (CosmologyComputeExpansionFactor(InitTime, &a_value, &dadt) == FAIL) {
      ENZO_FAIL("Error in CosmologyComputeExpansionFactors.\n");
    }
    grackle_units.a_units = (double)(1.0 / (1.0 + InitialRedshift));
  }
  grackle_units.comoving_coordinates = (std::int32_t)ComovingCoordinates;
  grackle_units.density_units = (double)DensityUnits;
  grackle_units.length_units = (double)LengthUnits;
  grackle_units.time_units = (double)TimeUnits;
  grackle_units.velocity_units = (double)VelocityUnits;
  grackle_units.a_value = (double)a_value;

  // Initialize chemistry structure.
  if (initialize_chemistry_data(&grackle_units) == FAIL) {
    ENZO_FAIL("Error in Grackle initialize_chemistry_data.\n");
  }

  // Step 4: Verify header/library gr_float ABI parity and sync post-init fields to Enzo.
  enzo::grackle::VerifyPrecisionConsistency(&grackle_units, MyProcessorNumber == ROOT_PROCESSOR);

  /*
    Return this value to Enzo's storage as Grackle will change this value during
    initialization (see Grackle PR #200
    https://github.com/grackle-project/grackle/pull/200).
  */
  CoolData.HydrogenFractionByMass = (Real)grackle_data->HydrogenFractionByMass;

  // Need to set these after initialize_chemistry_data since
  // that function sets them automatically based on the tables.
  if (FinalRedshift < grackle_data->UVbackground_redshift_off) {
    grackle_data->UVbackground_redshift_off = FinalRedshift;
    grackle_data->UVbackground_redshift_drop = FinalRedshift;
  }

#endif  // end USE_GRACKLE

  delete[] dummy;

  return SUCCESS;
}
