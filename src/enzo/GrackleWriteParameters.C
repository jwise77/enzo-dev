/***********************************************************************
/
/  WRITES GRACKLE PARAMETERS FROM INPUT FILE
/
/  written by: Andrew Emerick
/  date:       April, 2020
/  modified1:
/
/  PURPOSE:
/
/  NOTE: Handles writing of Grackle-specific parameters to file
/
************************************************************************/

#include "preincludes.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"

/* function prototypes */

Eint GrackleWriteParameters(FILE *fptr) {
#ifndef USE_GRACKLE

  if (use_grackle == TRUE) {
    ENZO_FAIL("Error: Enzo must be compiled with 'make grackle-yes' to run with use_grackle = 1");
  }

#else

  if (grackle_data == NULL) {
    return SUCCESS;
  }

  enzo::write_param(fptr, "with_radiative_cooling", grackle_data->with_radiative_cooling);
  enzo::write_param(fptr, "use_volumetric_heating_rate", grackle_data->use_volumetric_heating_rate);
  enzo::write_param(fptr, "use_specific_heating_rate", grackle_data->use_specific_heating_rate);
  enzo::write_param(fptr, "self_shielding_method", grackle_data->self_shielding_method);
  enzo::write_param(fptr, "H2_self_shielding", grackle_data->H2_self_shielding);
  enzo::write_param_if_set(fptr, "grackle_data_file", grackle_data->grackle_data_file);
  enzo::write_param(fptr, "UVbackground", grackle_data->UVbackground);
  enzo::write_param(fptr, "Compton_xray_heating", grackle_data->Compton_xray_heating);
  enzo::write_param(fptr, "LWbackground_intensity", grackle_data->LWbackground_intensity);
  enzo::write_param(fptr, "LWbackground_sawtooth_suppression",
                    grackle_data->LWbackground_sawtooth_suppression);
  enzo::write_param(fptr, "dust_chemistry", grackle_data->dust_chemistry);
  enzo::write_param(fptr, "local_dust_to_gas_ratio", grackle_data->local_dust_to_gas_ratio);
  enzo::write_param(fptr, "use_isrf_field", grackle_data->use_isrf_field);
  enzo::write_param(fptr, "use_dust_density_field", grackle_data->use_dust_density_field);
  [&](auto *gd) {
    if constexpr (requires { gd->max_iterations; }) {
      enzo::write_param(fptr, "grackle_max_iterations", gd->max_iterations);
    }
  }(grackle_data);

#endif

  return SUCCESS;
}
