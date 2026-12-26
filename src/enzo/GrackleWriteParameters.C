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
#include "GrackleSupport.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"

/* function prototypes */

int GrackleWriteParameters(FILE *fptr) {
#ifndef USE_GRACKLE

  if (use_grackle == TRUE) {
    ENZO_FAIL("Error: Enzo must be compiled with 'make grackle-yes' to run with use_grackle = 1");
  }

#else

  if (grackle_data == NULL || use_grackle == FALSE) {
    return SUCCESS;
  }

  enzo::ParamSection sec(fptr, "Grackle Chemistry & Cooling");
  sec.write("with_radiative_cooling", grackle_data->with_radiative_cooling);
  sec.write("use_volumetric_heating_rate", grackle_data->use_volumetric_heating_rate);
  sec.write("use_specific_heating_rate", grackle_data->use_specific_heating_rate);
  sec.write("self_shielding_method", grackle_data->self_shielding_method);
  sec.write("H2_self_shielding", grackle_data->H2_self_shielding);
  sec.write_if_set("grackle_data_file", grackle_data->grackle_data_file);
  sec.write("UVbackground", grackle_data->UVbackground);
  sec.write("Compton_xray_heating", grackle_data->Compton_xray_heating);
  sec.write("LWbackground_intensity", grackle_data->LWbackground_intensity);
  sec.write("LWbackground_sawtooth_suppression", grackle_data->LWbackground_sawtooth_suppression);
  sec.write("dust_chemistry", grackle_data->dust_chemistry);
  sec.write("local_dust_to_gas_ratio", grackle_data->local_dust_to_gas_ratio);
  sec.write("use_isrf_field", grackle_data->use_isrf_field);
  sec.write("use_dust_density_field", grackle_data->use_dust_density_field);
  [&](auto *gd) {
    if constexpr (enzo::grackle::has_max_iterations_v<std::remove_pointer_t<decltype(gd)> >) {
      sec.write("grackle_max_iterations", gd->max_iterations);
    }
  }(grackle_data);

#endif

  return SUCCESS;
}
