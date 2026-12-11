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
#include "typedefs.h"
#include "global_data.h"

/* function prototypes */

Eint GrackleWriteParameters(FILE *fptr) {
#ifndef USE_GRACKLE

  if (use_grackle == TRUE) {
    ENZO_FAIL("Error: Enzo must be compiled with 'make grackle-yes' to run with use_grackle = 1");
  }

#else

  enzo::print(fptr, "with_radiative_cooling      = {}\n", grackle_data->with_radiative_cooling);
  enzo::print(fptr, "use_volumetric_heating_rate = {}\n",
              grackle_data->use_volumetric_heating_rate);
  enzo::print(fptr, "use_specific_heating_rate   = {}\n", grackle_data->use_specific_heating_rate);
  enzo::print(fptr, "self_shielding_method       = {}\n", grackle_data->self_shielding_method);
  enzo::print(fptr, "H2_self_shielding           = {}\n", grackle_data->H2_self_shielding);
  enzo::print(fptr, "grackle_data_file           = {}\n", grackle_data->grackle_data_file);
  enzo::print(fptr, "UVbackground                = {}\n", grackle_data->UVbackground);
  enzo::print(fptr, "Compton_xray_heating        = {}\n", grackle_data->Compton_xray_heating);
  enzo::print(fptr, "LWbackground_intensity      = {:f}\n", grackle_data->LWbackground_intensity);
  enzo::print(fptr, "LWbackground_sawtooth_suppression = {}\n",
              grackle_data->LWbackground_sawtooth_suppression);
  enzo::print(fptr, "dust_chemistry              = {}\n", grackle_data->dust_chemistry);
  enzo::print(fptr, "local_dust_to_gas_ratio     = {:f}\n", grackle_data->local_dust_to_gas_ratio);
  enzo::print(fptr, "use_isrf_field              = {}\n", grackle_data->use_isrf_field);
  enzo::print(fptr, "use_dust_density_field      = {}\n", grackle_data->use_dust_density_field);

#endif

  return SUCCESS;
}
