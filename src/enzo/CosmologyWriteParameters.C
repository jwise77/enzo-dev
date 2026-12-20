/***********************************************************************
/
/  WRITES COSMOLOGY PARAMETERS TO AN OUTPUT FILE
/
/  written by: Greg Bryan
/  date:       April, 1995
/  modified1:
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/

#include <string.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "CosmologyParameters.h"

/* function prototypes */

Eint CosmologyWriteParameters(FILE *fptr, FLOAT StopTime, FLOAT CurrentTime) {
  FLOAT a, dadt, CurrentRedshift;
  /* Compute the current redshift (for information only). */

  CosmologyComputeExpansionFactor(CurrentTime, &a, &dadt);
  CurrentRedshift = (1 + InitialRedshift) / a - 1;

  /* write output to file */

  for (Eint i = 0; i < MAX_NUMBER_OF_OUTPUT_REDSHIFTS; i++)
    if (CosmologyOutputRedshift[i] != -1) {
      enzo::write_param_indexed_full(fptr, "CosmologyOutputRedshift", i,
                                     CosmologyOutputRedshift[i]);
      if (CosmologyOutputRedshiftName[i] != NULL)
        enzo::write_param_indexed(fptr, "CosmologyOutputRedshiftName", i,
                                  CosmologyOutputRedshiftName[i]);
    }

  enzo::write_param(fptr, "CosmologyHubbleConstantNow", HubbleConstantNow);
  enzo::write_param(fptr, "CosmologyOmegaMatterNow", OmegaMatterNow);
  enzo::write_param(fptr, "CosmologyOmegaDarkMatterNow", OmegaDarkMatterNow);
  enzo::write_param(fptr, "CosmologyOmegaLambdaNow", OmegaLambdaNow);
  enzo::write_param(fptr, "CosmologyOmegaRadiationNow", OmegaRadiationNow);
  enzo::write_param(fptr, "CosmologyComovingBoxSize", ComovingBoxSize);
  enzo::write_param(fptr, "CosmologyMaxExpansionRate", MaxExpansionRate);
  enzo::write_param_full(fptr, "CosmologyInitialRedshift", InitialRedshift);
  enzo::write_param_full(fptr, "CosmologyFinalRedshift", FinalRedshift);
  enzo::write_param(fptr, "CosmologyTableNumberOfBins", CosmologyTableNumberOfBins);
  enzo::write_param_full(fptr, "CosmologyTableLogaInitial", CosmologyTableLogaInitial);
  enzo::write_param_full(fptr, "CosmologyTableLogaFinal", CosmologyTableLogaFinal);
  enzo::write_param_full(fptr, "CosmologyCurrentRedshift", CurrentRedshift);
  std::fputc('\n', fptr);

  return SUCCESS;
}
