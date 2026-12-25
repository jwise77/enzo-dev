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

int CosmologyWriteParameters(FILE *fptr, FLOAT StopTime, FLOAT CurrentTime) {
  FLOAT a, dadt, CurrentRedshift;
  /* Compute the current redshift (for information only). */

  CosmologyComputeExpansionFactor(CurrentTime, &a, &dadt);
  CurrentRedshift = (1 + InitialRedshift) / a - 1;

  /* write output to file */

  enzo::ParamSection sec(fptr, "Cosmology");

  for (int i = 0; i < MAX_NUMBER_OF_OUTPUT_REDSHIFTS; i++)
    if (CosmologyOutputRedshift[i] != -1) {
      sec.write_indexed_full("CosmologyOutputRedshift", i, CosmologyOutputRedshift[i]);
      if (CosmologyOutputRedshiftName[i] != NULL)
        sec.write_indexed("CosmologyOutputRedshiftName", i, CosmologyOutputRedshiftName[i]);
    }

  sec.write("CosmologyHubbleConstantNow", HubbleConstantNow);
  sec.write("CosmologyOmegaMatterNow", OmegaMatterNow);
  sec.write("CosmologyOmegaDarkMatterNow", OmegaDarkMatterNow);
  sec.write("CosmologyOmegaLambdaNow", OmegaLambdaNow);
  sec.write("CosmologyOmegaRadiationNow", OmegaRadiationNow);
  sec.write("CosmologyComovingBoxSize", ComovingBoxSize);
  sec.write("CosmologyMaxExpansionRate", MaxExpansionRate);
  sec.write_full("CosmologyInitialRedshift", InitialRedshift);
  sec.write_full("CosmologyFinalRedshift", FinalRedshift);
  sec.write("CosmologyTableNumberOfBins", CosmologyTableNumberOfBins);
  sec.write_full("CosmologyTableLogaInitial", CosmologyTableLogaInitial);
  sec.write_full("CosmologyTableLogaFinal", CosmologyTableLogaFinal);
  sec.write_full("CosmologyCurrentRedshift", CurrentRedshift);

  return SUCCESS;
}
