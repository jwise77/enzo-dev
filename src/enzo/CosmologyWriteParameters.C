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
#include "CosmologyParameters.h"

/* function prototypes */

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);

Eint CosmologyWriteParameters(FILE *fptr, FLOAT StopTime, FLOAT CurrentTime) {
  FLOAT a, dadt, CurrentRedshift;
  /* Compute the current redshift (for information only). */

  CosmologyComputeExpansionFactor(CurrentTime, &a, &dadt);
  CurrentRedshift = (1 + InitialRedshift) / a - 1;

  /* write output to file */

  for (Eint i = 0; i < MAX_NUMBER_OF_OUTPUT_REDSHIFTS; i++)
    if (CosmologyOutputRedshift[i] != -1) {
      enzo::print(fptr, "CosmologyOutputRedshift[{}] = {}\n", i,
                  enzo::full_prec(CosmologyOutputRedshift[i]));
      if (CosmologyOutputRedshiftName[i] != NULL)

        enzo::print(fptr, "CosmologyOutputRedshiftName[{}] = {}\n", i,
                    CosmologyOutputRedshiftName[i]);
    }

  enzo::print(fptr, "CosmologyHubbleConstantNow  = {:g}\n", HubbleConstantNow);
  enzo::print(fptr, "CosmologyOmegaMatterNow     = {:g}\n", OmegaMatterNow);
  enzo::print(fptr, "CosmologyOmegaDarkMatterNow = {:g}\n", OmegaDarkMatterNow);
  enzo::print(fptr, "CosmologyOmegaLambdaNow     = {:g}\n", OmegaLambdaNow);
  enzo::print(fptr, "CosmologyOmegaRadiationNow  = {:g}\n", OmegaRadiationNow);
  enzo::print(fptr, "CosmologyComovingBoxSize    = {:g}\n", ComovingBoxSize);
  enzo::print(fptr, "CosmologyMaxExpansionRate   = {:g}\n", MaxExpansionRate);
  enzo::print(fptr, "CosmologyInitialRedshift    = {}\n", enzo::full_prec(InitialRedshift));
  enzo::print(fptr, "CosmologyFinalRedshift      = {}\n", enzo::full_prec(FinalRedshift));
  enzo::print(fptr, "CosmologyTableNumberOfBins  = {}\n", CosmologyTableNumberOfBins);
  enzo::print(fptr, "CosmologyTableLogaInitial   = {}\n",
              enzo::full_prec(CosmologyTableLogaInitial));
  enzo::print(fptr, "CosmologyTableLogaFinal     = {}\n", enzo::full_prec(CosmologyTableLogaFinal));
  enzo::print(fptr, "CosmologyCurrentRedshift    = {}\n\n", enzo::full_prec(CurrentRedshift));

  return SUCCESS;
}
