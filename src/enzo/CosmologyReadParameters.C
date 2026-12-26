/***********************************************************************
/
/  READS COSMOLOGY PARAMETERS FROM INPUT FILE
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
#include <math.h>
#include <memory>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "CosmologyParameters.h"

int InitializeCosmologyTable();
int CosmologyComputeTimeFromRedshift(FLOAT Redshift, FLOAT *TimeCodeUnits);

// Initialize cosmology defaults, parse Cosmology* parameters from fptr, build the a(t) lookup
// table covering [InitialRedshift, FinalRedshift], and convert initial, stop, output, and
// time-action redshifts into Enzo code-unit times (setting *InitTime if zero). Executed on all
// MPI ranks; unrecognized-line warnings and missing-OmegaDM errors are gated on ROOT_PROCESSOR.
int CosmologyReadParameters(FILE *fptr, FLOAT *StopTime, FLOAT *InitTime) {
  int i, OutputNumber;
  FLOAT CurrentRedshift, logaInitial, logaFinal;
  char line[MAX_LINE_LENGTH];
  std::unique_ptr<char[]> dummy(new char[MAX_LINE_LENGTH]());

  /* Set defaults. */

  HubbleConstantNow = 0.701;
  OmegaMatterNow = 0.279;
  OmegaDarkMatterNow = FLOAT_UNDEFINED;
  OmegaLambdaNow = 0.721;
  OmegaRadiationNow = 0.0;
  ComovingBoxSize = 64;
  MaxExpansionRate = 0.01;
  InitialRedshift = 20;
  FinalRedshift = 0;
  CosmologyTableNumberOfBins = 1000;
  CosmologyTableLogt = NULL;
  CosmologyTableLoga = NULL;
  CosmologyTableLogaInitial = -6.0;
  CosmologyTableLogaFinal = 0.0;
  CosmologyTableLogtIndex = 0;

  for (i = 0; i < MAX_NUMBER_OF_OUTPUT_REDSHIFTS; i++) {
    CosmologyOutputRedshift[i] = -1;  // Never!!
    CosmologyOutputRedshiftName[i] = NULL;
  }

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    int ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "CosmologyHubbleConstantNow", HubbleConstantNow);
    ret += enzo::read_param(line, "CosmologyOmegaMatterNow", OmegaMatterNow);
    ret += enzo::read_param(line, "CosmologyOmegaDarkMatterNow", OmegaDarkMatterNow);
    ret += enzo::read_param(line, "CosmologyOmegaLambdaNow", OmegaLambdaNow);
    ret += enzo::read_param(line, "CosmologyOmegaRadiationNow", OmegaRadiationNow);
    ret += enzo::read_param(line, "CosmologyComovingBoxSize", ComovingBoxSize);
    ret += enzo::read_param(line, "CosmologyMaxExpansionRate", MaxExpansionRate);
    ret += enzo::read_param(line, "CosmologyInitialRedshift", InitialRedshift);
    ret += enzo::read_param(line, "CosmologyFinalRedshift", FinalRedshift);
    ret += enzo::read_param(line, "CosmologyCurrentRedshift", CurrentRedshift);
    ret += enzo::read_param(line, "CosmologyTableNumberOfBins", CosmologyTableNumberOfBins);
    ret += enzo::read_param(line, "CosmologyTableLogaInitial", CosmologyTableLogaInitial);
    ret += enzo::read_param(line, "CosmologyTableLogaFinal", CosmologyTableLogaFinal);

    ret += enzo::read_param_indexed(line, "CosmologyOutputRedshift", CosmologyOutputRedshift);
    if (enzo::read_param_indexed_str(line, "CosmologyOutputRedshiftName", OutputNumber, dummy.get(),
                                     MAX_LINE_LENGTH) == 1 &&
        OutputNumber >= 0 && OutputNumber < MAX_NUMBER_OF_OUTPUT_REDSHIFTS) {
      delete[] CosmologyOutputRedshiftName[OutputNumber];
      CosmologyOutputRedshiftName[OutputNumber] = dummy.release();
      dummy.reset(new char[MAX_LINE_LENGTH]());
      ret++;
    } else if (*dummy.get() != 0) {
      dummy[0] = '\0';
      ret++;
    }

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") != NULL && line[0] != '#' && strstr(line, "Cosmology") &&
        !strstr(line, "CosmologySimulation") && MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);
  }

  /* Calculate the table of a vs. t.
     Adjust table bounds if exceeded by the initial/final redshift. */

  logaInitial = log10(1. / (1. + InitialRedshift));
  logaFinal = log10(1. / (1. + FinalRedshift));
  CosmologyTableLogaInitial = enzo::min(CosmologyTableLogaInitial, logaInitial);
  CosmologyTableLogaFinal = enzo::max(CosmologyTableLogaFinal, logaFinal);

  if (InitializeCosmologyTable() == FAIL) {
    ENZO_FAIL("Error in InitializeCosmologyTable.\n");
  }

  if (MyProcessorNumber == ROOT_PROCESSOR && OmegaDarkMatterNow == FLOAT_UNDEFINED &&
      MustRefineParticlesCreateParticles > 0)
    ENZO_FAIL(
        "Must define CosmologyOmegaDarkMatterNow if using must-refine particles in a cosmology "
        "simulation.");

  /* Initialize by finding the time at the initial redshift. */

  if (CosmologyComputeTimeFromRedshift(InitialRedshift, &InitialTimeInCodeUnits) == FAIL) {
    ENZO_FAIL("Error in ComputeTimeFromRedshift.\n");
  }
  if (*InitTime == 0.0)
    *InitTime = InitialTimeInCodeUnits;

  /* Now find the time at the end of the simulation. */

  if (CosmologyComputeTimeFromRedshift(FinalRedshift, StopTime) == FAIL) {
    ENZO_FAIL("Error in ComputeTimeFromRedshift.\n");
  }

  /* Convert the output redshifts into time, for later convenience. */

  for (i = 0; i < MAX_NUMBER_OF_OUTPUT_REDSHIFTS; i++)
    if (CosmologyOutputRedshift[i] != -1)
      CosmologyComputeTimeFromRedshift(CosmologyOutputRedshift[i], &CosmologyOutputRedshiftTime[i]);

  /* Convert the time action redshift into time. */

  for (i = 0; i < MAX_TIME_ACTIONS; i++)
    if (TimeActionRedshift[i] != -1)

      CosmologyComputeTimeFromRedshift(TimeActionRedshift[i], &TimeActionTime[i]);

  return SUCCESS;
}
