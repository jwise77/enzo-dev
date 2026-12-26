/***********************************************************************
/
/  READS POWER SPECTRUM PARAMETERS FROM INPUT FILE
/
/  written by: Greg Bryan
/  date:       April, 1995
/  modified1:  Robert Harkness
/  date:       November, 2003
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/

#include <string.h>
#include <stdio.h>

#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "PowerSpectrumParameters.h"

/* Initialize global power-spectrum defaults (PowerSpectrumParameters.h,
 * including kmin = 1e-3 Mpc^-1, kmax = 1e5 Mpc^-1, RandomSeed = -123456789,
 * and NULL filename/table pointers) and parse matching key-value pairs from
 * open stream fptr via enzo::read_param / read_param_str. Warns to stderr for
 * unrecognized non-comment lines containing "PowerSpectrum" and "=", validates
 * RandomSeed <= -1 (returning FAIL otherwise), and leaves fptr at EOF.
 * Serial; filename buffers allocated via new[] live until process exit. */
int ReadPowerSpectrumParameters(FILE *fptr) {
  int i;
  char line[MAX_LINE_LENGTH], *dummy = new char[MAX_LINE_LENGTH];
  dummy[0] = 0;

  // Set defaults

  sigma8 = 0.6;
  PrimordialIndex = 1.0;
  Gamma = 0.25;
  kcutoff = 0.0;
  RandomSeed = -123456789;
  kmin = 1.0e-3; /* in Mpc^-1 */
  kmax = 1.0e+5; /* in Mpc^-1 */
  NumberOfkPoints = 10000;
  PowerSpectrumType = 1;
  WDMPartMass = 1.0;
  WDMg_x = 1.5;

  for (i = 0; i < 2; i++)
    PSFileName[i] = NULL;

  for (i = 0; i < MAX_SPECIES; i++)
    PSLookUpTable[i] = NULL;

  Normalization = 1.0;
  GrowthFactor = 1.0;
  Redshift = 0.0;
  TophatRadius = 0.0;

  // Read input from file

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    int ret = 0;

    // Read parameters

    ret += enzo::read_param(line, "PowerSpectrumSigma8", sigma8);
    ret += enzo::read_param(line, "PowerSpectrumPrimordialIndex", PrimordialIndex);
    ret += enzo::read_param(line, "PowerSpectrumGamma", Gamma);
    ret += enzo::read_param(line, "PowerSpectrumRandomSeed", RandomSeed);
    ret += enzo::read_param(line, "PowerSpectrumkcutoff", kcutoff);
    ret += enzo::read_param(line, "PowerSpectrumkmin", kmin);
    ret += enzo::read_param(line, "PowerSpectrumkmax", kmax);
    ret += enzo::read_param(line, "PowerSpectrumNumberOfkPoints", NumberOfkPoints);
    ret += enzo::read_param(line, "PowerSpectrumType", PowerSpectrumType);
    ret += enzo::read_param(line, "PowerSpectrumWDMParticleMass", WDMPartMass);
    ret += enzo::read_param(line, "PowerSpectrumWDMDegreesOfFreedom", WDMg_x);

    if (enzo::read_param_str(line, "PowerSpectrumFileNameRedshiftZero", dummy, MAX_LINE_LENGTH) ==
        1)
      PSFileName[0] = dummy;

    if (enzo::read_param_str(line, "PowerSpectrumFileNameInitialRedshift", dummy,
                             MAX_LINE_LENGTH) == 1)
      PSFileName[1] = dummy;

    // If the dummy char space was used, then make another

    if (*dummy != 0) {
      dummy = new char[MAX_LINE_LENGTH];
      ret++;
    }

    // if the line is suspicious, issue a warning

    if (ret == 0 && strstr(line, "=") != NULL && line[0] != '#' && strstr(line, "PowerSpectrum"))
      enzo::print(stderr, "Warning: the following parameter line was not interpreted:\n{}\n", line);
  }

  // Error check

  if (RandomSeed > -1) {
    enzo::print(stderr, "RandomSeed must be a negative integer.\n");
    return FAIL;
  }

  return SUCCESS;
}
