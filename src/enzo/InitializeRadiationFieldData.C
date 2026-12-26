/***********************************************************************
/
/  INITIALIZE THE RADIATION FIELD
/
/  written by: Greg Bryan
/  date:       October, 1999
/  modified1:
/
/  PURPOSE:
/    For runs with a dynamic internal radiation field, initialize the data
/    (This applies only for RadiationFieldType = 10 or 11)
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

#include <string.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "CosmologyParameters.h"

/* function prototypes */

extern "C" void FORTRAN_NAME(chtable)(int *NFREQ, Real *FREQDEL, Real *SIGH, Real *SIGHE,
                                      Real *SIGHE2, Real *SPSTAR1, Real *SPSTAR2);

// Allocate and zero RadiationData lookup tables for dynamic internal radiation
// field runs (RadiationFieldType 10 or 11) and populate cross sections and
// base stellar/quasar spectra via Fortran `chtable`. Input `Time` (code time)
// seeds TimeFieldLastUpdated; frequency bins span 0.02 dex in log10(eV) and
// temperature bins span 0.02 dex from 10^3 K across MAX_DEPTH_OF_HIERARCHY
// levels. Host-only startup routine executed on each MPI rank; returns SUCCESS.
int InitializeRadiationFieldData(FLOAT Time) {
  int i, j, level;

  /* Set radiation data parameters. */
  /* These should really be read in. */

  int nfbins = 400, ntbins = 600;

  RadiationData.TimeFieldLastUpdated = Time;

  RadiationData.NumberOfFrequencyBins = nfbins;
  RadiationData.FrequencyBinWidth = 0.02;  // in log10(eV)

  RadiationData.NumberOfTemperatureBins = ntbins;
  RadiationData.TemperatureBinWidth = 0.02;   // in log10(K)
  RadiationData.TemperatureBinMinimum = 3.0;  // in log10(K)

  /* Allocate space. */

  RadiationData.HICrossSection = new Real[nfbins];
  RadiationData.HeICrossSection = new Real[nfbins];
  RadiationData.HeIICrossSection = new Real[nfbins];

  RadiationData.StellarSpectrum = new Real[nfbins];
  RadiationData.QuasarSpectrum = new Real[nfbins];

  for (i = 0; i < 4; i++) {
    RadiationData.Spectrum[i] = new Real[nfbins];
    RadiationData.Emissivity[i] = new Real[nfbins];
  }

  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    RadiationData.FreeFreeDensity[level] = new Real[ntbins];
    RadiationData.HIIFreeBoundDensity[level] = new Real[ntbins];
    RadiationData.HeIIFreeBoundDensity[level] = new Real[ntbins];
    RadiationData.HeIIIFreeBoundDensity[level] = new Real[ntbins];
  }

  /* Zero fields. */

  for (i = 0; i < 4; i++)
    for (j = 0; j < nfbins; j++) {
      RadiationData.Spectrum[i][j] = 0;
      RadiationData.Emissivity[i][j] = 0;
    }

  RadiationData.HIAveragePhotoionizationCrossSection = 0;
  RadiationData.HeIAveragePhotoionizationCrossSection = 0;
  RadiationData.HeIIAveragePhotoionizationCrossSection = 0;
  RadiationData.HIAveragePhotoHeatingCrossSection = 0;
  RadiationData.HeIAveragePhotoHeatingCrossSection = 0;
  RadiationData.HeIIAveragePhotoHeatingCrossSection = 0;

  RadiationData.IntegratedStarFormation = 0;

  RadiationData.ComptonXrayTemperature = 0;
  RadiationData.ComptonXrayEnergyDensity = 0;

  /* Call fortran routine to generate tables. */

  FORTRAN_NAME(chtable)(&RadiationData.NumberOfFrequencyBins, &RadiationData.FrequencyBinWidth,
                        RadiationData.HICrossSection, RadiationData.HeICrossSection,
                        RadiationData.HeIICrossSection, RadiationData.StellarSpectrum,
                        RadiationData.QuasarSpectrum);

  return SUCCESS;
}
