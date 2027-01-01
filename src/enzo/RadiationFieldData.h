/***********************************************************************
/
/  RADIATION FIELD DATA
/
***********************************************************************/

struct RadiationFieldDataType {
  FLOAT TimeFieldLastUpdated;
  int RadiationShield;

  /* Frequency dependant information (constant). */

  int NumberOfFrequencyBins;
  Real FrequencyBinWidth;  // in log10(eV)

  Real *HICrossSection;
  Real *HeICrossSection;
  Real *HeIICrossSection;

  Real *StellarSpectrum;
  Real *QuasarSpectrum;

  /* Frequency dependant information (current spectra)
      0 - Total, 1 - Gas only, 2 - stars only, 3 - Quasar only. */

  Real *Spectrum[4];
  Real *Emissivity[4];

  /* Temperature dependant information. */

  int NumberOfTemperatureBins;
  Real TemperatureBinWidth;
  Real TemperatureBinMinimum;

  Real *FreeFreeDensity[MAX_DEPTH_OF_HIERARCHY];
  Real *HIIFreeBoundDensity[MAX_DEPTH_OF_HIERARCHY];
  Real *HeIIFreeBoundDensity[MAX_DEPTH_OF_HIERARCHY];
  Real *HeIIIFreeBoundDensity[MAX_DEPTH_OF_HIERARCHY];

  /* global averages */

  Real HIMeanDensity[MAX_DEPTH_OF_HIERARCHY];
  Real HeIMeanDensity[MAX_DEPTH_OF_HIERARCHY];
  Real HeIIMeanDensity[MAX_DEPTH_OF_HIERARCHY];

  Real HIAveragePhotoionizationCrossSection;
  Real HeIAveragePhotoionizationCrossSection;
  Real HeIIAveragePhotoionizationCrossSection;
  Real HIAveragePhotoHeatingCrossSection;
  Real HeIAveragePhotoHeatingCrossSection;
  Real HeIIAveragePhotoHeatingCrossSection;

  Real ComptonXrayTemperature;
  Real ComptonXrayEnergyDensity;

  Real IntegratedStarFormation;

  /* tabulated LW background vs. redshift */
  const char *LymanWernerTableFile;
  int NumberOfLWRedshiftBins;
  Real *LymanWerner_J21;
  Real *LymanWerner_redshift;
};
