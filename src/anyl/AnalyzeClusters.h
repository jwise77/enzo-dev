#ifndef ANALYZE_CLUSTERS_H_
#define ANALYZE_CLUSTERS_H_

/***********************************************************************
/  
/ MACRO DEFINITIONS AND PARAMETERS FOR ANALYSIS ROUTINES
/
************************************************************************/

#ifndef MAX_PROFILES
#define MAX_PROFILES 200  //############# I found it finally!!!
#endif

struct AnalyzeClusterParameters {
  /* Radial profile parameters (in Mpc). */

  FLOAT rinner;
  FLOAT router;
  Eint npoints;

  /* Virial overdensity parameter (times critical density). */

  Real virial_dens;

  /* Fraction of rvir within which the mean velocity should be computed. */

  Real MeanVelocityVirialFraction;

  /* The maximum temperature of "cold gas" in K.  If the second parameter
     is > 0, then the first is set to Tvir * fraction. */

  Real ColdTemperatureCutoff;
  Real ColdTemperatureCutoffVirialFraction;

  /* Normalization of the M-T-z relation (f_T in Bryan & Norman 1998). */

  Real VirialTemperatureNormalization;

  /* Lower cut-off used in computing dense gas and cold gas fractions,
     as well as L_dense (in solar masses/Mpc^3). */

  Real LowerDensityCutoff;

  /* Upper density cutoff used in computing L_dens (Msolar/Mpc^3). */

  Real UpperDensityCutoff;

  /* Boolean: if set to TRUE (1), then computes disk information. */

  Eint ComputeDiskInformation;

  /* Disk image size in pixels, and size of disk image in terms of the virial
     radius. */

  Eint DiskImageSize;
  Real DiskRadius;

  /* Lower and Upper energy cutoff in luminosity look-up table computation,
     in keV.  The last variable is the file name of the look-up table.
     (if NULL, then rho^2 * T is used instead). */

  Real XrayLowerCutoffkeV;
  Real XrayUpperCutoffkeV;
  char *XrayTableFileName;

  /* Flag indicating if the special clumping factor computation should be
     called. */

  Eint ComputeClumpingFactor;

  /* Any extra information to be placed in the AnalyzeCluster file */

  char *MetaData;

  /* For Vertical profile */

  Real DiskRadiusCutoff;
  Eint LinearProfileRadiusForVertical;

  /* For printing out global profile values (averaged gas surface densities 
     on the disk, averaged SFR surface densities on the disk, etc.) */

  Eint PrintGlobalProfileValues;
};

#endif  // ANALYZE_CLUSTERS_H_
