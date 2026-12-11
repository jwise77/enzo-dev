/***********************************************************************
/
/  Cloudy Cooling Data
/
***********************************************************************/

#define CLOUDY_COOLING_MAX_DIMENSION 5

struct CloudyCoolingDataType
{

  // Use a CMB temperature floor.
  Eint CMBTemperatureFloor;

  // Flag to control whether or not to include heating from Cloudy.
  Eint IncludeCloudyHeating;

  // Factor to account for extra electrons from metals.
  /* 
     f = SUM { A_i * i }, for i = 3 to N.
     N = Atomic number of heaviest element in cooling model.
     For solar abundance patters and N = 30 (Zn), f = 9.153959e-3.
   */
  Real CloudyElectronFractionFactor;

  // Cooling grid file.
  const char *CloudyCoolingGridFile;

  // Rank of Cloudy dataset.
  Eint CloudyCoolingGridRank;

  // Dimension of Cloudy dataset.
  Eint *CloudyCoolingGridDimension;

  // Dataset parameter values.
  //  float *CloudyCoolingGridParameters[CLOUDY_COOLING_MAX_DIMENSION];
  Real **CloudyCoolingGridParameters;

  // Heating values
  Real *CloudyHeating;

  // Cooling values
  Real *CloudyCooling;

  // Length of 1D flattened Cloudy data
  Eint CloudyDataSize;
};
