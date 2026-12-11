/***********************************************************************
/
/  MULTI-SPECIES RATE DATA (see solve_rate.src)
/
***********************************************************************/

struct RateDataType
{
  Eint NumberOfTemperatureBins;   
  Eint CaseBRecombination;
  Real TemperatureStart;        // range of temperature in K
  Real TemperatureEnd;

  /* 6 species rates */

  Real *k1;
  Real *k2;
  Real *k3;
  Real *k4;
  Real *k5;
  Real *k6;

  /* 9 species rates (including H2) */

  Real *k7;
  Real *k8;
  Real *k9;
  Real *k10;
  Real *k11;
  Real *k12;
  Real *k13;
  Real *k14;
  Real *k15;
  Real *k16;
  Real *k17;
  Real *k18;
  Real *k19;
  Real *k20;  /* currently not used */
  Real *k21;  /* currently not used */
  Real *k22;  /* 3-body H2 formation */
  Real *k23;  /* H2-H2 dissociation */

  Real *k13dd;  /* density dependent version of k13 (collisional H2
                    dissociation); actually 7 functions instead of 1. */

  /* Radiative rates for 6-species (for external field). */

  Real k24;
  Real k25;
  Real k26;

  /* Radiative rates for 9-species (for external field). */

  Real k27;
  Real k28;
  Real k29;
  Real k30;
  Real k31;

  /* 12 species rates (with Deuterium). */

  Real *k50;
  Real *k51;
  Real *k52;
  Real *k53;
  Real *k54;
  Real *k55;
  Real *k56;

  /* H2 formation on dust. */

  Eint NumberOfDustTemperatureBins;   
  Real DustTemperatureStart;        // range of temperature in K
  Real DustTemperatureEnd;
  Real *h2dust;                     // function of Tgas and Tdust

  /* Chemical heating from H2 formation. */
  /* numerator and denominator of Eq 23 of Omukai ea. 2000. */
  Real *n_cr_n;
  Real *n_cr_d1;
  Real *n_cr_d2;



  /* Haardt and Madau 2012 photorates */
  Eint HM12NumberOfRedshiftBins;
  Real HM12RedshiftLo;        
  Real HM12RedshiftHi;

  Real *HM12Redshifts; 

  /* hydrogen / helium photo-ionization rates (functions of z) */
  Real *HM12GH1;
  Real *HM12GHe1;
  Real *HM12GHe2;

  /* hydrogen / helium photo-heating rates (functions of z) */
  Real *HM12GhH1;
  Real *HM12GhHe1;
  Real *HM12GhHe2;

  /* Compton heating rate */
  Real *HM12Compton;


};
