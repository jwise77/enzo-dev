/***********************************************************************
/
/  MULTI-SPECIES COOLING DATA (see multi_cool.src)
/
***********************************************************************/

struct CoolDataType
{
  Eint NumberOfTemperatureBins;   
  Eint ih2co;                     // flag for H2 cooling (0-off/1-on)
  Eint ipiht;                     // flag for photoionization cooling
  Real TemperatureStart;        // range of temperature in K
  Real TemperatureEnd;

  /* Radiation parameters (should be put in own spot). */

  Real alpha0;
  Real f3;
  Real f0to3;
  Real RadiationRedshiftOn;
  Real RadiationRedshiftOff;
  Real RadiationRedshiftFullOn;
  Real RadiationRedshiftDropOff;
  Real HydrogenFractionByMass;
  Real DeuteriumToHydrogenRatio;
  Real SolarMetalFractionByMass;

  /* Equilibrium rates */

  Real *EquilibriumRate;

  /* 6 species rates */

  Real *ceHI;                   // collisional excitation rates
  Real *ceHeI;
  Real *ceHeII;
  Real *ciHI;                   // collisional ionization
  Real *ciHeI;
  Real *ciHeIS;
  Real *ciHeII;
  Real *reHII;                  // recombination
  Real *reHeII1;
  Real *reHeII2;
  Real *reHeIII;
  Real *brem;                   // free-free (Bremsstrahlung)
  Real comp;                    // Compton cooling
  Real comp_xray;               // X-ray compton heating coefficient
  Real temp_xray;               // X-ray compton heating temperature (K)
  Real gammah;                  // Photoelectric heating

  /* radiative rates (external field). */

  Real piHI;                    // photo-ionization cooling
  Real piHeI;                   //    (no temperature dependance)
  Real piHeII;

  /* 9 species rates (including H2) 
       The first five are for the Lepp & Shull rates.
       The next two are for the (better) Galli & Palla 1999 rates. 
       The selection is controlled by a flag in cool1d_multi.src. */

  Real *hyd01k;
  Real *h2k01;
  Real *vibh;
  Real *roth;
  Real *rotl;

  Real *GP99LowDensityLimit;
  Real *GP99HighDensityLimit;

  /* Revised H2 cooling rates from Glover & Abel 2008 */
  Real *GAHI;
  Real *GAH2;
  Real *GAHe;
  Real *GAHp;
  Real *GAel;

  /* 12 species rates (including HD) */

  Real *HDlte;
  Real *HDlow;
  Real *HDcool;

  /* CIE cooling */
  Real *cieco;

  /* Metal line cooling (tabulated by temperature and electron
     fraction) */

  Eint NumberOfElectronFracBins;
  Real ElectronFracStart;
  Real ElectronFracEnd;
  Real *metals;

  /* Energy transfer to grains. */
  Real *gas_grain;

  /* For analysis, ratios of metal fine structure line emission is
     desired sometimes. */

  Real *metal_ratios;
  Eint MR_NumberOfTemperatureBins;
  Eint MR_NumberOfElectronFracBins;
  Real MR_TemperatureStart;
  Real MR_TemperatureEnd;
  Real MR_ElectronFracStart;
  Real MR_ElectronFracEnd;

};
