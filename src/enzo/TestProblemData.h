/***********************************************************************
/
/  Test problem data structure
/  Look in SetDefaultGlobalValues.C for default settings!
/
***********************************************************************/
struct TestProblemDataType
{

  Real HydrogenFractionByMass;
  Real HeliumFractionByMass;
  Real MetalFractionByMass;
  Real DeuteriumToHydrogenRatio;

  /* multispecies */
  Eint MultiSpecies;

  // fractions in the interior (where the blast wave energy is injected)
  Real HI_Fraction_Inner;
  Real HII_Fraction_Inner;
  Real HeI_Fraction_Inner;
  Real HeII_Fraction_Inner;
  Real HeIII_Fraction_Inner;
  Real HM_Fraction_Inner;
  Real H2I_Fraction_Inner;
  Real H2II_Fraction_Inner;
  Real DI_Fraction_Inner;
  Real DII_Fraction_Inner;
  Real HDI_Fraction_Inner;

  // fractions in the surrouding medium
  Real HI_Fraction;
  Real HII_Fraction;
  Real HeI_Fraction;
  Real HeII_Fraction;
  Real HeIII_Fraction;
  Real HM_Fraction;
  Real H2I_Fraction;
  Real H2II_Fraction;
  Real DI_Fraction;
  Real DII_Fraction;
  Real HDI_Fraction;
  
  Eint UseMassInjection;
  Real InitialHydrogenMass;
  Real InitialHeliumMass;
  Real InitialDeuteriumMass;

  // H mass fraction for inner region in blast wave problem
  Real InnerHydrogenFractionByMass;
  // D/H for inner region in blast wave problem
  Real InnerDeuteriumToHydrogenRatio;

  /*  metallicity fields */
  Eint UseMetallicityField;
  Real MetallicityField_Fraction;
  Real MetallicitySNIaField_Fraction;
  Real MetallicitySNIIField_Fraction;
  Real MetallicityNormalization;

  Real InitialMetalMass;

  Eint MultiMetals;
  Real MultiMetalsField1_Fraction;
  Real MultiMetalsField2_Fraction;

  /* simon glover chemistry+cooling */
  Eint GloverChemistryModel;
  
  Real StartOfHighTempRegime;

  // fractions in the interior (where the blast wave energy is injected)
  Real CI_Fraction_Inner;
  Real CII_Fraction_Inner;
  Real OI_Fraction_Inner;
  Real OII_Fraction_Inner;
  Real SiI_Fraction_Inner;
  Real SiII_Fraction_Inner;
  Real SiIII_Fraction_Inner;
  Real CHI_Fraction_Inner;
  Real CH2I_Fraction_Inner;
  Real CH3II_Fraction_Inner;
  Real C2I_Fraction_Inner;
  Real COI_Fraction_Inner;
  Real HCOII_Fraction_Inner;
  Real OHI_Fraction_Inner;
  Real H2OI_Fraction_Inner;
  Real O2I_Fraction_Inner;

  // fractions in the surrouding medium
  // these are also the fractions used in the uniform grid setup 
  // and constant density problem.
  Real CI_Fraction;
  Real CII_Fraction;
  Real OI_Fraction;
  Real OII_Fraction;
  Real SiI_Fraction;
  Real SiII_Fraction;
  Real SiIII_Fraction;
  Real CHI_Fraction;
  Real CH2I_Fraction;
  Real CH3II_Fraction;
  Real C2I_Fraction;
  Real COI_Fraction;
  Real HCOII_Fraction;
  Real OHI_Fraction;
  Real H2OI_Fraction;
  Real O2I_Fraction;

  /* Cooling Test parameters */
  Real MinimumHNumberDensity;
  Real MaximumHNumberDensity;
  Real MinimumMetallicity;
  Real MaximumMetallicity;
  Real MinimumTemperature;
  Real MaximumTemperature;
  Eint ResetEnergies;

  /* Cosmic Ray Fields */
  Eint CRModel;
  Eint CRDiffusion;
  Real CRkappa;
  Real CRgamma;
  
  /* Shock Fields */
  Eint ShockMethod;
  Eint StorePreShockFields;
  Real ShockTemperatureFloor;

  /* constant for analytical solution to free-fall collapse */
  Real OneZoneFreefallConstant;
  /* fraction of free-fall time for timestep */
  Real OneZoneFreefallTimestepFraction;
  Real OneZoneFreefallUseEffectiveGamma;
};
