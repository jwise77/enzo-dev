/***********************************************************************
/
/  INITIALIZE THE MULTI-SPECIES RATES
/
/  written by: Greg Bryan
/  date:       October, 1996
/  modified1:  Dan Reynolds, July 2010; added case-B recombination rates
/  modified2:  Britton Smith, October 2010; moved reading/writing of 
/              parameters to Read/WriteParameterFile.
/
/  PURPOSE:
/    For multi-species runs (with cooling), initialize both the
/      CoolData and RateData rate tables.
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

#include <cmath>
#include <string.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "phys_constants.h"
#include "typedefs.h"
#include "global_data.h"
#include "CosmologyParameters.h"

/* function prototypes */
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);
Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
Eint InitializeCloudyCooling(FLOAT Time);
Eint InitializeLymanWernerTable();
Eint InitializeHM12Photorates();
Eint ReadMetalCoolingRates(Real TemperatureUnits, Real LengthUnits, Real aUnits, Real DensityUnits,
                           Real TimeUnits, Real aye);
extern "C" void FORTRAN_NAME(calc_rates)(
    Eint *nratec, Real *aye, Real *temstart, Real *temend, Real *alpha0, Real *f3, Eint *iradtype,
    Eint *casebrates, Eint *threebody, Real *utem, Real *uxyz, Real *uaye, Real *urho, Real *utim,
    Real *ceHIa, Real *ceHeIa, Real *ceHeIIa, Real *ciHIa, Real *ciHeIa, Real *ciHeISa,
    Real *ciHeIIa, Real *reHIIa, Real *reHeII1a, Real *reHeII2a, Real *reHeIIIa, Real *brema,
    Real *compa, Real *gammahacgs, Real *gammaha, Real *piHI, Real *piHeI, Real *piHeII,
    Real *hyd01ka, Real *h2k01a, Real *vibha, Real *rotha, Real *rotla, Real *gpldl, Real *gphdl,
    Real *hdlte, Real *hdlow, Real *hdcool, Real *cieco, Real *gaHIa, Real *gaH2a, Real *gaHea,
    Real *gaHpa, Real *gaela, Real *gasgr, Real *k1a, Real *k2a, Real *k3a, Real *k4a, Real *k5a,
    Real *k6a, Real *k7a, Real *k8a, Real *k9a, Real *k10a, Real *k11a, Real *k12a, Real *k13a,
    Real *k13dda, Real *k14a, Real *k15a, Real *k16a, Real *k17a, Real *k18a, Real *k19a,
    Real *k20a, Real *k21a, Real *k22, Real *k23, Real *k24, Real *k25, Real *k26, Real *k27,
    Real *k28, Real *k29, Real *k30, Real *k31, Real *k50, Real *k51, Real *k52, Real *k53,
    Real *k54, Real *k55, Real *k56, Eint *ndratec, Real *dtemstart, Real *dtemend, Real *h2dusta,
    Real *ncrca, Real *ncrd1a, Real *ncrd2a, Eint *ioutput);

// character strings
EXTERN char outfilename[];

Eint InitializeRateData(FLOAT Time) {
  /* Declarations. */

  FLOAT a = 1, dadt;

  if (H2FormationOnDust && !RadiativeCooling) {
    ENZO_FAIL("For H2FormationOnDust = 1, must have RadiativeCooling = 1 and MultiSpecies > 0.");
  }

  if (debug)
    enzo::print("InitializeRateData: NumberOfTemperatureBins = {}\n",
                CoolData.NumberOfTemperatureBins);

  if (debug)
    enzo::print("InitializeRateData: RadiationFieldType = {}\n", RadiationFieldType);

  /* Allocate CoolData space for rates. */

  CoolData.ceHI = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.ceHeI = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.ceHeII = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.ciHI = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.ciHeI = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.ciHeIS = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.ciHeII = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.reHII = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.reHeII1 = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.reHeII2 = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.reHeIII = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.brem = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.hyd01k = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.h2k01 = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.vibh = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.roth = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.rotl = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.GP99LowDensityLimit = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.GP99HighDensityLimit = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.HDlte = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.HDlow = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.HDcool = new Real[CoolData.NumberOfTemperatureBins * 5];
  CoolData.cieco = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.GAHI = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.GAH2 = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.GAHe = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.GAHp = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.GAel = new Real[CoolData.NumberOfTemperatureBins];
  CoolData.gas_grain = new Real[CoolData.NumberOfTemperatureBins];

  /* Set RateData parameters. */
  // NOTE: calc_rates expects these to be the same size as CoolData
  //   RateData.NumberOfTemperatureBins = 600;
  //   RateData.TemperatureStart        = 1;
  //   RateData.TemperatureEnd          = 1.0e8;
  RateData.NumberOfTemperatureBins = CoolData.NumberOfTemperatureBins;
  RateData.TemperatureStart = CoolData.TemperatureStart;
  RateData.TemperatureEnd = CoolData.TemperatureEnd;

  /* Allocate space in RateData for rates. */

  RateData.k1 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k2 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k3 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k4 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k5 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k6 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k7 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k8 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k9 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k10 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k11 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k12 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k13 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k13dd = new Real[RateData.NumberOfTemperatureBins * 7];
  RateData.k14 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k15 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k16 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k17 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k18 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k19 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k20 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k21 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k22 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k23 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k50 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k51 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k52 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k53 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k54 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k55 = new Real[RateData.NumberOfTemperatureBins];
  RateData.k56 = new Real[RateData.NumberOfTemperatureBins];
  RateData.h2dust =
      new Real[RateData.NumberOfTemperatureBins * RateData.NumberOfDustTemperatureBins];
  RateData.n_cr_n = new Real[RateData.NumberOfTemperatureBins];
  RateData.n_cr_d1 = new Real[RateData.NumberOfTemperatureBins];
  RateData.n_cr_d2 = new Real[RateData.NumberOfTemperatureBins];

  /* If using cosmology, compute the expansion factor and get units. */

  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1,
       aUnits = 1;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  if (ComovingCoordinates) {
    if (CosmologyComputeExpansionFactor(Time, &a, &dadt) == FAIL) {
      ENZO_FAIL("Error in CosmologyComputeExpansionFactors.\n");
    }

    aUnits = 1.0 / (1.0 + InitialRedshift);
  }
  Real afloat = Real(a);
  Eint ioutput = ((MyProcessorNumber == ROOT_PROCESSOR) ? 1 : 0);

  /* Call FORTRAN routine to do the hard work.
     Legacy calc_rates.F supports ThreeBodyRate 0..4; handle Forrey (2013)
     ThreeBodyRate == 5 in C++ immediately afterward so legacy Fortran stays untouched. */

  Eint calc_rates_threebody = (ThreeBodyRate == 5) ? 4 : ThreeBodyRate;

  FORTRAN_NAME(calc_rates)(
      &CoolData.NumberOfTemperatureBins, &afloat, &CoolData.TemperatureStart,
      &CoolData.TemperatureEnd, &CoolData.alpha0, &CoolData.f3, &RadiationFieldType,
      &RateData.CaseBRecombination, &calc_rates_threebody, &TemperatureUnits, &LengthUnits, &aUnits,
      &DensityUnits, &TimeUnits, CoolData.ceHI, CoolData.ceHeI, CoolData.ceHeII, CoolData.ciHI,
      CoolData.ciHeI, CoolData.ciHeIS, CoolData.ciHeII, CoolData.reHII, CoolData.reHeII1,
      CoolData.reHeII2, CoolData.reHeIII, CoolData.brem, &CoolData.comp, &PhotoelectricHeatingRate,
      &CoolData.gammah, &CoolData.piHI, &CoolData.piHeI, &CoolData.piHeII, CoolData.hyd01k,
      CoolData.h2k01, CoolData.vibh, CoolData.roth, CoolData.rotl, CoolData.GP99LowDensityLimit,
      CoolData.GP99HighDensityLimit, CoolData.HDlte, CoolData.HDlow, CoolData.HDcool,
      CoolData.cieco, CoolData.GAHI, CoolData.GAH2, CoolData.GAHe, CoolData.GAHp, CoolData.GAel,
      CoolData.gas_grain, RateData.k1, RateData.k2, RateData.k3, RateData.k4, RateData.k5,
      RateData.k6, RateData.k7, RateData.k8, RateData.k9, RateData.k10, RateData.k11, RateData.k12,
      RateData.k13, RateData.k13dd, RateData.k14, RateData.k15, RateData.k16, RateData.k17,
      RateData.k18, RateData.k19, RateData.k20, RateData.k21, RateData.k22, RateData.k23,
      &RateData.k24, &RateData.k25, &RateData.k26, &RateData.k27, &RateData.k28, &RateData.k29,
      &RateData.k30, &RateData.k31, RateData.k50, RateData.k51, RateData.k52, RateData.k53,
      RateData.k54, RateData.k55, RateData.k56, &RateData.NumberOfDustTemperatureBins,
      &RateData.DustTemperatureStart, &RateData.DustTemperatureEnd, RateData.h2dust,
      RateData.n_cr_n, RateData.n_cr_d1, RateData.n_cr_d2, &ioutput);

  if (ThreeBodyRate == 5 && CoolData.NumberOfTemperatureBins > 1) {
    /* Forrey (2013) 3-body H2 formation (k22) and detailed-balance dissociation (k13),
       matching Grackle's three_body_rate == 5 in calc_rates.F code units. */
    const double tbase1 = static_cast<double>(TimeUnits);
    const double au = static_cast<double>(aUnits);
    const double aa = static_cast<double>(afloat) * au;
    const double dbase1 = static_cast<double>(DensityUnits) * aa * aa * aa;
    const double kunit = (au * au * au * mh) / (dbase1 * tbase1);
    const double kunit_3bdy = kunit * (au * au * au * mh) / dbase1;
    const Eint nratec = CoolData.NumberOfTemperatureBins;
    const double log_t0 = std::log(static_cast<double>(CoolData.TemperatureStart));
    const double dlogtem =
        (std::log(static_cast<double>(CoolData.TemperatureEnd)) - log_t0) /
        static_cast<double>(nratec - 1);
    for (Eint i = 0; i < nratec; ++i) {
      const double ttt = std::exp(log_t0 + static_cast<double>(i) * dlogtem);
      const double k13_cgs = (ttt <= 3000.0)
                                 ? (2.4e-8 * std::exp(-5.2e4 / ttt))
                                 : (2.2e-6 * std::pow(ttt, -0.565) * std::exp(-5.2e4 / ttt));
      const double k22_cgs = (6.0e-32 / std::pow(ttt, 0.25)) + (2.0e-31 / std::pow(ttt, 0.5));
      RateData.k13[i] = static_cast<Real>(k13_cgs / kunit);
      RateData.k22[i] = static_cast<Real>(k22_cgs / kunit_3bdy);
    }
  }

  /* If using tabulated J21 values for Lyman-Werner, initialize. */
  if (TabulatedLWBackground) {
    if (InitializeLymanWernerTable() == FAIL) {
      ENZO_FAIL("Error in InitializeLymanWernerTable.\n");
    }
  }

  /* If using tabulated HM12 photo-ionization/heating rates, initialize. */
  if (RadiationFieldType == 15) {
    if (InitializeHM12Photorates() == FAIL) {
      ENZO_FAIL("Error in InitializeHM12Photorates.\n");
    }
  }

  /* Initialize Cloudy cooling, even if not being used. */
  /* If not used, this will just initialize some data structues. */
  if (InitializeCloudyCooling(Time) == FAIL) {
    ENZO_FAIL("Error in InitializeCloudyCooling.");
  }

  /* If table exists, read metal cooling rates */
  if (MetalCooling == JHW_METAL_COOLING)
    if (ReadMetalCoolingRates(TemperatureUnits, LengthUnits, aUnits, DensityUnits, TimeUnits,
                              afloat) == FAIL) {
      ENZO_FAIL("Error in ReadMetalCoolingRates.\n");
    }

  return SUCCESS;
}
