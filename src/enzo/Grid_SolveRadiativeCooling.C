/***********************************************************************
/
/  GRID CLASS (SOLVE THE COOLING/HEATING RATE EQUATIONS)
/
/  written by: Greg Bryan
/  date:       October, 1996
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "fortran.def"
#include "CosmologyParameters.h"
#include "Gadget.h"

/* This parameter controls whether the cooling function recomputes
   the metal cooling rates.  It is reset by RadiationFieldUpdate. */

Eint RadiationFieldRecomputeMetalRates = TRUE;

/* function prototypes */

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);
Eint RadiationFieldCalculateRates(FLOAT Time);
Eint FindField(Eint field, Eint farray[], Eint numfields);
Eint GadgetCalculateCooling(Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w, Eint *in,
                            Eint *jn, Eint *kn, Eint *iexpand, hydro_method *imethod, Eint *idual,
                            Eint *idim, Eint *is, Eint *js, Eint *ks, Eint *ie, Eint *je, Eint *ke,
                            Real *dt, Real *aye, Real *fh, Real *utem, Real *uxyz, Real *uaye,
                            Real *urho, Real *utim, Real *gamma);

extern "C" void FORTRAN_NAME(multi_cool)(
    Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w, Real *de, Real *HI, Real *HII, Real *HeI,
    Real *HeII, Real *HeIII, Eint *in, Eint *jn, Eint *kn, Eint *nratec, Eint *iexpand,
    hydro_method *imethod, Eint *igammah, Eint *idual, Eint *ispecies, Eint *imetal, Eint *imcool,
    Eint *idust, Eint *idim, Eint *is, Eint *js, Eint *ks, Eint *ie, Eint *je, Eint *ke,
    Eint *ih2co, Eint *ipiht, Real *dt, Real *aye, Real *redshift, Real *temstart, Real *temend,
    Real *utem, Real *uxyz, Real *uaye, Real *urho, Real *utim, Real *eta1, Real *eta2, Real *gamma,
    Real *z_solar, Real *ceHIa, Real *ceHeIa, Real *ceHeIIa, Real *ciHIa, Real *ciHeIa,
    Real *ciHeISa, Real *ciHeIIa, Real *reHIIa, Real *reHeII1a, Real *reHeII2a, Real *reHeIIIa,
    Real *brema, Real *compa, Real *gammaha, Real *comp_xraya, Real *comp_temp, Real *piHI,
    Real *piHeI, Real *piHeII, Real *HM, Real *H2I, Real *H2II, Real *DI, Real *DII, Real *HDI,
    Real *metal, Real *hyd01ka, Real *h2k01a, Real *vibha, Real *rotha, Real *rotla, Real *gpldl,
    Real *gphdl, Real *HDltea, Real *HDlowa, Real *gaHIa, Real *gaH2a, Real *gaHea, Real *gaHpa,
    Real *gaela, Real *gasgra, Real *metala, Eint *n_xe, Real *xe_start, Real *xe_end, Real *inutot,
    Eint *iradtype, Eint *nfreq, Eint *imetalregen, Eint *iradshield, Real *avgsighp,
    Real *avgsighep, Real *avgsighe2p, Eint *iradtrans, Real *photogamma, Eint *ih2optical,
    Eint *iciecool, Real *ciecoa, Eint *icmbTfloor, Eint *iClHeat, Real *clEleFra, Eint *clGridRank,
    Eint *clGridDim, Real *clPar1, Real *clPar2, Real *clPar3, Real *clPar4, Real *clPar5,
    Eint *clDataSize, Real *clCooling, Real *clHeating);

extern "C" void FORTRAN_NAME(solve_cool)(Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w,
                                         Eint *in, Eint *jn, Eint *kn, Eint *nratec, Eint *iexpand,
                                         hydro_method *imethod, Eint *cool_method, Eint *idual,
                                         Eint *idim, Eint *igammah, Eint *is, Eint *js, Eint *ks,
                                         Eint *ie, Eint *je, Eint *ke, Real *dt, Real *aye,
                                         Real *temstart, Real *temend, Real *fh, Real *utem,
                                         Real *uxyz, Real *urho, Real *utim, Real *eta1, Real *eta2,
                                         Real *gamma, Real *coola, Real *gammaha, Real *mu);

Eint grid::SolveRadiativeCooling() {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  if (RadiativeCooling == 0)
    return SUCCESS;

  this->DebugCheck("SolveRadiativeCooling");

  /* Declarations */

  Eint DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num, B1Num, B2Num, B3Num;
  Eint DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
      HDINum;
  FLOAT a = 1.0, dadt;

  /* Compute size (in floats) of the current grid. */

  Eint i, dim, size = 1;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* Find fields: density, total energy, velocity1-3. */

  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }

  /* Find Multi-species fields. */

  DeNum = HINum = HIINum = HeINum = HeIINum = HeIIINum = HMNum = H2INum = H2IINum = DINum = DIINum =
      HDINum = 0;

  if (MultiSpecies)
    if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                              H2IINum, DINum, DIINum, HDINum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
    }

  /* Find photo-ionization fields */

  Eint kphHINum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
  Eint gammaNum;
  IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum,
                                  kdissH2IINum);

  /* Get easy to handle pointers for each variable. */

  Real *density = BaryonField[DensNum];
  Real *totalenergy = BaryonField[TENum];
  Real *gasenergy = BaryonField[GENum];
  Real *velocity1 = BaryonField[Vel1Num];
  Real *velocity2 = BaryonField[Vel2Num];
  Real *velocity3 = BaryonField[Vel3Num];

  /* Compute total gas energy if using MHD */
  if (UseMHD) {
    totalenergy = new Real[size];
    Real B2;
    for (Eint n = 0; n < size; n++) {
      B2 = pow(BaryonField[B1Num][n], 2) + pow(BaryonField[B2Num][n], 2) +
           pow(BaryonField[B3Num][n], 2);
      totalenergy[n] = BaryonField[TENum][n] - 0.5 * B2 / BaryonField[DensNum][n];
    }
  } else {
    totalenergy = BaryonField[TENum];
  }

  /* If using cosmology, compute the expansion factor and get units. */

  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1,
       aUnits = 1;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  if (ComovingCoordinates) {
    if (CosmologyComputeExpansionFactor(Time + 0.5 * dtFixed, &a, &dadt) == FAIL) {
      ENZO_FAIL("Error in CosmologyComputeExpansionFactors.\n");
    }

    aUnits = 1.0 / (1.0 + InitialRedshift);
  }

  Real afloat = Real(a);

  /* Metal cooling codes. */

  Eint MetalNum = 0, SNColourNum = 0;
  Eint MetalFieldPresent = FALSE;

  // First see if there's a metal field (so we can conserve species in
  // the solver)
  MetalNum = FindField(Metallicity, FieldType, NumberOfBaryonFields);
  SNColourNum = FindField(SNColour, FieldType, NumberOfBaryonFields);
  MetalFieldPresent = (MetalNum != -1 || SNColourNum != -1);

  // Double check if there's a metal field when we have metal cooling
  if (MetalCooling && MetalFieldPresent == FALSE) {
    if (debug)
      enzo::print(stderr, "Warning: No metal field found.  Turning OFF MetalCooling.\n");
    MetalCooling = FALSE;
    MetalNum = 0;
  }

  /* If both metal fields (Pop I/II and III) exist, create a field
     that contains their sum */

  Real *MetalPointer = NULL;
  Real *TotalMetals = NULL;

  if (MetalNum != -1 && SNColourNum != -1) {
    TotalMetals = new Real[size];
    for (i = 0; i < size; i++)
      TotalMetals[i] = BaryonField[MetalNum][i] + BaryonField[SNColourNum][i];
    MetalPointer = TotalMetals;
  }  // ENDIF both metal types
  else {
    if (MetalNum != -1)
      MetalPointer = BaryonField[MetalNum];
    else if (SNColourNum != -1)
      MetalPointer = BaryonField[SNColourNum];
  }  // ENDELSE both metal types

  /* Calculate the rates due to the radiation field. */

  /* Calculate the rates due to the radiation field, but ONLY if
     you are NOT using Gadget cooling (it's taken care of in that
     variety of cooling within the subroutines. */

  if (!GadgetEquilibriumCooling) {
    if (RadiationFieldCalculateRates(Time + 0.5 * dtFixed) == FAIL) {
      ENZO_FAIL("Error in RadiationFieldCalculateRates.");
    }
  }

  /* Set up information for rates which depend on the radiation field. 
     Precompute factors for self shielding (this is the cross section * dx). */

  Real HIShieldFactor =
      RadiationData.HIAveragePhotoHeatingCrossSection * double(LengthUnits) * CellWidth[0][0];
  Real HeIShieldFactor =
      RadiationData.HeIAveragePhotoHeatingCrossSection * double(LengthUnits) * CellWidth[0][0];
  Real HeIIShieldFactor =
      RadiationData.HeIIAveragePhotoHeatingCrossSection * double(LengthUnits) * CellWidth[0][0];

  /* Call the appropriate routine to solve cooling equations. */

  if (MultiSpecies) {
    // Multispecies cooling
    Eint addRT = (RadiativeTransfer) || (RadiativeTransferFLD);

    FORTRAN_NAME(multi_cool)(
        density, totalenergy, gasenergy, velocity1, velocity2, velocity3, BaryonField[DeNum],
        BaryonField[HINum], BaryonField[HIINum], BaryonField[HeINum], BaryonField[HeIINum],
        BaryonField[HeIIINum], GridDimension, GridDimension + 1, GridDimension + 2,
        &CoolData.NumberOfTemperatureBins, &ComovingCoordinates, &HydroMethod,
        &PhotoelectricHeating, &DualEnergyFormalism, &MultiSpecies, &MetalFieldPresent,
        &MetalCooling, &H2FormationOnDust, &GridRank, GridStartIndex, GridStartIndex + 1,
        GridStartIndex + 2, GridEndIndex, GridEndIndex + 1, GridEndIndex + 2, &CoolData.ih2co,
        &CoolData.ipiht, &dtFixed, &afloat, &RadiationFieldRedshift, &CoolData.TemperatureStart,
        &CoolData.TemperatureEnd, &TemperatureUnits, &LengthUnits, &aUnits, &DensityUnits,
        &TimeUnits, &DualEnergyFormalismEta1, &DualEnergyFormalismEta2, &Gamma,
        &CoolData.SolarMetalFractionByMass, CoolData.ceHI, CoolData.ceHeI, CoolData.ceHeII,
        CoolData.ciHI, CoolData.ciHeI, CoolData.ciHeIS, CoolData.ciHeII, CoolData.reHII,
        CoolData.reHeII1, CoolData.reHeII2, CoolData.reHeIII, CoolData.brem, &CoolData.comp,
        &CoolData.gammah, &CoolData.comp_xray, &CoolData.temp_xray, &CoolData.piHI, &CoolData.piHeI,
        &CoolData.piHeII, BaryonField[HMNum], BaryonField[H2INum], BaryonField[H2IINum],
        BaryonField[DINum], BaryonField[DIINum], BaryonField[HDINum], MetalPointer, CoolData.hyd01k,
        CoolData.h2k01, CoolData.vibh, CoolData.roth, CoolData.rotl, CoolData.GP99LowDensityLimit,
        CoolData.GP99HighDensityLimit, CoolData.HDlte, CoolData.HDlow, CoolData.GAHI, CoolData.GAH2,
        CoolData.GAHe, CoolData.GAHp, CoolData.GAel, CoolData.gas_grain, CoolData.metals,
        &CoolData.NumberOfElectronFracBins, &CoolData.ElectronFracStart, &CoolData.ElectronFracEnd,
        RadiationData.Spectrum[0], &RadiationFieldType, &RadiationData.NumberOfFrequencyBins,
        &RadiationFieldRecomputeMetalRates, &RadiationData.RadiationShield, &HIShieldFactor,
        &HeIShieldFactor, &HeIIShieldFactor, &addRT, BaryonField[gammaNum],
        &H2OpticalDepthApproximation, &CIECooling, CoolData.cieco,
        &CloudyCoolingData.CMBTemperatureFloor, &CloudyCoolingData.IncludeCloudyHeating,
        &CloudyCoolingData.CloudyElectronFractionFactor, &CloudyCoolingData.CloudyCoolingGridRank,
        CloudyCoolingData.CloudyCoolingGridDimension,
        CloudyCoolingData.CloudyCoolingGridParameters[0],
        CloudyCoolingData.CloudyCoolingGridParameters[1],
        CloudyCoolingData.CloudyCoolingGridParameters[2],
        CloudyCoolingData.CloudyCoolingGridParameters[3],
        CloudyCoolingData.CloudyCoolingGridParameters[4], &CloudyCoolingData.CloudyDataSize,
        CloudyCoolingData.CloudyCooling, CloudyCoolingData.CloudyHeating);
  } else if (GadgetEquilibriumCooling == 1) {
    // Gadget cooling

    Eint result = GadgetCalculateCooling(
        density, totalenergy, gasenergy, velocity1, velocity2, velocity3, GridDimension,
        GridDimension + 1, GridDimension + 2, &ComovingCoordinates, &HydroMethod,
        &DualEnergyFormalism, &GridRank, GridStartIndex, GridStartIndex + 1, GridStartIndex + 2,
        GridEndIndex, GridEndIndex + 1, GridEndIndex + 2, &dtFixed, &afloat,
        &CoolData.HydrogenFractionByMass, &TemperatureUnits, &LengthUnits, &aUnits, &DensityUnits,
        &TimeUnits, &Gamma);

    if (result == FAIL) {
      ENZO_FAIL("Error in GadgetCalculateCooling.  Exiting.");
    }

  } else {
    // Generic cooling

    FORTRAN_NAME(solve_cool)(
        density, totalenergy, gasenergy, velocity1, velocity2, velocity3, GridDimension,
        GridDimension + 1, GridDimension + 2, &CoolData.NumberOfTemperatureBins,
        &ComovingCoordinates, &HydroMethod, &RadiativeCoolingModel, &DualEnergyFormalism, &GridRank,
        &PhotoelectricHeating, GridStartIndex, GridStartIndex + 1, GridStartIndex + 2, GridEndIndex,
        GridEndIndex + 1, GridEndIndex + 2, &dtFixed, &afloat, &CoolData.TemperatureStart,
        &CoolData.TemperatureEnd, &CoolData.HydrogenFractionByMass, &TemperatureUnits, &LengthUnits,
        &DensityUnits, &TimeUnits, &DualEnergyFormalismEta1, &DualEnergyFormalismEta2, &Gamma,
        CoolData.EquilibriumRate, &CoolData.gammah, &Mu);
  }

  if (UseMHD) {
    Real B2, v2;  //, rho, eint, p, h, cs, dpdrho, dpde;
    for (Eint n = 0; n < size; n++) {
      B2 = pow(BaryonField[B1Num][n], 2) + pow(BaryonField[B2Num][n], 2) +
           pow(BaryonField[B3Num][n], 2);

      /* Always trust gas energy in cooling routine */

      if (DualEnergyFormalism) {
        v2 = pow(BaryonField[Vel1Num][n], 2) + pow(BaryonField[Vel2Num][n], 2) +
             pow(BaryonField[Vel3Num][n], 2);
        BaryonField[TENum][n] = gasenergy[n] + 0.5 * v2 + 0.5 * B2 / BaryonField[DensNum][n];
      } else {
        BaryonField[TENum][n] = totalenergy[n] + 0.5 * B2 / BaryonField[DensNum][n];
      }
    }

    delete[] totalenergy;
  }

  delete[] TotalMetals;

  return SUCCESS;
}
