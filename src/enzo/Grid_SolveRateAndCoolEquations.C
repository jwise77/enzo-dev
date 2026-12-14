/***********************************************************************
/
/  GRID CLASS (SOLVE THE COOLING/HEATING AND RATE EQUATIONS)
/
/  written by: Greg Bryan
/  date:       October, 1996
/  modified1:  July, 2005 to solve cool and rate equations simultaneously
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
#include "EnzoTarget.h"
#include "cooling/RateCoolKernels.h"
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

extern Eint RadiationFieldRecomputeMetalRates;

/* function prototypes */

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);
Eint RadiationFieldCalculateRates(FLOAT Time);
Eint FindField(Eint field, Eint farray[], Eint numfields);
double ReturnWallTime();
extern "C" void FORTRAN_NAME(solve_rate_cool)(
    Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w, Real *de, Real *HI, Real *HII, Real *HeI,
    Real *HeII, Real *HeIII, Eint *in, Eint *jn, Eint *kn, Eint *nratec, Eint *iexpand,
    hydro_method *imethod, Eint *idual, Eint *ispecies, Eint *imetal, Eint *imcool, Eint *idust,
    Eint *idim, Eint *is, Eint *js, Eint *ks, Eint *ie, Eint *je, Eint *ke, Eint *imax, Eint *ih2co,
    Eint *ipiht, Eint *igammah, Real *dx, Real *dt, Real *aye, Real *redshift, Real *temstart,
    Real *temend, Real *utem, Real *uxyz, Real *uaye, Real *urho, Real *utim, Real *eta1,
    Real *eta2, Real *gamma, Real *fh, Real *dtoh, Real *z_solar, Real *k1a, Real *k2a, Real *k3a,
    Real *k4a, Real *k5a, Real *k6a, Real *k7a, Real *k8a, Real *k9a, Real *k10a, Real *k11a,
    Real *k12a, Real *k13a, Real *k13dda, Real *k14a, Real *k15a, Real *k16a, Real *k17a,
    Real *k18a, Real *k19a, Real *k22a, Real *k24, Real *k25, Real *k26, Real *k27, Real *k28,
    Real *k29, Real *k30, Real *k31, Real *k50a, Real *k51a, Real *k52a, Real *k53a, Real *k54a,
    Real *k55a, Real *k56a, Eint *ndratec, Real *dtemstart, Real *dtemend, Real *h2dusta,
    Real *ncrna, Real *ncrd1a, Real *ncrd2a, Real *ceHIa, Real *ceHeIa, Real *ceHeIIa, Real *ciHIa,
    Real *ciHeIa, Real *ciHeISa, Real *ciHeIIa, Real *reHIIa, Real *reHeII1a, Real *reHeII2a,
    Real *reHeIIIa, Real *brema, Real *compa, Real *gammaha, Real *comp_xraya, Real *comp_temp,
    Real *piHI, Real *piHeI, Real *piHeII, Real *HM, Real *H2I, Real *H2II, Real *DI, Real *DII,
    Real *HDI, Real *metal, Real *hyd01ka, Real *h2k01a, Real *vibha, Real *rotha, Real *rotla,
    Real *gpldl, Real *gphdl, Real *HDltea, Real *HDlowa, Real *gaHIa, Real *gaH2a, Real *gaHea,
    Real *gaHpa, Real *gaela, Real *gasgra, Real *metala, Eint *n_xe, Real *xe_start, Real *xe_end,
    Real *inutot, Eint *iradtype, Eint *nfreq, Eint *imetalregen, Eint *iradshield, Real *avgsighp,
    Real *avgsighep, Real *avgsighe2p, Eint *iradtrans, Eint *iradcoupled, Eint *iradstep,
    Eint *ierr, Eint *irt_honly, Real *kphHI, Real *kphHeI, Real *kphHeII, Real *kdissH2I,
    Real *photogamma, Eint *ih2optical, Eint *iciecool, Eint *ithreebody, Real *ciecoa,
    Eint *icmbTfloor, Eint *iClHeat, Real *clEleFra, Eint *clGridRank, Eint *clGridDim,
    Real *clPar1, Real *clPar2, Real *clPar3, Real *clPar4, Real *clPar5, Eint *clDataSize,
    Real *clCooling, Real *clHeating);

Eint grid::SolveRateAndCoolEquations(Eint RTCoupledSolverIntermediateStep) {
  /* Return if this doesn't concern us. */
  if (!(MultiSpecies && RadiativeCooling))
    return SUCCESS;

  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  this->DebugCheck("SolveRadiativeCooling");

  /* Declarations */

  Eint DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num, B1Num, B2Num, B3Num;
  Eint DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
      HDINum;
  FLOAT a = 1.0, dadt;

  /* Find fields: density, total energy, velocity1-3. */

  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }

  /* Find Multi-species fields. */

  if (MultiSpecies)
    if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                              H2IINum, DINum, DIINum, HDINum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.");
    }

  /* Find photo-ionization fields */

  Eint kphHINum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
  Eint gammaNum;
  IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum,
                                  kdissH2IINum);

  /* Compute size of the current grid. */

  Eint i, dim, MaxDimension = 0, size = 1;
  for (dim = 0; dim < GridRank; dim++) {
    MaxDimension = enzo::max(MaxDimension, GridDimension[dim]);
    size *= GridDimension[dim];
  }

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

  if (ComovingCoordinates) {
    if (CosmologyComputeExpansionFactor(Time + 0.5 * dtFixed, &a, &dadt) == FAIL) {
      ENZO_FAIL("Error in CosmologyComputeExpansionFactors.");
    }

    aUnits = 1.0 / (1.0 + InitialRedshift);
  }

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.");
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

  Real dtCool = dtFixed;
#ifdef TRANSFER
  dtCool = (RTCoupledSolverIntermediateStep == TRUE) ? dtPhoton : dtFixed;
#endif

  /* Call the fortran routine to solve cooling equations. */

  Eint ierr = 0;
  Eint addRT = (RadiativeTransfer) || (RadiativeTransferFLD);
  Eint RTcoupled = RadiativeTransferCoupledRateSolver;
  if ((RadiativeTransferFLD) && (RadiativeTransfer == 0))
    RTcoupled = 0;  // disable if using FLD and not ray-tracing

  Real dx_val = static_cast<Real>(CellWidth[0][0]);

  /* Single-source C++ / Two-Regime GPU rate & cooling solver (0 B steady-state transfers) */
  const bool want_ss_cool =
      !enzo::cooling::ForceLegacyFortranCooling() && (MetalCooling != CEN_METAL_COOLING);
  const bool on_dev = enzo::target::gpu_active();
  if (want_ss_cool) {
    if (on_dev) {
      this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    } else {
      this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    }
  }
  const bool use_ss_cool = want_ss_cool && BaryonSlab_ != NULL && BaryonFieldStride_ > 0;
  if (use_ss_cool) {
    delete[] TotalMetals;
    if (UseMHD) {
      delete[] totalenergy;
    }
    enzo::cooling::RateCoolFieldIdx fidx{};
    fidx.dens = DensNum;
    fidx.te = TENum;
    fidx.ge = DualEnergyFormalism ? GENum : -1;
    fidx.vel1 = Vel1Num;
    fidx.vel2 = (GridRank > 1) ? Vel2Num : -1;
    fidx.vel3 = (GridRank > 2) ? Vel3Num : -1;
    fidx.b1 = UseMHD ? B1Num : -1;
    fidx.b2 = UseMHD ? B2Num : -1;
    fidx.b3 = UseMHD ? B3Num : -1;
    fidx.de = DeNum;
    fidx.hi = HINum;
    fidx.hii = HIINum;
    fidx.hei = HeINum;
    fidx.heii = HeIINum;
    fidx.heiii = HeIIINum;
    fidx.hm = (MultiSpecies > 1) ? HMNum : -1;
    fidx.h2i = (MultiSpecies > 1) ? H2INum : -1;
    fidx.h2ii = (MultiSpecies > 1) ? H2IINum : -1;
    fidx.di = (MultiSpecies > 2) ? DINum : -1;
    fidx.dii = (MultiSpecies > 2) ? DIINum : -1;
    fidx.hdi = (MultiSpecies > 2) ? HDINum : -1;
    fidx.metal = (MetalNum != -1) ? MetalNum : -1;
    fidx.sn_colour = (SNColourNum != -1) ? SNColourNum : -1;
    fidx.kphHI = addRT ? kphHINum : -1;
    fidx.kphHeI = (addRT && RadiativeTransferHydrogenOnly == FALSE) ? kphHeINum : -1;
    fidx.kphHeII = (addRT && RadiativeTransferHydrogenOnly == FALSE) ? kphHeIINum : -1;
    fidx.kdissH2I = (addRT && MultiSpecies > 1) ? kdissH2INum : -1;
    fidx.photogamma = addRT ? gammaNum : -1;

    const enzo::cooling::RateCoolParams rcp = enzo::cooling::build_rate_cool_params(
        GridDimension, GridStartIndex, GridEndIndex, GridRank, dtCool, dx_val, afloat, aUnits,
        DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, MultiSpecies, MetalFieldPresent,
        MetalCooling, H2FormationOnDust, DualEnergyFormalism, static_cast<Eint>(HydroMethod),
        UseMHD, addRT, RTcoupled, RTCoupledSolverIntermediateStep, HIShieldFactor, HeIShieldFactor,
        HeIIShieldFactor, RadiativeCoolingModel);

    Real *slab = on_dev ? this->GetDeviceBaryonSlab() : BaryonSlab_;
    return enzo::cooling::run_solve_rate_cool(slab, static_cast<std::size_t>(BaryonFieldStride_),
                                              fidx, rcp, on_dev);
  }

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  if (UseMHD) {
    Real B2;
    for (Eint n = 0; n < size; n++) {
      B2 = pow(BaryonField[B1Num][n], 2) + pow(BaryonField[B2Num][n], 2) +
           pow(BaryonField[B3Num][n], 2);
      totalenergy[n] = BaryonField[TENum][n] - 0.5 * B2 / BaryonField[DensNum][n];
    }
  }
  if (MetalNum != -1 && SNColourNum != -1) {
    for (i = 0; i < size; i++)
      TotalMetals[i] = BaryonField[MetalNum][i] + BaryonField[SNColourNum][i];
  }

  FORTRAN_NAME(solve_rate_cool)(
      density, totalenergy, gasenergy, velocity1, velocity2, velocity3, BaryonField[DeNum],
      BaryonField[HINum], BaryonField[HIINum], BaryonField[HeINum], BaryonField[HeIINum],
      BaryonField[HeIIINum], GridDimension, GridDimension + 1, GridDimension + 2,
      &CoolData.NumberOfTemperatureBins, &ComovingCoordinates, &HydroMethod, &DualEnergyFormalism,
      &MultiSpecies, &MetalFieldPresent, &MetalCooling, &H2FormationOnDust, &GridRank,
      GridStartIndex, GridStartIndex + 1, GridStartIndex + 2, GridEndIndex, GridEndIndex + 1,
      GridEndIndex + 2, &MaxDimension, &CoolData.ih2co, &CoolData.ipiht, &PhotoelectricHeating,
      &dx_val, &dtCool, &afloat, &RadiationFieldRedshift, &CoolData.TemperatureStart,
      &CoolData.TemperatureEnd, &TemperatureUnits, &LengthUnits, &aUnits, &DensityUnits, &TimeUnits,
      &DualEnergyFormalismEta1, &DualEnergyFormalismEta2, &Gamma, &CoolData.HydrogenFractionByMass,
      &CoolData.DeuteriumToHydrogenRatio, &CoolData.SolarMetalFractionByMass, RateData.k1,
      RateData.k2, RateData.k3, RateData.k4, RateData.k5, RateData.k6, RateData.k7, RateData.k8,
      RateData.k9, RateData.k10, RateData.k11, RateData.k12, RateData.k13, RateData.k13dd,
      RateData.k14, RateData.k15, RateData.k16, RateData.k17, RateData.k18, RateData.k19,
      RateData.k22, &RateData.k24, &RateData.k25, &RateData.k26, &RateData.k27, &RateData.k28,
      &RateData.k29, &RateData.k30, &RateData.k31, RateData.k50, RateData.k51, RateData.k52,
      RateData.k53, RateData.k54, RateData.k55, RateData.k56, &RateData.NumberOfDustTemperatureBins,
      &RateData.DustTemperatureStart, &RateData.DustTemperatureEnd, RateData.h2dust,
      RateData.n_cr_n, RateData.n_cr_d1, RateData.n_cr_d2, CoolData.ceHI, CoolData.ceHeI,
      CoolData.ceHeII, CoolData.ciHI, CoolData.ciHeI, CoolData.ciHeIS, CoolData.ciHeII,
      CoolData.reHII, CoolData.reHeII1, CoolData.reHeII2, CoolData.reHeIII, CoolData.brem,
      &CoolData.comp, &CoolData.gammah, &CoolData.comp_xray, &CoolData.temp_xray, &CoolData.piHI,
      &CoolData.piHeI, &CoolData.piHeII, BaryonField[HMNum], BaryonField[H2INum],
      BaryonField[H2IINum], BaryonField[DINum], BaryonField[DIINum], BaryonField[HDINum],
      MetalPointer, CoolData.hyd01k, CoolData.h2k01, CoolData.vibh, CoolData.roth, CoolData.rotl,
      CoolData.GP99LowDensityLimit, CoolData.GP99HighDensityLimit, CoolData.HDlte, CoolData.HDlow,
      CoolData.GAHI, CoolData.GAH2, CoolData.GAHe, CoolData.GAHp, CoolData.GAel, CoolData.gas_grain,
      CoolData.metals, &CoolData.NumberOfElectronFracBins, &CoolData.ElectronFracStart,
      &CoolData.ElectronFracEnd, RadiationData.Spectrum[0], &RadiationFieldType,
      &RadiationData.NumberOfFrequencyBins, &RadiationFieldRecomputeMetalRates,
      &RadiationData.RadiationShield, &HIShieldFactor, &HeIShieldFactor, &HeIIShieldFactor, &addRT,
      &RTcoupled, &RTCoupledSolverIntermediateStep, &ierr, &RadiativeTransferHydrogenOnly,
      BaryonField[kphHINum], BaryonField[kphHeINum], BaryonField[kphHeIINum],
      BaryonField[kdissH2INum], BaryonField[gammaNum], &H2OpticalDepthApproximation, &CIECooling,
      &ThreeBodyRate, CoolData.cieco, &CloudyCoolingData.CMBTemperatureFloor,
      &CloudyCoolingData.IncludeCloudyHeating, &CloudyCoolingData.CloudyElectronFractionFactor,
      &CloudyCoolingData.CloudyCoolingGridRank, CloudyCoolingData.CloudyCoolingGridDimension,
      CloudyCoolingData.CloudyCoolingGridParameters[0],
      CloudyCoolingData.CloudyCoolingGridParameters[1],
      CloudyCoolingData.CloudyCoolingGridParameters[2],
      CloudyCoolingData.CloudyCoolingGridParameters[3],
      CloudyCoolingData.CloudyCoolingGridParameters[4], &CloudyCoolingData.CloudyDataSize,
      CloudyCoolingData.CloudyCooling, CloudyCoolingData.CloudyHeating);

  if (ierr) {
    enzo::print(stdout, "GridLeftEdge = {:f} {:f} {:f}\n", GridLeftEdge[0], GridLeftEdge[1],
                GridLeftEdge[2]);
    enzo::print(stdout, "GridRightEdge = {:f} {:f} {:f}\n", GridRightEdge[0], GridRightEdge[1],
                GridRightEdge[2]);
    enzo::print(stdout, "GridDimension = {} {} {}\n", GridDimension[0], GridDimension[1],
                GridDimension[2]);
    ENZO_FAIL("Error in FORTRAN rate/cool solver!\n");
  }

  if (UseMHD) {
    Real B2, v2;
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
