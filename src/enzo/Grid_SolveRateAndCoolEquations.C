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
#include "EnzoScratchPool.h"

/* This parameter controls whether the cooling function recomputes
   the metal cooling rates.  It is reset by RadiationFieldUpdate. */

extern Eint RadiationFieldRecomputeMetalRates;

/* function prototypes */

Eint RadiationFieldCalculateRates(FLOAT Time);
double ReturnWallTime();
extern "C" void FORTRAN_NAME(solve_rate_cool)(
    Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w, Real *de, Real *HI, Real *HII, Real *HeI,
    Real *HeII, Real *HeIII, Eint *in, Eint *jn, Eint *kn, Eint *nratec, Eint *iexpand,
    hydro_method *imethod, Eint *idual, Eint *ispecies, Eint *imetal, Eint *imcool, Eint *idust,
    Eint *idim, Eint *is, Eint *js, Eint *ks, Eint *ie, Eint *je, Eint *ke, Eint *ih2co,
    Eint *ipiht, Eint *igammah, FLOAT *dx, Real *dt, Real *aye, Real *redshift, Real *temstart,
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

  auto ctx = this->BuildPhysicsContext(enzo::ctx::PhysicsContextOptions::Cooling());
  enzo::ScratchScope scratch;
  const Eint size = ctx.size;

  /* Get easy to handle pointers for each variable. */

  Real *density = BaryonField[ctx.hydro.Dens];
  Real *totalenergy = this->PrepareMHDStrippedTotalEnergy(size, ctx.hydro, ctx.mhd, scratch);
  Real *gasenergy = BaryonField[ctx.hydro.GE];
  Real *velocity1 = BaryonField[ctx.hydro.Vel1];
  Real *velocity2 = BaryonField[ctx.hydro.Vel2];
  Real *velocity3 = BaryonField[ctx.hydro.Vel3];

  Real afloat = ctx.units.afloat();

  /* Metal cooling codes. */

  Eint MetalFieldPresent = FALSE;
  Real *MetalPointer = this->ResolveTotalMetalField(size, ctx.colours, scratch, MetalFieldPresent);

  // Double check if there's a metal field when we have metal cooling
  if (MetalCooling && MetalFieldPresent == FALSE) {
    if (debug)
      enzo::print(stderr, "Warning: No metal field found.  Turning OFF MetalCooling.\n");
    MetalCooling = FALSE;
  }

  /* Calculate the rates due to the radiation field. */

  if (!GadgetEquilibriumCooling) {
    if (RadiationFieldCalculateRates(Time + 0.5 * dtFixed) == FAIL) {
      ENZO_FAIL("Error in RadiationFieldCalculateRates.");
    }
  }

  /* Set up information for rates which depend on the radiation field.
     Precompute factors for self shielding (this is the cross section * dx). */

  Real HIShieldFactor = RadiationData.HIAveragePhotoHeatingCrossSection *
                        double(ctx.units.LengthUnits) * CellWidth[0][0];
  Real HeIShieldFactor = RadiationData.HeIAveragePhotoHeatingCrossSection *
                         double(ctx.units.LengthUnits) * CellWidth[0][0];
  Real HeIIShieldFactor = RadiationData.HeIIAveragePhotoHeatingCrossSection *
                          double(ctx.units.LengthUnits) * CellWidth[0][0];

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

  FORTRAN_NAME(solve_rate_cool)(
      density, totalenergy, gasenergy, velocity1, velocity2, velocity3, BaryonField[ctx.species.De],
      BaryonField[ctx.species.HI], BaryonField[ctx.species.HII], BaryonField[ctx.species.HeI],
      BaryonField[ctx.species.HeII], BaryonField[ctx.species.HeIII], GridDimension,
      GridDimension + 1, GridDimension + 2, &CoolData.NumberOfTemperatureBins, &ComovingCoordinates,
      &HydroMethod, &DualEnergyFormalism, &MultiSpecies, &MetalFieldPresent, &MetalCooling,
      &H2FormationOnDust, &GridRank, GridStartIndex, GridStartIndex + 1, GridStartIndex + 2,
      GridEndIndex, GridEndIndex + 1, GridEndIndex + 2, &CoolData.ih2co, &CoolData.ipiht,
      &PhotoelectricHeating, CellWidth[0], &dtCool, &afloat, &RadiationFieldRedshift,
      &CoolData.TemperatureStart, &CoolData.TemperatureEnd, &ctx.units.TemperatureUnits,
      &ctx.units.LengthUnits, &ctx.units.aUnits, &ctx.units.DensityUnits, &ctx.units.TimeUnits,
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
      &CoolData.piHeI, &CoolData.piHeII, BaryonField[ctx.species.HM], BaryonField[ctx.species.H2I],
      BaryonField[ctx.species.H2II], BaryonField[ctx.species.DI], BaryonField[ctx.species.DII],
      BaryonField[ctx.species.HDI], MetalPointer, CoolData.hyd01k, CoolData.h2k01, CoolData.vibh,
      CoolData.roth, CoolData.rotl, CoolData.GP99LowDensityLimit, CoolData.GP99HighDensityLimit,
      CoolData.HDlte, CoolData.HDlow, CoolData.GAHI, CoolData.GAH2, CoolData.GAHe, CoolData.GAHp,
      CoolData.GAel, CoolData.gas_grain, CoolData.metals, &CoolData.NumberOfElectronFracBins,
      &CoolData.ElectronFracStart, &CoolData.ElectronFracEnd, RadiationData.Spectrum[0],
      &RadiationFieldType, &RadiationData.NumberOfFrequencyBins, &RadiationFieldRecomputeMetalRates,
      &RadiationData.RadiationShield, &HIShieldFactor, &HeIShieldFactor, &HeIIShieldFactor, &addRT,
      &RTcoupled, &RTCoupledSolverIntermediateStep, &ierr, &RadiativeTransferHydrogenOnly,
      BaryonField[ctx.rt.kphHI], BaryonField[ctx.rt.kphHeI], BaryonField[ctx.rt.kphHeII],
      BaryonField[ctx.rt.kdissH2I], BaryonField[ctx.rt.gamma], &H2OpticalDepthApproximation,
      &CIECooling, &ThreeBodyRate, CoolData.cieco, &CloudyCoolingData.CMBTemperatureFloor,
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

  this->RestoreMHDTotalEnergyAfterCooling(size, ctx.hydro, ctx.mhd, totalenergy);

  return SUCCESS;
}
