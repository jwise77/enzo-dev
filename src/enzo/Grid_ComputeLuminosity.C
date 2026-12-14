/***********************************************************************
/
/  GRID CLASS (COMPUTE COOLING LUMINOSITY)
/
/  written by: John Wise
/  date:       May, 2008
/  modified1:
/
/  PURPOSE: Modified from grid::ComputeCoolingTime
/
/  RETURNS: luminosity (argument) in units of erg /cm3 /s
/
************************************************************************/

// Compute the cooling luminosity

#include <stdlib.h>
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

/* This parameter controls whether the cooling function recomputes
   the metal cooling rates.  It is reset by RadiationFieldUpdate. */

extern Eint RadiationFieldRecomputeMetalRates;

/* function prototypes */

Eint RadiationFieldCalculateRates(FLOAT Time);
extern "C" void FORTRAN_NAME(cool_multi_lum)(
    Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w, Real *de, Real *HI, Real *HII, Real *HeI,
    Real *HeII, Real *HeIII, Real *lum, Eint *nlum, Real *dx, Eint *in, Eint *jn, Eint *kn,
    Eint *nratec, Eint *iexpand, hydro_method *imethod, Eint *idual, Eint *ispecies, Eint *imetal,
    Eint *imcool, Eint *idim, Eint *is, Eint *js, Eint *ks, Eint *ie, Eint *je, Eint *ke,
    Eint *ih2co, Eint *ipiht, Real *dt, Real *aye, Real *temstart, Real *temend, Real *utem,
    Real *uxyz, Real *uaye, Real *urho, Real *utim, Real *eta1, Real *eta2, Real *gamma,
    Real *ceHIa, Real *ceHeIa, Real *ceHeIIa, Real *ciHIa, Real *ciHeIa, Real *ciHeISa,
    Real *ciHeIIa, Real *reHIIa, Real *reHeII1a, Real *reHeII2a, Real *reHeIIIa, Real *brema,
    Real *compa, Real *comp_xraya, Real *comp_temp, Real *piHI, Real *piHeI, Real *piHeII, Real *HM,
    Real *H2I, Real *H2II, Real *DI, Real *DII, Real *HDI, Real *metal, Real *hyd01ka, Real *h2k01a,
    Real *vibha, Real *rotha, Real *rotla, Real *gpldl, Real *gphdl, Real *HDltea, Real *HDlowa,
    Real *metala, Eint *n_xe, Real *xe_start, Real *xe_end, Real *inutot, Eint *iradfield,
    Eint *nfreq, Eint *imetalregen, Eint *iradshield, Real *avgsighp, Real *avgsighep,
    Real *avgsighe2p, Eint *iradtrans, Real *photogamma);
extern "C" void FORTRAN_NAME(cool_time)(Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w,
                                        Real *cooltime, Eint *in, Eint *jn, Eint *kn, Eint *nratec,
                                        Eint *iexpand, hydro_method *imethod, Eint *idual,
                                        Eint *idim, Eint *is, Eint *js, Eint *ks, Eint *ie,
                                        Eint *je, Eint *ke, Real *dt, Real *aye, Real *temstart,
                                        Real *temend, Real *fh, Real *utem, Real *urho, Real *eta1,
                                        Real *eta2, Real *gamma, Real *coola, Real *mu);

Eint grid::ComputeLuminosity(Real *luminosity, Eint NumberOfLuminosityFields) {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  auto ctx = this->BuildPhysicsContext(enzo::ctx::PhysicsContextOptions::Cooling());

  /* Get easy to handle pointers for each variable. */

  Real *density = BaryonField[ctx.hydro.Dens];
  Real *totalenergy = BaryonField[ctx.hydro.TE];
  Real *gasenergy = BaryonField[ctx.hydro.GE];
  Real *velocity1 = BaryonField[ctx.hydro.Vel1];
  Real *velocity2 = BaryonField[ctx.hydro.Vel2];
  Real *velocity3 = BaryonField[ctx.hydro.Vel3];

  Real afloat = ctx.units.afloat();

  /* Metal cooling codes. */

  Eint MetalCoolingType = FALSE;
  Eint MetalNum = ctx.colours.primary_metal();
  Eint MetalFieldPresent = ctx.colours.has_metals() ? TRUE : FALSE;

  // Double check if there's a metal field when we have metal cooling
  if (MetalCooling == JHW_METAL_COOLING) {
    if (MetalNum != -1)
      MetalCoolingType = JHW_METAL_COOLING;
    else {
      enzo::print(stderr, "Warning: No metal field found.  Turning OFF MetalCooling.\n");
      MetalCooling = FALSE;
      MetalNum = 0;
    }
  }
  if (MetalCooling == CEN_METAL_COOLING) {
    if (MetalNum != -1) {
      MetalCoolingType = CEN_METAL_COOLING;
    } else {
      enzo::print(stderr, "Warning: No metal field found.  Turning OFF MetalCooling.\n");
      MetalCooling = FALSE;
      MetalNum = 0;
    }
  }

  if (MetalCooling == CLOUDY_METAL_COOLING) {
    enzo::print(stderr, "Warning: Cloudy cooling not implemented into projections.\n");
    MetalCooling = FALSE;
    MetalCoolingType = FALSE;
    MetalFieldPresent = FALSE;
    MetalNum = 0;
  }

  if (MetalNum == -1) {
    MetalNum = 0;
  }

  /* Calculate the rates due to the radiation field. */

  if (RadiationFieldCalculateRates(Time + 0.5 * dtFixed) == FAIL) {
    ENZO_FAIL("Error in RadiationFieldCalculateRates.\n");
  }

  /* Set up information for rates which depend on the radiation field.
     Precompute factors for self shielding (this is the cross section * dx). */

  Real HIShieldFactor = RadiationData.HIAveragePhotoHeatingCrossSection *
                        double(ctx.units.LengthUnits) * CellWidth[0][0];
  Real HeIShieldFactor = RadiationData.HeIAveragePhotoHeatingCrossSection *
                         double(ctx.units.LengthUnits) * CellWidth[0][0];
  Real HeIIShieldFactor = RadiationData.HeIIAveragePhotoHeatingCrossSection *
                          double(ctx.units.LengthUnits) * CellWidth[0][0];

  Real CellLength = CellWidth[0][0];

  /* Call the appropriate FORTRAN routine to do the work. */

  if (MultiSpecies)
    FORTRAN_NAME(cool_multi_lum)(
        density, totalenergy, gasenergy, velocity1, velocity2, velocity3,
        BaryonField[ctx.species.De], BaryonField[ctx.species.HI], BaryonField[ctx.species.HII],
        BaryonField[ctx.species.HeI], BaryonField[ctx.species.HeII], BaryonField[ctx.species.HeIII],
        luminosity, &NumberOfLuminosityFields, &CellLength, GridDimension, GridDimension + 1,
        GridDimension + 2, &CoolData.NumberOfTemperatureBins, &ComovingCoordinates, &HydroMethod,
        &DualEnergyFormalism, &MultiSpecies, &MetalFieldPresent, &MetalCoolingType, &GridRank,
        GridStartIndex, GridStartIndex + 1, GridStartIndex + 2, GridEndIndex, GridEndIndex + 1,
        GridEndIndex + 2, &CoolData.ih2co, &CoolData.ipiht, &dtFixed, &afloat,
        &CoolData.TemperatureStart, &CoolData.TemperatureEnd, &ctx.units.TemperatureUnits,
        &ctx.units.LengthUnits, &ctx.units.aUnits, &ctx.units.DensityUnits, &ctx.units.TimeUnits,
        &DualEnergyFormalismEta1, &DualEnergyFormalismEta2, &Gamma, CoolData.ceHI, CoolData.ceHeI,
        CoolData.ceHeII, CoolData.ciHI, CoolData.ciHeI, CoolData.ciHeIS, CoolData.ciHeII,
        CoolData.reHII, CoolData.reHeII1, CoolData.reHeII2, CoolData.reHeIII, CoolData.brem,
        &CoolData.comp, &CoolData.comp_xray, &CoolData.temp_xray, &CoolData.piHI, &CoolData.piHeI,
        &CoolData.piHeII, BaryonField[ctx.species.HM], BaryonField[ctx.species.H2I],
        BaryonField[ctx.species.H2II], BaryonField[ctx.species.DI], BaryonField[ctx.species.DII],
        BaryonField[ctx.species.HDI], BaryonField[MetalNum], CoolData.hyd01k, CoolData.h2k01,
        CoolData.vibh, CoolData.roth, CoolData.rotl, CoolData.GP99LowDensityLimit,
        CoolData.GP99HighDensityLimit, CoolData.HDlte, CoolData.HDlow, CoolData.metals,
        &CoolData.NumberOfElectronFracBins, &CoolData.ElectronFracStart, &CoolData.ElectronFracEnd,
        RadiationData.Spectrum[0], &RadiationFieldType, &RadiationData.NumberOfFrequencyBins,
        &RadiationFieldRecomputeMetalRates, &RadiationData.RadiationShield, &HIShieldFactor,
        &HeIShieldFactor, &HeIIShieldFactor, &RadiativeTransfer, BaryonField[ctx.rt.gamma]);
  else {
#ifdef UNUSED
    FORTRAN_NAME(cool_time)(
        BaryonField[DensNum], BaryonField[TENum], BaryonField[GENum], BaryonField[Vel1Num],
        BaryonField[Vel2Num], BaryonField[Vel3Num], luminosity, GridDimension, GridDimension + 1,
        GridDimension + 2, &CoolData.NumberOfTemperatureBins, &ComovingCoordinates, &HydroMethod,
        &DualEnergyFormalism, &GridRank, GridStartIndex, GridStartIndex + 1, GridStartIndex + 2,
        GridEndIndex, GridEndIndex + 1, GridEndIndex + 2, &dtFixed, &afloat,
        &CoolData.TemperatureStart, &CoolData.TemperatureEnd, &CoolData.HydrogenFractionByMass,
        &TemperatureUnits, &DensityUnits, &DualEnergyFormalismEta1, &DualEnergyFormalismEta2,
        &Gamma, CoolData.EquilibriumRate, &Mu);
#endif

    // TODO: Convert cooling time to luminosity

    ENZO_FAIL("Grid_ComputeLuminosity not ready for MultiSpecies = 0\n");
  }

  return SUCCESS;
}
