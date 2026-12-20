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
#include "EnzoTarget.h"
#include "cooling/RateCoolTypes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "fortran.def"
#include "CosmologyParameters.h"
#include "Gadget.h"
#include "EnzoScratchPool.h"

/* This parameter controls whether the cooling function recomputes
   the metal cooling rates.  It is reset by RadiationFieldUpdate. */

Eint RadiationFieldRecomputeMetalRates = TRUE;

/* function prototypes */

Eint RadiationFieldCalculateRates(FLOAT Time);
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

  auto ctx = this->BuildPhysicsContext(enzo::ctx::PhysicsContextOptions::Cooling());
  enzo::ScratchScope scratch;
  const Eint size = ctx.size;

  Real afloat = ctx.units.afloat();

  /* Metal cooling codes. */

  Eint MetalFieldPresent = (ctx.colours.Metal != -1 || ctx.colours.SNColour != -1) ? TRUE : FALSE;

  // Double check if there's a metal field when we have metal cooling
  if (MetalCooling && MetalFieldPresent == FALSE) {
    if (debug)
      enzo::print(stderr, "Warning: No metal field found.  Turning OFF MetalCooling.\n");
    MetalCooling = FALSE;
  }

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

  Real HIShieldFactor = RadiationData.HIAveragePhotoHeatingCrossSection *
                        double(ctx.units.LengthUnits) * CellWidth[0][0];
  Real HeIShieldFactor = RadiationData.HeIAveragePhotoHeatingCrossSection *
                         double(ctx.units.LengthUnits) * CellWidth[0][0];
  Real HeIIShieldFactor = RadiationData.HeIIAveragePhotoHeatingCrossSection *
                          double(ctx.units.LengthUnits) * CellWidth[0][0];

  /* Call the appropriate routine to solve cooling equations. */

  if (MultiSpecies) {
    // Multispecies cooling
    Eint addRT = (RadiativeTransfer) || (RadiativeTransferFLD);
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
      enzo::cooling::RateCoolFieldIdx fidx{};
      fidx.dens = ctx.hydro.Dens;
      fidx.te = ctx.hydro.TE;
      fidx.ge = DualEnergyFormalism ? ctx.hydro.GE : -1;
      fidx.vel1 = ctx.hydro.Vel1;
      fidx.vel2 = (GridRank > 1) ? ctx.hydro.Vel2 : -1;
      fidx.vel3 = (GridRank > 2) ? ctx.hydro.Vel3 : -1;
      fidx.b1 = UseMHD ? ctx.mhd.B1 : -1;
      fidx.b2 = UseMHD ? ctx.mhd.B2 : -1;
      fidx.b3 = UseMHD ? ctx.mhd.B3 : -1;
      fidx.de = ctx.species.De;
      fidx.hi = ctx.species.HI;
      fidx.hii = ctx.species.HII;
      fidx.hei = ctx.species.HeI;
      fidx.heii = ctx.species.HeII;
      fidx.heiii = ctx.species.HeIII;
      fidx.hm = (MultiSpecies > 1) ? ctx.species.HM : -1;
      fidx.h2i = (MultiSpecies > 1) ? ctx.species.H2I : -1;
      fidx.h2ii = (MultiSpecies > 1) ? ctx.species.H2II : -1;
      fidx.di = (MultiSpecies > 2) ? ctx.species.DI : -1;
      fidx.dii = (MultiSpecies > 2) ? ctx.species.DII : -1;
      fidx.hdi = (MultiSpecies > 2) ? ctx.species.HDI : -1;
      fidx.metal = (ctx.colours.Metal != -1) ? ctx.colours.Metal : -1;
      fidx.sn_colour = (ctx.colours.SNColour != -1) ? ctx.colours.SNColour : -1;
      fidx.photogamma = addRT ? ctx.rt.gamma : -1;

      const enzo::cooling::RateCoolParams rcp = enzo::cooling::build_rate_cool_params(
          GridDimension, GridStartIndex, GridEndIndex, GridRank, dtFixed,
          static_cast<Real>(CellWidth[0][0]), afloat, ctx.units.aUnits, ctx.units.DensityUnits,
          ctx.units.LengthUnits, ctx.units.TemperatureUnits, ctx.units.TimeUnits, MultiSpecies,
          MetalFieldPresent, MetalCooling, H2FormationOnDust, DualEnergyFormalism,
          static_cast<Eint>(HydroMethod), UseMHD, addRT, 0, 0, HIShieldFactor, HeIShieldFactor,
          HeIIShieldFactor, RadiativeCoolingModel);

      Real *slab = on_dev ? this->GetDeviceBaryonSlab() : BaryonSlab_;
      return enzo::cooling::run_multi_cool(slab, static_cast<std::size_t>(BaryonFieldStride_), fidx,
                                           rcp, on_dev);
    }

    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    Real *density = BaryonField[ctx.hydro.Dens];
    Real *totalenergy = this->PrepareMHDStrippedTotalEnergy(size, ctx.hydro, ctx.mhd, scratch);
    Real *gasenergy = BaryonField[ctx.hydro.GE];
    Real *velocity1 = BaryonField[ctx.hydro.Vel1];
    Real *velocity2 = BaryonField[ctx.hydro.Vel2];
    Real *velocity3 = BaryonField[ctx.hydro.Vel3];
    Real *MetalPointer =
        this->ResolveTotalMetalField(size, ctx.colours, scratch, MetalFieldPresent);

    FORTRAN_NAME(multi_cool)(
        density, totalenergy, gasenergy, velocity1, velocity2, velocity3,
        BaryonField[ctx.species.De], BaryonField[ctx.species.HI], BaryonField[ctx.species.HII],
        BaryonField[ctx.species.HeI], BaryonField[ctx.species.HeII], BaryonField[ctx.species.HeIII],
        GridDimension, GridDimension + 1, GridDimension + 2, &CoolData.NumberOfTemperatureBins,
        &ComovingCoordinates, &HydroMethod, &PhotoelectricHeating, &DualEnergyFormalism,
        &MultiSpecies, &MetalFieldPresent, &MetalCooling, &H2FormationOnDust, &GridRank,
        GridStartIndex, GridStartIndex + 1, GridStartIndex + 2, GridEndIndex, GridEndIndex + 1,
        GridEndIndex + 2, &CoolData.ih2co, &CoolData.ipiht, &dtFixed, &afloat,
        &RadiationFieldRedshift, &CoolData.TemperatureStart, &CoolData.TemperatureEnd,
        &ctx.units.TemperatureUnits, &ctx.units.LengthUnits, &ctx.units.aUnits,
        &ctx.units.DensityUnits, &ctx.units.TimeUnits, &DualEnergyFormalismEta1,
        &DualEnergyFormalismEta2, &Gamma, &CoolData.SolarMetalFractionByMass, CoolData.ceHI,
        CoolData.ceHeI, CoolData.ceHeII, CoolData.ciHI, CoolData.ciHeI, CoolData.ciHeIS,
        CoolData.ciHeII, CoolData.reHII, CoolData.reHeII1, CoolData.reHeII2, CoolData.reHeIII,
        CoolData.brem, &CoolData.comp, &CoolData.gammah, &CoolData.comp_xray, &CoolData.temp_xray,
        &CoolData.piHI, &CoolData.piHeI, &CoolData.piHeII, BaryonField[ctx.species.HM],
        BaryonField[ctx.species.H2I], BaryonField[ctx.species.H2II], BaryonField[ctx.species.DI],
        BaryonField[ctx.species.DII], BaryonField[ctx.species.HDI], MetalPointer, CoolData.hyd01k,
        CoolData.h2k01, CoolData.vibh, CoolData.roth, CoolData.rotl, CoolData.GP99LowDensityLimit,
        CoolData.GP99HighDensityLimit, CoolData.HDlte, CoolData.HDlow, CoolData.GAHI, CoolData.GAH2,
        CoolData.GAHe, CoolData.GAHp, CoolData.GAel, CoolData.gas_grain, CoolData.metals,
        &CoolData.NumberOfElectronFracBins, &CoolData.ElectronFracStart, &CoolData.ElectronFracEnd,
        RadiationData.Spectrum[0], &RadiationFieldType, &RadiationData.NumberOfFrequencyBins,
        &RadiationFieldRecomputeMetalRates, &RadiationData.RadiationShield, &HIShieldFactor,
        &HeIShieldFactor, &HeIIShieldFactor, &addRT, BaryonField[ctx.rt.gamma],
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

    this->RestoreMHDTotalEnergyAfterCooling(size, ctx.hydro, ctx.mhd, totalenergy);
  } else if (GadgetEquilibriumCooling == 1) {
    // Gadget cooling
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    Real *density = BaryonField[ctx.hydro.Dens];
    Real *totalenergy = this->PrepareMHDStrippedTotalEnergy(size, ctx.hydro, ctx.mhd, scratch);
    Real *gasenergy = BaryonField[ctx.hydro.GE];
    Real *velocity1 = BaryonField[ctx.hydro.Vel1];
    Real *velocity2 = BaryonField[ctx.hydro.Vel2];
    Real *velocity3 = BaryonField[ctx.hydro.Vel3];

    Eint result = GadgetCalculateCooling(
        density, totalenergy, gasenergy, velocity1, velocity2, velocity3, GridDimension,
        GridDimension + 1, GridDimension + 2, &ComovingCoordinates, &HydroMethod,
        &DualEnergyFormalism, &GridRank, GridStartIndex, GridStartIndex + 1, GridStartIndex + 2,
        GridEndIndex, GridEndIndex + 1, GridEndIndex + 2, &dtFixed, &afloat,
        &CoolData.HydrogenFractionByMass, &ctx.units.TemperatureUnits, &ctx.units.LengthUnits,
        &ctx.units.aUnits, &ctx.units.DensityUnits, &ctx.units.TimeUnits, &Gamma);

    if (result == FAIL) {
      ENZO_FAIL("Error in GadgetCalculateCooling.  Exiting.");
    }

    this->RestoreMHDTotalEnergyAfterCooling(size, ctx.hydro, ctx.mhd, totalenergy);
  } else {
    // Generic cooling
    const bool want_ss_eq = !enzo::cooling::ForceLegacyFortranCooling() &&
                            (RadiativeCoolingModel == 1 || RadiativeCoolingModel == 3);
    const bool on_dev = enzo::target::gpu_active();
    if (want_ss_eq) {
      if (on_dev) {
        this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      } else {
        this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      }
    }
    const bool use_ss_eq = want_ss_eq && BaryonSlab_ != NULL && BaryonFieldStride_ > 0;
    if (use_ss_eq) {
      enzo::cooling::RateCoolFieldIdx fidx{};
      fidx.dens = ctx.hydro.Dens;
      fidx.te = ctx.hydro.TE;
      fidx.ge = DualEnergyFormalism ? ctx.hydro.GE : -1;
      fidx.vel1 = ctx.hydro.Vel1;
      fidx.vel2 = (GridRank > 1) ? ctx.hydro.Vel2 : -1;
      fidx.vel3 = (GridRank > 2) ? ctx.hydro.Vel3 : -1;
      fidx.b1 = UseMHD ? ctx.mhd.B1 : -1;
      fidx.b2 = UseMHD ? ctx.mhd.B2 : -1;
      fidx.b3 = UseMHD ? ctx.mhd.B3 : -1;

      const enzo::cooling::RateCoolParams rcp = enzo::cooling::build_rate_cool_params(
          GridDimension, GridStartIndex, GridEndIndex, GridRank, dtFixed,
          static_cast<Real>(CellWidth[0][0]), afloat, ctx.units.aUnits, ctx.units.DensityUnits,
          ctx.units.LengthUnits, ctx.units.TemperatureUnits, ctx.units.TimeUnits, 0, 0, 0, 0,
          DualEnergyFormalism, static_cast<Eint>(HydroMethod), UseMHD, 0, 0, 0, Real(0.0),
          Real(0.0), Real(0.0), RadiativeCoolingModel);

      Real *slab = on_dev ? this->GetDeviceBaryonSlab() : BaryonSlab_;
      return enzo::cooling::run_solve_cool(slab, static_cast<std::size_t>(BaryonFieldStride_), fidx,
                                           rcp, on_dev);
    }

    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    Real *density = BaryonField[ctx.hydro.Dens];
    Real *totalenergy = this->PrepareMHDStrippedTotalEnergy(size, ctx.hydro, ctx.mhd, scratch);
    Real *gasenergy = BaryonField[ctx.hydro.GE];
    Real *velocity1 = BaryonField[ctx.hydro.Vel1];
    Real *velocity2 = BaryonField[ctx.hydro.Vel2];
    Real *velocity3 = BaryonField[ctx.hydro.Vel3];

    FORTRAN_NAME(solve_cool)(
        density, totalenergy, gasenergy, velocity1, velocity2, velocity3, GridDimension,
        GridDimension + 1, GridDimension + 2, &CoolData.NumberOfTemperatureBins,
        &ComovingCoordinates, &HydroMethod, &RadiativeCoolingModel, &DualEnergyFormalism, &GridRank,
        &PhotoelectricHeating, GridStartIndex, GridStartIndex + 1, GridStartIndex + 2, GridEndIndex,
        GridEndIndex + 1, GridEndIndex + 2, &dtFixed, &afloat, &CoolData.TemperatureStart,
        &CoolData.TemperatureEnd, &CoolData.HydrogenFractionByMass, &ctx.units.TemperatureUnits,
        &ctx.units.LengthUnits, &ctx.units.DensityUnits, &ctx.units.TimeUnits,
        &DualEnergyFormalismEta1, &DualEnergyFormalismEta2, &Gamma, CoolData.EquilibriumRate,
        &CoolData.gammah, &Mu);

    this->RestoreMHDTotalEnergyAfterCooling(size, ctx.hydro, ctx.mhd, totalenergy);
  }

  return SUCCESS;
}
