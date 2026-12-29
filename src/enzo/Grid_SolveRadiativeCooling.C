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
#include "EnzoHydroConfig.h"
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
#include "star/IndividualStarParams.h"

/* This parameter controls whether the cooling function recomputes
   the metal cooling rates.  It is reset by RadiationFieldUpdate. */

int RadiationFieldRecomputeMetalRates = TRUE;

/* function prototypes */

int RadiationFieldCalculateRates(FLOAT Time);
int GadgetCalculateCooling(Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w, int *in, int *jn,
                           int *kn, int *iexpand, hydro_method *imethod, int *idual, int *idim,
                           int *is, int *js, int *ks, int *ie, int *je, int *ke, Real *dt,
                           Real *aye, Real *fh, Real *utem, Real *uxyz, Real *uaye, Real *urho,
                           Real *utim, Real *gamma);

extern "C" void FORTRAN_NAME(multi_cool)(
    Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w, Real *de, Real *HI, Real *HII, Real *HeI,
    Real *HeII, Real *HeIII, int *in, int *jn, int *kn, int *nratec, int *iexpand,
    hydro_method *imethod, int *igammah, int *idual, int *ispecies, int *imetal, int *imcool,
    int *idust, int *idim, int *is, int *js, int *ks, int *ie, int *je, int *ke, int *ih2co,
    int *ipiht, Real *dt, Real *aye, Real *redshift, Real *temstart, Real *temend, Real *utem,
    Real *uxyz, Real *uaye, Real *urho, Real *utim, Real *eta1, Real *eta2, Real *gamma,
    Real *z_solar, Real *ceHIa, Real *ceHeIa, Real *ceHeIIa, Real *ciHIa, Real *ciHeIa,
    Real *ciHeISa, Real *ciHeIIa, Real *reHIIa, Real *reHeII1a, Real *reHeII2a, Real *reHeIIIa,
    Real *brema, Real *compa, Real *gammaha, Real *comp_xraya, Real *comp_temp, Real *piHI,
    Real *piHeI, Real *piHeII, Real *HM, Real *H2I, Real *H2II, Real *DI, Real *DII, Real *HDI,
    Real *metal, Real *hyd01ka, Real *h2k01a, Real *vibha, Real *rotha, Real *rotla, Real *gpldl,
    Real *gphdl, Real *HDltea, Real *HDlowa, Real *gaHIa, Real *gaH2a, Real *gaHea, Real *gaHpa,
    Real *gaela, Real *gasgra, Real *metala, int *n_xe, Real *xe_start, Real *xe_end, Real *inutot,
    int *iradtype, int *nfreq, int *imetalregen, int *iradshield, Real *avgsighp, Real *avgsighep,
    Real *avgsighe2p, int *iradtrans, Real *photogamma, int *ih2optical, int *iciecool,
    Real *ciecoa, int *icmbTfloor, int *iClHeat, Real *clEleFra, int *clGridRank, int *clGridDim,
    Real *clPar1, Real *clPar2, Real *clPar3, Real *clPar4, Real *clPar5, int *clDataSize,
    Real *clCooling, Real *clHeating);

extern "C" void FORTRAN_NAME(solve_cool)(Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w,
                                         int *in, int *jn, int *kn, int *nratec, int *iexpand,
                                         hydro_method *imethod, int *cool_method, int *idual,
                                         int *idim, int *igammah, int *is, int *js, int *ks,
                                         int *ie, int *je, int *ke, Real *dt, Real *aye,
                                         Real *temstart, Real *temend, Real *fh, Real *utem,
                                         Real *uxyz, Real *urho, Real *utim, Real *eta1, Real *eta2,
                                         Real *gamma, Real *coola, Real *gammaha, Real *mu);

// Dispatch radiative cooling and chemical/thermal rate integration for this local grid.
//
// Purpose & Pipeline Role:
//   Selects among four cooling backends over dtFixed (code time): single-source C++/GPU
//   run_multi_cool or legacy Fortran multi_cool (MultiSpecies > 0), Gadget equilibrium cooling
//   (GadgetEquilibriumCooling == 1), and single-source C++/GPU run_solve_cool or legacy Fortran
//   solve_cool (equilibrium cooling models).
//
// Governing Physics & Equations:
//   Updates specific internal energy and optional species mass fractions using radiation-field
//   rates evaluated at midpoint Time + 0.5 * dtFixed and self-shielding optical-depth factors
//   sigma_i * LengthUnits * CellWidth[0][0] (cm^2 * cm = cm^3 per unit number density).
//   Single-source backends handle MHD magnetic energy directly via RateCoolFieldIdx; legacy
//   Fortran and Gadget paths strip 0.5 * B^2 / rho before cooling and restore it afterward.
//
// Algorithm Steps:
//   Step 1: Skip non-local, empty, or cooling-disabled grids; build cooling PhysicsContext,
//           disable MetalCooling if no metal field exists, refresh radiation-field rates
//           (except Gadget mode), and compute HI/HeI/HeII self-shielding factors.
//   Step 2: MultiSpecies branch: prefer run_multi_cool (unless legacy Fortran is forced or
//           CEN_METAL_COOLING is selected); else stage host, strip MHD energy, resolve total
//           metals, call Fortran multi_cool, and restore MHD energy.
//   Step 3: Gadget branch: stage host, strip MHD energy, run GadgetCalculateCooling, and
//           restore MHD energy.
//   Step 4: Generic equilibrium branch: prefer run_solve_cool for models 1 or 3; else stage
//           host, strip MHD energy, call Fortran solve_cool, and restore MHD energy.
//
// MPI / OpenMP / GPU Residency & Conservation Invariants:
//   Runs on owning rank only (ProcessorNumber == MyProcessorNumber). Single-source kernels
//   request host or device residency matching enzo::target::gpu_active() and operate on
//   BaryonSlab_ with stride BaryonFieldStride_. Legacy Fortran/Gadget paths force host
//   residency and preserve magnetic energy in TotalEnergy. Scratch allocations use ScratchScope.
int grid::SolveRadiativeCooling(Real dt_factor, Real time_offset_frac) {
  // Step 1: Skip non-local, baryon-free, or cooling-disabled grids before rate/context setup.

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  if (RadiativeCooling == 0)
    return SUCCESS;

  this->DebugCheck("SolveRadiativeCooling");

  Real dtCool = dt_factor * dtFixed;
  Real evalOffset = time_offset_frac * dtFixed;

  auto ctx_opts = enzo::ctx::PhysicsContextOptions::Cooling(dtCool);
  ctx_opts.expansion_time_policy = enzo::ctx::TimeEvalPolicy::AtCustomTime;
  ctx_opts.custom_time = Time + evalOffset;
  auto ctx = this->BuildPhysicsContext(ctx_opts);
  enzo::ScratchScope scratch;
  const int size = ctx.size;

  Real afloat = ctx.units.afloat();

  /* Metal cooling codes. */

  int MetalFieldPresent = (ctx.colours.Metal != -1 || ctx.colours.SNColour != -1) ? TRUE : FALSE;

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
    if (RadiationFieldCalculateRates(Time + evalOffset) == FAIL) {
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
    // Step 2: Multispecies cooling via single-source slab kernel or legacy Fortran multi_cool.
    int addRT = (RadiativeTransfer) || (RadiativeTransferFLD);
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
      // Populate field-index bundle for the contiguous BaryonSlab_ multi_cool kernel.
      enzo::cooling::RateCoolFieldIdx fidx{};
      fidx.dens = ctx.hydro.Dens;
      fidx.te = ctx.hydro.TE;
      fidx.ge = DualEnergyFormalism ? ctx.hydro.GE : -1;
      fidx.vel1 = ctx.hydro.Vel1;
      fidx.vel2 = (GridRank > 1) ? ctx.hydro.Vel2 : -1;
      fidx.vel3 = (GridRank > 2) ? ctx.hydro.Vel3 : -1;
      fidx.b1 = enzo::hydro::is_mhd(HydroMethod) ? ctx.mhd.B1 : -1;
      fidx.b2 = enzo::hydro::is_mhd(HydroMethod) ? ctx.mhd.B2 : -1;
      fidx.b3 = enzo::hydro::is_mhd(HydroMethod) ? ctx.mhd.B3 : -1;
      fidx.pe_heating =
          (enzo::star::GlobalIndividualStarParams().fuv_heating != 0) ? ctx.rt.peHeating : -1;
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
      fidx.pe_heating =
          (enzo::star::GlobalIndividualStarParams().fuv_heating != 0) ? ctx.rt.peHeating : -1;

      // Pack scalar physics/unit parameters and dispatch on host or device slab.
      const enzo::cooling::RateCoolParams rcp = enzo::cooling::build_rate_cool_params(
          GridDimension, GridStartIndex, GridEndIndex, GridRank, dtCool,
          static_cast<Real>(CellWidth[0][0]), afloat, ctx.units.aUnits, ctx.units.DensityUnits,
          ctx.units.LengthUnits, ctx.units.TemperatureUnits, ctx.units.TimeUnits, MultiSpecies,
          MetalFieldPresent, MetalCooling, H2FormationOnDust, DualEnergyFormalism,
          static_cast<int>(HydroMethod), enzo::hydro::is_mhd(HydroMethod), addRT, 0, 0,
          HIShieldFactor, HeIShieldFactor, HeIIShieldFactor, RadiativeCoolingModel);

      Real *slab = on_dev ? this->GetDeviceBaryonSlab() : BaryonSlab_;
      return enzo::cooling::run_multi_cool(slab, static_cast<std::size_t>(BaryonFieldStride_), fidx,
                                           rcp, on_dev);
    }

    // Fallback path: stage to host and strip MHD magnetic energy before Fortran multi_cool.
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
        GridEndIndex + 2, &CoolData.ih2co, &CoolData.ipiht, &dtCool, &afloat,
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
        // RT photoheating, H2 optical-depth, CIE cooling, and Cloudy table arguments.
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
    // Step 3: Gadget equilibrium cooling (host residency with MHD energy strip/restore).
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    Real *density = BaryonField[ctx.hydro.Dens];
    Real *totalenergy = this->PrepareMHDStrippedTotalEnergy(size, ctx.hydro, ctx.mhd, scratch);
    Real *gasenergy = BaryonField[ctx.hydro.GE];
    Real *velocity1 = BaryonField[ctx.hydro.Vel1];
    Real *velocity2 = BaryonField[ctx.hydro.Vel2];
    Real *velocity3 = BaryonField[ctx.hydro.Vel3];

    int result = GadgetCalculateCooling(
        density, totalenergy, gasenergy, velocity1, velocity2, velocity3, GridDimension,
        GridDimension + 1, GridDimension + 2, &ComovingCoordinates, &HydroMethod,
        &DualEnergyFormalism, &GridRank, GridStartIndex, GridStartIndex + 1, GridStartIndex + 2,
        GridEndIndex, GridEndIndex + 1, GridEndIndex + 2, &dtCool, &afloat,
        &CoolData.HydrogenFractionByMass, &ctx.units.TemperatureUnits, &ctx.units.LengthUnits,
        &ctx.units.aUnits, &ctx.units.DensityUnits, &ctx.units.TimeUnits, &Gamma);

    if (result == FAIL) {
      ENZO_FAIL("Error in GadgetCalculateCooling.  Exiting.");
    }

    this->RestoreMHDTotalEnergyAfterCooling(size, ctx.hydro, ctx.mhd, totalenergy);
  } else {
    // Step 4: Generic equilibrium cooling via single-source kernel or legacy Fortran solve_cool.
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
      // Populate field-index bundle for the contiguous BaryonSlab_ solve_cool kernel.
      enzo::cooling::RateCoolFieldIdx fidx{};
      fidx.dens = ctx.hydro.Dens;
      fidx.te = ctx.hydro.TE;
      fidx.ge = DualEnergyFormalism ? ctx.hydro.GE : -1;
      fidx.vel1 = ctx.hydro.Vel1;
      fidx.vel2 = (GridRank > 1) ? ctx.hydro.Vel2 : -1;
      fidx.vel3 = (GridRank > 2) ? ctx.hydro.Vel3 : -1;
      fidx.b1 = enzo::hydro::is_mhd(HydroMethod) ? ctx.mhd.B1 : -1;
      fidx.b2 = enzo::hydro::is_mhd(HydroMethod) ? ctx.mhd.B2 : -1;
      fidx.b3 = enzo::hydro::is_mhd(HydroMethod) ? ctx.mhd.B3 : -1;
      fidx.pe_heating =
          (enzo::star::GlobalIndividualStarParams().fuv_heating != 0) ? ctx.rt.peHeating : -1;

      // Pack scalar physics/unit parameters and dispatch on host or device slab.
      const enzo::cooling::RateCoolParams rcp = enzo::cooling::build_rate_cool_params(
          GridDimension, GridStartIndex, GridEndIndex, GridRank, dtCool,
          static_cast<Real>(CellWidth[0][0]), afloat, ctx.units.aUnits, ctx.units.DensityUnits,
          ctx.units.LengthUnits, ctx.units.TemperatureUnits, ctx.units.TimeUnits, 0, 0, 0, 0,
          DualEnergyFormalism, static_cast<int>(HydroMethod), enzo::hydro::is_mhd(HydroMethod), 0,
          0, 0, Real(0.0), Real(0.0), Real(0.0), RadiativeCoolingModel);

      Real *slab = on_dev ? this->GetDeviceBaryonSlab() : BaryonSlab_;
      return enzo::cooling::run_solve_cool(slab, static_cast<std::size_t>(BaryonFieldStride_), fidx,
                                           rcp, on_dev);
    }

    // Fallback path: stage to host and strip MHD magnetic energy before Fortran solve_cool.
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
        GridEndIndex + 1, GridEndIndex + 2, &dtCool, &afloat, &CoolData.TemperatureStart,
        &CoolData.TemperatureEnd, &CoolData.HydrogenFractionByMass, &ctx.units.TemperatureUnits,
        &ctx.units.LengthUnits, &ctx.units.DensityUnits, &ctx.units.TimeUnits,
        &DualEnergyFormalismEta1, &DualEnergyFormalismEta2, &Gamma, CoolData.EquilibriumRate,
        &CoolData.gammah, &Mu);

    this->RestoreMHDTotalEnergyAfterCooling(size, ctx.hydro, ctx.mhd, totalenergy);
  }

  return SUCCESS;
}
