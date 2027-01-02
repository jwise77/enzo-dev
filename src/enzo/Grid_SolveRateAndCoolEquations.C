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
#include <cstdlib>
#include <vector>
#include "ErrorExceptions.h"
#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "mpi/EnzoMpi.h"
#include "lb/EnzoLoadBalanceConfig.h"
#include "cooling/CoupledDust.h"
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

extern int RadiationFieldRecomputeMetalRates;

/* function prototypes */

int RadiationFieldCalculateRates(FLOAT Time);
double ReturnWallTime();
extern "C" void FORTRAN_NAME(solve_rate_cool)(
    Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w, Real *de, Real *HI, Real *HII, Real *HeI,
    Real *HeII, Real *HeIII, int *in, int *jn, int *kn, int *nratec, int *iexpand,
    hydro_method *imethod, int *idual, int *ispecies, int *imetal, int *imcool, int *idust,
    int *idim, int *is, int *js, int *ks, int *ie, int *je, int *ke, int *imax, int *ih2co,
    int *ipiht, int *igammah, Real *dx, Real *dt, Real *aye, Real *redshift, Real *temstart,
    Real *temend, Real *utem, Real *uxyz, Real *uaye, Real *urho, Real *utim, Real *eta1,
    Real *eta2, Real *gamma, Real *fh, Real *dtoh, Real *z_solar, Real *k1a, Real *k2a, Real *k3a,
    Real *k4a, Real *k5a, Real *k6a, Real *k7a, Real *k8a, Real *k9a, Real *k10a, Real *k11a,
    Real *k12a, Real *k13a, Real *k13dda, Real *k14a, Real *k15a, Real *k16a, Real *k17a,
    Real *k18a, Real *k19a, Real *k22a, Real *k24, Real *k25, Real *k26, Real *k27, Real *k28,
    Real *k29, Real *k30, Real *k31, Real *k50a, Real *k51a, Real *k52a, Real *k53a, Real *k54a,
    Real *k55a, Real *k56a, int *ndratec, Real *dtemstart, Real *dtemend, Real *h2dusta,
    Real *ncrna, Real *ncrd1a, Real *ncrd2a, Real *ceHIa, Real *ceHeIa, Real *ceHeIIa, Real *ciHIa,
    Real *ciHeIa, Real *ciHeISa, Real *ciHeIIa, Real *reHIIa, Real *reHeII1a, Real *reHeII2a,
    Real *reHeIIIa, Real *brema, Real *compa, Real *gammaha, Real *comp_xraya, Real *comp_temp,
    Real *piHI, Real *piHeI, Real *piHeII, Real *HM, Real *H2I, Real *H2II, Real *DI, Real *DII,
    Real *HDI, Real *metal, Real *hyd01ka, Real *h2k01a, Real *vibha, Real *rotha, Real *rotla,
    Real *gpldl, Real *gphdl, Real *HDltea, Real *HDlowa, Real *gaHIa, Real *gaH2a, Real *gaHea,
    Real *gaHpa, Real *gaela, Real *gasgra, Real *metala, int *n_xe, Real *xe_start, Real *xe_end,
    Real *inutot, int *iradtype, int *nfreq, int *imetalregen, int *iradshield, Real *avgsighp,
    Real *avgsighep, Real *avgsighe2p, int *iradtrans, int *iradcoupled, int *iradstep, int *ierr,
    int *irt_honly, Real *kphHI, Real *kphHeI, Real *kphHeII, Real *kdissH2I, Real *photogamma,
    int *ih2optical, int *ih2limiter, int *iciecool, int *ithreebody, Real *ciecoa, int *icmbTfloor,
    int *iClHeat, Real *clEleFra, int *clGridRank, int *clGridDim, Real *clPar1, Real *clPar2,
    Real *clPar3, Real *clPar4, Real *clPar5, int *clDataSize, Real *clCooling, Real *clHeating);

// Purpose: Advances multi-species chemical abundances and radiative
// heating/cooling for one grid, selecting the single-source C++/GPU solver
// (run_solve_rate_cool) or the legacy Fortran solve_rate_cool fallback.
//
// Units & Epochs: Uses dtCool = dtPhoton when TRANSFER is defined and
// RTCoupledSolverIntermediateStep == TRUE, else dtFixed. Evaluates units
// at grid Time, expansion factor a and RadiationFieldCalculateRates at
// Time + 0.5 * dtCool (unless GadgetEquilibriumCooling), and computes
// self-shielding column factors sigma * LengthUnits * CellWidth[0][0].
// Globally disables MetalCooling if no metal field is present.
//
// Algorithm Steps:
//   Step 1: Choose dtCool, build cooling context, check metals, refresh
//           radiation rates, and compute self-shielding factors.
//   Step 2: Execute single-source C++/GPU solver when enabled and backed
//           by a contiguous BaryonSlab_.
//   Step 3: Otherwise run host Fortran solve_rate_cool with MHD-stripped
//           total energy and merged metal field, then restore MHD energy.
//
// Residency & Invariants: Single-source path requests kBaryons read-write
// on device when gpu_active() (else host) for zero steady-state transfers.
// Fortran fallback (forced or CEN_METAL_COOLING) runs strictly on host.
int grid::SolveRateAndCoolEquations(int RTCoupledSolverIntermediateStep, Real dt_factor,
                                    Real time_offset_frac) {
  /* Return if this doesn't concern us. */
  if (!(MultiSpecies && RadiativeCooling))
    return SUCCESS;

  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  this->DebugCheck("SolveRadiativeCooling");

  // Step 1: Select dtCool, build cooling context, and check metal fields.
  Real dtCool = dt_factor * dtFixed;
  Real evalOffset = time_offset_frac * dtFixed;
#ifdef TRANSFER
  if (RTCoupledSolverIntermediateStep == TRUE) {
    dtCool = dtPhoton;
    evalOffset = Real(0.5) * dtPhoton;
  }
#endif

  auto ctx_opts = enzo::ctx::PhysicsContextOptions::Cooling(dtCool);
  ctx_opts.expansion_time_policy = enzo::ctx::TimeEvalPolicy::AtCustomTime;
  ctx_opts.custom_time = Time + evalOffset;
  auto ctx = this->BuildPhysicsContext(ctx_opts);
  enzo::ScratchScope scratch;
  const int size = ctx.size;

  int MaxDimension = 0;
  for (int dim = 0; dim < GridRank; dim++) {
    MaxDimension = enzo::max(MaxDimension, GridDimension[dim]);
  }

  Real afloat = ctx.units.afloat();

  /* Metal cooling codes. */

  int MetalFieldPresent = ctx.colours.has_metals() ? TRUE : FALSE;

  // Double check if there's a metal field when we have metal cooling
  if (MetalCooling && MetalFieldPresent == FALSE) {
    if (debug)
      enzo::print(stderr, "Warning: No metal field found.  Turning OFF MetalCooling.\n");
    MetalCooling = FALSE;
  }

  /* Calculate the rates due to the radiation field. */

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

  /* Call the solver to solve cooling equations. */

  int ierr = 0;
  int addRT = (RadiativeTransfer) || (RadiativeTransferFLD);
  int RTcoupled = RadiativeTransferCoupledRateSolver;
  if ((RadiativeTransferFLD) && (RadiativeTransfer == 0))
    RTcoupled = 0;  // disable if using FLD and not ray-tracing

  Real dx_val = static_cast<Real>(CellWidth[0][0]);

  // Step 2: Single-source C++/GPU rate & cooling solver (0 B steady-state).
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
    fidx.b1 = enzo::hydro::is_mhd(HydroMethod) ? ctx.mhd.B1 : -1;
    fidx.b2 = enzo::hydro::is_mhd(HydroMethod) ? ctx.mhd.B2 : -1;
    fidx.b3 = enzo::hydro::is_mhd(HydroMethod) ? ctx.mhd.B3 : -1;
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
    fidx.metal = ctx.colours.Metal;
    fidx.sn_colour = ctx.colours.SNColour;
    // Populate RT rates; fall back to optically thin LW kdissH2I if no RT.
    fidx.kphHI = addRT ? ctx.rt.kphHI : -1;
    fidx.kphHeI = (addRT && RadiativeTransferHydrogenOnly == FALSE) ? ctx.rt.kphHeI : -1;
    fidx.kphHeII = (addRT && RadiativeTransferHydrogenOnly == FALSE) ? ctx.rt.kphHeII : -1;
    const auto &indiv_p = enzo::star::GlobalIndividualStarParams();
    const bool ot_lw_only = (!addRT && MultiSpecies > 1 && indiv_p.lw_radiation != 0);
    fidx.kdissH2I = (addRT && MultiSpecies > 1)
                        ? ctx.rt.kdissH2I
                        : (ot_lw_only ? FindField(kdissH2I, FieldType, NumberOfBaryonFields) : -1);
    fidx.photogamma = addRT ? ctx.rt.gamma : -1;
    fidx.pe_heating = (indiv_p.fuv_heating != 0) ? ctx.rt.peHeating : -1;
    enzo::cooling::populate_coupled_dust_field_idx(FieldType, NumberOfBaryonFields, fidx);

    // Assemble scalar cooling/EOS/RT parameters and launch solver on slab.
    const enzo::cooling::RateCoolParams rcp = enzo::cooling::build_rate_cool_params(
        GridDimension, GridStartIndex, GridEndIndex, GridRank, dtCool, dx_val, afloat,
        ctx.units.aUnits, ctx.units.DensityUnits, ctx.units.LengthUnits, ctx.units.TemperatureUnits,
        ctx.units.TimeUnits, MultiSpecies, MetalFieldPresent, MetalCooling, H2FormationOnDust,
        DualEnergyFormalism, static_cast<int>(HydroMethod), enzo::hydro::is_mhd(HydroMethod), addRT,
        RTcoupled, RTCoupledSolverIntermediateStep, HIShieldFactor, HeIShieldFactor,
        HeIIShieldFactor, RadiativeCoolingModel);

    Real *slab = on_dev ? this->GetDeviceBaryonSlab() : BaryonSlab_;
    return enzo::cooling::run_solve_rate_cool(slab, static_cast<std::size_t>(BaryonFieldStride_),
                                              fidx, rcp, on_dev);
  }

  // Step 3: Legacy host Fortran fallback; strip magnetic energy from TE.
  if (enzo::dust::IsCoupledDustEnabled()) {
    ENZO_FAIL(
        "CoupledDust = 1 requires Enzo's single-source C++/GPU chemistry solver (slab-backed "
        "baryons with MetalCooling != CEN_METAL_COOLING and ENZO_COOL_LEGACY_FORTRAN=0).\n");
  }
  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  Real *density = BaryonField[ctx.hydro.Dens];
  Real *totalenergy = this->PrepareMHDStrippedTotalEnergy(size, ctx.hydro, ctx.mhd, scratch);
  Real *gasenergy = BaryonField[ctx.hydro.GE];
  Real *velocity1 = BaryonField[ctx.hydro.Vel1];
  Real *velocity2 = BaryonField[ctx.hydro.Vel2];
  Real *velocity3 = BaryonField[ctx.hydro.Vel3];
  Real *MetalPointer = this->ResolveTotalMetalField(size, ctx.colours, scratch, MetalFieldPresent);

  // Invoke Fortran solve_rate_cool with full rate/cooling/Cloudy tables.
  FORTRAN_NAME(solve_rate_cool)(
      density, totalenergy, gasenergy, velocity1, velocity2, velocity3, BaryonField[ctx.species.De],
      BaryonField[ctx.species.HI], BaryonField[ctx.species.HII], BaryonField[ctx.species.HeI],
      BaryonField[ctx.species.HeII], BaryonField[ctx.species.HeIII], GridDimension,
      GridDimension + 1, GridDimension + 2, &CoolData.NumberOfTemperatureBins, &ComovingCoordinates,
      &HydroMethod, &DualEnergyFormalism, &MultiSpecies, &MetalFieldPresent, &MetalCooling,
      &H2FormationOnDust, &GridRank, GridStartIndex, GridStartIndex + 1, GridStartIndex + 2,
      GridEndIndex, GridEndIndex + 1, GridEndIndex + 2, &MaxDimension, &CoolData.ih2co,
      &CoolData.ipiht, &PhotoelectricHeating, &dx_val, &dtCool, &afloat, &RadiationFieldRedshift,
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
      // Photoheating, molecular/metal cooling, RT, and Cloudy lookup tables.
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
      &H2ChemistryTimestepLimiter, &CIECooling, &ThreeBodyRate, CoolData.cieco,
      &CloudyCoolingData.CMBTemperatureFloor, &CloudyCoolingData.IncludeCloudyHeating,
      &CloudyCoolingData.CloudyElectronFractionFactor, &CloudyCoolingData.CloudyCoolingGridRank,
      CloudyCoolingData.CloudyCoolingGridDimension,
      CloudyCoolingData.CloudyCoolingGridParameters[0],
      CloudyCoolingData.CloudyCoolingGridParameters[1],
      CloudyCoolingData.CloudyCoolingGridParameters[2],
      CloudyCoolingData.CloudyCoolingGridParameters[3],
      CloudyCoolingData.CloudyCoolingGridParameters[4], &CloudyCoolingData.CloudyDataSize,
      CloudyCoolingData.CloudyCooling, CloudyCoolingData.CloudyHeating);

  // Abort with grid bounds on solver error; restore MHD magnetic energy.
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

// Purpose: Batches device-resident grids into one multi-grid GPU launch
// (enzo::cooling::run_solve_rate_cool_batch) to amortize kernel-launch
// overhead while falling back per grid for non-slab or CPU/legacy modes.
//
// Units & Caching: Caches expansion factor a, aUnits, CGS units, and
// RadiationFieldCalculateRates(gtime + 0.5 * dtCool) across grids sharing
// identical (gtime, dtCool). Derives dx_val from active extent
// (right[0] - left[0]) / (end_idx[0] - start_idx[0] + 1).
//
// Algorithm Steps:
//   Step 1: Fall back sequentially to SolveRateAndCoolEquations when
//           single-source cooling or GPU execution is unavailable.
//   Step 2: Ensure owned grids are on device (deferring non-slab grids to
//           fallback_grids) and refresh cached time/unit/radiation state.
//   Step 3: Identify hydro/species/RT/colour indices, disable MetalCooling
//           if metals are missing, and build RateCoolBatchItem descriptors.
//   Step 4: Launch run_solve_rate_cool_batch (recording warp substeps when
//           LoadBalancing == 5) and run deferred fallback grids sequentially.
//
// Residency & Invariants: Requests kBaryons read-write on device for every
// owned non-empty grid added to batch_items.
int EnzoSolveRateAndCoolEquationsBatch(grid **Grids, int NumberOfGrids,
                                       int RTCoupledSolverIntermediateStep, Real dt_factor,
                                       Real time_offset_frac) {
  if (!(MultiSpecies && RadiativeCooling) || NumberOfGrids <= 0 || Grids == NULL)
    return SUCCESS;

  // Step 1: Delegate sequentially when single-source C++/GPU path is inactive.
  const bool want_ss_cool =
      !enzo::cooling::ForceLegacyFortranCooling() && (MetalCooling != CEN_METAL_COOLING);
  const bool on_dev = enzo::target::gpu_active();
  if (!want_ss_cool) {
    for (int gi = 0; gi < NumberOfGrids; ++gi) {
      if (Grids[gi] != NULL) {
        if (Grids[gi]->SolveRateAndCoolEquations(RTCoupledSolverIntermediateStep, dt_factor,
                                                 time_offset_frac) == FAIL)
          return FAIL;
      }
    }
    return SUCCESS;
  }

  int addRT = (RadiativeTransfer) || (RadiativeTransferFLD);
  int RTcoupled = RadiativeTransferCoupledRateSolver;
  if ((RadiativeTransferFLD) && (RadiativeTransfer == 0))
    RTcoupled = 0;

  thread_local std::vector<enzo::cooling::RateCoolBatchItem> batch_items;
  thread_local std::vector<grid *> batch_grids;
  thread_local std::vector<grid *> fallback_grids;
  batch_items.clear();
  batch_grids.clear();
  fallback_grids.clear();
  batch_items.reserve(static_cast<std::size_t>(NumberOfGrids));
  batch_grids.reserve(static_cast<std::size_t>(NumberOfGrids));

  // Step 2a: Precompute epoch-shared cosmology, CGS units, radiation rates, and template
  // RateCoolParams once per unique (gtime, dtCool) pair so Pass 2b runs fully parallel.
  struct RateCoolEpochTemplate {
    FLOAT gtime = FLOAT(0.0);
    Real dt_cool = Real(0.0);
    double len_units = 1.0;
    double d_xbase1 = 1.0;
    double hi_shield_base = 0.0;
    double hei_shield_base = 0.0;
    double heii_shield_base = 0.0;
    enzo::cooling::RateCoolParams params{};
  };

  thread_local std::vector<RateCoolEpochTemplate> epochs;
  epochs.clear();
  epochs.reserve(16);
  enzo::ScratchScope scratch_cool;
  int *const grid_epoch = scratch_cool.alloc<int>(static_cast<std::size_t>(NumberOfGrids));
  std::fill_n(grid_epoch, static_cast<std::size_t>(NumberOfGrids), -1);
  const int base_metal_cooling = MetalCooling;
  const int use_mhd_int = enzo::hydro::is_mhd(HydroMethod) ? 1 : 0;
  const auto &indiv_p = enzo::star::GlobalIndividualStarParams();
  const bool ot_lw_only = (!addRT && MultiSpecies > 1 && indiv_p.lw_radiation != 0);
  const bool coupled_dust_on = enzo::dust::IsCoupledDustEnabled();
  const bool need_ft_scan = ot_lw_only || (indiv_p.fuv_heating != 0) || coupled_dust_on;

  for (int gi = 0; gi < NumberOfGrids; ++gi) {
    grid *g = Grids[gi];
    if (g == NULL || g->ReturnProcessorNumber() != MyProcessorNumber ||
        g->ReturnNumberOfBaryonFields() == 0) {
      continue;
    }
    const FLOAT gtime = g->ReturnTime();
    Real dtCool = dt_factor * g->ReturnTimeStep();
    Real evalOffset = time_offset_frac * g->ReturnTimeStep();
#ifdef TRANSFER
    if (RTCoupledSolverIntermediateStep == TRUE) {
      dtCool = dtPhoton;
      evalOffset = Real(0.5) * dtPhoton;
    }
#endif
    int ep_idx = -1;
    for (int e = 0; e < static_cast<int>(epochs.size()); ++e) {
      if (epochs[static_cast<std::size_t>(e)].gtime == gtime &&
          epochs[static_cast<std::size_t>(e)].dt_cool == dtCool) {
        ep_idx = e;
        break;
      }
    }
    if (ep_idx < 0) {
      FLOAT a = 1.0, dadt = 0.0;
      Real aUnits = Real(1.0);
      if (ComovingCoordinates) {
        if (CosmologyComputeExpansionFactor(gtime + evalOffset, &a, &dadt) == FAIL) {
          ENZO_FAIL("Error in CosmologyComputeExpansionFactors.");
        }
        aUnits = Real(1.0) / Real(1.0 + InitialRedshift);
      }
      const Real afloat = static_cast<Real>(a);
      Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1,
           TimeUnits = 1;
      if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                   gtime) == FAIL) {
        ENZO_FAIL("Error in GetUnits.");
      }
      if (!GadgetEquilibriumCooling) {
        if (RadiationFieldCalculateRates(gtime + evalOffset) == FAIL) {
          ENZO_FAIL("Error in RadiationFieldCalculateRates.");
        }
      }
      RateCoolEpochTemplate ep{};
      ep.gtime = gtime;
      ep.dt_cool = dtCool;
      ep.len_units = static_cast<double>(LengthUnits);
      ep.d_xbase1 = ep.len_units / (static_cast<double>(afloat) * static_cast<double>(aUnits));
      ep.hi_shield_base =
          static_cast<double>(RadiationData.HIAveragePhotoHeatingCrossSection) * ep.len_units;
      ep.hei_shield_base =
          static_cast<double>(RadiationData.HeIAveragePhotoHeatingCrossSection) * ep.len_units;
      ep.heii_shield_base =
          static_cast<double>(RadiationData.HeIIAveragePhotoHeatingCrossSection) * ep.len_units;
      const int dummy_dims[3] = {1, 1, 1};
      const int dummy_zero[3] = {0, 0, 0};
      ep.params = enzo::cooling::build_rate_cool_params(
          dummy_dims, dummy_zero, dummy_zero, 3, dtCool, Real(1.0), afloat, aUnits, DensityUnits,
          LengthUnits, TemperatureUnits, TimeUnits, MultiSpecies, TRUE, base_metal_cooling,
          H2FormationOnDust, DualEnergyFormalism, static_cast<int>(HydroMethod), use_mhd_int, addRT,
          RTcoupled, RTCoupledSolverIntermediateStep, Real(0.0), Real(0.0), Real(0.0),
          RadiativeCoolingModel);
      ep_idx = static_cast<int>(epochs.size());
      epochs.push_back(ep);
    }
    grid_epoch[static_cast<std::size_t>(gi)] = ep_idx;
  }

  // Step 2b: Gather device/host batch descriptors in parallel directly into `batch_items`
  // (eliminating the ~11 MB serial `batch_items.push_back(sl.item)` copy on 30k-grid RT_Coupled
  // steps when all grids are eligible). Only parallelize RequireOnDevice when grids are already
  // device-valid (avoids parallel H2D).
  struct CoolPrepMeta {
    std::uint8_t kind = 0;  // 0=skip, 1=batch, 2=fallback
    std::uint8_t err = 0;   // 1=phys, 2=species, 3=colour
    std::uint8_t missing_metal = 0;
  };
  CoolPrepMeta *const prep_meta =
      scratch_cool.alloc<CoolPrepMeta>(static_cast<std::size_t>(NumberOfGrids));
  batch_items.resize(static_cast<std::size_t>(NumberOfGrids));

  // Pre-resolve common baryon/species/RT/colour layout once from the first local grid so
  // 37k-grid RT_Coupled and level cooling batches avoid 4x linear FieldType scans per grid.
  struct RefCoolFieldLayout {
    bool valid = false;
    int nbf = 0;
    int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
    int B1Num = 0, B2Num = 0, B3Num = 0;
    int DeNum = -1, HINum = -1, HIINum = -1, HeINum = -1, HeIINum = -1, HeIIINum = -1;
    int HMNum = -1, H2INum = -1, H2IINum = -1, DINum = -1, DIINum = -1, HDINum = -1;
    int kphHINum = -1, gammaNum = -1, kphHeINum = -1, kphHeIINum = -1;
    int kdissH2INum = -1, kphHMNum = -1, kdissH2IINum = -1;
    enzo::ctx::ColourFieldIndices colours{};
    int kdiss_ft = -1, pe_ft = -1;
    enzo::cooling::RateCoolFieldIdx dust_fidx{};
  };
  RefCoolFieldLayout ref_fl{};
  for (int gi = 0; gi < NumberOfGrids; ++gi) {
    if (grid_epoch[static_cast<std::size_t>(gi)] < 0) {
      continue;
    }
    grid *g0 = Grids[gi];
    const int nbf0 = g0->ReturnNumberOfBaryonFields();
    if (nbf0 <= 0 || nbf0 > MAX_NUMBER_OF_BARYON_FIELDS) {
      continue;
    }
    if (g0->IdentifyPhysicalQuantities(ref_fl.DensNum, ref_fl.GENum, ref_fl.Vel1Num, ref_fl.Vel2Num,
                                       ref_fl.Vel3Num, ref_fl.TENum, ref_fl.B1Num, ref_fl.B2Num,
                                       ref_fl.B3Num) == FAIL) {
      break;
    }
    if (g0->IdentifySpeciesFields(ref_fl.DeNum, ref_fl.HINum, ref_fl.HIINum, ref_fl.HeINum,
                                  ref_fl.HeIINum, ref_fl.HeIIINum, ref_fl.HMNum, ref_fl.H2INum,
                                  ref_fl.H2IINum, ref_fl.DINum, ref_fl.DIINum,
                                  ref_fl.HDINum) == FAIL) {
      break;
    }
    g0->IdentifyRadiativeTransferFields(ref_fl.kphHINum, ref_fl.gammaNum, ref_fl.kphHeINum,
                                        ref_fl.kphHeIINum, ref_fl.kdissH2INum, ref_fl.kphHMNum,
                                        ref_fl.kdissH2IINum);
    if (g0->IdentifyColourFields(ref_fl.colours.SNColour, ref_fl.colours.Metal,
                                 ref_fl.colours.MetalIa, ref_fl.colours.MetalII,
                                 ref_fl.colours.MBHColour, ref_fl.colours.Galaxy1Colour,
                                 ref_fl.colours.Galaxy2Colour) == FAIL) {
      break;
    }
    g0->ReturnFieldType(ref_fl.ft);
    ref_fl.nbf = nbf0;
    if (need_ft_scan) {
      ref_fl.kdiss_ft = FindField(kdissH2I, ref_fl.ft, nbf0);
      ref_fl.pe_ft = FindField(PeHeatingRate, ref_fl.ft, nbf0);
      if (coupled_dust_on) {
        enzo::cooling::populate_coupled_dust_field_idx(ref_fl.ft, nbf0, ref_fl.dust_fidx);
      }
    }
    ref_fl.valid = true;
    break;
  }

  bool all_dev_ready = on_dev;
  if (on_dev && NumberOfGrids >= 64) {
    for (int gi = 0; gi < NumberOfGrids; ++gi) {
      if (grid_epoch[static_cast<std::size_t>(gi)] >= 0 &&
          !Grids[gi]->GetDeviceState().is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
        all_dev_ready = false;
        break;
      }
    }
  }
  [[maybe_unused]] const bool par_prep = (NumberOfGrids >= 64) && (!on_dev || all_dev_ready);

  enzo::cooling::RateCoolBatchItem *const items_p = batch_items.data();
  CoolPrepMeta *const meta_p = prep_meta;
  const RateCoolEpochTemplate *const epochs_p = epochs.data();
#ifdef _OPENMP
#pragma omp parallel for if (par_prep) schedule(static)
#endif
  for (int gi = 0; gi < NumberOfGrids; ++gi) {
    CoolPrepMeta &sl = meta_p[gi];
    sl.kind = 0;
    sl.err = 0;
    sl.missing_metal = 0;
    const int ep_idx = grid_epoch[static_cast<std::size_t>(gi)];
    if (ep_idx < 0) {
      continue;
    }
    grid *g = Grids[gi];

    if (on_dev) {
      if (!g->IsBaryonsStrictlyDeviceResident()) {
        g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      }
    } else {
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    }
    Real *slab = on_dev ? g->GetDeviceBaryonSlab() : g->GetBaryonSlabHost();
    const std::size_t fstride = static_cast<std::size_t>(g->GetBaryonFieldStride());
    if (slab == nullptr || fstride == 0) {
      sl.kind = 2;
      continue;
    }

    int rank = 0;
    int dims[MAX_DIMENSION] = {1, 1, 1};
    FLOAT left[MAX_DIMENSION] = {0, 0, 0};
    FLOAT right[MAX_DIMENSION] = {0, 0, 0};
    g->ReturnGridInfo(&rank, dims, left, right);
    int start_idx[3] = {0, 0, 0};
    int end_idx[3] = {0, 0, 0};
    for (int d = 0; d < 3; ++d) {
      if (d < rank && dims[d] > 1) {
        start_idx[d] = NumberOfGhostZones;
        end_idx[d] = dims[d] - NumberOfGhostZones - 1;
      } else {
        dims[d] = 1;
        start_idx[d] = 0;
        end_idx[d] = 0;
      }
    }
    const Real dx_val =
        static_cast<Real>((right[0] - left[0]) / FLOAT(end_idx[0] - start_idx[0] + 1));

    // Step 3: Identify hydro, species, RT, and colour indices for grid g (O(1) signature hit).
    int g_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    const int nbf_g = g->ReturnNumberOfBaryonFields();
    bool use_ref = false;
    if (ref_fl.valid && nbf_g == ref_fl.nbf) {
      g->ReturnFieldType(g_ft);
      use_ref = (std::memcmp(g_ft, ref_fl.ft, static_cast<std::size_t>(nbf_g) * sizeof(int)) == 0);
    } else if (need_ft_scan) {
      g->ReturnFieldType(g_ft);
    }
    int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
    int B1Num = 0, B2Num = 0, B3Num = 0;
    int DeNum = -1, HINum = -1, HIINum = -1, HeINum = -1, HeIINum = -1, HeIIINum = -1;
    int HMNum = -1, H2INum = -1, H2IINum = -1, DINum = -1, DIINum = -1, HDINum = -1;
    int kphHINum = -1, gammaNum = -1, kphHeINum = -1, kphHeIINum = -1, kdissH2INum = -1,
        kphHMNum = -1, kdissH2IINum = -1;
    enzo::ctx::ColourFieldIndices colours{};
    if (use_ref) {
      DensNum = ref_fl.DensNum;
      GENum = ref_fl.GENum;
      TENum = ref_fl.TENum;
      Vel1Num = ref_fl.Vel1Num;
      Vel2Num = ref_fl.Vel2Num;
      Vel3Num = ref_fl.Vel3Num;
      B1Num = ref_fl.B1Num;
      B2Num = ref_fl.B2Num;
      B3Num = ref_fl.B3Num;
      DeNum = ref_fl.DeNum;
      HINum = ref_fl.HINum;
      HIINum = ref_fl.HIINum;
      HeINum = ref_fl.HeINum;
      HeIINum = ref_fl.HeIINum;
      HeIIINum = ref_fl.HeIIINum;
      HMNum = ref_fl.HMNum;
      H2INum = ref_fl.H2INum;
      H2IINum = ref_fl.H2IINum;
      DINum = ref_fl.DINum;
      DIINum = ref_fl.DIINum;
      HDINum = ref_fl.HDINum;
      kphHINum = ref_fl.kphHINum;
      gammaNum = ref_fl.gammaNum;
      kphHeINum = ref_fl.kphHeINum;
      kphHeIINum = ref_fl.kphHeIINum;
      kdissH2INum = ref_fl.kdissH2INum;
      kphHMNum = ref_fl.kphHMNum;
      kdissH2IINum = ref_fl.kdissH2IINum;
      colours = ref_fl.colours;
    } else {
      if (g->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                        B2Num, B3Num) == FAIL) {
        sl.err = 1;
        continue;
      }
      if (g->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                   H2IINum, DINum, DIINum, HDINum) == FAIL) {
        sl.err = 2;
        continue;
      }
      g->IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                         kphHMNum, kdissH2IINum);
      if (g->IdentifyColourFields(colours.SNColour, colours.Metal, colours.MetalIa, colours.MetalII,
                                  colours.MBHColour, colours.Galaxy1Colour,
                                  colours.Galaxy2Colour) == FAIL) {
        sl.err = 3;
        continue;
      }
    }
    const int MetalFieldPresent = colours.has_metals() ? TRUE : FALSE;
    int grid_metal_cooling = base_metal_cooling;
    if (base_metal_cooling && MetalFieldPresent == FALSE) {
      sl.missing_metal = 1;
      grid_metal_cooling = FALSE;
      colours.Metal = -1;
    }

    enzo::cooling::RateCoolFieldIdx fidx{};
    fidx.dens = DensNum;
    fidx.te = TENum;
    fidx.ge = DualEnergyFormalism ? GENum : -1;
    fidx.vel1 = Vel1Num;
    fidx.vel2 = (rank > 1) ? Vel2Num : -1;
    fidx.vel3 = (rank > 2) ? Vel3Num : -1;
    fidx.b1 = use_mhd_int ? B1Num : -1;
    fidx.b2 = use_mhd_int ? B2Num : -1;
    fidx.b3 = use_mhd_int ? B3Num : -1;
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
    fidx.metal = (colours.Metal != -1) ? colours.Metal : -1;
    fidx.sn_colour = (colours.SNColour != -1) ? colours.SNColour : -1;
    fidx.kphHI = addRT ? kphHINum : -1;
    fidx.kphHeI = (addRT && RadiativeTransferHydrogenOnly == FALSE) ? kphHeINum : -1;
    fidx.kphHeII = (addRT && RadiativeTransferHydrogenOnly == FALSE) ? kphHeIINum : -1;
    fidx.kdissH2I =
        (addRT && MultiSpecies > 1)
            ? kdissH2INum
            : (ot_lw_only ? (use_ref ? ref_fl.kdiss_ft : FindField(kdissH2I, g_ft, nbf_g)) : -1);
    fidx.photogamma = addRT ? gammaNum : -1;
    fidx.pe_heating = (indiv_p.fuv_heating != 0)
                          ? (use_ref ? ref_fl.pe_ft : FindField(PeHeatingRate, g_ft, nbf_g))
                          : -1;
    if (coupled_dust_on) {
      if (use_ref) {
        enzo::cooling::copy_coupled_dust_field_idx(ref_fl.dust_fidx, fidx);
      } else {
        enzo::cooling::populate_coupled_dust_field_idx(g_ft, nbf_g, fidx);
      }
    }

    const RateCoolEpochTemplate &ep = epochs_p[static_cast<std::size_t>(ep_idx)];
    enzo::cooling::RateCoolParams p = ep.params;
    for (int d = 0; d < 3; ++d) {
      p.dims[d] = (d < rank) ? dims[d] : 1;
      p.start[d] = (d < rank) ? start_idx[d] : 0;
      p.end[d] = (d < rank) ? end_idx[d] : 0;
    }
    p.rank = rank;
    p.imetal = MetalFieldPresent;
    p.imcool = grid_metal_cooling;
    p.dx_cgs = static_cast<Real>(static_cast<double>(dx_val) * ep.d_xbase1);
    p.dx_proper_cgs = static_cast<Real>(static_cast<double>(dx_val) * ep.len_units);
    p.box_proper_cgs = static_cast<Real>(ep.len_units);
    p.avgsighp = static_cast<Real>(ep.hi_shield_base * static_cast<double>(dx_val));
    p.avgsighep = static_cast<Real>(ep.hei_shield_base * static_cast<double>(dx_val));
    p.avgsighe2p = static_cast<Real>(ep.heii_shield_base * static_cast<double>(dx_val));

    enzo::cooling::RateCoolBatchItem &dst = items_p[gi];
    dst.bslab = slab;
    dst.fstride = fstride;
    dst.fidx = fidx;
    dst.params = p;
    sl.kind = 1;
  }

  bool collect_warp_stats =
      on_dev && (LoadBalancing == 5) && !RTCoupledSolverIntermediateStep &&
      (enzo::lb::EffectiveLoadBalanceCostModel(enzo::lb::GlobalLoadBalanceConfig()) == 1);
  if (collect_warp_stats) {
    const auto &sops = enzo::device_pool::device_stream_ops();
    if (sops.async_pipeline_enabled != nullptr && sops.async_pipeline_enabled()) {
      static const bool allow_cool_warp_stats =
          enzo::mpi::env_flag_enabled("ENZO_LB5_COOL_WARP_STATS", false);
      if (!allow_cool_warp_stats) {
        collect_warp_stats = false;
      }
    }
  }
  std::size_t out_n = 0;
  for (int gi = 0; gi < NumberOfGrids; ++gi) {
    const CoolPrepMeta &sl = meta_p[gi];
    if (sl.err == 1) {
      ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
    } else if (sl.err == 2) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.");
    } else if (sl.err == 3) {
      ENZO_FAIL("Error in grid->IdentifyColourFields.");
    }
    if (sl.missing_metal != 0 && MetalCooling) {
      if (debug)
        enzo::print(stderr, "Warning: No metal field found.  Turning OFF MetalCooling.\n");
      MetalCooling = FALSE;
    }
    if (sl.kind == 1) {
      if (out_n != static_cast<std::size_t>(gi)) {
        items_p[out_n] = items_p[gi];
      }
      if (collect_warp_stats) {
        batch_grids.push_back(Grids[gi]);
      }
      ++out_n;
    } else if (sl.kind == 2) {
      fallback_grids.push_back(Grids[gi]);
    }
  }
  batch_items.resize(out_n);

  // Step 4: Launch multi-grid batch (GPU or flat-segment CPU OpenMP).
  if (!batch_items.empty()) {
    std::vector<std::uint32_t> warp_substeps;
    if (collect_warp_stats) {
      warp_substeps.assign(batch_items.size(), 0u);
    }
    if (enzo::cooling::run_solve_rate_cool_batch(
            batch_items.data(), batch_items.size(), on_dev,
            collect_warp_stats ? warp_substeps.data() : nullptr) == FAIL) {
      return FAIL;
    }
    if (collect_warp_stats) {
      for (std::size_t bi = 0; bi < batch_grids.size(); ++bi) {
        batch_grids[bi]->AddLoadBalanceGpuWarpSubsteps(warp_substeps[bi]);
      }
    }
  }
  for (grid *fg : fallback_grids) {
    if (fg->SolveRateAndCoolEquations(RTCoupledSolverIntermediateStep, dt_factor,
                                      time_offset_frac) == FAIL)
      return FAIL;
  }
  return SUCCESS;
}
