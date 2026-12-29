/***********************************************************************
/
/  GRID CLASS (SOLVE THE MULTI-SPECIES RATE EQUATIONS)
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
#include "ErrorExceptions.h"
#include "EnzoDevicePool.h"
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
#include "EnzoScratchPool.h"

#include "phys_constants.h"

/* function prototypes */

int RadiationFieldCalculateRates(FLOAT Time);
extern "C" void FORTRAN_NAME(solve_rate)(
    Real *de, Real *HI, Real *HII, Real *HeI, Real *HeII, Real *HeIII, Real *tgas, Real *dens,
    int *in, int *jn, int *kn, int *nratec, int *iuse_hm, int *is, int *js, int *ks, int *ie,
    int *je, int *ke, Real *dt, Real *aye, Real *temstart, Real *temend, Real *uaye, Real *utim,
    Real *urho, Real *uxyz, Real *fh, Real *dtoh, Real *k1a, Real *k2a, Real *k3a, Real *k4a,
    Real *k5a, Real *k6a, Real *k7a, Real *k8a, Real *k9a, Real *k10a, Real *k11a, Real *k12a,
    Real *k13a, Real *k13dda, Real *k14a, Real *k15a, Real *k16a, Real *k17a, Real *k18a,
    Real *k19a, Real *k22a, Real *k24, Real *k25, Real *k26, Real *k27, Real *k28, Real *k29,
    Real *k30, Real *k31, Real *k50a, Real *k51a, Real *k52a, Real *k53a, Real *k54a, Real *k55a,
    Real *k56a, Real *HM, Real *H2I, Real *H2II, Real *DI, Real *DII, Real *HDI, int *iradshield,
    Real *avgsigh, Real *avgsighe, Real *avgsighe2, int *iradfield, Real *piHI, Real *piHeI,
    int *iradtrans, int *irt_honly, Real *kphHI, Real *kphHeI, Real *kphHeII, Real *kdissH2I);

// Purpose: Advances only the non-equilibrium multi-species chemical rate
// equations (when radiative cooling is disabled or handled separately by
// CLOUDY_METAL_COOLING), dispatching either the single-source C++/GPU
// solver (run_solve_rate) or legacy Fortran solve_rate.
//
// Units & Epochs: Evaluates GetUnits at grid Time, and evaluates expansion
// factor a and RadiationFieldCalculateRates at Time + 0.5 * dtFixed.
// ToCGS = DensityUnits * a^3 / mh converts code number densities to CGS
// (the a^3 cancels 1/a^3 inside multi_cool.src) for the photoionization
// self-shielding column factors sigma * LengthUnits * dx * ToCGS.
//
// Algorithm Steps:
//   Step 1: Build species/RT/unit context, refresh radiation rates at
//           Time + 0.5 * dtFixed, and compute CGS self-shielding factors.
//   Step 2: Run single-source C++/GPU solver when enabled and slab-backed
//           (device-pool d_tgas on GPU, ScratchScope temperature on host).
//   Step 3: Otherwise fall back to host Fortran solve_rate with pooled
//           temperature workspace.
//
// Residency & Invariants: Single-source path requests kBaryons read-write
// on device when gpu_active() (else host). Device temperature slab d_tgas
// is allocated and freed via enzo::device_pool within this call.
int grid::SolveRateEquations(Real dt_factor, Real time_offset_frac) {
  /* Return if this doesn't concern us. */
  /* We should be calling SolveRateAndCoolingEquations if both are true */

  if (MultiSpecies && RadiativeCooling && (MetalCooling != CLOUDY_METAL_COOLING))
    return SUCCESS;

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  this->DebugCheck("SolveRateEquations");

  Real dtRate = dt_factor * dtFixed;
  Real evalOffset = time_offset_frac * dtFixed;

  // Step 1: Build species/RT/unit context and refresh radiation rates.
  enzo::ctx::PhysicsContextOptions opts;
  opts.include_hydro = false;
  opts.require_species = true;
  opts.include_rt = true;
  opts.include_units = true;
  opts.unit_time_policy = enzo::ctx::TimeEvalPolicy::AtGridTime;
  opts.expansion_time_policy = enzo::ctx::TimeEvalPolicy::AtCustomTime;
  opts.custom_time = Time + evalOffset;
  auto ctx = this->BuildPhysicsContext(opts);
  enzo::ScratchScope scratch;

  /* Find the density field. */

  int DensNum = FindField(Density, FieldType, NumberOfBaryonFields);
  Real afloat = ctx.units.afloat();

  /* Calculate the rates due to the radiation field. */

  if (RadiationFieldCalculateRates(Time + evalOffset) == FAIL) {
    ENZO_FAIL("Error in RadiationFieldCalculateRates.\n");
  }

  /* Set up information for rates which depend on the radiation field. */

  /* Precompute factors for self shielding (this is the cross section * dx).
     The factor ToCGS convert code number densities to real number densites
     (the factor of a^3 comes from cancelling a factor of 1/a^3 in
      multi_cool.src) */

  Real ToCGS =
      double(ctx.units.DensityUnits) * ctx.units.a * ctx.units.a * ctx.units.a / double(mh);
  Real HIShieldFactor = RadiationData.HIAveragePhotoionizationCrossSection *
                        double(ctx.units.LengthUnits) * CellWidth[0][0] * ToCGS;
  Real HeIShieldFactor = RadiationData.HeIAveragePhotoionizationCrossSection *
                         double(ctx.units.LengthUnits) * CellWidth[0][0] * ToCGS;
  Real HeIIShieldFactor = RadiationData.HeIIAveragePhotoionizationCrossSection *
                          double(ctx.units.LengthUnits) * CellWidth[0][0] * ToCGS;

  // Step 2: Single-source C++/GPU rate solver when enabled and slab-backed.
  int addRT = (RadiativeTransfer) || (RadiativeTransferFLD);
  const bool want_ss_rate = !enzo::cooling::ForceLegacyFortranCooling();
  const bool on_dev = enzo::target::gpu_active();
  if (want_ss_rate) {
    if (on_dev) {
      this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    } else {
      this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    }
  }
  const bool use_ss_rate = want_ss_rate && BaryonSlab_ != NULL && BaryonFieldStride_ > 0;
  if (use_ss_rate) {
    int DensN2 = -1, GENum = -1, TENum = -1, Vel1Num = -1, Vel2Num = -1, Vel3Num = -1;
    int B1Num = -1, B2Num = -1, B3Num = -1;
    if (this->IdentifyPhysicalQuantities(DensN2, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                         B2Num, B3Num) == FAIL) {
      ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
    }
    enzo::cooling::RateCoolFieldIdx fidx{};
    fidx.dens = DensNum;
    fidx.te = TENum;
    fidx.ge = DualEnergyFormalism ? GENum : -1;
    fidx.vel1 = Vel1Num;
    fidx.vel2 = (GridRank > 1) ? Vel2Num : -1;
    fidx.vel3 = (GridRank > 2) ? Vel3Num : -1;
    fidx.b1 = enzo::hydro::is_mhd(HydroMethod) ? B1Num : -1;
    fidx.b2 = enzo::hydro::is_mhd(HydroMethod) ? B2Num : -1;
    fidx.b3 = enzo::hydro::is_mhd(HydroMethod) ? B3Num : -1;
    // Map species, metal, and RT photoionization/dissociation field slots.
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
    fidx.kphHI = addRT ? ctx.rt.kphHI : -1;
    fidx.kphHeI = (addRT && RadiativeTransferHydrogenOnly == FALSE) ? ctx.rt.kphHeI : -1;
    fidx.kphHeII = (addRT && RadiativeTransferHydrogenOnly == FALSE) ? ctx.rt.kphHeII : -1;
    fidx.kdissH2I = (addRT && MultiSpecies > 1) ? ctx.rt.kdissH2I : -1;

    // Build scalar rate-solver parameters matching the Fortran interface.
    const int imetal_flag = (ctx.colours.Metal != -1) ? 1 : 0;
    const enzo::cooling::RateCoolParams rcp = enzo::cooling::build_rate_cool_params(
        GridDimension, GridStartIndex, GridEndIndex, GridRank, dtRate,
        static_cast<Real>(CellWidth[0][0]), afloat, ctx.units.aUnits, ctx.units.DensityUnits,
        ctx.units.LengthUnits, ctx.units.TemperatureUnits, ctx.units.TimeUnits, MultiSpecies,
        imetal_flag, 0, 0, DualEnergyFormalism, static_cast<int>(HydroMethod),
        enzo::hydro::is_mhd(HydroMethod), addRT, 0, 0, HIShieldFactor, HeIShieldFactor,
        HeIIShieldFactor, RadiativeCoolingModel);

    // GPU path allocates transient d_tgas from device_pool and frees it.
    if (on_dev) {
      const std::size_t tbytes = static_cast<std::size_t>(GridDimension[0]) *
                                 static_cast<std::size_t>(GridDimension[1]) *
                                 static_cast<std::size_t>(GridDimension[2]) * sizeof(Real);
      Real *d_tgas = static_cast<Real *>(enzo::device_pool::alloc_device_slab(tbytes));
      Real *d_slab = this->GetDeviceBaryonSlab();
      enzo::cooling::run_compute_temperature_device(
          d_slab, static_cast<std::size_t>(BaryonFieldStride_), d_tgas, fidx, rcp);
      const int rc = enzo::cooling::run_solve_rate(
          d_slab, static_cast<std::size_t>(BaryonFieldStride_), d_tgas, fidx, rcp, true);
      enzo::device_pool::free_device_slab(d_tgas, tbytes);
      return rc;
    }

    const int sz = GridDimension[0] * GridDimension[1] * GridDimension[2];
    Real *temperature = scratch.alloc<Real>(static_cast<std::size_t>(sz));
    if (this->ComputeTemperatureField(temperature) == FAIL) {
      ENZO_FAIL("Error in grid->ComputeTemperatureField.\n");
    }
    return enzo::cooling::run_solve_rate(BaryonSlab_, static_cast<std::size_t>(BaryonFieldStride_),
                                         temperature, fidx, rcp, false);
  }

  // Step 3: Legacy host Fortran fallback using pooled temperature array.
  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  /* Allocate space for the temperature and compute it. */

  int size = GridDimension[0] * GridDimension[1] * GridDimension[2];
  Real *temperature = scratch.alloc<Real>(static_cast<std::size_t>(size));
  if (this->ComputeTemperatureField(temperature) == FAIL) {
    ENZO_FAIL("Error in grid->ComputeTemperatureField.\n");
  }

  /* Call the fortran routine to solve cooling equations. */

  FORTRAN_NAME(solve_rate)(
      BaryonField[ctx.species.De], BaryonField[ctx.species.HI], BaryonField[ctx.species.HII],
      BaryonField[ctx.species.HeI], BaryonField[ctx.species.HeII], BaryonField[ctx.species.HeIII],
      temperature, BaryonField[DensNum], GridDimension, GridDimension + 1, GridDimension + 2,
      &CoolData.NumberOfTemperatureBins, &MultiSpecies, GridStartIndex, GridStartIndex + 1,
      GridStartIndex + 2, GridEndIndex, GridEndIndex + 1, GridEndIndex + 2, &dtRate, &afloat,
      &CoolData.TemperatureStart, &CoolData.TemperatureEnd, &ctx.units.aUnits, &ctx.units.TimeUnits,
      &ctx.units.DensityUnits, &ctx.units.LengthUnits, &CoolData.HydrogenFractionByMass,
      &CoolData.DeuteriumToHydrogenRatio, RateData.k1, RateData.k2, RateData.k3, RateData.k4,
      RateData.k5, RateData.k6, RateData.k7, RateData.k8, RateData.k9, RateData.k10, RateData.k11,
      RateData.k12, RateData.k13, RateData.k13dd, RateData.k14, RateData.k15, RateData.k16,
      RateData.k17, RateData.k18, RateData.k19, RateData.k22, &RateData.k24, &RateData.k25,
      &RateData.k26, &RateData.k27, &RateData.k28, &RateData.k29, &RateData.k30, &RateData.k31,
      RateData.k50, RateData.k51, RateData.k52, RateData.k53, RateData.k54, RateData.k55,
      RateData.k56, BaryonField[ctx.species.HM], BaryonField[ctx.species.H2I],
      BaryonField[ctx.species.H2II], BaryonField[ctx.species.DI], BaryonField[ctx.species.DII],
      BaryonField[ctx.species.HDI], &RadiationData.RadiationShield, &HIShieldFactor,
      &HeIShieldFactor, &HeIIShieldFactor, &RadiationFieldType, &CoolData.piHI, &CoolData.piHeI,
      &addRT, &RadiativeTransferHydrogenOnly, BaryonField[ctx.rt.kphHI], BaryonField[ctx.rt.kphHeI],
      BaryonField[ctx.rt.kphHeII], BaryonField[ctx.rt.kdissH2I]);

  return SUCCESS;
}
