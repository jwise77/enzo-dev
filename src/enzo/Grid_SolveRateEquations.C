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

#include "phys_constants.h"

/* function prototypes */

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
Eint FindField(Eint f, Eint farray[], Eint n);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);
Eint RadiationFieldCalculateRates(FLOAT Time);
extern "C" void FORTRAN_NAME(solve_rate)(
    Real *de, Real *HI, Real *HII, Real *HeI, Real *HeII, Real *HeIII, Real *tgas, Real *dens,
    Eint *in, Eint *jn, Eint *kn, Eint *nratec, Eint *iuse_hm, Eint *is, Eint *js, Eint *ks,
    Eint *ie, Eint *je, Eint *ke, Real *dt, Real *aye, Real *temstart, Real *temend, Real *uaye,
    Real *utim, Real *urho, Real *uxyz, Real *fh, Real *dtoh, Real *k1a, Real *k2a, Real *k3a,
    Real *k4a, Real *k5a, Real *k6a, Real *k7a, Real *k8a, Real *k9a, Real *k10a, Real *k11a,
    Real *k12a, Real *k13a, Real *k13dda, Real *k14a, Real *k15a, Real *k16a, Real *k17a,
    Real *k18a, Real *k19a, Real *k22a, Real *k24, Real *k25, Real *k26, Real *k27, Real *k28,
    Real *k29, Real *k30, Real *k31, Real *k50a, Real *k51a, Real *k52a, Real *k53a, Real *k54a,
    Real *k55a, Real *k56a, Real *HM, Real *H2I, Real *H2II, Real *DI, Real *DII, Real *HDI,
    Eint *iradshield, Real *avgsigh, Real *avgsighe, Real *avgsighe2, Eint *iradfield, Real *piHI,
    Real *piHeI, Eint *iradtrans, Eint *irt_honly, Real *kphHI, Real *kphHeI, Real *kphHeII,
    Real *kdissH2I);

Eint grid::SolveRateEquations() {
  /* Return if this doesn't concern us. */
  /* We should be calling SolveRateAndCoolingEquations if both are true */

  if (MultiSpecies && RadiativeCooling && (MetalCooling != CLOUDY_METAL_COOLING))
    return SUCCESS;

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  this->DebugCheck("SolveRateEquations");

  /* Declarations */

  Eint DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
      HDINum;
  FLOAT a = 1.0, dadt;

  /* Find Multi-species fields. */

  if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum,
                            DINum, DIINum, HDINum) == FAIL) {
    ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
  }

  /* Find photo-ionization fields */

  Eint kphHINum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
  Eint gammaNum;
  IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum,
                                  kdissH2IINum);

  /* Find the density field. */

  Eint DensNum = FindField(Density, FieldType, NumberOfBaryonFields);

  Eint MetalNum = 0;

  // First see if there's a metal field (so we can conserve species in
  // the solver)
  if ((MetalNum = FindField(Metallicity, FieldType, NumberOfBaryonFields)) == -1)
    MetalNum = FindField(SNColour, FieldType, NumberOfBaryonFields);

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

  /* Calculate the rates due to the radiation field. */

  if (RadiationFieldCalculateRates(Time + 0.5 * dtFixed) == FAIL) {
    ENZO_FAIL("Error in RadiationFieldCalculateRates.\n");
  }

  /* Set up information for rates which depend on the radiation field. */

  /* Precompute factors for self shielding (this is the cross section * dx).
     The factor ToCGS convert code number densities to real number densites
     (the factor of a^3 comes from cancelling a factor of 1/a^3 in
      multi_cool.src) */

  Real ToCGS = double(DensityUnits) * a * a * a / double(mh);
  Real HIShieldFactor = RadiationData.HIAveragePhotoionizationCrossSection * double(LengthUnits) *
                        CellWidth[0][0] * ToCGS;
  Real HeIShieldFactor = RadiationData.HeIAveragePhotoionizationCrossSection * double(LengthUnits) *
                         CellWidth[0][0] * ToCGS;
  Real HeIIShieldFactor = RadiationData.HeIIAveragePhotoionizationCrossSection *
                          double(LengthUnits) * CellWidth[0][0] * ToCGS;

  /* Call the single-source C++ / Two-Regime GPU solver when enabled. */
  Eint addRT = (RadiativeTransfer) || (RadiativeTransferFLD);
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
    Eint DensN2 = -1, GENum = -1, TENum = -1, Vel1Num = -1, Vel2Num = -1, Vel3Num = -1;
    Eint B1Num = -1, B2Num = -1, B3Num = -1;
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
    fidx.kphHI = addRT ? kphHINum : -1;
    fidx.kphHeI = (addRT && RadiativeTransferHydrogenOnly == FALSE) ? kphHeINum : -1;
    fidx.kphHeII = (addRT && RadiativeTransferHydrogenOnly == FALSE) ? kphHeIINum : -1;
    fidx.kdissH2I = (addRT && MultiSpecies > 1) ? kdissH2INum : -1;

    const Eint imetal_flag = (MetalNum != -1) ? 1 : 0;
    const enzo::cooling::RateCoolParams rcp = enzo::cooling::build_rate_cool_params(
        GridDimension, GridStartIndex, GridEndIndex, GridRank, dtFixed,
        static_cast<Real>(CellWidth[0][0]), afloat, aUnits, DensityUnits, LengthUnits,
        TemperatureUnits, TimeUnits, MultiSpecies, imetal_flag, 0, 0, DualEnergyFormalism,
        static_cast<Eint>(HydroMethod), UseMHD, addRT, 0, 0, HIShieldFactor, HeIShieldFactor,
        HeIIShieldFactor, RadiativeCoolingModel);

    if (on_dev) {
      const std::size_t tbytes = static_cast<std::size_t>(GridDimension[0]) *
                                 static_cast<std::size_t>(GridDimension[1]) *
                                 static_cast<std::size_t>(GridDimension[2]) * sizeof(Real);
      Real *d_tgas = static_cast<Real *>(enzo::device_pool::alloc_device_slab(tbytes));
      Real *d_slab = this->GetDeviceBaryonSlab();
      enzo::cooling::run_compute_temperature_device(
          d_slab, static_cast<std::size_t>(BaryonFieldStride_), d_tgas, fidx, rcp);
      const Eint rc = enzo::cooling::run_solve_rate(
          d_slab, static_cast<std::size_t>(BaryonFieldStride_), d_tgas, fidx, rcp, true);
      enzo::device_pool::free_device_slab(d_tgas, tbytes);
      return rc;
    }

    const Eint sz = GridDimension[0] * GridDimension[1] * GridDimension[2];
    Real *temperature = new Real[sz];
    if (this->ComputeTemperatureField(temperature) == FAIL) {
      delete[] temperature;
      ENZO_FAIL("Error in grid->ComputeTemperatureField.\n");
    }
    const Eint rc = enzo::cooling::run_solve_rate(
        BaryonSlab_, static_cast<std::size_t>(BaryonFieldStride_), temperature, fidx, rcp, false);
    delete[] temperature;
    return rc;
  }

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  /* Allocate space for the temperature and compute it. */

  Eint size = GridDimension[0] * GridDimension[1] * GridDimension[2];
  Real *temperature = new Real[size];
  if (this->ComputeTemperatureField(temperature) == FAIL) {
    ENZO_FAIL("Error in grid->ComputeTemperatureField.\n");
  }

  /* Call the fortran routine to solve cooling equations. */

  FORTRAN_NAME(solve_rate)(
      BaryonField[DeNum], BaryonField[HINum], BaryonField[HIINum], BaryonField[HeINum],
      BaryonField[HeIINum], BaryonField[HeIIINum], temperature, BaryonField[DensNum], GridDimension,
      GridDimension + 1, GridDimension + 2, &CoolData.NumberOfTemperatureBins, &MultiSpecies,
      GridStartIndex, GridStartIndex + 1, GridStartIndex + 2, GridEndIndex, GridEndIndex + 1,
      GridEndIndex + 2, &dtFixed, &afloat, &CoolData.TemperatureStart, &CoolData.TemperatureEnd,
      &aUnits, &TimeUnits, &DensityUnits, &LengthUnits, &CoolData.HydrogenFractionByMass,
      &CoolData.DeuteriumToHydrogenRatio, RateData.k1, RateData.k2, RateData.k3, RateData.k4,
      RateData.k5, RateData.k6, RateData.k7, RateData.k8, RateData.k9, RateData.k10, RateData.k11,
      RateData.k12, RateData.k13, RateData.k13dd, RateData.k14, RateData.k15, RateData.k16,
      RateData.k17, RateData.k18, RateData.k19, RateData.k22, &RateData.k24, &RateData.k25,
      &RateData.k26, &RateData.k27, &RateData.k28, &RateData.k29, &RateData.k30, &RateData.k31,
      RateData.k50, RateData.k51, RateData.k52, RateData.k53, RateData.k54, RateData.k55,
      RateData.k56, BaryonField[HMNum], BaryonField[H2INum], BaryonField[H2IINum],
      BaryonField[DINum], BaryonField[DIINum], BaryonField[HDINum], &RadiationData.RadiationShield,
      &HIShieldFactor, &HeIShieldFactor, &HeIIShieldFactor, &RadiationFieldType, &CoolData.piHI,
      &CoolData.piHeI, &addRT, &RadiativeTransferHydrogenOnly, BaryonField[kphHINum],
      BaryonField[kphHeINum], BaryonField[kphHeIINum], BaryonField[kdissH2INum]);

  /* deallocate temporary space for solver */

  delete[] temperature;

  return SUCCESS;
}
