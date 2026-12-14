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
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "fortran.def"
#include "CosmologyParameters.h"
#include "EnzoScratchPool.h"

#include "phys_constants.h"

/* function prototypes */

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

  enzo::ctx::PhysicsContextOptions opts;
  opts.include_hydro = false;
  opts.require_species = true;
  opts.include_rt = true;
  opts.include_units = true;
  opts.unit_time_policy = enzo::ctx::TimeEvalPolicy::AtGridTime;
  opts.expansion_time_policy = enzo::ctx::TimeEvalPolicy::AtHalfStep;
  auto ctx = this->BuildPhysicsContext(opts);
  enzo::ScratchScope scratch;

  /* Find the density field. */

  Eint DensNum = FindField(Density, FieldType, NumberOfBaryonFields);
  Real afloat = ctx.units.afloat();

  /* Calculate the rates due to the radiation field. */

  if (RadiationFieldCalculateRates(Time + 0.5 * dtFixed) == FAIL) {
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

  /* Allocate space for the temperature and compute it. */

  Eint size = GridDimension[0] * GridDimension[1] * GridDimension[2];
  Real *temperature = scratch.alloc<Real>(static_cast<std::size_t>(size));
  if (this->ComputeTemperatureField(temperature) == FAIL) {
    ENZO_FAIL("Error in grid->ComputeTemperatureField.\n");
  }

  /* Call the fortran routine to solve cooling equations. */
  Eint addRT = (RadiativeTransfer) || (RadiativeTransferFLD);

  FORTRAN_NAME(solve_rate)(
      BaryonField[ctx.species.De], BaryonField[ctx.species.HI], BaryonField[ctx.species.HII],
      BaryonField[ctx.species.HeI], BaryonField[ctx.species.HeII], BaryonField[ctx.species.HeIII],
      temperature, BaryonField[DensNum], GridDimension, GridDimension + 1, GridDimension + 2,
      &CoolData.NumberOfTemperatureBins, &MultiSpecies, GridStartIndex, GridStartIndex + 1,
      GridStartIndex + 2, GridEndIndex, GridEndIndex + 1, GridEndIndex + 2, &dtFixed, &afloat,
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
