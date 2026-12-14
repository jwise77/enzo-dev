/***********************************************************************
/
/  GRID CLASS (COMPUTE TIME STEP)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/    dt   - timestep
/
************************************************************************/

// Compute the timestep from all the constrains for this grid.
//
// Somebody fix the error handling in this routine! please.
//

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "RadiativeTransferParameters.h"

/* function prototypes */

Eint CosmologyComputeExpansionTimestep(FLOAT time, Real *dtExpansion);
Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);
extern "C" void FORTRAN_NAME(calc_dt)(Eint *rank, Eint *idim, Eint *jdim, Eint *kdim, Eint *i1,
                                      Eint *i2, Eint *j1, Eint *j2, Eint *k1, Eint *k2,
                                      hydro_method *ihydro, Real *C2, FLOAT *dx, FLOAT *dy,
                                      FLOAT *dz, Real *vgx, Real *vgy, Real *vgz, Real *gamma,
                                      Eint *ipfree, Real *aye, Real *d, Real *p, Real *u, Real *v,
                                      Real *w, Real *dt, Real *dtviscous);

Real grid::ComputePhotonTimestep() {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return huge_number;

  this->DebugCheck((char *)"ComputeTimeStep");

  /* initialize */

  Real dt, dtTemp;
  Real dtBaryons = huge_number;
  Real dtViscous = huge_number;
  Real dtParticles = huge_number;
  Real dtExpansion = huge_number;
  Real dtAcceleration = huge_number;
  Eint dim, i, result;

  /* If using cosmology, get units. */

  Real TemperatureUnits, DensityUnits, LengthUnits, VelocityUnits, TimeUnits;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  /* Compute the field size. */

  Eint size = 1;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* If using comoving coordinates, compute the expansion factor a.  Otherwise,
     set it to one. */

  FLOAT a = 1, dadt;
  if (ComovingCoordinates)
    CosmologyComputeExpansionFactor(Time, &a, &dadt);
  Real afloat = Real(a);

  /* GPU-resident fast path: reuse GPU ComputeTimeStep() when hydro is active
     and RadiationPressure is off, then apply the RT velocity-limit floor. */
  if (enzo::target::gpu_active() && HydroMethod >= 0 && !(RadiationPressure && RadiativeTransfer)) {
    dt = this->ComputeTimeStep();
    Real dtPhotonSafety = tiny_number;
    if (RadiativeTransferTimestepVelocityLimit > 0)
      dtPhotonSafety =
          a * CellWidth[0][0] / (RadiativeTransferTimestepVelocityLimit * 1e5 / VelocityUnits);
    if (RadiativeTransferTimestepVelocityLevel >= 0) {
      const Real dx_level =
          TopGridDx[0] * enzo::pow(RefineBy, -RadiativeTransferTimestepVelocityLevel);
      const Real dx_ratio = dx_level / CellWidth[0][0];
      if (dx_ratio > 1)
        dtPhotonSafety *= dx_ratio;
    }
    return enzo::max(dt, CourantSafetyNumber * dtPhotonSafety);
  }

  /* Host fallback residency guards */
  if (NumberOfBaryonFields > 0)
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  if (NumberOfParticles > 0)
    this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
  if (SelfGravity && AccelerationField[0] != NULL)
    this->RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);

  /* 1) Compute Courant condition for baryons. */

  if (NumberOfBaryonFields > 0) {
    /* Find fields: density, total energy, velocity1-3. */

    Eint DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum;
    if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) ==
        FAIL) {
      enzo::print(stderr, "ComputeTimeStep: IdentifyPhysicalQuantities error.\n");
      exit(FAIL);
    }

    /* Compute the pressure. */

    Real *pressure_field = new Real[size];
    result = this->ComputePressure(Time, pressure_field);

    if (result == FAIL) {
      enzo::print(stderr, "Error in grid->ComputePressure.\n");
      exit(EXIT_FAILURE);
    }

#ifdef UNUSED
    Eint Zero[3] = {0, 0, 0}, TempInt[3] = {0, 0, 0};
    for (dim = 0; dim < GridRank; dim++)
      TempInt[dim] = GridDimension[dim] - 1;
#endif /* UNUSED */

    /* Call fortran routine to do calculation. */

    FORTRAN_NAME(calc_dt)(
        &GridRank, GridDimension, GridDimension + 1, GridDimension + 2,
        //                        Zero, TempInt, Zero+1, TempInt+1, Zero+2, TempInt+2,
        GridStartIndex, GridEndIndex, GridStartIndex + 1, GridEndIndex + 1, GridStartIndex + 2,
        GridEndIndex + 2, &HydroMethod, &ZEUSQuadraticArtificialViscosity, CellWidth[0],
        CellWidth[1], CellWidth[2], GridVelocity, GridVelocity + 1, GridVelocity + 2, &Gamma,
        &PressureFree, &afloat, BaryonField[DensNum], pressure_field, BaryonField[Vel1Num],
        BaryonField[Vel2Num], BaryonField[Vel3Num], &dtBaryons, &dtViscous);

    /* Clean up */

    delete[] pressure_field;

    /* Multiply resulting dt by CourantSafetyNumber (for extra safety!). */

    dtBaryons *= CourantSafetyNumber;
  }

  /* 2) Calculate dt from particles. */

  if (NumberOfParticles > 0) {
    /* Compute dt constraint from particle velocities. */

    for (dim = 0; dim < GridRank; dim++) {
      Real dCell = CellWidth[dim][0] * a;
      for (i = 0; i < NumberOfParticles; i++) {
        dtTemp = dCell / enzo::max(fabs(ParticleVelocity[dim][i]), tiny_number);
        dtParticles = enzo::min(dtParticles, dtTemp);
      }
    }

    /* Multiply resulting dt by ParticleCourantSafetyNumber. */

    dtParticles *= ParticleCourantSafetyNumber;
  }

  /* 3) Find dt from expansion. */

  if (ComovingCoordinates)
    if (CosmologyComputeExpansionTimestep(Time, &dtExpansion) == FAIL) {
      enzo::print(stderr, "nudt: Error in ComputeExpansionTimestep.\n");
      exit(FAIL);
    }

  /* 4) Calculate minimum dt due to acceleration field (if present). */

  if (SelfGravity) {
    for (dim = 0; dim < GridRank; dim++)
      if (AccelerationField[dim])
        for (i = 0; i < size; i++) {
          dtTemp = sqrt(CellWidth[dim][0] / fabs(AccelerationField[dim][i]) + tiny_number);
          dtAcceleration = enzo::min(dtAcceleration, dtTemp);
        }
    if (dtAcceleration != huge_number)
      dtAcceleration *= 0.5;
  }

  /* 5) calculate minimum timestep */

  dt = enzo::min(dtBaryons, dtParticles);
  dt = enzo::min(dt, dtViscous);
  dt = enzo::min(dt, dtAcceleration);
  dt = enzo::min(dt, dtExpansion);

  /* 6) If star formation (Pop III for now), set a minimum timestep */

#ifdef UNUSED
  Real mindtNOstars;  // Myr
  const Eint NumberOfStepsInLifetime = 5;
  Real dtStar = huge_number;

  if (STARFEED_METHOD(POP3_STAR))
    mindtNOstars = 3;  // Myr
  if (STARFEED_METHOD(STAR_CLUSTER))
    mindtNOstars = 10;  // Myr

  if (STARFEED_METHOD(POP3_STAR) && STARFEED_METHOD(STAR_CLUSTER)) {
    if (G_TotalNumberOfStars > 0 && minStarLifetime < 1e6) {
      dtStar = minStarLifetime / NumberOfStepsInLifetime;
    } else {
      dtStar = Myr_s * mindtNOstars / TimeUnits;
    }
  }

  dt = enzo::min(dt, dtStar);
#endif

  /* 7) If using radiation pressure, calculate minimum dt */

  Real dtRadPressure = huge_number;

  if (RadiationPressure && RadiativeTransfer) {
    Eint RPresNum1, RPresNum2, RPresNum3;
    if (IdentifyRadiationPressureFields(RPresNum1, RPresNum2, RPresNum3) == FAIL) {
      ENZO_FAIL("Error in IdentifyRadiationPressureFields.\n");
    }

    for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
      for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
        Eint idx = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
        for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, idx++)
          for (dim = 0; dim < GridRank; dim++) {
            dtTemp =
                sqrt(CellWidth[dim][0] / (fabs(BaryonField[RPresNum1 + dim][idx]) + tiny_number));
            dtRadPressure = enzo::min(dtRadPressure, dtTemp);
          }
      }

    if (dtRadPressure < huge_number)
      dtRadPressure *= 0.5;

    dt = enzo::min(dt, dtRadPressure);

  } /* ENDIF RadiationPressure */

  /* 8) Safety Velocity to limit timesteps */

  Real dtSafetyVelocity = huge_number;
  if (TimestepSafetyVelocity > 0)
    dtSafetyVelocity =
        a * CellWidth[0][0] / (TimestepSafetyVelocity * 1e5 / VelocityUnits);  // parameter in km/s

  dt = enzo::min(dt, dtSafetyVelocity);

  /* 9) If we're calculating the timestep for RT, limit it (doesn't
     affect hydro dt). */

  // parameter in km/s
  Real dx_level, dx_ratio;
  Real dtPhotonSafety = tiny_number;

  if (RadiativeTransferTimestepVelocityLimit > 0)
    dtPhotonSafety =
        a * CellWidth[0][0] / (RadiativeTransferTimestepVelocityLimit * 1e5 / VelocityUnits);
  if (RadiativeTransferTimestepVelocityLevel >= 0) {
    dx_level = TopGridDx[0] * enzo::pow(RefineBy, -RadiativeTransferTimestepVelocityLevel);
    dx_ratio = dx_level / CellWidth[0][0];
    if (dx_ratio > 1)
      dtPhotonSafety *= dx_ratio;
  }
  dt = enzo::max(dt, CourantSafetyNumber * dtPhotonSafety);

  /* Debugging info. */

  //  if (debug || NumberOfProcessors > 1) {
  //  if (debug) {
  //    printf("ComputeTimeStep = %" FSYM" (", dt);
  //    if (NumberOfBaryonFields > 0)
  //      printf("Bar = %" GSYM" ", dtBaryons);
  //    if (HydroMethod == Zeus_Hydro)
  //      printf("Vis = %" FSYM" ", dtViscous);
  //    if (ComovingCoordinates)
  //      printf("Exp = %" FSYM" ", dtExpansion);
  //    if (dtAcceleration != huge_number)
  //      printf("Acc = %" FSYM" ", dtAcceleration);
  //    if (NumberOfParticles)
  //      printf("Part = %" FSYM" ", dtParticles);
  //#ifdef TRANSFER
  //    if (RadiationPressure && RadiativeTransfer && dtRadPressure < 100)
  //      printf("Rad = %" GSYM" ", dtRadPressure);
  //    if (dtSafetyVelocity != huge_number)
  //      printf("Saf = %" GSYM" ", dtSafetyVelocity);
  //#endif /* TRANSFER */
  //    printf(")\n");
  //  }

  return dt;
}
