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
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "RadiativeTransferParameters.h"
#include "EnzoCFLHost.h"
#include "EnzoScratchPool.h"

/* function prototypes */

int CosmologyComputeExpansionTimestep(FLOAT time, Real *dtExpansion);

// Purpose:
//   Computes the explicit radiative-transfer grid timestep limit [code time] from all hydro,
//   particle, expansion, gravity, and radiation-pressure constraints, bounded below by the
//   RT safety-velocity floor (leaving the main hydro timestep unaffected).
//
// Physics & Discretization:
//   Takes the minimum of baryon CFL/viscous, particle velocity (comoving cell width a * dx),
//   cosmological expansion, gravitational acceleration (0.5 * sqrt(dx / |a_g|)), and
//   radiation-pressure acceleration limits. Applies TimestepSafetyVelocity as a ceiling and
//   RadiativeTransferTimestepVelocityLimit (both parameters in km/s, scaled via
//   1e5 / VelocityUnits) as a floor scaled up to RadiativeTransferTimestepVelocityLevel.
//
// Algorithm Steps:
//   Step 1: Evaluate unit context and take GPU fast path via ComputeTimeStep() when hydro is
//           active and RadiationPressure is disabled.
//   Step 2: On host, acquire kReadOnly guards and compute baryon CFL/viscous limits.
//   Step 3: Combine particle, expansion, and self-gravity acceleration constraints.
//   Step 4: Include radiation-pressure acceleration when active.
//   Step 5: Apply TimestepSafetyVelocity ceiling and RT velocity-limit floor.
//
// Residency & Invariants:
//   Returns huge_number on non-owning ranks. GPU fast path avoids D2H copies; host fallback
//   uses ScratchScope for pressure and leaves baryon, particle, and acceleration data intact.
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
  int dim, i, result;

  const auto units = this->BuildUnitContext();
  const Real VelocityUnits = units.VelocityUnits;
  const FLOAT a = units.a;
  Real afloat = units.afloat();

  /* Compute the field size. */

  const int size = this->GetGridSize();
  enzo::ScratchScope scratch;

  // Step 1: GPU-resident fast path reuses ComputeTimeStep() when RadiationPressure is off.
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

  // Step 2: Host fallback residency guards and baryon CFL/viscous timestep.
  if (NumberOfBaryonFields > 0)
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  if (NumberOfParticles > 0)
    this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
  if (SelfGravity && AccelerationField[0] != NULL)
    this->RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);

  /* 1) Compute Courant condition for baryons. */

  if (NumberOfBaryonFields > 0) {
    /* Find fields: density, total energy, velocity1-3. */

    int DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum;
    if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) ==
        FAIL) {
      enzo::print(stderr, "ComputeTimeStep: IdentifyPhysicalQuantities error.\n");
      exit(FAIL);
    }

    /* Compute the pressure. */

    Real *pressure_field = scratch.alloc<Real>(static_cast<std::size_t>(size));
    result = this->ComputePressure(Time, pressure_field);

    if (result == FAIL) {
      enzo::print(stderr, "Error in grid->ComputePressure.\n");
      exit(EXIT_FAILURE);
    }

    /* Call C++ host helper to compute CFL and viscous timesteps. */

    enzo::hydro::calc_dt_host(
        GridRank, GridDimension[0], GridDimension[1], GridDimension[2], GridStartIndex[0],
        GridEndIndex[0], GridStartIndex[1], GridEndIndex[1], GridStartIndex[2], GridEndIndex[2],
        static_cast<int>(HydroMethod), ZEUSQuadraticArtificialViscosity, CellWidth[0], CellWidth[1],
        CellWidth[2], GridVelocity[0], GridVelocity[1], GridVelocity[2], Gamma, PressureFree,
        afloat, BaryonField[DensNum], pressure_field, BaryonField[Vel1Num], BaryonField[Vel2Num],
        BaryonField[Vel3Num], dtBaryons, dtViscous);

    /* Multiply resulting dt by CourantSafetyNumber (for extra safety!). */

    dtBaryons *= CourantSafetyNumber;
  }

  // Step 3: Particle CFL, expansion, and self-gravity acceleration constraints.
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

  // Step 4: Radiation-pressure acceleration timestep limit (0.5 * sqrt(dx / |a_rad|)).
  Real dtRadPressure = huge_number;

  if (RadiationPressure && RadiativeTransfer) {
    int RPresNum1, RPresNum2, RPresNum3;
    if (IdentifyRadiationPressureFields(RPresNum1, RPresNum2, RPresNum3) == FAIL) {
      ENZO_FAIL("Error in IdentifyRadiationPressureFields.\n");
    }

    for (int k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
      for (int j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
        int idx = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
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

  // Step 5: Apply safety-velocity ceiling and RT velocity-limit floor (km/s -> code).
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
