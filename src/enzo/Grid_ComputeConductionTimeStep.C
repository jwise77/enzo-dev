/***********************************************************************
/
/  GRID CLASS (Compute thermal conduction time-scale)
/
/  written by:  David A. Ventimiglia & Brian O'Shea
/  date:        December, 2009
/
/  PURPOSE:  Calculates the shortest time scale for thermal conduction
/  on a given grid patch.
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "fortran.def"
#include "phys_constants.h"
#include "CosmologyParameters.h"
#include "EnzoScratchPool.h"

// Function prototypes

// Member functions
Real grid::ComputeConductionTimeStep(Real &dt) {
  dt = huge_number;

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  if (NumberOfBaryonFields == 0)
    return SUCCESS;
  this->DebugCheck("ComputeConductionTimeStep");

  // Some locals
  Real *rho;
  Real dt_est, light_cross_time;
  double all_units;

  Real SpitzerFraction;
  if (IsotropicConduction && AnisotropicConduction) {
    SpitzerFraction =
        enzo::max(IsotropicConductionSpitzerFraction, AnisotropicConductionSpitzerFraction);
  } else if (IsotropicConduction) {
    SpitzerFraction = IsotropicConductionSpitzerFraction;
  } else if (AnisotropicConduction) {
    SpitzerFraction = AnisotropicConductionSpitzerFraction;
  } else {
    return SUCCESS;
  }

  const auto ctx =
      this->BuildPhysicsContext(enzo::ctx::PhysicsContextOptions::Hydro(false, false, true));
  const Eint DensNum = ctx.hydro.Dens;
  const Real DensityUnits = ctx.units.DensityUnits;
  const Real LengthUnits = ctx.units.LengthUnits;
  const Real TimeUnits = ctx.units.TimeUnits;
  const Real VelocityUnits = ctx.units.VelocityUnits;
  Eint grid_index, right_side_index;

  enzo::ScratchScope scratch;
  Real *Temp = scratch.alloc<Real>(static_cast<std::size_t>(ctx.size));
  FLOAT dx = CellWidth[0][0];

  // for conduction saturation
  double saturation_factor =
      enzo::phys::conduction_saturation_factor / (DensityUnits * LengthUnits * dx);
  // 4.2 * lambda_e * mH
  // lambda_e from Jubelgas ea 2004
  // mH for converting rho into n_e
  // dx for dT/dx

  // get temperature
  if (this->ComputeTemperatureField(Temp) == FAIL) {
    ENZO_FAIL("Error in grid->ComputeTemperatureField.");
  }

  // mask for baryon density
  rho = BaryonField[DensNum];

  // Set up a struct to hold properties defined on cell faces
  struct cellface {
    Real T, dT, kappa, dedt, rho;
  } l, r, cfzero;

  // zero struct
  cfzero.T = cfzero.dT = cfzero.kappa = cfzero.dedt = cfzero.rho = 0.0;

  // Find shortest time scale on the grid patch
  Eint GridStart[] = {0, 0, 0}, GridEnd[] = {0, 0, 0};
  for (Eint dim = 0; dim < GridRank; dim++) {
    GridStart[dim] = 0;
    GridEnd[dim] = GridDimension[dim] - 1;
  }

  dt = huge_number;

  /* timestep is calculated as dt < 0.5 * dx^2 / alpha, where
     alpha = thermal diffusivity = Kappa/(number density * k_boltz).
     The 0.5 is actually put in ComputeTimeStep 
     (as ConductionCourantSafetyFactor), and the rest is calculated
     here.  We first calculate the density and temperature parts in
     the loop (this is the only stuff that varies), and then multiply
     by all of the constants necessary to put this into Enzo internal
     units.  Since the saturation coefficient requires the temperature 
     gradients, this calculation now looks a lot like what is done in 
     Grid_ComputeHeat. */

  if (GridRank > 0) {
    for (Eint k = GridStart[2]; k <= GridEnd[2]; k++) {
      for (Eint j = GridStart[1]; j <= GridEnd[1]; j++) {
        r = cfzero;
        for (Eint i = GridStart[0]; i <= GridEnd[0]; i++) {
          l = r;

          grid_index = ELT(i, j, k);
          right_side_index = ELT(i + 1, j, k);

          if (i == GridEnd[0]) {
            r = cfzero;
          } else {
            // get temperature, temperature gradient on + face of cell
            // (the 'l' struct has it on the right face)
            r.T = 0.5 * (Temp[grid_index] + Temp[right_side_index]);
            r.rho = 0.5 * (rho[grid_index] + rho[right_side_index]);
            r.dT = Temp[grid_index] - Temp[right_side_index];

            // kappa is the spitzer conductivity, which scales as
            // the temperature to the 2.5 power
            r.kappa = enzo::pow(r.T, 2.5);
            // conduction saturation
            r.kappa /= (1 + (saturation_factor * r.T * fabs(r.dT) / r.rho));
          }

          if (r.kappa > Real(0.0)) {
            dt_est = rho[ELT(i, j, k)] / r.kappa;
            dt = enzo::min(dt, dt_est);
          }
        }
      }
    }
  }  // if (GridRank>0)

  if (GridRank > 1) {
    for (Eint i = GridStart[0]; i <= GridEnd[0]; i++) {
      for (Eint k = GridStart[2]; k <= GridEnd[2]; k++) {
        r = cfzero;
        for (Eint j = GridStart[1]; j <= GridEnd[1]; j++) {
          l = r;

          grid_index = ELT(i, j, k);
          right_side_index = ELT(i, j + 1, k);

          if (j == GridEnd[1]) {
            r = cfzero;
          } else {
            r.T = 0.5 * (Temp[grid_index] + Temp[right_side_index]);
            r.rho = 0.5 * (rho[grid_index] + rho[right_side_index]);
            r.dT = Temp[grid_index] - Temp[right_side_index];

            r.kappa = enzo::pow(r.T, 2.5);
            r.kappa /= (1 + (saturation_factor * r.T * fabs(r.dT) / r.rho));
          }

          if (r.kappa > Real(0.0)) {
            dt_est = rho[ELT(i, j, k)] / r.kappa;
            dt = enzo::min(dt, dt_est);
          }
        }
      }
    }
  }  // if (GridRank>1)

  if (GridRank > 2) {
    for (Eint j = GridStart[1]; j <= GridEnd[1]; j++) {
      for (Eint i = GridStart[0]; i <= GridEnd[0]; i++) {
        r = cfzero;
        for (Eint k = GridStart[2]; k <= GridEnd[2]; k++) {
          l = r;

          grid_index = ELT(i, j, k);
          right_side_index = ELT(i, j, k + 1);

          if (k == GridEnd[2]) {
            r = cfzero;
          } else {
            r.T = 0.5 * (Temp[grid_index] + Temp[right_side_index]);
            r.rho = 0.5 * (rho[grid_index] + rho[right_side_index]);
            r.dT = Temp[grid_index] - Temp[right_side_index];

            r.kappa = enzo::pow(r.T, 2.5);
            r.kappa /= (1 + (saturation_factor * r.T * fabs(r.dT) / r.rho));
          }

          if (r.kappa > Real(0.0)) {
            dt_est = rho[ELT(i, j, k)] / r.kappa;
            dt = enzo::min(dt, dt_est);
          }
        }
      }
    }
  }  // if (GridRank>2)

  // all of the units required to put this into the appropriate enzo internal
  // units, scaled correctly. Note that this does NOT contain a factor
  // of 1/mu, since we don't necessarily know anything about the gas in question.
  all_units = enzo::pow(dx, 2.0) * enzo::pow(LengthUnits, 2.0) * DensityUnits * kboltz /
              (enzo::phys::spitzer_kappa * SpitzerFraction * mh * TimeUnits);

  dt *= Real(all_units);
  dt *= ConductionCourantSafetyNumber;  // for stability, this has to be < 0.5

  if (SpeedOfLightTimeStepLimit) {
    light_cross_time = dx * VelocityUnits / clight;
    dt = enzo::max(dt, light_cross_time);
  }

  return SUCCESS;
}
