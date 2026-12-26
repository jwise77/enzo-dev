/***********************************************************************
/
/  GRID CLASS (COMPUTE THE TEMPERATURE AT THE GIVEN TIME USING
/              GADGET EQUILIBRIUM COOLING)
/
/  written by: Brian O'Shea
/  date:       February 2004
/  modified1:
/
/  PURPOSE:
/    Handles both standard total-energy and DualEnergyFormalism modes,
/    with or without time interpolation, using centralized EnzoEOS and
/    EnzoGridContext primitives.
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
#include "EnzoEOS.h"

// Computes cell gas temperatures [K] (floored at 1 K) across the full grid under
// Gadget equilibrium cooling, linearly interpolating baryon fields between OldTime
// and Time when time != Time (requires OldTime <= time <= Time). Converts specific
// internal energy [code velocity^2] and density to CGS for Gadgetconvert_u_to_temp,
// warm-starting the electron-fraction guess from 0.01 across cells. Host-only
// (RequireOnHost kBaryons | kOldBaryons on the owning rank).
int grid::GadgetComputeTemperature(FLOAT time, Real *temperature) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons | enzo::target::kOldBaryons,
                        enzo::target::AccessMode::kReadOnly);
  }
  /* Error Check */

  if (time < OldTime || time > Time) {
    ENZO_FAIL("requested time is outside available range.");
  }

  /* Compute interpolation coefficients. */

  Real coef = Real(1);
  if (Time - OldTime > 0) {
    coef = (time - OldTime) / (Time - OldTime);
  }
  const Real coefold = Real(1) - coef;
  const bool interpolate = (time != Time);

  const auto ctx = this->BuildPhysicsContext(enzo::ctx::PhysicsContextOptions::AtTime(time, true));
  const bool use_dual_energy = (DualEnergyFormalism != 0);
  const bool is_zeus = enzo::eos::is_zeus_hydro();
  const bool is_mhd = ctx.mhd.active;

  const Real vel_units_sq = ctx.units.VelocityUnits * ctx.units.VelocityUnits;
  const Real dens_units = ctx.units.DensityUnits;

  auto sample = [&](int field_num, int i) -> Real {
    return interpolate ? (coef * BaryonField[field_num][i] + coefold * OldBaryonField[field_num][i])
                       : BaryonField[field_num][i];
  };

  // Set electron fraction guess to 1% for the first cell, reusing the previous
  // cell's converged guess thereafter.
  Real guess = Real(0.01);

  for (int i = 0; i < ctx.size; i++) {
    const Real density = sample(ctx.hydro.Dens, i);
    Real gas_energy = Real(0);

    if (use_dual_energy) {
      gas_energy = sample(ctx.hydro.GE, i);
    } else {
      const Real total_energy = sample(ctx.hydro.TE, i);
      const Real vx = sample(ctx.hydro.Vel1, i);
      const Real vy = (MaxVelocityIndex > 1) ? sample(ctx.hydro.Vel2, i) : Real(0);
      const Real vz = (MaxVelocityIndex > 2) ? sample(ctx.hydro.Vel3, i) : Real(0);
      const Real bx = is_mhd ? sample(ctx.mhd.B1, i) : Real(0);
      const Real by = is_mhd ? sample(ctx.mhd.B2, i) : Real(0);
      const Real bz = is_mhd ? sample(ctx.mhd.B3, i) : Real(0);
      gas_energy = enzo::eos::extract_internal_energy(total_energy, Real(0), density, vx, vy, vz,
                                                      bx, by, bz, false, is_zeus, is_mhd);
    }

    temperature[i] =
        Gadgetconvert_u_to_temp(gas_energy * vel_units_sq, density * dens_units, &guess);
    if (temperature[i] < Real(1.0)) {
      temperature[i] = Real(1.0);
    }
  }

  return SUCCESS;
}
