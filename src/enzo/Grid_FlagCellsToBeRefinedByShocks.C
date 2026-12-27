/***********************************************************************
/
/  GRID CLASS (FLAG CELLS TO BE REFINED BY THE PRESENCE OF SHOCKS)
/
/  written by: Greg Bryan
/  date:       April, 1995
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/    number of flagged cells, or -1 on failure
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "HPRefinementParameters.h"
#include "phys_constants.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "EnzoScratchPool.h"

// Flags active hydro cells containing compressive shocks along each active axis
// (GridDimension[dim] > 1). A cell is flagged when the centered pressure jump
// |p(i+1) - p(i-1)| / min(p(i+1), p(i-1)) > MinimumPressureJumpForRefinement, velocity is
// converging (u(i-1) - u(i+1) > 0), and e_th / max(E_tot(i-1..i+1)) >
// MinimumEnergyRatioForRefinement (code units). When hot_shock_mode is true, additionally
// requires max(T_{i-1}, T_i, T_{i+1}) >= HPParams.shock_hot_min_temp [K], DelVelocity >=
// HPParams.shock_hot_min_vel_jump [km/s], and (if HPParams.shock_hot_require_metals != 0)
// max(Z_tot / rho across i-1..i+1) > EnrichedMetalFraction (false if no metal fields
// exist). Host-only via ScratchScope; returns count or -1.
int grid::FlagCellsToBeRefinedByShocks(bool hot_shock_mode) {
  int i, j, k, index, dim;
  Real DelPressure, DelVelocity;
  Real EnergyThisCell, EnergyRatio, Energy1, Energy2, Energy3;

  /* Return if this grid is not on this processor. */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);

  if (FlaggingField == NULL) {
    enzo::print(stderr, "Flagging Field is undefined.\n");
    return -1;
  }

  enzo::ctx::PhysicsContextOptions opts =
      enzo::ctx::PhysicsContextOptions::Hydro(false, false, false);
  opts.include_colours = hot_shock_mode && (HPParams.shock_hot_require_metals != 0);
  opts.include_units = hot_shock_mode && (HPParams.shock_hot_min_vel_jump > Real(0.0));
  const auto ctx = this->BuildPhysicsContext(opts);
  const int size = ctx.size;
  const int DensNum = ctx.hydro.Dens;
  const int TENum = ctx.hydro.TE;
  const int Vel1Num = ctx.hydro.Vel1;

  /* Compute the pressure (and optional temperature / total metals in hot-shock mode). */

  enzo::ScratchScope scratch;
  Real *Pressure = scratch.alloc<Real>(static_cast<std::size_t>(size));
  this->ComputePressure(Time, Pressure);

  Real *Temperature = nullptr;
  const Real *total_metals = nullptr;
  Real dv_min_code = Real(0.0);
  if (hot_shock_mode) {
    Temperature = scratch.alloc<Real>(static_cast<std::size_t>(size));
    if (this->ComputeTemperatureField(Temperature) == FAIL) {
      return -1;
    }
    if (HPParams.shock_hot_min_vel_jump > Real(0.0)) {
      const Real vel_units =
          (ctx.units.VelocityUnits > Real(0.0)) ? ctx.units.VelocityUnits : Real(1.0);
      dv_min_code =
          HPParams.shock_hot_min_vel_jump * (static_cast<Real>(enzo::phys::km_cm) / vel_units);
    }
    if (HPParams.shock_hot_require_metals != 0) {
      int metal_present = FALSE;
      total_metals = this->ResolveTotalMetalField(size, ctx.colours, scratch, metal_present);
      if (!metal_present || total_metals == nullptr) {
        int NumberOfFlaggedCells = 0;
        for (i = 0; i < size; i++) {
          if (FlaggingField[i] > 0) {
            NumberOfFlaggedCells++;
          }
        }
        return NumberOfFlaggedCells;
      }
    }
  }

  /* loop over active dimensions */

  int Offset = 1;
  for (dim = 0; dim < GridRank; dim++)
    if (GridDimension[dim] > 1) {
      /* For shock: (p(j+1) - p(j-1))/min(p(j+1),p(j-1)) > parameter1,
	             u(j-1) - u(j+1)                     > 0,
		     e(j)/E(j)                           > parameter2 */

      for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
        for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++)
          for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
            index = i + j * GridDimension[0] + k * GridDimension[1] * GridDimension[0];

            DelPressure = fabs((Pressure[index + Offset] - Pressure[index - Offset]) /
                               enzo::min(Pressure[index + Offset], Pressure[index - Offset]));

            DelVelocity = BaryonField[Vel1Num + dim][index - Offset] -
                          BaryonField[Vel1Num + dim][index + Offset];

            EnergyThisCell = (Pressure[index]) / (Gamma - 1.0);

            Energy1 = BaryonField[TENum][index + Offset] * BaryonField[DensNum][index + Offset];
            Energy2 = BaryonField[TENum][index] * BaryonField[DensNum][index];
            Energy3 = BaryonField[TENum][index - Offset] * BaryonField[DensNum][index - Offset];

            EnergyRatio = EnergyThisCell / enzo::max(enzo::max(Energy1, Energy2), Energy3);

            //	      EnergyRatio =  Pressure[index]/
            //		            (BaryonField[DensNum][index]*(Gamma-1.0)*
            //			     BaryonField[TENum  ][index]);

            bool hot_ok = true;
            if (hot_shock_mode) {
              const Real t_max =
                  enzo::max(Temperature[index - Offset],
                            enzo::max(Temperature[index], Temperature[index + Offset]));
              hot_ok = (t_max >= HPParams.shock_hot_min_temp) && (DelVelocity >= dv_min_code);
              if (hot_ok && HPParams.shock_hot_require_metals != 0) {
                auto z_frac_at = [&](int idx) noexcept -> Real {
                  const Real r = BaryonField[DensNum][idx];
                  return (r > Real(0.0)) ? (total_metals[idx] / r) : Real(0.0);
                };
                const Real z_max =
                    enzo::max(z_frac_at(index - Offset),
                              enzo::max(z_frac_at(index), z_frac_at(index + Offset)));
                hot_ok = (z_max > EnrichedMetalFraction);
              }
            }

            FlaggingField[index] +=
                (hot_ok && DelPressure > MinimumPressureJumpForRefinement && DelVelocity > 0 &&
                 EnergyRatio > MinimumEnergyRatioForRefinement)
                    ? 1
                    : 0;
          }

      Offset *= GridDimension[dim];

    }  // end loop over dimension

  /* clean up */

  /* Count number of flagged Cells. */

  int NumberOfFlaggedCells = 0;
  for (i = 0; i < size; i++)
    if (FlaggingField[i] > 0)

      NumberOfFlaggedCells++;

  return NumberOfFlaggedCells;
}
