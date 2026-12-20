/***********************************************************************
/
/  GRID CLASS (Compute Cosmic Ray Diffusion Time-scale)
/
/  written by:  Munier A. Salem
/  date:        January, 2011
/
/  PURPOSE:  Calculates the shortest time scale for cosmic ray diffusion
/            on the current grid.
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
#include "hydro_rk/EOS.h"

// Member functions
Eint grid::ComputeCRStreamingTimeStep(Real &dt) {
  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  if (NumberOfBaryonFields == 0) {
    return SUCCESS;
  }
  this->DebugCheck("ComputeCRDiffusionTimeStep");

  // Some locals
  Real rho, v_stream, B2, dt_est;

  Eint idx;

  FLOAT dx = CellWidth[0][0];

  enzo::ctx::PhysicsContextOptions opts;
  opts.include_hydro = true;
  opts.include_mhd = true;
  opts.require_phi_for_mhd_rk = true;
  opts.include_cr = true;
  opts.include_units = false;
  const auto ctx = this->BuildPhysicsContext(opts);
  const Eint DensNum = ctx.hydro.Dens;
  const Eint B1Num = ctx.mhd.B1;
  const Eint B2Num = ctx.mhd.B2;
  const Eint B3Num = ctx.mhd.B3;

  // Find shortest time scale on the grid patch
  Eint GridStart[] = {0, 0, 0}, GridEnd[] = {0, 0, 0};
  for (Eint dim = 0; dim < GridRank; dim++) {
    GridStart[dim] = 1;
    GridEnd[dim] = GridDimension[dim] - 2;
  }

  dt = huge_number;

  for (Eint k = GridStart[2]; k <= GridEnd[2]; k++)
    for (Eint j = GridStart[1]; j <= GridEnd[1]; j++)
      for (Eint i = GridStart[0]; i <= GridEnd[0]; i++) {
        idx = ELT(i, j, k);
        rho = BaryonField[DensNum][idx];

        B2 = BaryonField[B1Num][idx] * BaryonField[B1Num][idx] +
             BaryonField[B2Num][idx] * BaryonField[B2Num][idx] +
             BaryonField[B3Num][idx] * BaryonField[B3Num][idx];
        v_stream = CRStreamVelocityFactor * sqrt(B2 / rho);

        dt_est = dx / (2.0 * CRStreamStabilityFactor * v_stream);
        dt = enzo::min(dt, dt_est);

      }  // end triple for loop
  return SUCCESS;
}
