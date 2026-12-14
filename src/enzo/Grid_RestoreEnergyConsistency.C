/***********************************************************************
/
/  GRID CLASS (RESTORE CONSISTENCY BETWEEN TOTAL AND INTERNAL ENERGY)
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1: Tom Abel 2010 Added MHD
/
/  PURPOSE:
/    If using the dual energy formalism, this routine will restore
/     consistency between the total and internal (gas) energy fields.
/     This is done to either the entire field or just the boundary zones.
/     This can result in the supression of small shocks, so the routine
/     should be used with caution (i.e. just after interpolation which
/     generates errors of order a few percent anyway).
/
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoEOS.h"

/* function prototypes */

/* InterpolateBoundaryFromParent function */

Eint grid::RestoreEnergyConsistency(Eint Region) {
  Eint i, j, k, n;

  /* Error check */

  if (Region != ENTIRE_REGION && Region != ONLY_BOUNDARY) {
    ENZO_VFAIL("Region type {} unknown.\n", Region)
  }

  /* If there is no work, we're done. */

  if (NumberOfBaryonFields <= 0 || DualEnergyFormalism == 0 || enzo::eos::is_zeus_hydro())
    return SUCCESS;

  /* Find fields: density, total energy, velocity1-3, magnetic fields. */

  Eint DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
  Eint B1Num = 0, B2Num = 0, B3Num = 0;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    enzo::print(stderr, "\n");
    ENZO_FAIL("Error in grid->IdentifyPhysicalQuantities.");
  }

  const bool is_mhd = enzo::eos::is_mhd_active();
  auto restore_cell = [&](Eint idx) {
    const Real vx = BaryonField[Vel1Num][idx];
    const Real vy = (MaxVelocityIndex > 1) ? BaryonField[Vel2Num][idx] : Real(0);
    const Real vz = (MaxVelocityIndex > 2) ? BaryonField[Vel3Num][idx] : Real(0);
    const Real bx = is_mhd ? BaryonField[B1Num][idx] : Real(0);
    const Real by = is_mhd ? BaryonField[B2Num][idx] : Real(0);
    const Real bz = is_mhd ? BaryonField[B3Num][idx] : Real(0);
    BaryonField[TENum][idx] = enzo::eos::compose_total_energy(
        BaryonField[GENum][idx], BaryonField[DensNum][idx], vx, vy, vz, bx, by, bz, is_mhd);
  };

  /* a) Correct the entire field. */

  if (Region == ENTIRE_REGION) {
    Eint size = 1;
    for (Eint dim = 0; dim < GridRank; dim++)
      size *= GridDimension[dim];

    for (i = 0; i < size; i++) {
      restore_cell(i);
    }

  }  // end: Region == ENTIRE_FIELD

  /* b) Correct just the boundary zones. */

  if (Region == ONLY_BOUNDARY) {
    for (k = 0; k < GridDimension[2]; k++)
      for (j = 0; j < GridDimension[1]; j++)
        for (i = 0; i < GridDimension[0]; i++)
          if (i < GridStartIndex[0] || i > GridEndIndex[0] || j < GridStartIndex[1] ||
              j > GridEndIndex[1] || k < GridStartIndex[2] || k > GridEndIndex[2]) {
            n = k * GridDimension[0] * GridDimension[1] + j * GridDimension[0] + i;
            restore_cell(n);
          }

  }  // end: Region == BOUNDARY_ONLY

  return SUCCESS;
}
