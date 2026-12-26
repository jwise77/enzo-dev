/***********************************************************************
/
/  GRID CLASS (FLAG CELLS TO BE REFINED BY THE PRESENCE OF SHEAR)
/
/  written by: Greg Bryan
/  date:       April, 1995
/  modified1:  Alexei Kritsuk, Aug.2004
/  modified2:  Cameron Hummels, Oct.2013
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
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "phys_constants.h"
#include "EnzoScratchPool.h"

// Purpose:
//   Flags AMR grid cells exhibiting strong velocity shear relative to the local sound-crossing
//   rate during hierarchy refinement evaluation (or legacy shear+vorticity when OldShearMethod
//   is nonzero).
//
// Physics & Discretization:
//   With OldShearMethod == 0, accumulates off-diagonal symmetric shear tensor components
//   DelVel1 = dvx/dy + dvy/dx, DelVel2 = dvx/dz + dvz/dx, and DelVel3 = dvz/dy + dvy/dz
//   (scaled by dx) using centered [-1, +1] differences with Denom = 2 for PPM or staggered
//   [-1, 0] differences with Denom = 1 for Zeus (HydroMethod == 2). Cells are flagged when
//   (DelVel1^2 + DelVel2^2 + DelVel3^2) / (Denom^2 * c_sound^2) > MinimumShearForRefinement^2,
//   where c_sound^2 = Gamma * P / rho for ideal gas (EOSType == 0) or 1.0 otherwise in code
//   units. With OldShearMethod != 0, sums squared cross-derivatives against
//   MinimumShearForRefinement assuming c_sound = 1.
//
// Algorithm Steps:
//   Step 1: Require host baryon data, validate FlaggingField, build hydro context, and
//           allocate ScratchScope workspace arrays (DelVel1..3, pressure).
//   Step 2: Compute cell pressure via ComputePressure and select PPM vs. Zeus stencil offsets.
//   Step 3: Accumulate directional velocity differences across active dimensions and flag
//           cells exceeding the shear threshold (new symmetric vs. legacy method).
//   Step 4: Count and return the total number of flagged cells across the grid.
//
// Residency & Invariants:
//   Host-only CPU execution; calls RequireOnHost(kBaryons, kReadOnly) when local and uses
//   thread-local enzo::ScratchScope buffers freed automatically on return.
int grid::FlagCellsToBeRefinedByShear() {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  }

  // Step 1: Validate FlaggingField, resolve hydro field indices, and allocate scratch arrays.
  int i, j, k, index, dim, LeftOffset, RightOffset;
  Real Shear2, Denom, c_sound2;

  if (FlaggingField == NULL) {
    enzo::print(stderr, "Flagging Field is undefined.\n");
    return -1;
  }

  const auto ctx =
      this->BuildPhysicsContext(enzo::ctx::PhysicsContextOptions::Hydro(false, false, false));
  const int size = ctx.size;
  const int DensNum = ctx.hydro.Dens;
  const int Vel1Num = ctx.hydro.Vel1;
  const int Vel2Num = ctx.hydro.Vel2;
  const int Vel3Num = ctx.hydro.Vel3;

  enzo::ScratchScope scratch;
  const std::size_t n_cells = static_cast<std::size_t>(size);
  Real *DelVel1 = scratch.alloc_zeroed<Real>(n_cells);
  Real *DelVel2 = scratch.alloc_zeroed<Real>(n_cells);
  Real *DelVel3 = scratch.alloc_zeroed<Real>(n_cells);

  // Step 2: Compute local pressure and configure PPM vs. Zeus finite-difference stencils.
  Real *pressure = scratch.alloc<Real>(n_cells);

  if (this->ComputePressure(Time, pressure) == FAIL) {
    ENZO_FAIL("Error in grid->ComputePressure.");
  }

  /* Set up stencil for Zeus vs PPM data, since PPM uses cell-centered
     velocities and Zeus uses edge-centered velocities. */
  if (HydroMethod == 2) {  // Zeus
    LeftOffset = 1;
    RightOffset = 0;
    Denom = 1.0;
  } else {  // PPM
    LeftOffset = 1;
    RightOffset = 1;
    Denom = 2.0;
  }

  // Step 3: Accumulate directional velocity differences and flag cells exceeding shear limit.
  // OldShearMethod == 0 uses symmetric shear normalized by local sound speed; OldShearMethod != 0
  // preserves the legacy vorticity-inclusive criterion with c_s = 1 for reproducibility.
  if (OldShearMethod == 0) {
    /* loop over active dimensions */

    for (dim = 0; dim < GridRank; dim++) {
      if (GridDimension[dim] > 1) {
        /* Absolute Shear: [(dvx/dy + dvy/dx)^2 + (dvz/dy + dvy/dz)^2 + 
                      (dvx/dz + dvz/dx)^2  ]^(0.5)
     where:  dvx/dy = [vx(j-1) - vx(j+1)]/[2dy],
     in units of s^(-1)
    
     In order to use this as a refinement criterion, we need to compare
     it against the local cell width (ie dx).  So we refine when
     the shearing rate is larger than a user-defined threshold
     divided by the sound-crossing time of the cell:

     Shear > epsilon * c_s / dx

     We can save some extra calculations by removing dx from 
     the denominators of both sides of this equation:

     ((dvx + dvy)^2 + (dvz + dvy)^2 + (dvx + dvz)^2) / c_sound^2 > epsilon^2

     N.B.: DelVel1 = dvx(in dy) + dvy(in dx)
           DelVel2 = dvx(in dz) + dvz(in dx)
           DelVel3 = dvz(in dy) + dvy(in dz)
  */

        for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
          for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++)
            for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
              index = i + j * GridDimension[0] + k * GridDimension[1] * GridDimension[0];

              switch (dim) {
                case 0:
                  if (GridRank > 1)  // dvy (in dx)
                    DelVel1[index] += (BaryonField[Vel2Num][index - LeftOffset] -
                                       BaryonField[Vel2Num][index + RightOffset]);
                  if (GridRank > 2)  // dvz (in dx)
                    DelVel2[index] += (BaryonField[Vel3Num][index - LeftOffset] -
                                       BaryonField[Vel3Num][index + RightOffset]);
                  break;

                case 1:  // dvx (in dy)
                  DelVel1[index] += (BaryonField[Vel1Num][index - LeftOffset] -
                                     BaryonField[Vel1Num][index + RightOffset]);
                  if (GridRank > 2)  // dvz (in dy)
                    DelVel3[index] += (BaryonField[Vel3Num][index - LeftOffset] -
                                       BaryonField[Vel3Num][index + RightOffset]);
                  break;

                case 2:  // dvx (in dz) and dvy (in dz)
                  DelVel2[index] += (BaryonField[Vel1Num][index - LeftOffset] -
                                     BaryonField[Vel1Num][index + RightOffset]);
                  DelVel3[index] += (BaryonField[Vel2Num][index - LeftOffset] -
                                     BaryonField[Vel2Num][index + RightOffset]);
                  break;

                default:
                  break;
              }
            }
        LeftOffset *= GridDimension[dim];
        RightOffset *= GridDimension[dim];
      }  // end if (GridDimension[dim] > 1)
    }  // end loop over dimension

    /* Combine all finite differences to determine if criterion is met */
    for (index = 0; index < size; index++) {
      // If ideal gas, then calculate local sound speed
      if (EOSType == 0)
        c_sound2 = Gamma * pressure[index] / BaryonField[DensNum][index];

      // If nonideal gas, then assume sound speed is 1
      else
        c_sound2 = 1.0;

      Shear2 = (DelVel1[index] * DelVel1[index] + DelVel2[index] * DelVel2[index] +
                DelVel3[index] * DelVel3[index]) /
               (Denom * Denom * c_sound2);

      FlaggingField[index] +=
          (Shear2 > (MinimumShearForRefinement * MinimumShearForRefinement)) ? 1 : 0;
    }
  } else { /* OldShearMethod -- the old method for calculating shear 
                                 (which includes vorticity)
            */
    int Offset = LeftOffset;

    for (dim = 0; dim < GridRank; dim++) {
      if (GridDimension[dim] > 1) {
        /* For shear: [(du/dy)^2 + (dv/dx)^2 + (dw/dy)^2 +
                 (du/dz)^2 + (dv/dz)^2 + (dw/dx)^2  ] > parameter,
     where:  du/dy = [u(j-1) - u(j+1)]/[2dy],
     assume: dx=dy=dz;
     parameter ~ (sound/dx)^2
     assume: sound = 1
  */

        for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
          for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++)
            for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
              index = i + j * GridDimension[0] + k * GridDimension[1] * GridDimension[0];

              Real DelVel1 = 0.0, DelVel2 = 0.0;
              switch (dim) {
                case 0:
                  if (GridRank > 1)
                    DelVel1 = BaryonField[Vel1Num + 1][index - Offset] -
                              BaryonField[Vel1Num + 1][index + Offset];
                  if (GridRank > 2)
                    DelVel2 = BaryonField[Vel1Num + 2][index - Offset] -
                              BaryonField[Vel1Num + 2][index + Offset];
                  break;

                case 1:
                  DelVel1 =
                      BaryonField[Vel1Num][index - Offset] - BaryonField[Vel1Num][index + Offset];
                  if (GridRank > 2)
                    DelVel2 = BaryonField[Vel1Num + 2][index - Offset] -
                              BaryonField[Vel1Num + 2][index + Offset];
                  break;

                case 2:
                  if (GridRank > 1)
                    DelVel1 = BaryonField[Vel1Num + 1][index - Offset] -
                              BaryonField[Vel1Num + 1][index + Offset];
                  DelVel2 =
                      BaryonField[Vel1Num][index - Offset] - BaryonField[Vel1Num][index + Offset];
                  break;

                default:
                  break;
              }

              DelVel1 *= DelVel1;
              DelVel2 *= DelVel2;
              DelVel3[index] += DelVel1 + DelVel2;
              if (dim == GridRank - 1)
                FlaggingField[index] += (DelVel3[index] > MinimumShearForRefinement) ? 1 : 0;
            }

        Offset *= GridDimension[dim];
      }  // end loop over dimension
    }
  }

  // Step 4: Count and return total flagged cells across the grid.
  int NumberOfFlaggedCells = 0;
  for (i = 0; i < size; i++)
    if (FlaggingField[i])

      NumberOfFlaggedCells++;

  return NumberOfFlaggedCells;
}
