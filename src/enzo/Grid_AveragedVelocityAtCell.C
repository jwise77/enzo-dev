/***********************************************************************
/
/  RETURN SPATIALLY AVERAGED VELOCITY AT A CELL
/
/  written by: John Wise
/  date:       March, 2006
/  modified1:
/
/  PURPOSE: Used in the star formation routines to avoid "runaway" 
/           particles.
/
************************************************************************/
#include "preincludes.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"

std::array<Real, MAX_DIMENSION> grid::AveragedVelocityAtCell(Eint index, Eint DensNum,
                                                             Eint Vel1Num) {
  const Eint offset[] = {1, GridDimension[0], GridDimension[0] * GridDimension[1]};

  Eint i, dim, indices[7];
  Real weight;
  std::array<Real, MAX_DIMENSION> vel = {0, 0, 0};
  Real *rho = BaryonField[DensNum];
  Real *allv[] = {BaryonField[Vel1Num], BaryonField[Vel1Num + 1], BaryonField[Vel1Num + 2]};

  indices[0] = index;              //(i,j,k)
  indices[1] = index - offset[0];  //(i-1,j,k)
  indices[2] = index + offset[0];  //(i+1,j,k)
  indices[3] = index - offset[1];  //(i,j-1,k)
  indices[4] = index + offset[1];  //(i,j+1,k)
  indices[5] = index - offset[2];  //(i,j,k-1)
  indices[6] = index + offset[2];  //(i,j,k+1)

  if (HydroMethod == Zeus_Hydro) {
    for (dim = 0; dim < GridRank; dim++) {
      weight = 0;
      vel[dim] = 0;
      for (i = 0; i < 7; i++) {
        weight += rho[indices[i]];
        vel[dim] += 0.5 * (allv[dim][indices[i]] + allv[dim][indices[i] + offset[dim]]);
      }
      vel[dim] /= weight;
    }  // ENDFOR dim

  } else {
    for (dim = 0; dim < GridRank; dim++) {
      weight = 0;
      vel[dim] = 0;
      for (i = 0; i < 7; i++) {
        weight += rho[indices[i]];
        vel[dim] += allv[dim][indices[i]] * rho[indices[i]];
      }
      vel[dim] /= weight;
    }  // ENDFOR dim

  }  // ENDELSE !Zeus

  return vel;
}

std::array<Real, MAX_DIMENSION> grid::AveragedVelocityAtCell3D(Eint index, Eint DensNum,
                                                               Eint Vel1Num) {
  constexpr Eint kLeft = -2;
  constexpr Eint kRight = 2;
  constexpr Eint kNumNeighbours = 125;

  const Eint offset[] = {1, GridDimension[0], GridDimension[0] * GridDimension[1]};
  const Eint grid_size = GridDimension[0] * GridDimension[1] * GridDimension[2];
  Eint indices[kNumNeighbours];
  std::array<Real, MAX_DIMENSION> vel = {0, 0, 0};
  Real *rho = BaryonField[DensNum];
  Real *allv[] = {BaryonField[Vel1Num], BaryonField[Vel1Num + 1], BaryonField[Vel1Num + 2]};

  Eint count = 0;
  for (Eint x = kLeft; x <= kRight; x++) {
    for (Eint y = kLeft; y <= kRight; y++) {
      for (Eint z = kLeft; z <= kRight; z++) {
        const Eint idx = index + x * offset[0] + y * offset[1] + z * offset[2];
        if (idx >= 0 && idx < grid_size) {
          indices[count++] = idx;
        }
      }
    }
  }

  for (Eint dim = 0; dim < GridRank; dim++) {
    Real weight = 0;
    Real accum = 0;
    for (Eint i = 0; i < count; i++) {
      const Eint idx = indices[i];
      const Real r = rho[idx];
      weight += r;
      if (HydroMethod == Zeus_Hydro) {
        const Eint idx_p = (idx + offset[dim] < grid_size) ? (idx + offset[dim]) : idx;
        accum += Real(0.5) * (allv[dim][idx] + allv[dim][idx_p]) * r;
      } else {
        accum += allv[dim][idx] * r;
      }
    }
    vel[dim] = (weight > Real(0.0)) ? (accum / weight) : Real(0.0);
  }

  return vel;
}
