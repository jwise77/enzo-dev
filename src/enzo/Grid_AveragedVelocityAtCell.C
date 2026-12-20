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

std::array<Real, MAX_DIMENSION> grid::AveragedVelocityAtCell(int index, int DensNum, int Vel1Num) {
  if (enzo::target::gpu_active() && MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  }
  const int offset[] = {1, GridDimension[0], GridDimension[0] * GridDimension[1]};
  int gsize = 1;
  for (int dim = 0; dim < GridRank; dim++) {
    gsize *= GridDimension[dim];
  }

  int i, dim, n_indices = 0, indices[7];
  Real weight;
  std::array<Real, MAX_DIMENSION> vel = {0, 0, 0};
  Real *rho = BaryonField[DensNum];
  Real *allv[MAX_DIMENSION] = {
      BaryonField[Vel1Num],
      (GridRank > 1) ? BaryonField[Vel1Num + 1] : nullptr,
      (GridRank > 2) ? BaryonField[Vel1Num + 2] : nullptr,
  };

  auto push_idx = [&](int idx) {
    if (idx >= 0 && idx < gsize) {
      indices[n_indices++] = idx;
    }
  };
  push_idx(index);
  for (dim = 0; dim < GridRank; dim++) {
    push_idx(index - offset[dim]);
    push_idx(index + offset[dim]);
  }

  if (HydroMethod == Zeus_Hydro) {
    for (dim = 0; dim < GridRank; dim++) {
      weight = 0;
      vel[dim] = 0;
      for (i = 0; i < n_indices; i++) {
        const int idx = indices[i];
        const int idx_p = (idx + offset[dim] < gsize) ? (idx + offset[dim]) : idx;
        weight += rho[idx];
        vel[dim] += Real(0.5) * (allv[dim][idx] + allv[dim][idx_p]) * rho[idx];
      }
      vel[dim] = (weight > Real(0.0)) ? (vel[dim] / weight) : Real(0.0);
    }  // ENDFOR dim

  } else {
    for (dim = 0; dim < GridRank; dim++) {
      weight = 0;
      vel[dim] = 0;
      for (i = 0; i < n_indices; i++) {
        const int idx = indices[i];
        weight += rho[idx];
        vel[dim] += allv[dim][idx] * rho[idx];
      }
      vel[dim] = (weight > Real(0.0)) ? (vel[dim] / weight) : Real(0.0);
    }  // ENDFOR dim

  }  // ENDELSE !Zeus

  return vel;
}

std::array<Real, MAX_DIMENSION> grid::AveragedVelocityAtCell3D(int index, int DensNum,
                                                               int Vel1Num) {
  if (enzo::target::gpu_active() && MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  }
  constexpr int kLeft = -2;
  constexpr int kRight = 2;
  constexpr int kNumNeighbours = 125;

  const int offset[] = {1, GridDimension[0], GridDimension[0] * GridDimension[1]};
  const int grid_size = GridDimension[0] * GridDimension[1] * GridDimension[2];
  int indices[kNumNeighbours];
  std::array<Real, MAX_DIMENSION> vel = {0, 0, 0};
  Real *rho = BaryonField[DensNum];
  Real *allv[] = {BaryonField[Vel1Num], BaryonField[Vel1Num + 1], BaryonField[Vel1Num + 2]};

  int count = 0;
  for (int x = kLeft; x <= kRight; x++) {
    for (int y = kLeft; y <= kRight; y++) {
      for (int z = kLeft; z <= kRight; z++) {
        const int idx = index + x * offset[0] + y * offset[1] + z * offset[2];
        if (idx >= 0 && idx < grid_size) {
          indices[count++] = idx;
        }
      }
    }
  }

  for (int dim = 0; dim < GridRank; dim++) {
    Real weight = 0;
    Real accum = 0;
    for (int i = 0; i < count; i++) {
      const int idx = indices[i];
      const Real r = rho[idx];
      weight += r;
      if (HydroMethod == Zeus_Hydro) {
        const int idx_p = (idx + offset[dim] < grid_size) ? (idx + offset[dim]) : idx;
        accum += Real(0.5) * (allv[dim][idx] + allv[dim][idx_p]) * r;
      } else {
        accum += allv[dim][idx] * r;
      }
    }
    vel[dim] = (weight > Real(0.0)) ? (accum / weight) : Real(0.0);
  }

  return vel;
}
