/***********************************************************************
/
/  GRID CLASS: Phases
/
/  written by: Wolfram Schmidt
/  date:       October 2005
/  modified1: Sep, 2014: modified to support Enzo 2.4 // P. Grete
/
/  PURPOSE: sets initial phase factors and phase multiplicators
/           for the inverse FT of the global forcing spectrum
/           onto the local grid
/
************************************************************************/

#include <vector>

#include "preincludes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "StochasticForcing.h"
#include "phys_constants.h"

// Precomputes initial trigonometric phase factors (`PhaseFctInitEven`, `PhaseFctInitOdd`)
// at cell index (0, 0, 0) and per-cell phase shift multipliers (`PhaseFctMultEven`,
// `PhaseFctMultOdd`) along each active axis for the inverse FT of `Forcing` modes onto
// this grid. Allocates phase arrays once per grid (no-op if already initialized) using
// periodic domain wavenumbers k_d = 2*pi / L_d.
void grid::Phases() {
  int dim, i, j, k, m, n;
  int i1 = Forcing.get_LeftBoundary(1), i2 = Forcing.get_RightBoundary(1);
  int j1 = Forcing.get_LeftBoundary(2), j2 = Forcing.get_RightBoundary(2);
  int k2 = Forcing.get_RightBoundary(3);
  int size = Forcing.get_NumModes();
  std::vector<int> mask(size);

  Real delta[MAX_DIMENSION];
  Real wave_number[MAX_DIMENSION];
  Real phase_start[MAX_DIMENSION];
  Real incr[MAX_DIMENSION];

  if ((PhaseFctInitEven != NULL) && (PhaseFctInitOdd != NULL))
    return;

  if (debug)
    enzo::print("Computing initial phase factors\n");

  PhaseFctInitEven = new Real[size];
  PhaseFctInitOdd = new Real[size];

  Forcing.copy_mask(mask.data());

  for (dim = 0; dim < GridRank; dim++) {
    delta[dim] =
        (GridRightEdge[dim] - GridLeftEdge[dim]) / (GridEndIndex[dim] - GridStartIndex[dim] + 1);
    wave_number[dim] = 2. * pi / (DomainRightEdge[dim] - DomainLeftEdge[dim]);
    phase_start[dim] = wave_number[dim] * (GridLeftEdge[dim] - GridStartIndex[dim] * delta[dim]);
    incr[dim] = wave_number[dim] * delta[dim];

    PhaseFctMultEven[dim] = new Real[size];
    PhaseFctMultOdd[dim] = new Real[size];

    for (m = 0; m < size; m++) {
      PhaseFctMultEven[dim][m] = 1.0;
      PhaseFctMultOdd[dim][m] = 0.0;
    }
  }

  if (debug)
    enzo::print("Computing phase factor multiplicators\n");

  /* calculate initial phase factors corresponding to the origin of the grid 
       and multiplicators for single cell shifts */

  m = 0;
  for (i = 1; i <= i2; i++)
    if (mask[i - 1]) {
      PhaseFctInitEven[m] = cos(i * phase_start[0]);
      PhaseFctInitOdd[m] = sin(i * phase_start[0]);

      PhaseFctMultEven[0][m] = cos(i * incr[0]);
      PhaseFctMultOdd[0][m] = sin(i * incr[0]);

      ++m;
    }

  // 2D modes: accumulate cross-axis cos/sin angle-addition factors in (x, y).
  if (GridRank > 1) {
    n = i2;
    for (j = 1; j <= j2; j++)
      for (i = i1; i <= i2; i++)
        if (mask[n++]) {
          PhaseFctInitEven[m] = cos(i * phase_start[0]) * cos(j * phase_start[1]) -
                                sin(i * phase_start[0]) * sin(j * phase_start[1]);
          PhaseFctInitOdd[m] = cos(i * phase_start[0]) * sin(j * phase_start[1]) +
                               sin(i * phase_start[0]) * cos(j * phase_start[1]);

          PhaseFctMultEven[0][m] = cos(i * incr[0]);
          PhaseFctMultOdd[0][m] = sin(i * incr[0]);

          PhaseFctMultEven[1][m] = cos(j * incr[1]);
          PhaseFctMultOdd[1][m] = sin(j * incr[1]);

          ++m;
        }

    // 3D modes: extend (x, y) phase origin by z angle-addition terms for active masks.
    if (GridRank > 2) {
      for (k = 1; k <= k2; k++)
        for (j = j1; j <= j2; j++)
          for (i = i1; i <= i2; i++)
            if (mask[n++]) {
              PhaseFctInitEven[m] = (cos(i * phase_start[0]) * cos(j * phase_start[1]) -
                                     sin(i * phase_start[0]) * sin(j * phase_start[1])) *
                                        cos(k * phase_start[2]) -
                                    (cos(i * phase_start[0]) * sin(j * phase_start[1]) +
                                     sin(i * phase_start[0]) * cos(j * phase_start[1])) *
                                        sin(k * phase_start[2]);

              PhaseFctInitOdd[m] = (cos(i * phase_start[0]) * cos(j * phase_start[1]) -
                                    sin(i * phase_start[0]) * sin(j * phase_start[1])) *
                                       sin(k * phase_start[2]) +
                                   (cos(i * phase_start[0]) * sin(j * phase_start[1]) +
                                    sin(i * phase_start[0]) * cos(j * phase_start[1])) *
                                       cos(k * phase_start[2]);

              // Store per-cell phase shift multipliers along (x, y, z) for this 3D mode.
              PhaseFctMultEven[0][m] = cos(i * incr[0]);
              PhaseFctMultOdd[0][m] = sin(i * incr[0]);

              PhaseFctMultEven[1][m] = cos(j * incr[1]);
              PhaseFctMultOdd[1][m] = sin(j * incr[1]);

              PhaseFctMultEven[2][m] = cos(k * incr[2]);
              PhaseFctMultOdd[2][m] = sin(k * incr[2]);

              ++m;
            }
    }
  }
}
