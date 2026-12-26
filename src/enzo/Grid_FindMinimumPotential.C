/***********************************************************************
/
/  RETURN MINIMUM OF GRAVITATIONAL POTENTIAL IN A CONTROL VOLUME
/
/  written by: John Regan
/  date:       January 2017
/  modified1:
/
/  PURPOSE: Used to test for minimum of the potential
/
************************************************************************/
#include "preincludes.h"
#include <cmath>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "phys_constants.h"

// Scans active cells within spherical radius (code length units) of cellpos and returns the
// minimum non-NaN value of PotentialField (code specific energy units), or 1e20 if none.
// Calls ENZO_FAIL if PotentialField is null. Host-only.
Real grid::FindMinimumPotential(FLOAT *cellpos, FLOAT radius, Real *PotentialField) {
  if (PotentialField == NULL)
    ENZO_FAIL("PotentialField not defined.");

  int i = 0, j = 0, k = 0;
  FLOAT dx, dy, dz;
  FLOAT dx2, dy2, dz2;
  const FLOAT r2 = radius * radius;
  FLOAT pos[3];
  Real GravitationalMinimum = 1e20;
  int index = 0;

  /* Need to find gravitational minimum of this grid in advance */
  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    pos[2] = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k];
    dz = cellpos[2] - pos[2];
    dz2 = dz * dz;
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      pos[1] = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
      dy = cellpos[1] - pos[1];
      dy2 = dy * dy;
      index = GRIDINDEX_NOGHOST(GridStartIndex[0], j, k);
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
        pos[0] = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        dx = cellpos[0] - pos[0];
        dx2 = dx * dx;
        if (std::isnan(PotentialField[index]))
          continue;
        /* Use only values within the control volume */
        if ((dx2 + dy2 + dz2 <= r2) && (PotentialField[index] < GravitationalMinimum))
          GravitationalMinimum = PotentialField[index];
      }
    }
  }

  return GravitationalMinimum;
}

// Computes the direct N^2 Newtonian potential Phi = -G * sum_j(m_j / r_ij) in place into
// PotentialField (code specific energy units) from BaryonField[DensNum] (code density units),
// using half-cell softening (dx / 2) for self-terms. Host-only (RequireOnHost kBaryons).
void grid::CalculatePotentialField(Real *PotentialField, int DensNum, Real DensityUnits,
                                   Real TimeUnits, Real LengthUnits) {
  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  int i = 0, j = 0, k = 0, ii = 0, jj = 0, kk = 0;
  FLOAT dx, dy, dz, dx2, dy2, dz2;
  FLOAT sep = 0;
  const FLOAT dV = CellWidth[0][0] * CellWidth[0][0] * CellWidth[0][0];
  FLOAT pos[3], pos_j[3];
  Real G = GravitationalConstant;
  Real mass_j = 0;
  int index = 0, lindex = 0;
  Real *density = BaryonField[DensNum];

  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    pos[2] = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k];
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      pos[1] = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
      index = GRIDINDEX_NOGHOST(GridStartIndex[0], j, k);
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
        pos[0] = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];

        // Accumulate Newtonian -G * m_j / r from all active cells with dx/2 self-softening.
        for (kk = GridStartIndex[2]; kk <= GridEndIndex[2]; kk++) {
          pos_j[2] = CellLeftEdge[2][kk] + 0.5 * CellWidth[2][kk];
          dz = pos[2] - pos_j[2];
          dz2 = dz * dz;
          for (jj = GridStartIndex[1]; jj <= GridEndIndex[1]; jj++) {
            pos_j[1] = CellLeftEdge[1][jj] + 0.5 * CellWidth[1][jj];
            dy = pos[1] - pos_j[1];
            dy2 = dy * dy;
            lindex = GRIDINDEX_NOGHOST(GridStartIndex[0], jj, kk);
            for (ii = GridStartIndex[0]; ii <= GridEndIndex[0]; ii++, lindex++) {
              mass_j = static_cast<Real>(density[lindex] * dV);
              pos_j[0] = CellLeftEdge[0][ii] + 0.5 * CellWidth[0][ii];
              dx = pos[0] - pos_j[0];
              dx2 = dx * dx;
              sep = sqrt(dx2 + dy2 + dz2);
              if (index == lindex) {
                sep = CellWidth[0][ii] / 2.0;
              }
              PotentialField[index] += static_cast<Real>(-G * mass_j / sep);
            }
          }
        }
      }
    }
  }
  return;
}
