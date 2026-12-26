/***********************************************************************
/
/  GRID CLASS (RE-INITIALIZE FOR A SUPERNOVA EXPLOSION RUN)
/
/  written by: Greg Bryan
/  date:       February, 2000
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
#include <cmath>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoProblemInitHelpers.h"

/*
 * Re-initializes a spherical supernova ejecta region on an existing grid at
 * restart, setting density to EjectaDensity, zeroing velocities, and tapering
 * EjectaThermalEnergy over 0.8-1.2 * EjectaRadius (all in code units).
 *
 * Uses periodic minimum-image distances per axis via IsDomainPeriodicAxis and
 * increments *NumberOfCellsSet for every modified cell inside 1.2 * R.
 * Residency: Host-only; exits early if MyProcessorNumber != ProcessorNumber,
 * calls RequireOnHost(kBaryons, kReadWrite), and fails if ColourField is set.
 */
int grid::SupernovaRestartInitialize(Real EjectaDensity, Real EjectaRadius,
                                     Real EjectaThermalEnergy, FLOAT EjectaCenter[3],
                                     int ColourField, int *NumberOfCellsSet) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  /* declarations */

  int dim, i, j, k, n;
  FLOAT delx, dely, delz, radius2, DomainWidth[MAX_DIMENSION] = {0.0, 0.0, 0.0};
  for (dim = 0; dim < GridRank; dim++)
    DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];

  /* Set up colour field. */

  if (ColourField) {
    ENZO_FAIL("ColourField not implemented yet.\n");
  }

  /* Find fields: density, total energy, velocity1-3. */

  enzo::init::GridHydroMHDFieldIndices hf;
  if (enzo::init::IdentifyGridHydroMHDFields(*this, hf) == FAIL) {
    ENZO_FAIL("Error in IdentifyGridHydroMHDFields.\n");
  }

  /* Loop over grid and set quantities. */

  n = 0;
  for (k = 0; k < GridDimension[2]; k++) {
    if (GridRank > 2) {
      delz = std::fabs(CellLeftEdge[2][k] + 0.5 * CellWidth[2][k] - EjectaCenter[2]);
      if (IsDomainPeriodicAxis(2))
        delz = enzo::min(delz, DomainWidth[2] - delz);
    } else
      delz = 0;

    for (j = 0; j < GridDimension[1]; j++) {
      if (GridRank > 1) {
        dely = std::fabs(CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - EjectaCenter[1]);
        if (IsDomainPeriodicAxis(1))
          dely = enzo::min(dely, DomainWidth[1] - dely);
      } else
        dely = 0;

      for (i = 0; i < GridDimension[0]; i++, n++) {
        delx = std::fabs(CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - EjectaCenter[0]);
        if (IsDomainPeriodicAxis(0))
          delx = enzo::min(delx, DomainWidth[0] - delx);

        /* Compute square of distance from cell to center. */

        radius2 = delx * delx + dely * dely + delz * delz;

        if (radius2 <= EjectaRadius * EjectaRadius * 1.2 * 1.2) {
          Real r1 = sqrt(radius2) / EjectaRadius;
          Real ramp = enzo::min(enzo::max(1.0 - (r1 - 0.8) / 0.4, 0.01), 1.0);

          /* Cell is within ejecta, so set density, etc. */

          enzo::init::WriteCellHydroMHDState(*this, hf, n, EjectaDensity,
                                             EjectaThermalEnergy * ramp, Real(0), Real(0), Real(0));
          (*NumberOfCellsSet)++;

        }  // end: if (radius2 < EjectaRadius*EjectaRadius)

      }  // next i
    }  // next j
  }  // next j

  return SUCCESS;
}
