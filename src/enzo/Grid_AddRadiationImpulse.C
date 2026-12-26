/***********************************************************************
/
/  ADD H2 DISSOCIATION EMISSION FROM SHINING PARTICLES
/
/  written by: John Wise
/  date:       March, 2006
/  modified1:
/
/  PURPOSE:
/
************************************************************************/
#include <stdlib.h>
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
#include "Hierarchy.h"
#include "CosmologyParameters.h"
#include "Star.h"
#include "phys_constants.h"

// Adds a causally limited 1/r^2 radiation impulse from point source pos [code length] into
// baryon field `field` across all cells (including ghost zones) inside the light cone
// r <= c * (PhotonTime - BirthTime) at PhotonTime. Converts sigma to code length^2 /
// TimeUnits and softens r at 10 pc in code units. Host-only; requires kBaryons kReadWrite
// on the owning rank.
int grid::AddRadiationImpulse(int field, double Luminosity, double sigma, FLOAT BirthTime,
                              FLOAT *pos) {
  int i, j, k, index, dim, FieldNum;
  Real kdiss_r2;
  FLOAT delx, dely, delz, DomainWidth[MAX_DIMENSION];
  FLOAT innerFront, outerFront;
  double radius2;

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  if ((FieldNum = FindField(field, FieldType, NumberOfBaryonFields)) < 0)
    ENZO_FAIL("Failed to find radiation field.");

  /* If using cosmology, get units. */

  Real TemperatureUnits, DensityUnits, LengthUnits, VelocityUnits, TimeUnits;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, PhotonTime);

  // Absorb the unit conversions into the cross-section
  sigma *= (double)TimeUnits / ((double)LengthUnits * (double)LengthUnits);

  for (dim = 0; dim < GridRank; dim++)
    DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];

  // Dilution factor (prevent breaking in the rate solver near the star)
  Real dilutionRadius = 10.0 * pc_cm / (double)LengthUnits;
  Real dilRadius2 = dilutionRadius * dilutionRadius;
  Real LightTravelDist = TimeUnits * clight / LengthUnits;

  // Determine the inner and outer radiation fronts
  innerFront = 0;
  outerFront = (PhotonTime - BirthTime) * LightTravelDist;

  /* Loop over cells */

  index = 0;
  kdiss_r2 = (Real)(Luminosity * sigma / (4.0 * pi));
  const bool periodic_z = RadiativeTransferPeriodicBoundary && IsDomainPeriodicAxis(2);
  const bool periodic_y = RadiativeTransferPeriodicBoundary && IsDomainPeriodicAxis(1);
  const bool periodic_x = RadiativeTransferPeriodicBoundary && IsDomainPeriodicAxis(0);
  for (k = 0; k < GridDimension[2]; k++) {
    delz = fabs(CellLeftEdge[2][k] + 0.5 * CellWidth[2][k] - pos[2]);
    if (periodic_z)
      delz = enzo::min(delz, DomainWidth[2] - delz);
    for (j = 0; j < GridDimension[1]; j++) {
      dely = fabs(CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - pos[1]);
      if (periodic_y)
        dely = enzo::min(dely, DomainWidth[1] - dely);
      for (i = 0; i < GridDimension[0]; i++, index++) {
        delx = fabs(CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - pos[0]);
        if (periodic_x)
          delx = enzo::min(delx, DomainWidth[0] - delx);
        radius2 = delx * delx + dely * dely + delz * delz;
        if (radius2 > outerFront * outerFront || radius2 < innerFront * innerFront)
          continue;

        radius2 = enzo::max(radius2, dilRadius2);
        BaryonField[FieldNum][index] += kdiss_r2 / radius2;

      }  // END: i-direction
    }  // END: j-direction
  }  // END: k-direction

  return SUCCESS;
}
