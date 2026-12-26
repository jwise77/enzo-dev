/**********************************************************************
/
/  GRID CLASS (COMPUTE DOMAIN BOUNDARY MASS FLUX)
/
/  written by: Andrew Emerick
/  date:       January, 2017
/  modified1:
/
/  PURPOSE:
/    For density field and all species fields, compute
/    mass flux on domain boundary to count mass that
/    has left the domain. Stores this in global counter
/
/  RETURNS:
/     SUCCESS or FAIL
***********************************************************************/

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
#include "TopGridData.h"
#include "phys_constants.h"

// Accumulates outflowing mass (in solar masses) crossing external domain boundaries for
// total density and passive mass-carrying fields listed in BoundaryMassFluxFieldNumbers.
// Converts code BoundaryFluxes via CellWidth^3 * MassUnits / SolarMass on outflow faces
// specified by MetaData into grid_BoundaryMassFluxContainer and adds to
// allgrid_BoundaryMassFluxContainer. Requires host BoundaryFluxes RO on owning rank.
int grid::ComputeDomainBoundaryMassFlux(Real *allgrid_BoundaryMassFluxContainer,
                                        TopGridData *MetaData) {
  /* Return if this doesn't concern us */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (BoundaryFluxes != NULL) {
    RequireFluxesOnHost(BoundaryFluxes, enzo::target::AccessMode::kReadOnly);
  }

  this->PrepareBoundaryMassFluxFieldNumbers();

  /* get units */
  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  double MassUnits = 1.0;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               &MassUnits, this->Time) == FAIL) {
    ENZO_FAIL("Error in GetUnits");
  }

  /* Is this grid on the edge of the domain */
  int GridOffsetLeft[MAX_DIMENSION], GridOffsetRight[MAX_DIMENSION];
  for (int dim = 0; dim < MAX_DIMENSION; dim++) {
    if (dim < this->GridRank) {
      GridOffsetLeft[dim] =
          enzo::nint((this->GridLeftEdge[dim] - DomainLeftEdge[dim]) / this->CellWidth[dim][0]);
      GridOffsetRight[dim] =
          enzo::nint((this->GridRightEdge[dim] - DomainRightEdge[dim]) / this->CellWidth[dim][0]);
    } else {
      GridOffsetLeft[dim] = 0;
      GridOffsetRight[dim] = 0;
    }
  }

  int NumberOfBoundaryMassFields = 0;
  for (int i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; i++) {
    grid_BoundaryMassFluxContainer[i] = 0.0;
    if (BoundaryMassFluxFieldNumbers[i] != -1)
      NumberOfBoundaryMassFields++;
  }

  /* conversion factor to go from flux to actual mass */
  Real conversion;

  /* now loop over each dimension to check if at boundary - sum if we are */
  for (int dim = 0; dim < MAX_DIMENSION; dim++) {
    if (GridOffsetLeft[dim] != 0 && GridOffsetRight[dim] != 0)
      continue;  // not at any domain boundary

    int size = 1;
    for (int j = 0; j < GridRank; j++)
      size *= BoundaryFluxes->LeftFluxEndGlobalIndex[dim][j] -
              BoundaryFluxes->LeftFluxStartGlobalIndex[dim][j] + 1;

    /* (convert from dt * flux (density / area)  to mass in solar masses) */
    conversion = enzo::pow(this->CellWidth[dim][0], 3) * MassUnits / SolarMass;

    /* if here, we are at a domain boundary */
    if (MetaData->LeftFaceBoundaryCondition[dim] == outflow) {
      for (int i = 0; i < NumberOfBoundaryMassFields; i++) {
        Real left_mass = 0.0;

        int field_num = BoundaryMassFluxFieldNumbers[i];
        for (int index = 0; index < size; index++) {
          if (GridOffsetLeft[dim] == 0)
            left_mass +=
                enzo::max(-1.0 * this->BoundaryFluxes->LeftFluxes[field_num][dim][index], 0.0);
        }

        grid_BoundaryMassFluxContainer[i] += (left_mass)*conversion;
        // add into global container on this processor
        allgrid_BoundaryMassFluxContainer[i] += grid_BoundaryMassFluxContainer[i];
      }

    }  // if left

    if (MetaData->RightFaceBoundaryCondition[dim] == outflow) {
      for (int i = 0; i < NumberOfBoundaryMassFields; i++) {
        Real right_mass = 0.0;

        int field_num = BoundaryMassFluxFieldNumbers[i];
        for (int index = 0; index < size; index++) {
          if (GridOffsetRight[dim] == 0)
            right_mass += enzo::max(this->BoundaryFluxes->RightFluxes[field_num][dim][index], 0.0);
        }

        grid_BoundaryMassFluxContainer[i] += (right_mass)*conversion;
        // add into global container on this processor
        allgrid_BoundaryMassFluxContainer[i] += grid_BoundaryMassFluxContainer[i];
      }
    }  // if right

    //      if (grid_BoundaryMassFluxContainer[i] > 0) printf("field_num = %" ISYM" mass = %" ESYM"\n", field_num, grid_BoundaryMassFluxContainer[i]);

  }  // end loop over dim

  return SUCCESS;
}
