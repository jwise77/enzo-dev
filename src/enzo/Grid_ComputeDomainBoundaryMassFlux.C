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

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);

Eint grid::ComputeDomainBoundaryMassFlux(Real *allgrid_BoundaryMassFluxContainer,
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
  double MassUnits;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               this->Time) == FAIL) {
    ENZO_FAIL("Error in GetUnits");
  }
  MassUnits = DensityUnits * LengthUnits * LengthUnits * LengthUnits;  // mass unit

  /* Is this grid on the edge of the domain */
  Eint GridOffsetLeft[MAX_DIMENSION], GridOffsetRight[MAX_DIMENSION];
  for (Eint dim = 0; dim < MAX_DIMENSION; dim++) {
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

  Eint NumberOfBoundaryMassFields = 0;
  for (Eint i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; i++) {
    grid_BoundaryMassFluxContainer[i] = 0.0;
    if (BoundaryMassFluxFieldNumbers[i] != -1)
      NumberOfBoundaryMassFields++;
  }

  /* conversion factor to go from flux to actual mass */
  Real conversion;

  /* now loop over each dimension to check if at boundary - sum if we are */
  for (Eint dim = 0; dim < MAX_DIMENSION; dim++) {
    if (GridOffsetLeft[dim] != 0 && GridOffsetRight[dim] != 0)
      continue;  // not at any domain boundary

    Eint size = 1;
    for (Eint j = 0; j < GridRank; j++)
      size *= BoundaryFluxes->LeftFluxEndGlobalIndex[dim][j] -
              BoundaryFluxes->LeftFluxStartGlobalIndex[dim][j] + 1;

    /* (convert from dt * flux (density / area)  to mass in solar masses) */
    conversion = enzo::pow(this->CellWidth[dim][0], 3) * MassUnits / SolarMass;

    /* if here, we are at a domain boundary */
    if (MetaData->LeftFaceBoundaryCondition[dim] == outflow) {
      for (Eint i = 0; i < NumberOfBoundaryMassFields; i++) {
        Real left_mass = 0.0;

        Eint field_num = BoundaryMassFluxFieldNumbers[i];
        for (Eint index = 0; index < size; index++) {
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
      for (Eint i = 0; i < NumberOfBoundaryMassFields; i++) {
        Real right_mass = 0.0;

        Eint field_num = BoundaryMassFluxFieldNumbers[i];
        for (Eint index = 0; index < size; index++) {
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
