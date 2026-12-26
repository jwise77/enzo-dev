/***********************************************************************
/
/  GRID CLASS (INTERPOLATE PARTICLE POSITIONS FROM THE ACCELERATION FIELD)
/
/  written by: Greg Bryan
/  date:       March, 1995
/  modified1:
/
/  PURPOSE:
/
/  NOTE: THIS ROUTINE DOES NOT TRANSFER DATA BETWEEN PROCESSORS!
/
************************************************************************/

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ActiveParticle.h"

#define APDEBUG 0

/*
 * Interpolate gravitational accelerations (and potential when ComputePotential is set)
 * from FromGrid onto this grid's regular and active particles (code acceleration units),
 * applying a -0.5 * FromGrid->CellWidth[dim][0] offset for DIFFERENCE_TYPE_STAGGERED
 * spatial dimensions. Resets active particle accelerations per type via
 * ActiveParticleResetAccelerations. Operates locally on host with no MPI transfer.
 */
int grid::InterpolateParticlePositions(grid *FromGrid, int DifferenceType,
                                       bool allow_replicated_source) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kParticles | enzo::target::kParticleAccel,
                        enzo::target::AccessMode::kReadWrite);
  }

  /* Loop over all active dimensions */

  int dim1;

  for (int dim = 0; dim < GridRank + ComputePotential; dim++) {
    /* Adjust the grid position if the acceleration is face-centered. */

    const FLOAT offset = (DifferenceType == DIFFERENCE_TYPE_STAGGERED && dim != GridRank)
                             ? (-FLOAT(0.5) * FromGrid->CellWidth[dim][0])
                             : FLOAT(0.0);

    if (NumberOfParticles > 0)
      if (FromGrid->InterpolatePositions(ParticlePosition, dim, ParticleAcceleration[dim],
                                         NumberOfParticles, offset,
                                         allow_replicated_source) == FAIL) {
        ENZO_FAIL("Error in grid->InterpolatePositions.\n");
      }

    if (NumberOfActiveParticles > 0) {
      FLOAT **ActiveParticlePosition = new FLOAT *[GridRank];
      for (dim1 = 0; dim1 < GridRank; dim1++)
        ActiveParticlePosition[dim1] = new FLOAT[NumberOfActiveParticles];
      this->GetActiveParticlePosition(ActiveParticlePosition);

      if (FromGrid->InterpolatePositions(ActiveParticlePosition, dim,
                                         ActiveParticleAcceleration[dim], NumberOfActiveParticles,
                                         offset, allow_replicated_source) == FAIL) {
        ENZO_FAIL("Error in grid->InterpolatePositions.\n");
      }
      /* Reset Active Particle positions if required */
      ActiveParticleResetAccelerations(ActiveParticleAcceleration[dim], NumberOfActiveParticles,
                                       ActiveParticles);

      for (dim1 = 0; dim1 < GridRank; dim1++)
        delete[] ActiveParticlePosition[dim1];
      delete[] ActiveParticlePosition;
    }

    if (ProblemType == 29) {
      for (int i = 0; i < NumberOfParticles; i++)
        enzo::print("{}  particle accelerations:  {:e} {:e} {:e}\n", ParticleNumber[i],
                    ParticleAcceleration[0][i], ParticleAcceleration[1][i],
                    ParticleAcceleration[2][i]);
      fflush(stdout);
    }
  }

  return SUCCESS;
}
