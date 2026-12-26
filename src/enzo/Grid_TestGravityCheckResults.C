/***********************************************************************
/
/  GRID CLASS (CHECK THE NUMERICAL GRAVITY FORCE AGAINST ANALYTIC)
/
/  written by: Greg Bryan
/  date:       July, 1995
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <algorithm>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "phys_constants.h"

/*
 * Evaluates gravitational force accuracy for the TestGravity problem on grids owned by
 * MyProcessorNumber. Compares each test particle's velocity-inferred acceleration
 * (ParticleVelocity / max(dtFixed, TopGrid->dtFixed)) against the analytic 1D/2D/3D point-mass
 * force around the domain center (with periodic minimum-image wrapping unless
 * TopGridIsolated), sorted deterministically by ParticleNumber (excluding central particle 0),
 * and writes (r / TopGridCellWidth, tangential, -radial, analytic) rows to fptr.
 */
int grid::TestGravityCheckResults(FILE *fptr, grid *TopGrid) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kParticles,
                      enzo::target::AccessMode::kReadOnly); /* declarations */

  int dim, i;
  Real dist[MAX_DIMENSION], Middle[MAX_DIMENSION], Width[MAX_DIMENSION];
  Real r, fanalytic = 0.0, fradial, ftang;

  /* Set constants. */

  for (dim = 0; dim < GridRank; dim++) {
    Middle[dim] = 0.5 * (DomainLeftEdge[dim] + DomainRightEdge[dim]);
    Width[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
  }

  /* Set top grid cell size. */

  Real TopGridCellWidth = TopGrid->CellWidth[0][0];
  dtFixed = enzo::max(dtFixed, TopGrid->dtFixed);

  /* Loop over particles in deterministic ParticleNumber order (skipping central
     point-mass particle ParticleNumber == 0) so spatial Morton re-ordering
     never permutes output rows or drops slot 0 test particles. */

  std::vector<int> order;
  order.reserve(static_cast<std::size_t>(NumberOfParticles));
  if (ParticleNumber != NULL) {
    for (i = 0; i < NumberOfParticles; i++) {
      if (ParticleNumber[i] != 0) {
        order.push_back(i);
      }
    }
    std::sort(order.begin(), order.end(),
              [this](int a, int b) { return ParticleNumber[a] < ParticleNumber[b]; });
  } else {
    for (i = 1; i < NumberOfParticles; i++) {
      order.push_back(i);
    }
  }

  for (int idx = 0; idx < static_cast<int>(order.size()); idx++) {
    i = order[static_cast<std::size_t>(idx)];
    /* Compute distance. */

    r = 0.0;
    fradial = 0.0;
    for (dim = 0; dim < GridRank; dim++) {
      dist[dim] = ParticlePosition[dim][i] - Middle[dim];
      if (fabs(dist[dim]) > Middle[dim] && GravityBoundaryType != TopGridIsolated)
        dist[dim] = -(Width[dim] - fabs(dist[dim])) * enzo::sign(dist[dim]);

      /* Compute distance. */

      r += dist[dim] * dist[dim];

      /* Compute radial component. */

      fradial += ParticleVelocity[dim][i] / dtFixed * dist[dim];
    }

    /* Normalize radial force components. */

    r = sqrt(r);
    fradial /= r;

    /* Compute tangential component. */

    ftang = 0.0;
    for (dim = 0; dim < GridRank; dim++)
      ftang += enzo::pow(ParticleVelocity[dim][i] / dtFixed, Real(2.0));
    ftang = sqrt(enzo::max(ftang - fradial * fradial, 0.0));

    /* Compute analytic acceleration. */

    if (GridRank == 1)
      fanalytic = 2.0 * pi * TopGridCellWidth;
    if (GridRank == 2)
      fanalytic = 2.0 / r * TopGridCellWidth * TopGridCellWidth;
    if (GridRank == 3)
      fanalytic = 1.0 / (r * r) * enzo::pow(TopGridCellWidth, 3);

    /* Output results. */

    enzo::print(fptr, "{:f}  {:e}   {:e}   {:e}\n", r / TopGridCellWidth, ftang, -fradial,
                fanalytic);

  }  // end loop over particles.

  /* If requested, set up the baryon field. */

  if (NumberOfBaryonFields > 0) {
    /* INCOMPLETE */
  }

  return SUCCESS;
}
