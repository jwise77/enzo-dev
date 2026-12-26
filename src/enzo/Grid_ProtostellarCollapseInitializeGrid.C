/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE PROTOSTELLAR CORE COLLAPSE TEST) 
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Alexei Kritsuk, June 2005.
/
/  PURPOSE: Sets the initial core region.
/
/  RETURNS: FAIL or SUCCESS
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
#include "EnzoProblemInitHelpers.h"

// Initializes the spherical rotating core region (r < CoreRadius around the
// domain center) for the protostellar collapse test using code-unit density,
// specific internal energy, and solid-body angular velocity Omega around the
// z-axis (vx = Omega*dy, vy = -Omega*dx, vz = 0). Runs only on the owning MPI
// rank (ProcessorNumber == MyProcessorNumber) on CPU after grid allocation.
int grid::ProtostellarCollapseInitializeGrid(Real ProtostellarCollapseCoreDensity,
                                             Real ProtostellarCollapseCoreEnergy,
                                             Real ProtostellarCollapseCoreRadius,
                                             Real ProtostellarCollapseAnguarVelocity) {
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  /* declarations */

  int size = 1, dim;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  enzo::init::GridHydroMHDFieldIndices hf;
  if (enzo::init::IdentifyGridHydroMHDFields(*this, hf) == FAIL) {
    ENZO_FAIL("Error in IdentifyGridHydroMHDFields.\n");
  }

  /* set fields in the rotating core region: x^2+y^2+z^2 < dr^2. */

  int index, jndex, kndex, i;
  Real zonex, zoney, zonez;
  Real r2 = ProtostellarCollapseCoreRadius * ProtostellarCollapseCoreRadius;
  Real xcenter = (DomainRightEdge[0] - DomainLeftEdge[0]) / 2.0;
  Real ycenter = (DomainRightEdge[1] - DomainLeftEdge[1]) / 2.0;
  Real zcenter = (DomainRightEdge[2] - DomainLeftEdge[2]) / 2.0;
  for (i = 0; i < size; i++) {
    index = i % GridDimension[0];
    jndex = ((i - index) % (GridDimension[0] * GridDimension[1])) / GridDimension[0];
    kndex = (i - index - jndex * GridDimension[0]) / GridDimension[0] / GridDimension[1];

    zonex = *(CellLeftEdge[0] + index) + 0.5 * (*(CellWidth[0] + index)) - xcenter;
    zoney = *(CellLeftEdge[1] + jndex) + 0.5 * (*(CellWidth[1] + jndex)) - ycenter;
    zonez = *(CellLeftEdge[2] + kndex) + 0.5 * (*(CellWidth[2] + kndex)) - zcenter;

    if (zonex * zonex + zoney * zoney + zonez * zonez < r2) {
      enzo::init::WriteCellHydroMHDState(*this, hf, i, ProtostellarCollapseCoreDensity,
                                         ProtostellarCollapseCoreEnergy,
                                         ProtostellarCollapseAnguarVelocity * zoney,
                                         -ProtostellarCollapseAnguarVelocity * zonex, Real(0.0));
    }
  }

  return SUCCESS;
}
