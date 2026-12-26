/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE GRID TO A DOUBLE MACH REFLECTION PROBLEM)
/
/  written by: Greg Bryan
/  date:       March, 1997
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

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
#include "EnzoProblemInitHelpers.h"

// Initializes the 2D/3D Woodward & Colella (1984) Mach 10 double Mach reflection
// test, placing post-shock state (d0, specific internal energy e0/d0, velocity
// [u0,v0,w0]) behind the 60-degree oblique shock (x < 1/6 + y/sqrt(3)) and ambient
// gas (rho=1.4, e_int=2.5/1.4, v=0) ahead in code units. Requires GridRank >= 2;
// registers the hydro schema on all ranks and writes BaryonField on the owning
// rank (host CPU).
int grid::DoubleMachInitializeGrid(Real d0, Real e0, Real u0, Real v0, Real w0) {
  /* declarations */

  int index, i, j, k;
  Real xx;

  /* error check */

  if (GridRank < 2) {
    ENZO_FAIL("GridRank must be > 1\n");
  }

  /* create fields */

  this->ApplyFieldSchema(
      enzo::init::BuildBasicHydroFieldSchema(GridRank, DualEnergyFormalism != 0));

  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->AllocateGrids();

  enzo::init::GridHydroMHDFieldIndices hf;
  if (enzo::init::IdentifyGridHydroMHDFields(*this, hf) == FAIL) {
    ENZO_FAIL("Error in IdentifyGridHydroMHDFields.\n");
  }

  /* set fields */

  for (k = 0; k < GridDimension[2]; k++)
    for (j = 0; j < GridDimension[1]; j++) {
      index = (k * GridDimension[1] + j) * GridDimension[0];
      xx = 1.0 / 6.0 + (CellLeftEdge[1][j] + 0.5 * CellWidth[1][j]) / sqrt(3.0);
      for (i = 0; i < GridDimension[0]; i++) {
        if (CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] < xx) {
          enzo::init::WriteCellHydroMHDState(*this, hf, index + i, d0, e0 / d0, u0, v0, w0);
        } else {
          enzo::init::WriteCellHydroMHDState(*this, hf, index + i, Real(1.4), Real(2.5) / Real(1.4),
                                             Real(0.0), Real(0.0), Real(0.0));
        }
      }
    }

  return SUCCESS;
}
