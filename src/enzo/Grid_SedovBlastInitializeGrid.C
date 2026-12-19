/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE GRID FOR 2D SEDOV BLAST WAVE TEST) 
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Alexei Kritsuk, January 2005.
/
/  PURPOSE: Sets the total energy in the initial explosion region
/           Assumes 2D.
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

Eint grid::SedovBlastInitializeGrid(Real dr, Real SedovBlastInnerTotalEnergy) {
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  /* declarations */

  Eint size = 1, dim;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  enzo::init::GridHydroMHDFieldIndices hf;
  if (enzo::init::IdentifyGridHydroMHDFields(*this, hf) == FAIL) {
    ENZO_FAIL("Error in IdentifyGridHydroMHDFields.\n");
  }

  /* set fields in the initial explosion region: x^2+y^2 < dr^2. */

  Eint index, jndex, i;
  Real zonex, zoney, dr2 = dr * dr;
  for (i = 0; i < size; i++) {
    index = i % GridDimension[0];
    jndex = (i - index) / GridDimension[0];
    zonex = *(CellLeftEdge[0] + index) + 0.5 * (*(CellWidth[0] + index));
    zoney = *(CellLeftEdge[1] + jndex) + 0.5 * (*(CellWidth[1] + jndex));
    zonex -= 0.5 * CellWidth[0][0] * (GridEndIndex[0] - GridStartIndex[0] + 1) + GridLeftEdge[0];
    zoney -= 0.5 * CellWidth[1][0] * (GridEndIndex[1] - GridStartIndex[1] + 1) + GridLeftEdge[1];
    if (zonex * zonex + zoney * zoney < dr2) {
      enzo::init::WriteCellHydroMHDState(*this, hf, i, BaryonField[hf.DensNum][i],
                                         SedovBlastInnerTotalEnergy, Real(0), Real(0), Real(0));
    }
  }

  return SUCCESS;
}
