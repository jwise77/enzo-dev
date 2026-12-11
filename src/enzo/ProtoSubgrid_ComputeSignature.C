/***********************************************************************
/
/  PROTOSUBGRID CLASS (COMPUTES A 1D SIGNATURE (PROJECTION))
/
/  written by: Greg Bryan
/  date:       October, 1995
/  modified1:
/
/  PURPOSE:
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

/* function prototypes */

extern "C" void FORTRAN_NAME(project)(Eint *rank, Eint *i1, Eint *i2, Eint *i3, Eint *iline,
                                      Eint *pdim, Eint *field, Eint *line);

Eint ProtoSubgrid::ComputeSignature(Eint dim) {
  /* Error check. */

  if (dim >= GridRank) {
    ENZO_VFAIL("Project: dim = {} > GridRank = {}\n", dim, GridRank)
  }

  /* Already done? */

  if (Signature[dim] != NULL)
    return SUCCESS;

  /* Allocate space. */

  Signature[dim] = new Eint[GridDimension[dim]];
  for (Eint i = 0; i < GridDimension[dim]; i++)
    Signature[dim][i] = 0;

  /* Perform projection (and clear line)
     For 1D grids, no projection necessary, just copy. */

  if (GridRank == 1)
    for (Eint i = 0; i < GridDimension[dim]; i++)
      Signature[dim][i] += (GridFlaggingField[i]) ? 1 : 0;
  else
    FORTRAN_NAME(project)(&GridRank, GridDimension, GridDimension + 1, GridDimension + 2,
                          &GridDimension[dim], &dim, GridFlaggingField, Signature[dim]);

  /*  if (debug) {

      printf ("sig[%" ISYM"]=%" ISYM": ", dim, GridDimension[dim]);
      for (int j = 0; j < GridDimension[dim]; j++)
      printf("%" ISYM" ", Signature[dim][j]);
      printf("\n");
      } */

  return SUCCESS;
}
