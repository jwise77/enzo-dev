/*****************************************************************************
 *                                                                           *
 * Copyright 2009 Daniel R. Reynolds                                         *
 *                                                                           *
 * This software is released under the terms of the "Enzo Public License"    *
 * in the accompanying LICENSE file.                                         *
 *                                                                           *
 *****************************************************************************/
/*
/  Free-streaming Radiation Implicit Problem Class
/  Destructor routine
/
/  written by: Daniel Reynolds
/  date:       March, 2009
/
************************************************************************/
#ifdef TRANSFER
#include "FSProb.h"

/* Frees all host-CPU resources owned by FSProb: HYPRE struct grid/stencil/matrix/vectors (under
   USE_HYPRE), EnzoVector fields (U0, extsrc, sol, kappa), solver scratch buffers (matentries,
   rhsentries, HYPREbuff), and allocated BdryVals[3][2] face arrays. */
FSProb::~FSProb() {
  // delete HYPRE objects
#ifdef USE_HYPRE
  if (stencil != NULL)
    HYPRE_StructStencilDestroy(stencil);
  if (grid != NULL)
    HYPRE_StructGridDestroy(grid);
#endif

  // delete EnzoVectors and other internal arrays
  int i, j;
  //   EnzoVectors require deleting the structure
  delete U0;
  delete extsrc;
  delete sol;
  delete kappa;

  //   arrays require deleting the array
#ifdef USE_HYPRE
  if (rhsvec != NULL)
    HYPRE_StructVectorDestroy(rhsvec);
  if (solvec != NULL)
    HYPRE_StructVectorDestroy(solvec);
  if (J != NULL)
    HYPRE_StructMatrixDestroy(J);
#endif
  delete[] matentries;
  delete[] rhsentries;
  delete[] HYPREbuff;

  // delete boundary condition arrays
  for (i = 0; i < 3; i++)
    for (j = 0; j < 2; j++) {
      if (BdryVals[i][j] != NULL)
        delete[] BdryVals[i][j];
    }
}
#endif
