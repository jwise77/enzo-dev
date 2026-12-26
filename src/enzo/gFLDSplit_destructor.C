/*****************************************************************************
 *                                                                           *
 * Copyright 2009 Daniel R. Reynolds                                         *
 *                                                                           *
 * This software is released under the terms of the "Enzo Public License"    *
 * in the accompanying LICENSE file.                                         *
 *                                                                           *
 *****************************************************************************/
/***********************************************************************
/
/  Gray Flux-Limited Diffusion Split Implicit Problem Class 
/  Destructor routine
/
/  written by: Daniel Reynolds
/  date:       July 2009
/  modified1:  
/
/  PURPOSE: Frees all memory allocated for the implicit FLD problem.
/
************************************************************************/
#ifdef TRANSFER
#include "gFLDSplit.h"

// Purpose: Release all heap memory and HYPRE structured solver objects owned by gFLDSplit
//   (EnzoVectors sol/U0/extsrc, linear solver buffers, auxiliary arrays, and BdryVals).
// Preconditions: Destroys HYPRE stencil/grid/matrix/vectors only under USE_HYPRE when non-null;
//   non-owning Enzo field pointers (vx, vy, vz, rho, eh) are untouched, and private cgs_*
//   std::vector tables release automatically.
gFLDSplit::~gFLDSplit() {
  //   if (debug)  printf("Entering gFLDSplit::destructor routine\n");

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
  delete sol;
  delete U0;
  delete extsrc;

  //   arrays require deleting the array
#ifdef USE_HYPRE
  if (rhsvec != NULL)
    HYPRE_StructVectorDestroy(rhsvec);
  if (solvec != NULL)
    HYPRE_StructVectorDestroy(solvec);
  if (P != NULL)
    HYPRE_StructMatrixDestroy(P);
#endif
  delete[] matentries;
  delete[] rhsentries;
  delete[] HYPREbuff;
  delete[] FluidEnergyCorrection;
  delete[] OpacityE;
  delete[] Temperature;
  delete[] Temperature0;

  // delete boundary condition arrays
  for (i = 0; i < 3; i++)
    for (j = 0; j < 2; j++) {
      if (BdryVals[i][j] != NULL)
        delete[] BdryVals[i][j];
    }
}
#endif
