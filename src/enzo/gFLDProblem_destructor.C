/*****************************************************************************
 *                                                                           *
 * Copyright 2006 Daniel R. Reynolds                                         *
 * Copyright 2006 Laboratory for Computational Astrophysics                  *
 * Copyright 2006 Regents of the University of California                    *
 *                                                                           *
 * This software is released under the terms of the "Enzo Public License"    *
 * in the accompanying LICENSE file.                                         *
 *                                                                           *
 *****************************************************************************/
/***********************************************************************
/
/  Gray Flux-Limited Diffusion Implicit Problem Class destructor routine
/
/  written by: Daniel Reynolds
/  date:       March, 2006
/  modified1:  
/
/  PURPOSE: Frees all memory allocated for the implicit FLD problem.
/
************************************************************************/
#ifdef TRANSFER
#include "gFLDProblem.h"

// Releases all heap and HYPRE resources owned by gFLDProblem: stencil/grid/matrix/
// vector handles (under USE_HYPRE), InexactNewton state, EnzoVector temporaries and
// Jacobian blocks L[0..Nchem+1], scratch/opacity buffers, MarshakParms (for Models
// 20-29), and allocated EBdryVals faces. Host-only teardown; does not free non-owning
// Enzo field pointers (vx, vy, vz, rho, eh), FBdryVals, or UTypVals.
gFLDProblem::~gFLDProblem() {
  //   if (debug)  printf("Entering gFLDProblem::destructor routine\n");

#ifdef USE_HYPRE
  // delete HYPRE objects
  if (stencil != NULL)
    HYPRE_StructStencilDestroy(stencil);
  if (grid != NULL)
    HYPRE_StructGridDestroy(grid);
#endif

  // delete EnzoVectors and other internal arrays
  int i, j;
  //   InexactNewton solver requires deleting the structure
  delete INSolve;
  //   EnzoVectors require deleting the structure
  delete sol;
  delete U0;
  delete tmp1;
  delete tmp2;
  delete tmp3;
  delete extsrc;
  delete rhs0;
  delete rhs;
  if (L != NULL) {
    for (i = 0; i < (Nchem + 2); i++)
      delete L[i];
  }

  //   arrays require deleting the array
#ifdef USE_HYPRE
  if (rhsvec != NULL)
    HYPRE_StructVectorDestroy(rhsvec);
  if (solvec != NULL)
    HYPRE_StructVectorDestroy(solvec);
  if (P != NULL)
    HYPRE_StructMatrixDestroy(P);
#endif
  delete[] Ptmpvec;
  delete[] HYPREbuff;
  delete[] FluidEnergyCorrection;
  delete[] Temp;
  delete[] OpacityP;
  delete[] OpacityE;
  delete[] L;
  if ((Model >= 20) && (Model <= 29))
    delete[] MarshakParms;

  // delete boundary condition arrays
  for (i = 0; i < 3; i++)
    for (j = 0; j < 2; j++)
      if (EBdryVals[i][j] != NULL)
        delete[] EBdryVals[i][j];
}
#endif
