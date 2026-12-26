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
/  Line-search step size
/
/  written by: Daniel R. Reynolds
/  date:       March, 2006
/  modified1:
/
/  PURPOSE:  Performs the 1D line-search to find lambda in the 
/            Newton correction  x = x + lambda*s, 0<lambda<=1
/
************************************************************************/
#include "performance.h"
#include "InexactNewton.h"
#include "global_data.h"

// Perform a 1D backtracking line search along the Newton correction x - LSsize * s
// starting at LSsize = 1.0 and halving LSsize while LSsize > LSmin until the global
// RMS residual norm satisfies fnorm < fnorm0.
// Inputs/outputs: prob (supplies nlresid), x (current iterate, unmodified), s (Newton step
// dx, unmodified); updates LSsize and fnorm using tmp1 and fvec. Returns SUCCESS or FAIL.
// Host-orchestrated; fvec->rmsnorm() performs the underlying MPI global norm reduction.
int InexactNewtonSolver::LinesearchStepSize(NonlinearProblemABC *prob, EnzoVector *x,
                                            EnzoVector *s) {
  //   if (debug)
  //     printf("Entering InexactNewtonSolver::LinesearchStepSize routine\n");

  // check whether linesearch needed
  LSsize = 1.0;
  if (tmp1->copy(x) != SUCCESS) {
    enzo::print(stderr, "Error in EnzoVector copy routine!\n");
    return FAIL;
  }
  if (tmp1->axpy(-LSsize, s) != SUCCESS) {
    enzo::print(stderr, "Error in EnzoVector axpy routine!\n");
    return FAIL;
  }
  if (prob->nlresid(fvec, tmp1) != SUCCESS) {
    enzo::print(stderr, "Error in Problem nlresid routine!\n");
    return FAIL;
  }
  fnorm = fvec->rmsnorm();

  if (fnorm < fnorm0) {
    if (debug)
      enzo::print("   lambda = {:g}  ->  fnorm = {:g} (relchange = {:g})\n", LSsize, fnorm,
                  fnorm / fnorm0);
    return SUCCESS;
  }

  // perform backtracking line-search
  while (LSsize > LSmin) {
    // reduce line-search step length
    LSsize *= 0.5;

    // check residual with this step length
    if (tmp1->copy(x) != SUCCESS) {
      enzo::print(stderr, "Error in EnzoVector copy routine!\n");
      return FAIL;
    }
    if (tmp1->axpy(-LSsize, s) != SUCCESS) {
      enzo::print(stderr, "Error in EnzoVector axpy routine!\n");
      return FAIL;
    }
    if (prob->nlresid(fvec, tmp1) != SUCCESS) {
      enzo::print(stderr, "Error in Problem nlresid routine!\n");
      return FAIL;
    }
    fnorm = fvec->rmsnorm();

    if (fnorm < fnorm0) {
      if (debug)
        enzo::print("   lambda = {:g}  ->  fnorm = {:g} (relchange = {:g})\n", LSsize, fnorm,
                    fnorm / fnorm0);
      return SUCCESS;
    }
  }

  // Backtracking exhausted: step size fell to or below LSmin without reducing fnorm.
  if (debug)
    enzo::print("   line search failure: returning with minimum search length\n");
  return FAIL;
}
