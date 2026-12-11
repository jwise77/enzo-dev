/*****************************************************************************
 *                                                                           *
 * Copyright 2005 Daniel R. Reynolds
 * Copyright 2005 Laboratory for Computational Astrophysics                  *
 * Copyright 2005 Regents of the University of California                    *
 *                                                                           *
 * This software is released under the terms of the "Enzo Public License"    *
 * in the accompanying LICENSE file.                                         *
 *                                                                           *
 *****************************************************************************/
/***********************************************************************
/
/  This routine runs a number of checks on the EnzoVector class.
/
/  written by: Daniel R. Reynolds
/  date:       July, 2006
/
************************************************************************/
#ifdef USE_MPI
#include <mpi.h>
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"

#include "EnzoVector.h"

Eint EnzoVector::test() {
  enzo::print(stdout, "p{}: Entering EnzoVector::test routine\n", MyProcessorNumber);

  // output vector size diagnostics
  enzo::print(stdout, "  p{}: active dims = ({},{},{})\n", MyProcessorNumber, Nx0, Nx1, Nx2);
  enzo::print(stdout, "  p{}: ghosts = ({}:{},{}:{},{}:{})\n", MyProcessorNumber, Ng0l, Ng0r, Ng1l,
              Ng1r, Ng2l, Ng2r);
  enzo::print(stdout, "  p{}: species = {},  nglobal = {}\n", MyProcessorNumber, Nspecies, Nglobal);
  enzo::print(stdout, "  p{}: neighbors = ({}:{},{}:{},{}:{})\n", MyProcessorNumber, Nbors[0][0],
              Nbors[0][1], Nbors[1][0], Nbors[1][1], Nbors[2][0], Nbors[2][1]);

  // make a few copies for testing
  EnzoVector *x = this->clone();
  EnzoVector *y = this->clone();
  EnzoVector *z = this->clone();

  // initialize each vector to a constant
  x->constant(3.0);
  y->constant(2.0);
  z->constant(1.0);

  // test the vector constant, write routines
  enzo::print(stdout, "  p{}: writing out the constant 3.0 to test1_vec\n", MyProcessorNumber);
  x->write("test1_vec", 0);

  // test the norms
  enzo::print(stdout, "  p{}: x->dot(y) = {:f} ({:f})\n", MyProcessorNumber, x->dot(y),
              6.0 * Nglobal);
  fflush(NULL);
  enzo::print(stdout, "  p{}: x->rmsnorm() = {:f} ({:f})\n", MyProcessorNumber, x->rmsnorm(), 3.0);
  fflush(NULL);
  enzo::print(stdout, "  p{}: x->wrmsnorm(y) = {:f} ({:f})\n", MyProcessorNumber, x->wrmsnorm(y),
              6.0);
  fflush(NULL);
  enzo::print(stdout, "  p{}: x->wl2norm(y) = {:f} ({:f})\n", MyProcessorNumber, x->wl2norm(y),
              sqrt(36.0 * Nglobal));
  fflush(NULL);
  enzo::print(stdout, "  p{}: x->l1norm() = {:f} ({:f})\n", MyProcessorNumber, x->l1norm(),
              3.0 * Nglobal);
  fflush(NULL);
  enzo::print(stdout, "  p{}: x->infnorm() = {:f} ({:f})\n", MyProcessorNumber, x->infnorm(), 3.0);
  fflush(NULL);
  enzo::print(stdout, "  p{}: x->minval() = {:f} ({:f})\n", MyProcessorNumber, x->minval(), 3.0);
  fflush(NULL);

  // test the vector copy
  z->copy(x);
  enzo::print(stdout, "  p{}: z->copy(x), printing to test2_vec\n", MyProcessorNumber);
  fflush(NULL);
  z->write("test2_vec", 0);
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif

  // test the axpy operation
  z->axpy(-1.0, x);
  enzo::print(stdout, "  p{}: axpy test error = {:f}\n", MyProcessorNumber, z->infnorm());
  fflush(NULL);
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif

  // test the vector absolute value
  z->constant(-1.0);
  y->abs(z);
  x->constant(1.0);
  x->axpy(-1.0, y);
  enzo::print(stdout, "  p{}: abs test error = {:f}\n", MyProcessorNumber, x->infnorm());
  fflush(NULL);
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif

  // test the vector scale operation
  x->constant(3.0);
  y->constant(1.0);
  y->scale(-3.0);
  y->axpy(1.0, x);
  enzo::print(stdout, "  p{}: scale test error = {:f}\n", MyProcessorNumber, y->infnorm());
  fflush(NULL);
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif

  // test the vector linear sum operation
  x->constant(3.0);
  y->constant(2.0);
  z->linearsum(2.0, x, -3.0, y);
  enzo::print(stdout, "  p{}: linearsum test error = {:f}\n", MyProcessorNumber, z->infnorm());
  fflush(NULL);
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif

  // test the addconst operation
  y->addconst(-2.0);
  enzo::print(stdout, "  p{}: addconst test error = {:f}\n", MyProcessorNumber, y->infnorm());
  fflush(NULL);
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif

  // test the product operation
  x->constant(3.0);
  y->constant(2.0);
  z->product(x, y);
  x->scale(2.0);
  x->axpy(-1.0, z);
  enzo::print(stdout, "  p{}: product test error = {:f}\n", MyProcessorNumber, x->infnorm());
  fflush(NULL);
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif

  // test the quotient operation
  x->quotient(z, y);
  y->constant(3.0);
  y->axpy(-1.0, x);
  enzo::print(stdout, "  p{}: quotient test error = {:f}\n", MyProcessorNumber, y->infnorm());
  fflush(NULL);
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif

  // test the minquotient operation
  x->constant(3.0);
  y->constant(2.0);
  enzo::print(stdout, "  p{}: minquotient test error = {:f}\n", MyProcessorNumber,
              x->minquotient(y) - 1.5);
  fflush(NULL);
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif

  // test the inverse operation
  x->constant(4.0);
  y->inverse(x);
  z->constant(0.25);
  z->axpy(-1.0, y);
  enzo::print(stdout, "  p{}: inverse test error = {:f}\n", MyProcessorNumber, z->infnorm());
  fflush(NULL);
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif

  // test the communication routine
  Real *xdata = x->GetData(0);
  Eint i, j, k, idx;
  for (k = 0; k < Nx2 + Ng2l + Ng2r; k++)
    for (j = 0; j < Nx1 + Ng1l + Ng1r; j++)
      for (i = 0; i < Nx0 + Ng0l + Ng0r; i++) {
        idx = (k * (Nx1 + Ng1l + Ng1r) + j) * (Nx0 + Ng0l + Ng0r) + i;
        xdata[idx] = 10000 * k + 100 * j + i;
      }
  enzo::print(stdout, "  p{}: writing initial x to x_init\n", MyProcessorNumber);
  x->writeall("x_init", 0);
  x->exchange();
  enzo::print(stdout, "  p{}: writing communicated x to x_comm\n", MyProcessorNumber);
  x->writeall("x_comm", 0);

  enzo::print(stdout, "\n");
  fflush(NULL);

  return SUCCESS;
}

/******************************************************************/
