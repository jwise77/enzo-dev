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
/  Constructor routine
/
/  written by: Daniel Reynolds
/  date:       July 2009
/  modified1:  
/
/  PURPOSE: Initializes all values to illegal numbers, and sets all 
/           arrays to NULL;  Requires call to Initialize to actually 
/           set up these values.
/
************************************************************************/
#ifdef TRANSFER
#include "gFLDSplit.h"

// Purpose: Default-construct a gFLDSplit solver instance in an uninitialized sentinel state
//   prior to calling Initialize().
//
// Defaults & Conventions:
//   Zeros profiling timers; initializes solver parameters, stencil/grid dimensions, boundary
//   types, edge coordinates, and timestep/model flags to negative sentinels (-1) or safe
//   non-limiting defaults (Krylov_method = 1 BiCGStab, autoScale = true, HFrac = 1.0,
//   dtgrowth = 1.1, single-rank layout = 1 / location = 0, unit and expansion factors = 1.0).
//   All owned heap pointers, HYPRE handles, and borrowed Enzo field pointers start as NULL.
//
// Algorithm Steps:
//   Step 1: Zero accumulated wall-clock timers for RT, HYPRE, and chemistry solves.
//   Step 2: Initialize HYPRE solver settings, stencil metadata, and global index bounds.
//   Step 3: Reset grid decomposition, dimensions, boundary flags, and neighbor ranks.
//   Step 4: Initialize timestep controls, implicitness parameter, and EnzoVector pointers.
//   Step 5: Reset cosmology, unit conversions, chemistry/opacity defaults, and SED integrals.
//   Step 6: Null out linear solver arrays, HYPRE handles, Enzo field views, and work arrays.
//
// MPI / Ownership Invariants:
//   Performs zero heap allocations and zero MPI/HYPRE calls; safe before MPI_Init and when
//   USE_HYPRE is undefined. Borrowed Enzo pointers (vx, vy, vz, rho, eh) are non-owning.
gFLDSplit::gFLDSplit() {
  //   if (debug)  printf("\nEntering gFLDSplit::constructor routine\n");
  int dim, face;
#ifndef MPI_INT
  int MPI_PROC_NULL = -3;
#endif

  // Step 1: initialize total RT time to zero
  RTtime = 0.0;
  HYPREtime = 0.0;
  ChemTime = 0.0;

  // Step 2: initialize HYPRE values to -1/NULL
  mattype = -1;
  stSize = -1;
#ifdef USE_HYPRE
  grid = NULL;
  stencil = NULL;
#endif
  sol_tolerance = -1.0;
  sol_maxit = -1;
  sol_rlxtype = -1;
  sol_npre = -1;
  sol_npost = -1;
  sol_printl = -1;
  sol_log = -1;
  Krylov_method = 1;
  totIters = -1;
  for (dim = 0; dim < 3; dim++) {
    for (face = 0; face < 2; face++)
      SolvIndices[dim][face] = 0;
    SolvOff[dim] = 0;
  }

  // initialize solver values to -1
  initial_guess = -1;

  // Step 3: initialize problem grid information to -1/NULL
  rank = -1;
  for (dim = 0; dim < 3; dim++) {
    layout[dim] = 1;    // initialize for single-processor run
    location[dim] = 0;  // initialize for single-processor run
    LocDims[dim] = 1;
    ArrDims[dim] = 1;
    dx[dim] = 1.0;
    for (face = 0; face < 2; face++) {
      OnBdry[dim][face] = false;
      NBors[dim][face] = MPI_PROC_NULL;
      GhDims[dim][face] = 0;
      BdryType[dim][face] = -1;
      EdgeVals[dim][face] = -1.0;
      BdryVals[dim][face] = NULL;
    }
  }

  // Step 4: initialize time-stepping related data to -1/NULL
  maxdt = 1.0e20;
  mindt = 0.0;
  initdt = 1.0e20;
  maxsubcycles = 1.0;
  maxchemsub = 1.0;
  dtfac[0] = 1.0e20;
  dtfac[1] = 1.0e20;
  dtfac[2] = 1.0e20;
  dtnorm = 0.0;
  dtgrowth = 1.1;
  tnew = -1.0;
  told = -1.0;
  dt = -1.0;
  dtrad = -1.0;
  dtchem = -1.0;
  theta = -1.0;
  sol = NULL;
  U0 = NULL;
  extsrc = NULL;

  // Step 5: initialize problem defining data
  a = 1.0;
  a0 = 1.0;
  adot = 0.0;
  adot0 = 0.0;
  aUnits = 1.0;
  ErScale = 1.0;
  ecScale = 1.0;
  NiScale = 1.0;
  autoScale = true;
  StartAutoScale = false;
  ErUnits = 1.0;
  ErUnits0 = 1.0;
  ecUnits = 1.0;
  NiUnits = 1.0;
  NiUnits0 = 1.0;
  DenUnits = 1.0;
  DenUnits0 = 1.0;
  LenUnits = 1.0;
  LenUnits0 = 1.0;
  TimeUnits = 1.0;
  VelUnits = 1.0;
  Nchem = 0;
  HFrac = 1.0;  // default is pure hydrogen (no helium)
  Model = -1;
  ESpectrum = -1;
  intSigE = 0.0;
  intSigESigHI = 0.0;
  intSigESigHeI = 0.0;
  intSigESigHeII = 0.0;
  intSigESigHInu = 0.0;
  intSigESigHeInu = 0.0;
  intSigESigHeIInu = 0.0;

  // Step 6: initialize linear solver/Jacobian arrays to NULL
  matentries = NULL;
  rhsentries = NULL;
  HYPREbuff = NULL;

  // initialize HYPRE structures to NULL
#ifdef USE_HYPRE
  P = NULL;
  rhsvec = NULL;
  solvec = NULL;
#endif

  // initialize access to Enzo arrays to NULL
  vx = NULL;
  vy = NULL;
  vz = NULL;
  rho = NULL;
  eh = NULL;

  // initialize storage arrays to NULL
  Temperature = NULL;
  Temperature0 = NULL;
  FluidEnergyCorrection = NULL;
  OpacityE = NULL;
}
#endif
