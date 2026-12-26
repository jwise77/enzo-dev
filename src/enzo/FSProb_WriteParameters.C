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
/  Problem parameter output routine
/
/  written by: Daniel Reynolds
/  date:       March, 2009
/
************************************************************************/
#ifdef TRANSFER
#include "FSProb.h"

/* Writes FSProb restart and HYPRE multigrid parameters (EScale, theta, kappa0, source geometry
   NGammaDot/EtaRadius/EtaCenter, LimType, per-face BdryType up to rank, maxdt, and solver
   controls) to the open parameter stream fptr on host CPU (rank 0); returns SUCCESS. */
int FSProb::WriteParameters(FILE *fptr) {
  // write free-streaming radiation parameters and solver settings
  enzo::print(fptr, "FSRadiationScaling = {:22.16e}\n", EScale);
  enzo::print(fptr, "FSRadiationTheta = {:22.16e}\n", theta);
  enzo::print(fptr, "FSRadiationOpacity = {:22.16e}\n", kappa0);
  enzo::print(fptr, "FSRadiationNGammaDot = {:22.16e}\n", NGammaDot);
  enzo::print(fptr, "FSRadiationEtaRadius = {:22.16e}\n", EtaRadius);
  enzo::print(fptr, "FSRadiationEtaCenter = {:22.16e} {:22.16e} {:22.16e}\n", EtaCenter[0],
              EtaCenter[1], EtaCenter[2]);
  enzo::print(fptr, "FSRadiationLimiterType = {}\n", LimType);

  enzo::print(fptr, "FSRadiationBoundaryX0Faces = {} {}\n", BdryType[0][0], BdryType[0][1]);
  if (rank > 1) {
    enzo::print(fptr, "FSRadiationBoundaryX1Faces = {} {}\n", BdryType[1][0], BdryType[1][1]);
    if (rank > 2) {
      enzo::print(fptr, "FSRadiationBoundaryX2Faces = {} {}\n", BdryType[2][0], BdryType[2][1]);
    }
  }

  enzo::print(fptr, "FSRadiationMaxDt = {:22.16e}\n", maxdt);
  enzo::print(fptr, "FSRadiationInitialGuess = {}\n", initial_guess);
  enzo::print(fptr, "FSRadiationTolerance = {:22.16e}\n", sol_tolerance);
  enzo::print(fptr, "FSRadiationMaxMGIters = {}\n", sol_maxit);
  enzo::print(fptr, "FSRadiationMGRelaxType = {}\n", sol_rlxtype);
  enzo::print(fptr, "FSRadiationMGPreRelax = {}\n", sol_npre);
  enzo::print(fptr, "FSRadiationMGPostRelax = {}\n", sol_npost);

  return SUCCESS;
}
#endif
