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
/  Gray Flux-Limited Diffusion Split Implicit Problem Class problem 
/  Parameter output routine
/
/  written by: Daniel Reynolds
/  date:       July 2009
/
/  PURPOSE: Writes all necessary internal parameters for problem 
/           restart.
/
************************************************************************/
#ifdef TRANSFER
#include "gFLDSplit.h"

// Purpose: Serialize active gFLDSplit runtime parameters, solver controls, boundary types,
//   opacity coefficients, and restart timestep settings (RadHydroInitDt = dtrad) to fptr.
// Inputs/Outputs: fptr must be an open writable FILE* (typically called on ROOT_PROCESSOR);
//   also emits NGammaDot/EtaRadius/EtaCenter for ProblemType 410-415 and CGS base units
//   (DensityUnits, LengthUnits, TimeUnits) for analysis convenience. Returns SUCCESS.
int gFLDSplit::WriteParameters(FILE *fptr) {
  //   if (debug)  printf("Entering gFLDSplit::WriteParameters routine\n");

  enzo::print(fptr, "RadHydroESpectrum = {}\n", ESpectrum);
  enzo::print(fptr, "RadHydroChemistry = {}\n", Nchem);
  enzo::print(fptr, "RadHydroHFraction = {:22.16e}\n", HFrac);
  enzo::print(fptr, "RadHydroModel = {}\n", Model);

  // set restart initial time step to current time step
  enzo::print(fptr, "RadHydroInitDt = {:22.16e}\n", dtrad);
  enzo::print(fptr, "RadHydroMaxDt = {:22.16e}\n", maxdt);
  enzo::print(fptr, "RadHydroMinDt = {:22.16e}\n", mindt);
  enzo::print(fptr, "RadHydroMaxSubcycles = {:f}\n", maxsubcycles);
  enzo::print(fptr, "RadHydroMaxChemSubcycles = {:f}\n", maxchemsub);
  enzo::print(fptr, "RadHydroDtNorm = {:22.16e}\n", dtnorm);
  enzo::print(fptr, "RadHydroDtGrowth = {:22.16e}\n", dtgrowth);
  enzo::print(fptr, "RadHydroDtRadFac = {:22.16e}\n", dtfac[0]);
  enzo::print(fptr, "RadHydroDtGasFac = {:22.16e}\n", dtfac[1]);
  enzo::print(fptr, "RadHydroDtChemFac = {:22.16e}\n", dtfac[2]);

  enzo::print(fptr, "RadiationScaling = {:22.16e}\n", ErScale);
  enzo::print(fptr, "EnergyCorrectionScaling = {:22.16e}\n", ecScale);
  enzo::print(fptr, "ChemistryScaling = {:22.16e}\n", NiScale);
  if (autoScale) {
    enzo::print(fptr, "AutomaticScaling = 1\n");
  } else {
    enzo::print(fptr, "AutomaticScaling = 0\n");
  }

  enzo::print(fptr, "RadHydroTheta = {:22.16e}\n", theta);

  enzo::print(fptr, "RadiationBoundaryX0Faces = {} {}\n", BdryType[0][0], BdryType[0][1]);
  if (rank > 1) {
    enzo::print(fptr, "RadiationBoundaryX1Faces = {} {}\n", BdryType[1][0], BdryType[1][1]);
    if (rank > 2) {
      enzo::print(fptr, "RadiationBoundaryX2Faces = {} {}\n", BdryType[2][0], BdryType[2][1]);
    }
  }

  enzo::print(fptr, "RadHydroInitialGuess = {}\n", initial_guess);
  enzo::print(fptr, "RadHydroKrylovMethod = {}\n", Krylov_method);
  enzo::print(fptr, "RadHydroSolTolerance = {:22.16e}\n", sol_tolerance);
  enzo::print(fptr, "RadHydroMaxMGIters = {}\n", sol_maxit);
  enzo::print(fptr, "RadHydroMGRelaxType = {}\n", sol_rlxtype);
  enzo::print(fptr, "RadHydroMGPreRelax = {}\n", sol_npre);
  enzo::print(fptr, "RadHydroMGPostRelax = {}\n", sol_npost);

  enzo::print(fptr, "EnergyOpacityC0 = {:22.16e}\n", EnergyOpacityC0);
  enzo::print(fptr, "EnergyOpacityC1 = {:22.16e}\n", EnergyOpacityC1);
  enzo::print(fptr, "EnergyOpacityC2 = {:22.16e}\n", EnergyOpacityC2);

  // if doing an ionization problem (ProblemTypes 410-415),
  // output additional parameters
  if ((ProblemType >= 410) && (ProblemType <= 415)) {
    enzo::print(fptr, "NGammaDot = {:22.16e}\n", NGammaDot);
    enzo::print(fptr, "EtaRadius = {:22.16e}\n", EtaRadius);
    enzo::print(fptr, "EtaCenter = {:22.16e} {:22.16e} {:22.16e}\n", EtaCenter[0], EtaCenter[1],
                EtaCenter[2]);
  }

  // output relevant units: although these aren't required for restart,
  // cosmology runs never output the units (why?), making data analyisis tough
  enzo::print(fptr, "DensityUnits = {:22.16e}\n", DenUnits);
  enzo::print(fptr, "LengthUnits = {:22.16e}\n", LenUnits);
  enzo::print(fptr, "TimeUnits = {:22.16e}\n", TimeUnits);

  return SUCCESS;
}
#endif
