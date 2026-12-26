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
/  Gray Flux-Limited Diffusion Implicit Problem Class problem 
/  parameter output routine
/
/  written by: Daniel Reynolds
/  date:       March, 2008
/
/  PURPOSE: Writes all necessary internal parameters for problem 
/           restart.
/
************************************************************************/
#ifdef TRANSFER
#include "gFLDProblem.h"

// Serializes gFLDProblem configuration and restart parameters to open stream fptr.
// Writes current dt as RadHydroInitDt when dt > 0 (otherwise initdt), model/solver
// controls, opacity coefficients, problem-specific ionization (410-415) or Marshak
// (20-29) parameters, and DensityUnits/LengthUnits/TimeUnits for post-processing.
// Host-only, typically called on root rank; performs no state mutation.
int gFLDProblem::WriteParameters(FILE *fptr) {
  //   if (debug)  printf("Entering gFLDProblem::WriteParameters routine\n");

  enzo::print(fptr, "RadHydroESpectrum = {}\n", ESpectrum);
  enzo::print(fptr, "RadHydroChemistry = {}\n", Nchem);
  enzo::print(fptr, "RadHydroHFraction = {:22.16e}\n", HFrac);
  enzo::print(fptr, "RadHydroModel = {}\n", Model);

  // set restart initial time step to current time step
  if (dt == 0.0)
    enzo::print(fptr, "RadHydroInitDt = {:22.16e}\n", initdt);
  else
    enzo::print(fptr, "RadHydroInitDt = {:22.16e}\n", dt);
  enzo::print(fptr, "RadHydroMaxDt = {:22.16e}\n", maxdt);
  enzo::print(fptr, "RadHydroMinDt = {:22.16e}\n", mindt);
  enzo::print(fptr, "RadHydroDtNorm = {:22.16e}\n", dtnorm);
  enzo::print(fptr, "RadHydroDtRadFac = {:22.16e}\n", dtfac[0]);
  enzo::print(fptr, "RadHydroDtGasFac = {:22.16e}\n", dtfac[1]);
  enzo::print(fptr, "RadHydroDtChemFac = {:22.16e}\n", dtfac[2]);

  // radiation-hydrodynamics variable scaling factors
  enzo::print(fptr, "RadiationScaling = {:22.16e}\n", ErScale);
  enzo::print(fptr, "EnergyCorrectionScaling = {:22.16e}\n", ecScale);
  enzo::print(fptr, "ChemistryScaling = {:22.16e}\n", NiScale);

  // implicit time-centering, flux-limiter choice, and external BC types
  enzo::print(fptr, "RadHydroTheta = {:22.16e}\n", theta);
  enzo::print(fptr, "RadHydroLimiterType = {}\n", LimType);

  enzo::print(fptr, "RadiationBoundaryX0Faces = {} {}\n", BdryType[0][0], BdryType[0][1]);
  if (rank > 1) {
    enzo::print(fptr, "RadiationBoundaryX1Faces = {} {}\n", BdryType[1][0], BdryType[1][1]);
    if (rank > 2) {
      enzo::print(fptr, "RadiationBoundaryX2Faces = {} {}\n", BdryType[2][0], BdryType[2][1]);
    }
  }

  // inexact-Newton and HYPRE PFMG multigrid solver parameters
  enzo::print(fptr, "RadHydroAprxJacobian = {}\n", approx_jac);
  enzo::print(fptr, "RadHydroInitialGuess = {}\n", initial_guess);
  enzo::print(fptr, "RadHydroAnalyticChem = {}\n", AnalyticChem);
  enzo::print(fptr, "RadHydroNewtLinesearch = {}\n", newt_linesearch);
  enzo::print(fptr, "RadHydroNewtIters = {}\n", newt_maxit);
  enzo::print(fptr, "RadHydroNewtNorm = {}\n", newt_norm);
  enzo::print(fptr, "RadHydroINConst = {:22.16e}\n", newt_INconst);
  enzo::print(fptr, "RadHydroNewtTolerance = {:22.16e}\n", newt_tol);
  enzo::print(fptr, "RadHydroMinLinesearch = {:22.16e}\n", newt_MinLinesearch);
  enzo::print(fptr, "RadHydroMaxMGIters = {}\n", sol_maxit);
  enzo::print(fptr, "RadHydroMGRelaxType = {}\n", sol_rlxtype);
  enzo::print(fptr, "RadHydroMGPreRelax = {}\n", sol_npre);
  enzo::print(fptr, "RadHydroMGPostRelax = {}\n", sol_npost);

  // Planck- and energy-mean power-law opacity coefficients
  enzo::print(fptr, "PlanckOpacityC0 = {:22.16e}\n", PlanckOpacityC0);
  enzo::print(fptr, "PlanckOpacityC1 = {:22.16e}\n", PlanckOpacityC1);
  enzo::print(fptr, "PlanckOpacityC2 = {:22.16e}\n", PlanckOpacityC2);
  enzo::print(fptr, "PlanckOpacityC3 = {:22.16e}\n", PlanckOpacityC3);
  enzo::print(fptr, "PlanckOpacityC4 = {:22.16e}\n", PlanckOpacityC4);

  enzo::print(fptr, "EnergyOpacityC0 = {:22.16e}\n", EnergyOpacityC0);
  enzo::print(fptr, "EnergyOpacityC1 = {:22.16e}\n", EnergyOpacityC1);
  enzo::print(fptr, "EnergyOpacityC2 = {:22.16e}\n", EnergyOpacityC2);
  enzo::print(fptr, "EnergyOpacityC3 = {:22.16e}\n", EnergyOpacityC3);
  enzo::print(fptr, "EnergyOpacityC4 = {:22.16e}\n", EnergyOpacityC4);

  // if doing an ionization problem (ProblemTypes 410-415),
  // output additional parameters
  if ((ProblemType >= 410) && (ProblemType <= 415)) {
    enzo::print(fptr, "NGammaDot = {:22.16e}\n", IonizationParms[0]);
    enzo::print(fptr, "EtaRadius = {:22.16e}\n", IonizationParms[1]);
    enzo::print(fptr, "EtaCenter = {:22.16e} {:22.16e} {:22.16e}\n", IonizationParms[2],
                IonizationParms[3], IonizationParms[4]);
  }

  // if doing a Marshak-type problem (20 <= Model < 30),
  // output additional Marshak parameters
  if (Model >= 20 && Model <= 29) {
    enzo::print(fptr, "SuOlsonGreyEps = {:22.16e}", MarshakParms[0]);
  }

  // output relevant units: although these aren't required for restart,
  // cosmology runs never output the units (why?), making data analyisis tough
  enzo::print(fptr, "DensityUnits = {:22.16e}\n", DenUnits);
  enzo::print(fptr, "LengthUnits = {:22.16e}\n", LenUnits);
  enzo::print(fptr, "TimeUnits = {:22.16e}\n", TimeUnits);

  return SUCCESS;
}
#endif
