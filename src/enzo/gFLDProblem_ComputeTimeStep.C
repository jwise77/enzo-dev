/***********************************************************************
/
/  Gray Flux-Limited Diffusion Implicit Problem Class
/  Time Step Computation Routine
/
/  written by: Daniel Reynolds
/  date:       March, 2007
/  modified1:  Unified component error-norm estimation via EnzoFLDCommon.h
/
************************************************************************/
#ifdef TRANSFER
#include <vector>

#include "gFLDProblem.h"
#include "EnzoFLDCommon.h"

// Estimates the next normalized radiation timestep dt_est (code time units, clamped to
// [mindt, maxdt] and capped at 1.1*dt/TimeUnits) from component relative change norms
// between uold and unew using tolerances dtfac and norm dtnorm.
// Performs MPI reductions via ComputeComponentNormEstimates on host-resident vectors.
Real gFLDProblem::ComputeTimeStep(EnzoVector *uold, EnzoVector *unew, int /*NewtIts*/,
                                  Real /*FStep*/, Real /*FResid*/) {
  int Nx, Ny, Nz, Nvar, ghXl, ghXr, ghYl, ghYr, ghZl, ghZr;
  enzo::fld::ValidateTimeStepVectorDims(unew, LocDims, ArrDims, Nchem, Nx, Ny, Nz, Nvar, ghXl, ghXr,
                                        ghYl, ghYr, ghZl, ghZr);

  Real dt_est = huge_number;
  Real test = dtfac[0];
  const int ndtfac = (Nchem > 0) ? 3 : 2;
  for (int i = 0; i < ndtfac; ++i) {
    test = enzo::min(dtfac[i], test);
  }

  if (test != huge_number) {
    std::vector<Real> dtfactor(static_cast<std::size_t>(Nvar), huge_number);
    dtfactor[0] = dtfac[0];
    dtfactor[1] = dtfac[1];
    for (int l = 2; l < Nvar; ++l) {
      dtfactor[static_cast<std::size_t>(l)] = dtfac[2];
    }

    std::vector<Real> glob_est;
    enzo::fld::ComputeComponentNormEstimates(uold, unew, eh, ecScale, dtfactor.data(), Real(0.001),
                                             dtnorm, Nx, Ny, Nz, Nvar, ghXl, ghXr, ghYl, ghYr, ghZl,
                                             GlobDims, glob_est);

    std::vector<Real> dt_est_var(static_cast<std::size_t>(Nvar));
    dt_est = maxdt * TimeUnits;
    for (int l = 0; l < Nvar; ++l) {
      const std::size_t idx = static_cast<std::size_t>(l);
      dt_est_var[idx] = (glob_est[idx] == Real(0.0)) ? huge_number : dt / glob_est[idx];
      dt_est_var[idx] = enzo::min(dt_est_var[idx], huge_number);
      dt_est = enzo::min(dt_est, dt_est_var[idx]);
    }

    // Limit maximum growth per step and rescale to normalized units
    dt_est = enzo::min(dt_est, Real(1.1) * dt);
    dt_est /= TimeUnits;
    for (int l = 0; l < Nvar; ++l) {
      dt_est_var[static_cast<std::size_t>(l)] /= TimeUnits;
    }

    dt_est = enzo::max(dt_est, mindt);
    dt_est = enzo::min(dt_est, maxdt);

    if (debug) {
      enzo::print("gFLDProblem_ComputeTimestep: (E, e, ni) dt_est = (");
      for (int l = 0; l < Nvar; ++l) {
        enzo::print(" {:8.2e} ", dt_est_var[static_cast<std::size_t>(l)]);
      }
      enzo::print(")\ngFLDProblem_ComputeTimeStep: dt_est = {:g}\n", dt_est);
    }
  }

  dt_est = enzo::max(dt_est, mindt);
  dt_est = enzo::min(dt_est, maxdt);
  return dt_est;
}

#endif
