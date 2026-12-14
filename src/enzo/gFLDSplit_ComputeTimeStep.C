/***********************************************************************
/
/  Gray Flux-Limited Diffusion Split Implicit Problem Class
/  Time Step Computation Routine
/
/  written by: Daniel Reynolds
/  date:       July 2009
/  modified1:  Unified component error-norm estimation via EnzoFLDCommon.h
/
************************************************************************/
#ifdef TRANSFER
#include <vector>

#include "gFLDSplit.h"
#include "EnzoFLDCommon.h"

Real gFLDSplit::ComputeTimeStep(EnzoVector *uold, EnzoVector *unew, Eint flag) {
  Eint Nx, Ny, Nz, Nvar, ghXl, ghXr, ghYl, ghYr, ghZl, ghZr;
  enzo::fld::ValidateTimeStepVectorDims(unew, LocDims, ArrDims, Nchem, Nx, Ny, Nz, Nvar, ghXl, ghXr,
                                        ghYl, ghYr, ghZl, ghZr);

  if (Nchem < 0) {
    ENZO_FAIL("ComputeTimeStep error: illegal Nchem < 0");
  }
  const Eint Nspecies = Nchem + 2;
  std::vector<Real> dtfactor(static_cast<std::size_t>(Nspecies), huge_number);
  if (flag == 0) {
    dtfactor[0] = dtfac[0];
  } else if (flag == 1) {
    dtfactor[1] = dtfac[1];
    for (Eint i = 2; i < Nspecies; ++i) {
      dtfactor[static_cast<std::size_t>(i)] = dtfac[2];
    }
  } else if (flag == 2) {
    dtfactor[0] = dtfac[0];
    dtfactor[1] = dtfac[1];
    for (Eint i = 2; i < Nspecies; ++i) {
      dtfactor[static_cast<std::size_t>(i)] = dtfac[2];
    }
  }

  Real dt_est = huge_number;
  Real test = dtfactor[0];
  for (Eint i = 1; i < Nspecies; ++i) {
    test = enzo::min(dtfactor[static_cast<std::size_t>(i)], test);
  }

  if (test != huge_number) {
    std::vector<Real> glob_est;
    enzo::fld::ComputeComponentNormEstimates(uold, unew, eh, ecScale, dtfactor.data(), Real(0.1),
                                             dtnorm, Nx, Ny, Nz, Nvar, ghXl, ghXr, ghYl, ghYr, ghZl,
                                             GlobDims, glob_est);

    dt_est = maxdt;
    for (Eint l = 0; l < Nvar; ++l) {
      const std::size_t idx = static_cast<std::size_t>(l);
      Real dt_var = (glob_est[idx] == Real(0.0)) ? huge_number : dt / glob_est[idx];
      dt_var = enzo::min(dt_var, huge_number);
      dt_est = enzo::min(dt_est, dt_var);
    }

    dt_est = enzo::max(dt_est, mindt);
    dt_est = enzo::min(dt_est, maxdt);
  }

  dt_est = enzo::max(dt_est, mindt);
  dt_est = enzo::min(dt_est, maxdt);
  return dt_est;
}

#endif
