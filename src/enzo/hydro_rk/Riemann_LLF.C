/***********************************************************************
/
/  LLF RIEMANN SOLVER
/
/  written by: Peng Wang
/  date:       May, 2007
/  modified1:  Shared left/right state builder via HydroMHDRiemannCommon.h
/
************************************************************************/

#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "ReconstructionRoutines.h"
#include "EOS.h"
#include "HydroMHDRiemannCommon.h"

Eint llf(Real **FluxLine, Real **priml, Real **primr, Eint ActiveSize) {
  Real Ul[MAX_NUMBER_OF_BARYON_FIELDS], Ur[MAX_NUMBER_OF_BARYON_FIELDS],
      Fl[MAX_NUMBER_OF_BARYON_FIELDS], Fr[MAX_NUMBER_OF_BARYON_FIELDS];

  for (Eint n = 0; n < ActiveSize + 1; ++n) {
    const auto sl = enzo::rk::BuildHydroSideState<true>(priml, n, Ul, Fl);
    const auto sr = enzo::rk::BuildHydroSideState<true>(primr, n, Ur, Fr);

    const Real ap = Max(0, sl.lp, sr.lp);
    const Real am = Max(0, -sl.lm, -sr.lm);
    const Real a0 = enzo::max(ap, am);

    for (Eint field = 0; field < NEQ_HYDRO; ++field) {
      FluxLine[field][n] = 0.5 * (Fl[field] + Fr[field] - a0 * (Ur[field] - Ul[field]));
    }
  }

  return SUCCESS;
}
