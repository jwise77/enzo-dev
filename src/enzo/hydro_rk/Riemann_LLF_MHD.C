/***********************************************************************
/
/  MHD LLF RIEMANN SOLVER
/
/  written by: Peng Wang
/  date:       June, 2007
/  modified1:  Shared left/right state builder via HydroMHDRiemannCommon.h
/
************************************************************************/

#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "ReconstructionRoutines.h"
#include "EOS.h"
#include "HydroMHDRiemannCommon.h"

Eint llf_mhd(Real **FluxLine, Real **priml, Real **primr, Real ** /*prim*/, Eint ActiveSize) {
  Real Ul[MAX_NUMBER_OF_BARYON_FIELDS], Ur[MAX_NUMBER_OF_BARYON_FIELDS],
      Fl[MAX_NUMBER_OF_BARYON_FIELDS], Fr[MAX_NUMBER_OF_BARYON_FIELDS];
  const Real Zero = 0.0;

  for (Eint n = 0; n < ActiveSize + 1; ++n) {
    const auto sl = enzo::rk::BuildMHDSideStateEnthalpy(priml, n, Ul, Fl);
    const auto sr = enzo::rk::BuildMHDSideStateEnthalpy(primr, n, Ur, Fr);

    const Real ap = Max(Zero, sl.lp, sr.lp);
    const Real am = Max(Zero, -sl.lm, -sr.lm);
    const Real a0 = enzo::max(ap, am);

    for (Eint field = 0; field < NEQ_MHD; ++field) {
      if (field == iPhi) {
        continue;
      }
      FluxLine[field][n] = 0.5 * (Fl[field] + Fr[field] - a0 * (Ur[field] - Ul[field]));
    }

    enzo::rk::ApplyDednerGLMFlux(FluxLine, n, Ul, Ur, /*accumulate_bx=*/true);
  }

  return SUCCESS;
}
