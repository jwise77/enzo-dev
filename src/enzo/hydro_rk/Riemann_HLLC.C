/***********************************************************************
/
/  HLLC RIEMANN SOLVER
/
/  written by: Peng Wang
/  date:       May, 2007
/  modified1:  Shared left/right state builder via HydroMHDRiemannCommon.h
/
************************************************************************/

#include <cmath>

#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "ReconstructionRoutines.h"
#include "EOS.h"
#include "HydroMHDRiemannCommon.h"

Eint hllc(Real **FluxLine, Real **priml, Real **primr, Eint ActiveSize) {
  Real Ul[MAX_NUMBER_OF_BARYON_FIELDS], Ur[MAX_NUMBER_OF_BARYON_FIELDS],
      Fl[MAX_NUMBER_OF_BARYON_FIELDS], Fr[MAX_NUMBER_OF_BARYON_FIELDS],
      Fc[MAX_NUMBER_OF_BARYON_FIELDS];
  const Real ap = 0.0, am = 0.0;

  for (Eint n = 0; n < ActiveSize + 1; ++n) {
    const auto sl = enzo::rk::BuildHydroSideState(priml, n, Ul, Fl);
    const auto sr = enzo::rk::BuildHydroSideState(primr, n, Ur, Fr);

    const Real lam_l = enzo::min(sl.lm, sr.lm);
    const Real lam_r = enzo::max(sl.lp, sr.lp);

    const Real lam_c =
        (sr.rho * sr.vx * (lam_r - sr.vx) - sl.rho * sl.vx * (lam_l - sl.vx) + sl.p - sr.p) /
        (sr.rho * (lam_r - sr.vx) - sl.rho * (lam_l - sl.vx));

    auto emit_star_flux = [&](const enzo::rk::HydroSideState &side, Real lam) {
      Real rho_c = side.rho * (lam - side.vx) / (lam - lam_c);
      Real p_c = side.p + side.rho * (side.vx - lam) * (side.vx - lam_c);
      const Real p_star = p_c;
      const Real vx_c = lam_c;
      const Real vy_c = side.vy * side.rho / rho_c * (lam - side.vx) / (lam - lam_c);
      const Real vz_c = side.vz * side.rho / rho_c * (lam - side.vx) / (lam - lam_c);
      const Real v2 = vx_c * vx_c + vy_c * vy_c + vz_c * vz_c;
      Real eint_c = 0.0, h = 0.0, cs_c = 0.0, dpdrho = 0.0, dpde = 0.0;
      EOS(p_c, rho_c, eint_c, h, cs_c, dpdrho, dpde, EOSType, 1);
      Fc[iD] = rho_c * vx_c;
      Fc[iS1] = rho_c * vx_c * vx_c + p_star;
      Fc[iS2] = rho_c * vy_c * vx_c;
      Fc[iS3] = rho_c * vz_c * vx_c;
      Fc[iEtot] = (rho_c * (0.5 * v2 + eint_c) + p_star) * vx_c;
      if (DualEnergyFormalism) {
        Fc[iEint] = rho_c * eint_c * vx_c;
      }
      for (Eint field = 0; field < NEQ_HYDRO; ++field) {
        FluxLine[field][n] = Fc[field];
      }
    };

    if (lam_l >= 0) {
      for (Eint field = 0; field < NEQ_HYDRO; ++field) {
        FluxLine[field][n] = Fl[field];
      }
    } else if (lam_r <= 0) {
      for (Eint field = 0; field < NEQ_HYDRO; ++field) {
        FluxLine[field][n] = Fr[field];
      }
    } else if (lam_c >= 0) {
      emit_star_flux(sl, lam_l);
    } else {
      emit_star_flux(sr, lam_r);
    }

    if (std::isnan(FluxLine[iD][n])) {
      enzo::print(
          "F[iS1] NaN at n={}: fl[iS1]={:f}, fr[iS1]={:f}, Ul[iS1]={:f}, Ur[iS1]={:f}, ap={:f}, am "
          "= {:f}\n",
          n, Fl[iD], Fr[iD], Ul[iD], Ur[iD], ap, am);
      enzo::print("lp_l={:f}, lm_l={:f}, lp_r={:f}, lm_r={:f}, cs_l={:f}, cs_r={:f}\n", sl.lp,
                  sl.lm, sr.lp, sr.lm, sl.cs, sr.cs);
      enzo::print("priml: rho = {:g}, eint = {:g}, vx = {:g}, vy = {:g}, vz = {:g}\n", priml[0][n],
                  priml[1][n], priml[2][n], priml[3][n], priml[4][n]);
      enzo::print("primr: rho = {:g}, eint = {:g}, vx = {:g}, vy = {:g}, vz = {:g}\n", primr[0][n],
                  primr[1][n], primr[2][n], primr[3][n], primr[4][n]);
      return FAIL;
    }
  }

  return SUCCESS;
}
