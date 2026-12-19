/***********************************************************************
/
/  HLLD RIEMANN SOLVER
/
/  written by: J. S. Oishi
/  date:       1 April 2011
/  modified1:  Shared left/right state & Dedner GLM helpers via HydroMHDRiemannCommon.h
/
************************************************************************/

#include <cmath>

#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "ReconstructionRoutines.h"
#include "EOS.h"
#include "HydroMHDRiemannCommon.h"

namespace {

struct HLLDStarSide {
  Real rho_s;
  Real vy_s;
  Real vz_s;
  Real By_s;
  Real Bz_s;
  Real Bv_s;
  Real etot_s;
};

inline HLLDStarSide ComputeHLLDStarSide(const enzo::rk::MHDSideState &side, Real S, Real S_M,
                                        Real Bx, Real pt_s) {
  HLLDStarSide st{};
  st.rho_s = side.rho * (S - side.vx) / (S - S_M);
  const Real sam = side.vx - side.cf;
  const Real sap = side.vx + side.cf;

  const Real cs2_p = (EOSType > 0) ? (side.rho * side.cs * side.cs) : (Gamma * side.p);
  if ((std::fabs(S_M - side.vx) <= enzo::real_epsilon) &&
      (std::fabs(side.By) <= enzo::real_epsilon) && (std::fabs(side.Bz) <= enzo::real_epsilon) &&
      (Bx * Bx >= cs2_p) &&
      ((std::fabs(S - sam) <= enzo::real_epsilon) || (std::fabs(S - sap) <= enzo::real_epsilon))) {
    st.vy_s = side.vy;
    st.vz_s = side.vz;
    st.By_s = side.By;
    st.Bz_s = side.Bz;
  } else {
    const Real denom = side.rho * (S - side.vx) * (S - S_M) - Bx * Bx;
    const Real vv_s = (S_M - side.vx) / denom;
    const Real bb_s = (side.rho * (S - side.vx) * (S - side.vx) - Bx * Bx) / denom;
    st.vy_s = side.vy - Bx * side.By * vv_s;
    st.vz_s = side.vz - Bx * side.Bz * vv_s;
    st.By_s = side.By * bb_s;
    st.Bz_s = side.Bz * bb_s;
  }

  st.Bv_s = S_M * Bx + st.vy_s * st.By_s + st.vz_s * st.Bz_s;
  st.etot_s =
      ((S - side.vx) * side.etot - side.pt * side.vx + pt_s * S_M + Bx * (side.Bv - st.Bv_s)) /
      (S - S_M);
  return st;
}

inline void FillHLLDConservedState(Real U[], Real rho, Real S_M, Real vy, Real vz, Real etot,
                                   Real eint, Real Bx, Real By, Real Bz, Real Phi, Real Ecr) {
  U[iD] = rho;
  U[iS1] = rho * S_M;
  U[iS2] = rho * vy;
  U[iS3] = rho * vz;
  U[iEtot] = etot;
  if (DualEnergyFormalism) {
    U[iEint] = rho * eint;
  }
  U[iBx] = Bx;
  U[iBy] = By;
  U[iBz] = Bz;
  U[iPhi] = Phi;
  if (CRModel) {
    U[iCR] = Ecr;
  }
}

}  // namespace

Eint hlld_mhd(Real **FluxLine, Real **priml, Real **primr, Real ** /*prim*/, Eint ActiveSize) {
  Real Ul[MAX_NUMBER_OF_BARYON_FIELDS], Ur[MAX_NUMBER_OF_BARYON_FIELDS],
      Fl[MAX_NUMBER_OF_BARYON_FIELDS], Fr[MAX_NUMBER_OF_BARYON_FIELDS],
      Us[MAX_NUMBER_OF_BARYON_FIELDS], Uss[MAX_NUMBER_OF_BARYON_FIELDS];

  for (Eint n = 0; n < ActiveSize + 1; ++n) {
    const auto sl = enzo::rk::BuildMHDSideStateTotalPressure(priml, n, Ul, Fl);
    const auto sr = enzo::rk::BuildMHDSideStateTotalPressure(primr, n, Ur, Fr);

    const Real Bx = 0.5 * (sl.Bx + sr.Bx);
    const Real S_l = enzo::min(sl.vx, sr.vx) - enzo::max(sl.cf, sr.cf);
    const Real S_r = enzo::max(sl.vx, sr.vx) + enzo::max(sl.cf, sr.cf);

    if (S_l > 0) {
      for (Eint field = 0; field < NEQ_MHD; ++field) {
        if (field == iPhi) {
          continue;
        }
        FluxLine[field][n] = Fl[field];
      }
      enzo::rk::ApplyDednerGLMFlux(FluxLine, n, Ul, Ur, /*accumulate_bx=*/false);
      continue;
    }
    if (S_r < 0) {
      for (Eint field = 0; field < NEQ_MHD; ++field) {
        if (field == iPhi) {
          continue;
        }
        FluxLine[field][n] = Fr[field];
      }
      enzo::rk::ApplyDednerGLMFlux(FluxLine, n, Ul, Ur, /*accumulate_bx=*/false);
      continue;
    }

    const Real S_M =
        ((S_r - sr.vx) * sr.rho * sr.vx - (S_l - sl.vx) * sl.rho * sl.vx - sr.pt + sl.pt) /
        ((S_r - sr.vx) * sr.rho - (S_l - sl.vx) * sl.rho);

    const Real pt_s = ((S_r - sr.vx) * sr.rho * sl.pt - (S_l - sl.vx) * sl.rho * sr.pt +
                       sl.rho * sr.rho * (S_r - sr.vx) * (S_l - sl.vx) * (sr.vx - sl.vx)) /
                      ((S_r - sr.vx) * sr.rho - (S_l - sl.vx) * sl.rho);

    const auto ls = ComputeHLLDStarSide(sl, S_l, S_M, Bx, pt_s);
    const auto rs = ComputeHLLDStarSide(sr, S_r, S_M, Bx, pt_s);

    const Real S_ls = S_M - std::fabs(Bx) / std::sqrt(ls.rho_s);
    const Real S_rs = S_M + std::fabs(Bx) / std::sqrt(rs.rho_s);

    auto emit_star = [&](const enzo::rk::MHDSideState &side, const HLLDStarSide &st, Real S,
                         const Real U_side[], const Real F_side[]) {
      const Real Ecr_s = CRModel ? side.Ecr * (S - side.vx) / (S - S_M) : Real(0.0);
      FillHLLDConservedState(Us, st.rho_s, S_M, st.vy_s, st.vz_s, st.etot_s, side.eint, Bx, st.By_s,
                             st.Bz_s, side.Phi, Ecr_s);
      for (Eint field = 0; field < NEQ_MHD; ++field) {
        if (field == iPhi) {
          continue;
        }
        FluxLine[field][n] = F_side[field] + S * (Us[field] - U_side[field]);
      }
      enzo::rk::ApplyDednerGLMFlux(FluxLine, n, Ul, Ur, /*accumulate_bx=*/false);
    };

    if (S_l <= 0 && S_ls >= 0) {
      emit_star(sl, ls, S_l, Ul, Fl);
      continue;
    }
    if (S_rs <= 0 && S_r >= 0) {
      emit_star(sr, rs, S_r, Ur, Fr);
      continue;
    }

    const Real sqrt_rho_ls = std::sqrt(ls.rho_s);
    const Real sqrt_rho_rs = std::sqrt(rs.rho_s);
    const Real rho_savg = sqrt_rho_ls + sqrt_rho_rs;
    const Real sgn_bx = enzo::sign(Bx);
    const Real vy_ss =
        (sqrt_rho_ls * ls.vy_s + sqrt_rho_rs * rs.vy_s + (rs.By_s - ls.By_s) * sgn_bx) / rho_savg;
    const Real vz_ss =
        (sqrt_rho_ls * ls.vz_s + sqrt_rho_rs * rs.vz_s + (rs.Bz_s - ls.Bz_s) * sgn_bx) / rho_savg;
    const Real By_ss = (sqrt_rho_ls * rs.By_s + sqrt_rho_rs * ls.By_s +
                        std::sqrt(ls.rho_s * rs.rho_s) * (rs.vy_s - ls.vy_s) * sgn_bx) /
                       rho_savg;
    const Real Bz_ss = (sqrt_rho_ls * rs.Bz_s + sqrt_rho_rs * ls.Bz_s +
                        std::sqrt(ls.rho_s * rs.rho_s) * (rs.vz_s - ls.vz_s) * sgn_bx) /
                       rho_savg;
    const Real Bv_ss = S_M * Bx + vy_ss * By_ss + vz_ss * Bz_ss;
    const Real etot_lss = ls.etot_s - sqrt_rho_ls * (ls.Bv_s - Bv_ss) * sgn_bx;
    const Real etot_rss = rs.etot_s + sqrt_rho_rs * (rs.Bv_s - Bv_ss) * sgn_bx;

    auto emit_double_star = [&](const enzo::rk::MHDSideState &side, const HLLDStarSide &st, Real S,
                                Real S_star, Real etot_ss, const Real U_side[],
                                const Real F_side[]) {
      const Real Ecr_s = CRModel ? side.Ecr * (S - side.vx) / (S - S_M) : Real(0.0);
      FillHLLDConservedState(Us, st.rho_s, S_M, st.vy_s, st.vz_s, st.etot_s, side.eint, Bx, st.By_s,
                             st.Bz_s, side.Phi, Ecr_s);
      FillHLLDConservedState(Uss, st.rho_s, S_M, vy_ss, vz_ss, etot_ss, side.eint, Bx, By_ss, Bz_ss,
                             side.Phi, Ecr_s);
      for (Eint field = 0; field < NEQ_MHD; ++field) {
        if (field == iPhi) {
          continue;
        }
        FluxLine[field][n] =
            F_side[field] + S_star * Uss[field] - (S_star - S) * Us[field] - S * U_side[field];
      }
      enzo::rk::ApplyDednerGLMFlux(FluxLine, n, Ul, Ur, /*accumulate_bx=*/false);
    };

    if (S_ls <= 0 && S_M >= 0) {
      emit_double_star(sl, ls, S_l, S_ls, etot_lss, Ul, Fl);
      continue;
    }
    if (S_M <= 0 && S_rs >= 0) {
      emit_double_star(sr, rs, S_r, S_rs, etot_rss, Ur, Fr);
      continue;
    }
    return FAIL;
  }
  return SUCCESS;
}
