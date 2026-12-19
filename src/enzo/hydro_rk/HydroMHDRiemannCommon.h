#ifndef ENZO_HYDRO_RK_HYDRO_MHD_RIEMANN_COMMON_H_
#define ENZO_HYDRO_RK_HYDRO_MHD_RIEMANN_COMMON_H_

#include <cmath>

#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "EOS.h"

namespace enzo {
namespace rk {

struct HydroSideState {
  Real rho;
  Real eint;
  Real vx;
  Real vy;
  Real vz;
  Real p;
  Real cs;
  Real lp;
  Real lm;
};

inline HydroSideState BuildHydroSideState(Real **prim, Eint n, Real U[], Real F[]) {
  HydroSideState s{};
  s.rho = prim[0][n];
  s.vx = prim[2][n];
  s.vy = prim[3][n];
  s.vz = prim[4][n];

  Real h = 0.0, dpdrho = 0.0, dpde = 0.0;
  if (EOSType > 0) {
    s.p = prim[1][n];
    EOS(s.p, s.rho, s.eint, h, s.cs, dpdrho, dpde, EOSType, 1);
  } else {
    s.eint = prim[1][n];
    EOS(s.p, s.rho, s.eint, h, s.cs, dpdrho, dpde, EOSType, 2);
  }
  const Real v2 = s.vx * s.vx + s.vy * s.vy + s.vz * s.vz;
  const Real etot = s.eint + 0.5 * v2;

  U[iD] = s.rho;
  U[iS1] = s.rho * s.vx;
  U[iS2] = s.rho * s.vy;
  U[iS3] = s.rho * s.vz;
  U[iEtot] = s.rho * etot;
  if (DualEnergyFormalism) {
    U[iEint] = s.rho * s.eint;
  }

  F[iD] = s.rho * s.vx;
  F[iS1] = U[iS1] * s.vx + s.p;
  F[iS2] = U[iS2] * s.vx;
  F[iS3] = U[iS3] * s.vx;
  F[iEtot] = s.rho * (0.5 * v2 + h) * s.vx;
  if (DualEnergyFormalism) {
    F[iEint] = U[iEint] * s.vx;
  }

  s.lp = s.vx + s.cs;
  s.lm = s.vx - s.cs;
  return s;
}

struct MHDSideState {
  Real rho;
  Real eint;
  Real vx;
  Real vy;
  Real vz;
  Real Bx;
  Real By;
  Real Bz;
  Real Phi;
  Real Ecr;
  Real Pcr;
  Real B2;
  Real Bv;
  Real p;
  Real pt;
  Real etot;
  Real cs;
  Real cf;
  Real lp;
  Real lm;
};

// Builds conserved state U[], physical flux F[], and fast magnetosonic wave speeds
// for HLL/LLF MHD solvers (using EOS enthalpy h and specific total energy rho*etot).
inline MHDSideState BuildMHDSideStateEnthalpy(Real **prim, Eint n, Real U[], Real F[]) {
  MHDSideState s{};
  s.rho = prim[0][n];
  s.vx = prim[2][n];
  s.vy = prim[3][n];
  s.vz = prim[4][n];
  s.Bx = prim[5][n];
  s.By = prim[6][n];
  s.Bz = prim[7][n];
  s.Phi = prim[8][n];
  if (CRModel) {
    s.Ecr = prim[9][n];
    s.Pcr = s.Ecr * (CRgamma - 1.0);
  }

  s.B2 = s.Bx * s.Bx + s.By * s.By + s.Bz * s.Bz;
  s.Bv = s.Bx * s.vx + s.By * s.vy + s.Bz * s.vz;
  const Real v2 = s.vx * s.vx + s.vy * s.vy + s.vz * s.vz;

  Real h = 0.0, dpdrho = 0.0, dpde = 0.0;
  if (EOSType > 0) {
    s.p = prim[1][n];
    EOS(s.p, s.rho, s.eint, h, s.cs, dpdrho, dpde, EOSType, 1);
  } else {
    s.eint = prim[1][n];
    EOS(s.p, s.rho, s.eint, h, s.cs, dpdrho, dpde, EOSType, 2);
  }
  s.etot = s.eint + 0.5 * v2 + 0.5 * s.B2 / s.rho;
  Real cs2 = s.cs * s.cs;

  U[iD] = s.rho;
  U[iS1] = s.rho * s.vx;
  U[iS2] = s.rho * s.vy;
  U[iS3] = s.rho * s.vz;
  U[iEtot] = s.rho * s.etot;
  if (DualEnergyFormalism) {
    U[iEint] = s.rho * s.eint;
  }
  U[iBx] = s.Bx;
  U[iBy] = s.By;
  U[iBz] = s.Bz;
  U[iPhi] = s.Phi;
  if (CRModel) {
    U[iCR] = s.Ecr;
  }

  F[iD] = s.rho * s.vx;
  F[iS1] = U[iS1] * s.vx + s.p + 0.5 * s.B2 - s.Bx * s.Bx;
  F[iS2] = U[iS2] * s.vx - s.Bx * s.By;
  F[iS3] = U[iS3] * s.vx - s.Bx * s.Bz;
  F[iEtot] = s.rho * (0.5 * v2 + h) * s.vx + s.B2 * s.vx - s.Bx * s.Bv;
  if (DualEnergyFormalism) {
    F[iEint] = U[iEint] * s.vx;
  }
  F[iBx] = 0.0;
  F[iBy] = s.vx * s.By - s.vy * s.Bx;
  F[iBz] = -s.vz * s.Bx + s.vx * s.Bz;
  if (CRModel) {
    F[iS1] += s.Pcr;
    F[iEtot] += s.Pcr * s.vx;
    F[iCR] = (s.Ecr + s.Pcr) * s.vx;
  }

  if (CRModel) {
    cs2 += CRgamma * s.Pcr / s.rho;
  }
  const Real ca2 = s.Bx * s.Bx / s.rho;
  const Real temp1 = cs2 + s.B2 / s.rho;
  const Real cf2 = 0.5 * (temp1 + std::sqrt(std::fabs(temp1 * temp1 - 4.0 * cs2 * ca2)));
  s.cf = std::sqrt(cf2);
  s.lp = s.vx + s.cf;
  s.lm = s.vx - s.cf;
  return s;
}

// Builds conserved state U[], physical flux F[], total pressure pt, and fast speed cf
// for HLLD MHD (matching Miyoshi & Kusano 2005 total-energy form rho*(eint+0.5*v^2)+0.5*B^2).
inline MHDSideState BuildMHDSideStateTotalPressure(Real **prim, Eint n, Real U[], Real F[]) {
  MHDSideState s{};
  s.rho = prim[0][n];
  s.vx = prim[2][n];
  s.vy = prim[3][n];
  s.vz = prim[4][n];
  s.Bx = prim[5][n];
  s.By = prim[6][n];
  s.Bz = prim[7][n];
  s.Phi = prim[8][n];
  if (CRModel) {
    s.Ecr = prim[9][n];
    s.Pcr = s.Ecr * (CRgamma - 1.0);
  }

  s.B2 = s.Bx * s.Bx + s.By * s.By + s.Bz * s.Bz;
  s.Bv = s.Bx * s.vx + s.By * s.vy + s.Bz * s.vz;
  const Real v2 = s.vx * s.vx + s.vy * s.vy + s.vz * s.vz;

  Real h = 0.0, dpdrho = 0.0, dpde = 0.0;
  if (EOSType > 0) {
    s.p = prim[1][n];
    EOS(s.p, s.rho, s.eint, h, s.cs, dpdrho, dpde, EOSType, 1);
  } else {
    s.eint = prim[1][n];
    EOS(s.p, s.rho, s.eint, h, s.cs, dpdrho, dpde, EOSType, 2);
  }
  s.etot = s.rho * (s.eint + 0.5 * v2) + 0.5 * s.B2;
  s.pt = s.p + 0.5 * s.B2 + (CRModel ? s.Pcr : static_cast<Real>(0.0));
  const Real gp_gas = (EOSType > 0) ? (s.rho * s.cs * s.cs) : (Gamma * s.p);
  const Real gp = gp_gas + (CRModel ? CRgamma * s.Pcr : static_cast<Real>(0.0));
  const Real disc =
      enzo::max(static_cast<Real>(0.0),
                (gp + s.B2) * (gp + s.B2) - static_cast<Real>(4.0) * gp * s.Bx * s.Bx);
  s.cf = std::sqrt((gp + s.B2 + std::sqrt(disc)) / (2.0 * s.rho));

  U[iD] = s.rho;
  U[iS1] = s.rho * s.vx;
  U[iS2] = s.rho * s.vy;
  U[iS3] = s.rho * s.vz;
  U[iEtot] = s.etot;
  if (DualEnergyFormalism) {
    U[iEint] = s.rho * s.eint;
  }
  U[iBx] = s.Bx;
  U[iBy] = s.By;
  U[iBz] = s.Bz;
  U[iPhi] = s.Phi;
  if (CRModel) {
    U[iCR] = s.Ecr;
  }

  F[iD] = s.rho * s.vx;
  F[iS1] = U[iS1] * s.vx + s.pt - s.Bx * s.Bx;
  F[iS2] = U[iS2] * s.vx - s.Bx * s.By;
  F[iS3] = U[iS3] * s.vx - s.Bx * s.Bz;
  F[iEtot] = (s.etot + s.pt) * s.vx - s.Bx * s.Bv;
  if (DualEnergyFormalism) {
    F[iEint] = U[iEint] * s.vx;
  }
  F[iBx] = 0.0;
  F[iBy] = s.vx * s.By - s.vy * s.Bx;
  F[iBz] = -s.vz * s.Bx + s.vx * s.Bz;
  if (CRModel) {
    F[iCR] = (s.Ecr + s.Pcr) * s.vx;
  }

  s.lp = s.vx + s.cf;
  s.lm = s.vx - s.cf;
  return s;
}

inline void ApplyDednerGLMFlux(Real **FluxLine, Eint n, const Real Ul[], const Real Ur[],
                               bool accumulate_bx) {
  const Real bx_glm = Ul[iPhi] + 0.5 * (Ur[iPhi] - Ul[iPhi]) - 0.5 * C_h * (Ur[iBx] - Ul[iBx]);
  if (accumulate_bx) {
    FluxLine[iBx][n] += bx_glm;
  } else {
    FluxLine[iBx][n] = bx_glm;
  }
  FluxLine[iPhi][n] = Ul[iBx] + 0.5 * (Ur[iBx] - Ul[iBx]) - 0.5 / C_h * (Ur[iPhi] - Ul[iPhi]);
  FluxLine[iPhi][n] *= (C_h * C_h);
}

}  // namespace rk
}  // namespace enzo

#endif  // ENZO_HYDRO_RK_HYDRO_MHD_RIEMANN_COMMON_H_
