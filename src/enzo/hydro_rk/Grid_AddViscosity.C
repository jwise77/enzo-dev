/***********************************************************************
/
/  GRID CLASS (ADD VISCOSITY TERM)
/
/  written by: Peng Wang
/  date:       July, 2008
/  modified1:  11/09  Tom Abel, added ViscosityCoefficient
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <cstddef>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "fortran.def"
#include "CosmologyParameters.h"
#include "EnzoEOS.h"
#include "EnzoScratchPool.h"
#include "EOS.h"

Eint grid::AddViscosity() {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  Eint DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
  Eint B1Num = 0, B2Num = 0, B3Num = 0, PhiNum = 0;
  this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num,
                                   B3Num, PhiNum);

  Eint activesize = 1;
  for (Eint dim = 0; dim < GridRank; dim++) {
    activesize *= (GridDimension[dim] - 2 * NumberOfGhostZones);
  }

  enzo::ScratchScope scratch;
  const std::size_t n_active = static_cast<std::size_t>(activesize);
  double *d2Vx[5], *d2Vy[5], *d2Vz[5];
  for (Eint i = 0; i < 5; i++) {
    d2Vx[i] = scratch.alloc_zeroed<double>(n_active);
    d2Vy[i] = scratch.alloc_zeroed<double>(n_active);
    d2Vz[i] = scratch.alloc_zeroed<double>(n_active);
  }
  Real *phi_visc = scratch.alloc_zeroed<Real>(n_active);

  /* Compute the kinematic viscosity */

  Real *viscosity = scratch.alloc<Real>(n_active);

  this->ComputeViscosity(viscosity, DensNum);

  /* Compute viscous time step */

  const Real dx[3] = {Real(CellWidth[0][0]), (GridRank > 1) ? Real(CellWidth[1][0]) : Real(1.0),
                      (GridRank > 2) ? Real(CellWidth[2][0]) : Real(1.0)};
  Real dx_min = dx[0];
  for (Eint dim = 1; dim < GridRank; dim++) {
    dx_min = enzo::min(dx_min, dx[dim]);
  }
  const Real inv_dx2[3] = {Real(1.0) / (dx[0] * dx[0]),
                           (GridRank > 1) ? (Real(1.0) / (dx[1] * dx[1])) : Real(0.0),
                           (GridRank > 2) ? (Real(1.0) / (dx[2] * dx[2])) : Real(0.0)};
  const Real inv_4dxdy = (GridRank > 1) ? (Real(0.25) / (dx[0] * dx[1])) : Real(0.0);
  const Real inv_4dxdz = (GridRank > 2) ? (Real(0.25) / (dx[0] * dx[2])) : Real(0.0);
  const Real inv_4dydz = (GridRank > 2) ? (Real(0.25) / (dx[1] * dx[2])) : Real(0.0);

  FLOAT dt_vis = dtFixed, dt1;
  for (Eint i = 0; i < activesize; i++) {
    if (viscosity[i] > Real(0.0)) {
      dt1 = 0.1 * dx_min / viscosity[i] * dx_min;
      if (dt1 < dt_vis)
        dt_vis = dt1;
    }
  }

  FLOAT dt_total = 0;
  while (dt_total < dtFixed) {
    /* Calculate the 2nd derivatives and viscous dissipation rate */

    Eint n = 0, igrid;

    for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
      for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
        for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, n++) {
          igrid = i + (j + k * GridDimension[1]) * GridDimension[0];

          Eint ip1 = i + 1 + (j + k * GridDimension[1]) * GridDimension[0];
          Eint im1 = i - 1 + (j + k * GridDimension[1]) * GridDimension[0];
          d2Vx[0][n] = (BaryonField[Vel1Num][ip1] - 2.0 * BaryonField[Vel1Num][igrid] +
                        BaryonField[Vel1Num][im1]) *
                       inv_dx2[0];
          d2Vy[0][n] = (BaryonField[Vel2Num][ip1] - 2.0 * BaryonField[Vel2Num][igrid] +
                        BaryonField[Vel2Num][im1]) *
                       inv_dx2[0];
          d2Vz[0][n] = (BaryonField[Vel3Num][ip1] - 2.0 * BaryonField[Vel3Num][igrid] +
                        BaryonField[Vel3Num][im1]) *
                       inv_dx2[0];

          const Real ux =
              Real(0.5) * (BaryonField[Vel1Num][ip1] - BaryonField[Vel1Num][im1]) / dx[0];
          const Real vx =
              Real(0.5) * (BaryonField[Vel2Num][ip1] - BaryonField[Vel2Num][im1]) / dx[0];
          const Real wx =
              Real(0.5) * (BaryonField[Vel3Num][ip1] - BaryonField[Vel3Num][im1]) / dx[0];
          Real uy = Real(0.0), vy = Real(0.0), wy = Real(0.0);
          Real uz = Real(0.0), vz = Real(0.0), wz = Real(0.0);

          if (GridRank > 1) {
            Eint jp1 = i + (j + 1 + k * GridDimension[1]) * GridDimension[0];
            Eint jm1 = i + (j - 1 + k * GridDimension[1]) * GridDimension[0];
            d2Vx[1][n] = (BaryonField[Vel1Num][jp1] - 2.0 * BaryonField[Vel1Num][igrid] +
                          BaryonField[Vel1Num][jm1]) *
                         inv_dx2[1];
            d2Vy[1][n] = (BaryonField[Vel2Num][jp1] - 2.0 * BaryonField[Vel2Num][igrid] +
                          BaryonField[Vel2Num][jm1]) *
                         inv_dx2[1];
            d2Vz[1][n] = (BaryonField[Vel3Num][jp1] - 2.0 * BaryonField[Vel3Num][igrid] +
                          BaryonField[Vel3Num][jm1]) *
                         inv_dx2[1];

            uy = Real(0.5) * (BaryonField[Vel1Num][jp1] - BaryonField[Vel1Num][jm1]) / dx[1];
            vy = Real(0.5) * (BaryonField[Vel2Num][jp1] - BaryonField[Vel2Num][jm1]) / dx[1];
            wy = Real(0.5) * (BaryonField[Vel3Num][jp1] - BaryonField[Vel3Num][jm1]) / dx[1];

            Eint ip1jp1 = i + 1 + (j + 1 + k * GridDimension[1]) * GridDimension[0];
            Eint ip1jm1 = i + 1 + (j - 1 + k * GridDimension[1]) * GridDimension[0];
            Eint im1jp1 = i - 1 + (j + 1 + k * GridDimension[1]) * GridDimension[0];
            Eint im1jm1 = i - 1 + (j - 1 + k * GridDimension[1]) * GridDimension[0];
            d2Vx[3][n] = (BaryonField[Vel1Num][ip1jp1] + BaryonField[Vel1Num][im1jm1] -
                          BaryonField[Vel1Num][ip1jm1] - BaryonField[Vel1Num][im1jp1]) *
                         inv_4dxdy;
            d2Vy[3][n] = (BaryonField[Vel2Num][ip1jp1] + BaryonField[Vel2Num][im1jm1] -
                          BaryonField[Vel2Num][ip1jm1] - BaryonField[Vel2Num][im1jp1]) *
                         inv_4dxdy;
          } else {
            d2Vx[1][n] = Real(0);
            d2Vy[1][n] = Real(0);
            d2Vz[1][n] = Real(0);
            d2Vx[3][n] = Real(0);
            d2Vy[3][n] = Real(0);
          }

          if (GridRank > 2) {
            Eint kp1 = i + (j + (k + 1) * GridDimension[1]) * GridDimension[0];
            Eint km1 = i + (j + (k - 1) * GridDimension[1]) * GridDimension[0];
            d2Vx[2][n] = (BaryonField[Vel1Num][kp1] - 2.0 * BaryonField[Vel1Num][igrid] +
                          BaryonField[Vel1Num][km1]) *
                         inv_dx2[2];
            d2Vy[2][n] = (BaryonField[Vel2Num][kp1] - 2.0 * BaryonField[Vel2Num][igrid] +
                          BaryonField[Vel2Num][km1]) *
                         inv_dx2[2];
            d2Vz[2][n] = (BaryonField[Vel3Num][kp1] - 2.0 * BaryonField[Vel3Num][igrid] +
                          BaryonField[Vel3Num][km1]) *
                         inv_dx2[2];

            uz = Real(0.5) * (BaryonField[Vel1Num][kp1] - BaryonField[Vel1Num][km1]) / dx[2];
            vz = Real(0.5) * (BaryonField[Vel2Num][kp1] - BaryonField[Vel2Num][km1]) / dx[2];
            wz = Real(0.5) * (BaryonField[Vel3Num][kp1] - BaryonField[Vel3Num][km1]) / dx[2];

            Eint ip1kp1 = i + 1 + (j + (k + 1) * GridDimension[1]) * GridDimension[0];
            Eint ip1km1 = i + 1 + (j + (k - 1) * GridDimension[1]) * GridDimension[0];
            Eint im1kp1 = i - 1 + (j + (k + 1) * GridDimension[1]) * GridDimension[0];
            Eint im1km1 = i - 1 + (j + (k - 1) * GridDimension[1]) * GridDimension[0];
            d2Vx[4][n] = (BaryonField[Vel1Num][ip1kp1] + BaryonField[Vel1Num][im1km1] -
                          BaryonField[Vel1Num][ip1km1] - BaryonField[Vel1Num][im1kp1]) *
                         inv_4dxdz;
            d2Vz[3][n] = (BaryonField[Vel3Num][ip1kp1] + BaryonField[Vel3Num][im1km1] -
                          BaryonField[Vel3Num][ip1km1] - BaryonField[Vel3Num][im1kp1]) *
                         inv_4dxdz;

            Eint jp1kp1 = i + (j + 1 + (k + 1) * GridDimension[1]) * GridDimension[0];
            Eint jp1km1 = i + (j + 1 + (k - 1) * GridDimension[1]) * GridDimension[0];
            Eint jm1kp1 = i + (j - 1 + (k + 1) * GridDimension[1]) * GridDimension[0];
            Eint jm1km1 = i + (j - 1 + (k - 1) * GridDimension[1]) * GridDimension[0];
            d2Vy[4][n] = (BaryonField[Vel2Num][jp1kp1] + BaryonField[Vel2Num][jm1km1] -
                          BaryonField[Vel2Num][jp1km1] - BaryonField[Vel2Num][jm1kp1]) *
                         inv_4dydz;
            d2Vz[4][n] = (BaryonField[Vel3Num][jp1kp1] + BaryonField[Vel3Num][jm1km1] -
                          BaryonField[Vel3Num][jp1km1] - BaryonField[Vel3Num][jm1kp1]) *
                         inv_4dydz;
          } else {
            d2Vx[2][n] = Real(0);
            d2Vy[2][n] = Real(0);
            d2Vz[2][n] = Real(0);
            d2Vx[4][n] = Real(0);
            d2Vy[4][n] = Real(0);
            d2Vz[3][n] = Real(0);
            d2Vz[4][n] = Real(0);
          }

          const Real div_v = ux + vy + wz;
          phi_visc[n] = Real(2.0) * (ux * ux + vy * vy + wz * wz) + (uy + vx) * (uy + vx) +
                        (uz + wx) * (uz + wx) + (vz + wy) * (vz + wy) -
                        (Real(2.0) / Real(3.0)) * div_v * div_v;
        }
      }
    }

    /* Update velocity and energy (viscous heating + kinetic energy delta) */

    n = 0;
    for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
      for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
        for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, n++) {
          igrid = i + (j + k * GridDimension[1]) * GridDimension[0];

          const Real vx_old = BaryonField[Vel1Num][igrid];
          const Real vy_old = BaryonField[Vel2Num][igrid];
          const Real vz_old = BaryonField[Vel3Num][igrid];

          const Real dvx = dt_vis * viscosity[n] *
                           ((d2Vx[0][n] + d2Vx[1][n] + d2Vx[2][n]) +
                            (Real(1.0) / Real(3.0)) * (d2Vx[0][n] + d2Vy[3][n] + d2Vz[3][n]));
          const Real dvy = dt_vis * viscosity[n] *
                           ((d2Vy[0][n] + d2Vy[1][n] + d2Vy[2][n]) +
                            (Real(1.0) / Real(3.0)) * (d2Vx[3][n] + d2Vy[1][n] + d2Vz[4][n]));
          const Real dvz = dt_vis * viscosity[n] *
                           ((d2Vz[0][n] + d2Vz[1][n] + d2Vz[2][n]) +
                            (Real(1.0) / Real(3.0)) * (d2Vx[4][n] + d2Vy[4][n] + d2Vz[2][n]));

          BaryonField[Vel1Num][igrid] = vx_old + dvx;
          BaryonField[Vel2Num][igrid] = vy_old + dvy;
          BaryonField[Vel3Num][igrid] = vz_old + dvz;

          const Real d_ke = vx_old * dvx + Real(0.5) * dvx * dvx + vy_old * dvy +
                            Real(0.5) * dvy * dvy + vz_old * dvz + Real(0.5) * dvz * dvz;
          const Real d_eint = dt_vis * viscosity[n] * phi_visc[n];
          BaryonField[TENum][igrid] += d_ke + d_eint;
          if (DualEnergyFormalism && GENum >= 0) {
            BaryonField[GENum][igrid] += d_eint;
          }
        }
      }
    }

    dt_total += dt_vis;
    if (dt_total + dt_vis > dtFixed)
      dt_vis = dtFixed - dt_total;
  }

  return SUCCESS;
}

Eint grid::ComputeViscosity(Real *viscosity, Eint DensNum) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }
  Eint d_idx = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
  Eint B1Num = 0, B2Num = 0, B3Num = 0, PhiNum = 0;
  this->IdentifyPhysicalQuantities(d_idx, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num,
                                   B3Num, PhiNum);
  const bool is_mhd = enzo::eos::is_mhd_active();
  const bool dual_energy = (DualEnergyFormalism != 0);

  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1, TimeUnits = 1.0,
       VelocityUnits = 1.0;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);

  Eint n = 0, igrid;
  if (UseViscosity == 1) {
    for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
      for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++)
        for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, n++)
          viscosity[n] = ViscosityCoefficient;
    //printf("VISC: %" FSYM"\n", ViscosityCoefficient);
  } else if (UseViscosity == 2) {
    double alpha = 0.1;
    double Msun = enzo::phys::SolarMass;
    double GravConst = enzo::phys::GravConst;
    double M = 0.0;
    if (ExternalGravity == 4)
      M = 2.0 * ExternalGravityDensity * Msun;
    else if (ExternalGravity == 5)
      M = ExternalGravityDensity * Msun;
    else
      ENZO_FAIL("UseViscosity == 2 requires ExternalGravity == 4 or 5.");

    Real Omega = 0.0, rho = 0.0, p = 0.0, eint = 0.0, h = 0.0, cs = 0.0, dpdrho = 0.0, dpde = 0.0;
    FLOAT x, y, R;
    for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
      for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
        y = (GridRank > 1) ? (CellLeftEdge[1][j] + 0.5 * CellWidth[1][j]) : FLOAT(0.5);
        for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, n++) {
          igrid = i + (j + k * GridDimension[1]) * GridDimension[0];

          x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
          R = sqrt(pow(x - 0.5, 2) + pow(y - 0.5, 2));
          R = enzo::max(R, 0.5 * CellWidth[0][0]);

          rho = BaryonField[DensNum][igrid];
          const Real vx = BaryonField[Vel1Num][igrid];
          const Real vy = (Vel2Num >= 0) ? BaryonField[Vel2Num][igrid] : Real(0.0);
          const Real vz = (Vel3Num >= 0) ? BaryonField[Vel3Num][igrid] : Real(0.0);
          const Real bx = (is_mhd && B1Num >= 0) ? BaryonField[B1Num][igrid] : Real(0.0);
          const Real by = (is_mhd && B2Num >= 0) ? BaryonField[B2Num][igrid] : Real(0.0);
          const Real bz = (is_mhd && B3Num >= 0) ? BaryonField[B3Num][igrid] : Real(0.0);
          const Real ge_val = (dual_energy && GENum >= 0) ? BaryonField[GENum][igrid] : Real(0.0);
          eint = enzo::eos::extract_internal_energy(BaryonField[TENum][igrid], ge_val, rho, vx, vy,
                                                    vz, bx, by, bz, dual_energy, is_mhd);
          EOS(p, rho, eint, h, cs, dpdrho, dpde, EOSType, 2, Time);

          Omega = sqrt(GravConst * M / pow(R * LengthUnits, 3)) * TimeUnits;

          viscosity[n] = (Omega > Real(0.0)) ? (alpha * cs * cs / Omega) : Real(0.0);
        }
      }
    }
  }

  return SUCCESS;
}
