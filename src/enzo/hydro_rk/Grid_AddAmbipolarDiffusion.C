/***********************************************************************
/
/  GRID CLASS (ADD AMBIPOLAR DIFFUSION TERM)
/
/  written by: Peng Wang
/  date:       July, 2008
/  modified1:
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
#include "EnzoScratchPool.h"
#include "EOS.h"

Eint grid::AddAmbipolarDiffusion() {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  Eint DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;
  Eint B1Num, B2Num, B3Num, PhiNum;
  this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num,
                                   B3Num, PhiNum);

  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1, TimeUnits = 1.0,
       VelocityUnits = 1.0;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);

  double A = 1.4 / (3.5e13 * 3e-16);
  A = A / (TimeUnits * sqrt(DensityUnits));

  Eint size = 1;
  for (Eint dim = 0; dim < GridRank; dim++) {
    size *= GridDimension[dim];
  }

  /* D = A/rho^1.5 * curlB x B x B. */

  enzo::ScratchScope scratch;
  const std::size_t n_cells = static_cast<std::size_t>(size);
  double *D[3];
  for (Eint dim = 0; dim < 3; dim++) {
    D[dim] = scratch.alloc_zeroed<double>(n_cells);
  }
  double *jcrossb2 = scratch.alloc_zeroed<double>(n_cells);

  /* Compute AD time step */

  const Real dx[3] = {Real(CellWidth[0][0]), (GridRank > 1) ? Real(CellWidth[1][0]) : Real(1.0),
                      (GridRank > 2) ? Real(CellWidth[2][0]) : Real(1.0)};
  Real dx_min = dx[0];
  for (Eint dim = 1; dim < GridRank; dim++) {
    dx_min = enzo::min(dx_min, dx[dim]);
  }

  FLOAT dt_ad = dtFixed, dt1;
  double rho, Bx, By, Bz, B2;
  const Eint nx = GridDimension[0];
  const Eint ny = (GridRank > 1) ? GridDimension[1] : 1;
  Eint igrid;
  Eint kmp = (GridRank > 2) ? 1 : 0, jmp = (GridRank > 1) ? 1 : 0;
  for (Eint k = GridStartIndex[2] - kmp; k <= GridEndIndex[2] + kmp; k++) {
    for (Eint j = GridStartIndex[1] - jmp; j <= GridEndIndex[1] + jmp; j++) {
      for (Eint i = GridStartIndex[0] - 1; i <= GridEndIndex[0] + 1; i++) {
        igrid = i + (j + k * ny) * nx;

        rho = BaryonField[DensNum][igrid];
        Bx = BaryonField[B1Num][igrid];
        By = BaryonField[B2Num][igrid];
        Bz = BaryonField[B3Num][igrid];
        B2 = Bx * Bx + By * By + Bz * Bz;

        if (B2 > tiny_number) {
          dt1 = 0.3 * dx_min * pow(rho, 1.5) / (A * B2) * dx_min;
          if (dt1 < dt_ad)
            dt_ad = dt1;
        }
      }
    }
  }

  enzo::print("AD time step = {}\n", enzo::full_prec(dt_ad));

  FLOAT dt_total = 0;
  while (dt_total < dtFixed) {
    /* First calculate D */

    for (Eint k = GridStartIndex[2] - kmp; k <= GridEndIndex[2] + kmp; k++) {
      for (Eint j = GridStartIndex[1] - jmp; j <= GridEndIndex[1] + jmp; j++) {
        for (Eint i = GridStartIndex[0] - 1; i <= GridEndIndex[0] + 1; i++) {
          igrid = i + (j + k * ny) * nx;

          rho = BaryonField[DensNum][igrid];
          Bx = BaryonField[B1Num][igrid];
          By = BaryonField[B2Num][igrid];
          Bz = BaryonField[B3Num][igrid];

          const double dBydx =
              0.5 * (BaryonField[B2Num][igrid + 1] - BaryonField[B2Num][igrid - 1]) / dx[0];
          const double dBzdx =
              0.5 * (BaryonField[B3Num][igrid + 1] - BaryonField[B3Num][igrid - 1]) / dx[0];
          const double dBxdy =
              (GridRank > 1)
                  ? (0.5 * (BaryonField[B1Num][igrid + nx] - BaryonField[B1Num][igrid - nx]) /
                     dx[1])
                  : 0.0;
          const double dBzdy =
              (GridRank > 1)
                  ? (0.5 * (BaryonField[B3Num][igrid + nx] - BaryonField[B3Num][igrid - nx]) /
                     dx[1])
                  : 0.0;
          const double dBxdz =
              (GridRank > 2)
                  ? (0.5 *
                     (BaryonField[B1Num][igrid + nx * ny] - BaryonField[B1Num][igrid - nx * ny]) /
                     dx[2])
                  : 0.0;
          const double dBydz =
              (GridRank > 2)
                  ? (0.5 *
                     (BaryonField[B2Num][igrid + nx * ny] - BaryonField[B2Num][igrid - nx * ny]) /
                     dx[2])
                  : 0.0;

          D[0][igrid] = Bx * Bz * (dBydx - dBxdy) - (By * By + Bz * Bz) * (dBzdy - dBydz) +
                        Bx * By * (dBxdz - dBzdx);
          D[1][igrid] = Bx * By * (dBzdy - dBydz) - (Bx * Bx + Bz * Bz) * (dBxdz - dBzdx) +
                        By * Bz * (dBydx - dBxdy);
          D[2][igrid] = By * Bz * (dBxdz - dBzdx) - (Bx * Bx + By * By) * (dBydx - dBxdy) +
                        Bx * Bz * (dBzdy - dBydz);

          const double ad_pref = A / pow(rho, 1.5);
          D[0][igrid] *= ad_pref;
          D[1][igrid] *= ad_pref;
          D[2][igrid] *= ad_pref;

          const double jx = dBzdy - dBydz;
          const double jy = dBxdz - dBzdx;
          const double jz = dBydx - dBxdy;
          const double jcb_x = jy * Bz - jz * By;
          const double jcb_y = jz * Bx - jx * Bz;
          const double jcb_z = jx * By - jy * Bx;
          jcrossb2[igrid] = jcb_x * jcb_x + jcb_y * jcb_y + jcb_z * jcb_z;
        }
      }
    }

    /* Then calculate the AD term and update B field and energy */

    double AD[3];
    for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
      for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
        for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
          igrid = i + (j + k * ny) * nx;

          const double dD2dy =
              (GridRank > 1) ? (0.5 * (D[2][igrid + nx] - D[2][igrid - nx]) / dx[1]) : 0.0;
          const double dD1dz = (GridRank > 2)
                                   ? (0.5 * (D[1][igrid + nx * ny] - D[1][igrid - nx * ny]) / dx[2])
                                   : 0.0;
          const double dD0dz = (GridRank > 2)
                                   ? (0.5 * (D[0][igrid + nx * ny] - D[0][igrid - nx * ny]) / dx[2])
                                   : 0.0;
          const double dD2dx = 0.5 * (D[2][igrid + 1] - D[2][igrid - 1]) / dx[0];
          const double dD1dx = 0.5 * (D[1][igrid + 1] - D[1][igrid - 1]) / dx[0];
          const double dD0dy =
              (GridRank > 1) ? (0.5 * (D[0][igrid + nx] - D[0][igrid - nx]) / dx[1]) : 0.0;

          AD[0] = dD2dy - dD1dz;
          AD[1] = dD0dz - dD2dx;
          AD[2] = dD1dx - dD0dy;

          const Real rho_cell = BaryonField[DensNum][igrid];
          const Real bx_old = BaryonField[B1Num][igrid];
          const Real by_old = BaryonField[B2Num][igrid];
          const Real bz_old = BaryonField[B3Num][igrid];
          const Real dBx = dt_ad * AD[0];
          const Real dBy = dt_ad * AD[1];
          const Real dBz = dt_ad * AD[2];

          BaryonField[B1Num][igrid] = bx_old + dBx;
          BaryonField[B2Num][igrid] = by_old + dBy;
          BaryonField[B3Num][igrid] = bz_old + dBz;

          const Real d_mag = (bx_old * dBx + Real(0.5) * dBx * dBx + by_old * dBy +
                              Real(0.5) * dBy * dBy + bz_old * dBz + Real(0.5) * dBz * dBz) /
                             rho_cell;
          const Real d_eint = dt_ad * (A / pow(rho_cell, 2.5)) * jcrossb2[igrid];
          BaryonField[TENum][igrid] += d_mag + d_eint;
          if (DualEnergyFormalism && GENum >= 0) {
            BaryonField[GENum][igrid] += d_eint;
          }
        }
      }
    }

    dt_total += dt_ad;
    if (dt_total + dt_ad > dtFixed)
      dt_ad = dtFixed - dt_total;
  }

  return SUCCESS;
}
