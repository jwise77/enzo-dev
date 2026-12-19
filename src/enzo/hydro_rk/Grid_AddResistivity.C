/***********************************************************************
/
/  GRID CLASS (ADD RESISTIVITY TERM)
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
#include "EnzoEOS.h"
#include "EnzoScratchPool.h"
#include "EOS.h"
#include "phys_constants.h"

Eint grid::AddResistivity() {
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
  double *d2Bx[3], *d2By[3], *d2Bz[3];
  for (Eint dim = 0; dim < 3; dim++) {
    d2Bx[dim] = scratch.alloc_zeroed<double>(n_active);
    d2By[dim] = scratch.alloc_zeroed<double>(n_active);
    d2Bz[dim] = scratch.alloc_zeroed<double>(n_active);
  }
  Real *j2 = scratch.alloc_zeroed<Real>(n_active);

  /* Compute the resistivity */

  Real *resistivity = scratch.alloc<Real>(n_active);

  this->ComputeResistivity(resistivity, DensNum);

  /* Compute resistive time step */

  const Real dx[3] = {Real(CellWidth[0][0]), (GridRank > 1) ? Real(CellWidth[1][0]) : Real(1.0),
                      (GridRank > 2) ? Real(CellWidth[2][0]) : Real(1.0)};
  Real dx_min = dx[0];
  for (Eint dim = 1; dim < GridRank; dim++) {
    dx_min = enzo::min(dx_min, dx[dim]);
  }
  const Real inv_dx2[3] = {Real(1.0) / (dx[0] * dx[0]),
                           (GridRank > 1) ? (Real(1.0) / (dx[1] * dx[1])) : Real(0.0),
                           (GridRank > 2) ? (Real(1.0) / (dx[2] * dx[2])) : Real(0.0)};

  FLOAT dt_res = dtFixed, dt1;
  for (Eint i = 0; i < activesize; i++) {
    if (resistivity[i] > Real(0.0)) {
      dt1 = 0.3 * dx_min / resistivity[i] * dx_min;
      if (dt1 < dt_res)
        dt_res = dt1;
    }
  }

  FLOAT dt_total = 0;

  while (dt_total < dtFixed) {
    /* Calculate the 2nd derivatives and current density J = curl(B) */

    Eint n = 0, igrid;

    for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
      for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
        for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, n++) {
          igrid = i + (j + k * GridDimension[1]) * GridDimension[0];

          Eint ip1 = i + 1 + (j + k * GridDimension[1]) * GridDimension[0];
          Eint im1 = i - 1 + (j + k * GridDimension[1]) * GridDimension[0];
          d2Bx[0][n] = (BaryonField[B1Num][ip1] - 2.0 * BaryonField[B1Num][igrid] +
                        BaryonField[B1Num][im1]) *
                       inv_dx2[0];
          d2By[0][n] = (BaryonField[B2Num][ip1] - 2.0 * BaryonField[B2Num][igrid] +
                        BaryonField[B2Num][im1]) *
                       inv_dx2[0];
          d2Bz[0][n] = (BaryonField[B3Num][ip1] - 2.0 * BaryonField[B3Num][igrid] +
                        BaryonField[B3Num][im1]) *
                       inv_dx2[0];

          const Real dBydx =
              Real(0.5) * (BaryonField[B2Num][ip1] - BaryonField[B2Num][im1]) / dx[0];
          const Real dBzdx =
              Real(0.5) * (BaryonField[B3Num][ip1] - BaryonField[B3Num][im1]) / dx[0];
          Real dBxdy = Real(0.0), dBzdy = Real(0.0), dBxdz = Real(0.0), dBydz = Real(0.0);

          if (GridRank > 1) {
            Eint jp1 = i + (j + 1 + k * GridDimension[1]) * GridDimension[0];
            Eint jm1 = i + (j - 1 + k * GridDimension[1]) * GridDimension[0];
            d2Bx[1][n] = (BaryonField[B1Num][jp1] - 2.0 * BaryonField[B1Num][igrid] +
                          BaryonField[B1Num][jm1]) *
                         inv_dx2[1];
            d2By[1][n] = (BaryonField[B2Num][jp1] - 2.0 * BaryonField[B2Num][igrid] +
                          BaryonField[B2Num][jm1]) *
                         inv_dx2[1];
            d2Bz[1][n] = (BaryonField[B3Num][jp1] - 2.0 * BaryonField[B3Num][igrid] +
                          BaryonField[B3Num][jm1]) *
                         inv_dx2[1];
            dBxdy = Real(0.5) * (BaryonField[B1Num][jp1] - BaryonField[B1Num][jm1]) / dx[1];
            dBzdy = Real(0.5) * (BaryonField[B3Num][jp1] - BaryonField[B3Num][jm1]) / dx[1];
          }

          if (GridRank > 2) {
            Eint kp1 = i + (j + (k + 1) * GridDimension[1]) * GridDimension[0];
            Eint km1 = i + (j + (k - 1) * GridDimension[1]) * GridDimension[0];
            d2Bx[2][n] = (BaryonField[B1Num][kp1] - 2.0 * BaryonField[B1Num][igrid] +
                          BaryonField[B1Num][km1]) *
                         inv_dx2[2];
            d2By[2][n] = (BaryonField[B2Num][kp1] - 2.0 * BaryonField[B2Num][igrid] +
                          BaryonField[B2Num][km1]) *
                         inv_dx2[2];
            d2Bz[2][n] = (BaryonField[B3Num][kp1] - 2.0 * BaryonField[B3Num][igrid] +
                          BaryonField[B3Num][km1]) *
                         inv_dx2[2];
            dBxdz = Real(0.5) * (BaryonField[B1Num][kp1] - BaryonField[B1Num][km1]) / dx[2];
            dBydz = Real(0.5) * (BaryonField[B2Num][kp1] - BaryonField[B2Num][km1]) / dx[2];
          }

          const Real jx = dBzdy - dBydz;
          const Real jy = dBxdz - dBzdx;
          const Real jz = dBydx - dBxdy;
          j2[n] = jx * jx + jy * jy + jz * jz;
        }
      }
    }

    /* Update Magnetic Field and Energy (Ohmic heating + magnetic energy delta) */

    n = 0;
    for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
      for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
        for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, n++) {
          igrid = i + (j + k * GridDimension[1]) * GridDimension[0];

          const Real rho = BaryonField[DensNum][igrid];
          const Real bx_old = BaryonField[B1Num][igrid];
          const Real by_old = BaryonField[B2Num][igrid];
          const Real bz_old = BaryonField[B3Num][igrid];
          const Real dBx = dt_res * resistivity[n] * (d2Bx[0][n] + d2Bx[1][n] + d2Bx[2][n]);
          const Real dBy = dt_res * resistivity[n] * (d2By[0][n] + d2By[1][n] + d2By[2][n]);
          const Real dBz = dt_res * resistivity[n] * (d2Bz[0][n] + d2Bz[1][n] + d2Bz[2][n]);

          BaryonField[B1Num][igrid] = bx_old + dBx;
          BaryonField[B2Num][igrid] = by_old + dBy;
          BaryonField[B3Num][igrid] = bz_old + dBz;

          const Real d_mag = (bx_old * dBx + Real(0.5) * dBx * dBx + by_old * dBy +
                              Real(0.5) * dBy * dBy + bz_old * dBz + Real(0.5) * dBz * dBz) /
                             rho;
          const Real d_eint = dt_res * resistivity[n] * j2[n] / rho;
          BaryonField[TENum][igrid] += d_mag + d_eint;
          if (DualEnergyFormalism && GENum >= 0) {
            BaryonField[GENum][igrid] += d_eint;
          }
        }
      }
    }

    dt_total += dt_res;
    if (dt_total + dt_res > dtFixed)
      dt_res = dtFixed - dt_total;
  }

  return SUCCESS;
}

Eint grid::ComputeResistivity(Real *resistivity, Eint DensNum) {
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
  double ResistivityUnits = pow(LengthUnits, 2) / TimeUnits;

  Eint n = 0, igrid;
  Real rho = 0.0, p = 0.0, eint = 0.0, h = 0.0, cs = 0.0, dpdrho = 0.0, dpde = 0.0, T = 0.0,
       nH2 = 0.0;
  double mp = enzo::phys::mh;
  for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, n++) {
        igrid = i + (j + k * GridDimension[1]) * GridDimension[0];

        /* Calculate molecular number density */

        rho = BaryonField[DensNum][igrid];
        nH2 = rho * DensityUnits / (Mu * mp);

        /* Calculate temperature */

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
        T = p * Mu / rho * TemperatureUnits;

        resistivity[n] = 740.0 / (5.7e-4) * nH2 * sqrt(T / 10.0) * (1.0 - tanh(nH2 / 1e15));
        resistivity[n] /= ResistivityUnits;
      }
    }
  }

  return SUCCESS;
}
