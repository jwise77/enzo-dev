/***********************************************************************
/
/  GRID CLASS (Compute and apply anisotropic cosmic ray diffusion)
/
/  written by:  Iryna Butsky 
/  date:        March 2017
/
/  PURPOSE:  Calculates and explicit anisotropic cosmic ray diffusion 
/  
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <math.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "fortran.def"
#include "phys_constants.h"
#include "CosmologyParameters.h"

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, double *MassUnits, FLOAT Time);

/* Limiter functions */
static Real minmod(Real var1, Real var2); /* minmod limiter */
static Real mcd(Real var1, Real var2);    /* monotonized central diff. limiter */

Eint grid::ComputeAnisotropicCRDiffusion() {
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  // Some locals
  Eint size = 1, idx, i, j, k;
  Real *cr, *Bx, *By, *Bz, B2 = 0.0, crOld, dCRdt, dCRdt_tan, kappa;
  Real dEcrdy_x = 0.0, dEcrdz_x = 0.0, dEcrdx_y = 0.0, dEcrdz_y = 0.0, dEcrdx_z = 0.0,
       dEcrdy_z = 0.0;
  Real bx_xface, by_xface, bz_xface;
  Real bx_yface, by_yface, bz_yface;
  Real bx_zface, by_zface, bz_zface;

  Real *dx = new Real[GridRank];

  dx[0] = CellWidth[0][0];
  dx[1] = (GridRank > 1) ? CellWidth[1][0] : 1.0;
  dx[2] = (GridRank > 2) ? CellWidth[2][0] : 1.0;

  for (Eint dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];
  Real *dEcrdx = new Real[size];
  Real *dEcrdy = new Real[size];
  Real *dEcrdz = new Real[size];
  Real *BdotDelEcr = new Real[size];
  Real *BdotDelEcr_tan = new Real[size];
  Real *bx = new Real[size];
  Real *by = new Real[size];
  Real *bz = new Real[size];

  Eint DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, CRNum, B1Num, B2Num, B3Num, PhiNum;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num, PhiNum, CRNum) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }
  cr = BaryonField[CRNum];
  Bx = BaryonField[B1Num];
  By = BaryonField[B2Num];
  Bz = BaryonField[B3Num];

  // Some locals
  Real TemperatureUnits = 1.0, DensityUnits = 1.0, LengthUnits = 1.0;
  Real VelocityUnits = 1.0, TimeUnits = 1.0;
  double MassUnits = 1.0;

  // Get system of units
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               &MassUnits, Time) == FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }
  double units = ((double)LengthUnits) * LengthUnits / ((double)TimeUnits);
  kappa = CRkappa / units;  // Constant Kappa Model

  Eint GridStart[] = {0, 0, 0}, GridEnd[] = {0, 0, 0};
  /* Set up start and end indexes to cover all of grid except outermost cells. */
  for (Eint dim = 0; dim < GridRank; dim++) {
    GridStart[dim] = GridStartIndex[dim] - 1;
    GridEnd[dim] = GridEndIndex[dim] + 1;
  }
  /* Compute CR fluxes at each cell face. */
  for (k = GridStart[2]; k <= GridEnd[2]; k++)
    for (j = GridStart[1]; j <= GridEnd[1]; j++)
      for (i = GridStart[0]; i <= GridEnd[0]; i++) {
        idx = ELT(i, j, k);

        B2 = Bx[idx] * Bx[idx] + By[idx] * By[idx] + Bz[idx] * Bz[idx];
        bx[idx] = Bx[idx] / sqrt(B2);
        by[idx] = By[idx] / sqrt(B2);
        bz[idx] = Bz[idx] / sqrt(B2);

        bx_xface = 0.5 * (bx[idx] + bx[ELT(i - 1, j, k)]);
        by_xface = 0.5 * (by[idx] + by[ELT(i - 1, j, k)]);
        bz_xface = 0.5 * (bz[idx] + bz[ELT(i - 1, j, k)]);

        bx_yface = 0.5 * (bx[idx] + bx[ELT(i, j - 1, k)]);
        by_yface = 0.5 * (by[idx] + by[ELT(i, j - 1, k)]);
        bz_yface = 0.5 * (bz[idx] + bz[ELT(i, j - 1, k)]);

        bx_zface = 0.5 * (bx[idx] + bx[ELT(i, j, k - 1)]);
        by_zface = 0.5 * (by[idx] + by[ELT(i, j, k - 1)]);
        bz_zface = 0.5 * (bz[idx] + bz[ELT(i, j, k - 1)]);

        // CR flux through x-face
        dEcrdx[idx] = (cr[ELT(i, j, k)] - cr[ELT(i - 1, j, k)]) / dx[0];
        if (GridRank > 1) {
          dEcrdy_x = mcd(
              mcd(cr[ELT(i, j + 1, k)] - cr[ELT(i, j, k)], cr[ELT(i, j, k)] - cr[ELT(i, j - 1, k)]),
              mcd(cr[ELT(i - 1, j + 1, k)] - cr[ELT(i - 1, j, k)],
                  cr[ELT(i - 1, j, k)] - cr[ELT(i - 1, j - 1, k)]));
          dEcrdy_x /= dx[1];
        }
        if (GridRank > 2) {
          dEcrdz_x = mcd(
              mcd(cr[ELT(i, j, k + 1)] - cr[ELT(i, j, k)], cr[ELT(i, j, k)] - cr[ELT(i, j, k - 1)]),
              mcd(cr[ELT(i - 1, j, k + 1)] - cr[ELT(i - 1, j, k)],
                  cr[ELT(i - 1, j, k)] - cr[ELT(i - 1, j, k - 1)]));
          dEcrdz_x /= dx[2];
        }
        BdotDelEcr[idx] = bx_xface * dEcrdx[idx];
        BdotDelEcr_tan[idx] = by_xface * dEcrdy_x + bz_xface * dEcrdz_x;

        // CR flux through y-face
        if (GridRank > 1) {
          dEcrdy[idx] = (cr[ELT(i, j, k)] - cr[ELT(i, j - 1, k)]) / dx[1];
          dEcrdx_y = mcd(
              mcd(cr[ELT(i + 1, j, k)] - cr[ELT(i, j, k)], cr[ELT(i, j, k)] - cr[ELT(i - 1, j, k)]),
              mcd(cr[ELT(i + 1, j - 1, k)] - cr[ELT(i, j - 1, k)],
                  cr[ELT(i, j - 1, k)] - cr[ELT(i - 1, j - 1, k)]));
          dEcrdx_y /= dx[0];

          if (GridRank > 2) {
            dEcrdz_y = mcd(mcd(cr[ELT(i, j, k + 1)] - cr[ELT(i, j, k)],
                               cr[ELT(i, j, k)] - cr[ELT(i, j, k - 1)]),
                           mcd(cr[ELT(i, j - 1, k + 1)] - cr[ELT(i, j - 1, k)],
                               cr[ELT(i, j - 1, k)] - cr[ELT(i, j - 1, k - 1)]));
            dEcrdz_y /= dx[2];
          }
          BdotDelEcr[idx] += by_yface * dEcrdy[idx];
          BdotDelEcr_tan[idx] += (bx_yface * dEcrdx_y + bz_yface * dEcrdz_y);
        }

        // CR flux through z-face
        if (GridRank > 2) {
          dEcrdz[idx] = (cr[ELT(i, j, k)] - cr[ELT(i, j, k - 1)]) / dx[2];
          dEcrdx_z = mcd(
              mcd(cr[ELT(i + 1, j, k)] - cr[ELT(i, j, k)], cr[ELT(i, j, k)] - cr[ELT(i - 1, j, k)]),
              mcd(cr[ELT(i + 1, j, k - 1)] - cr[ELT(i, j, k - 1)],
                  cr[ELT(i, j, k - 1)] - cr[ELT(i - 1, j, k - 1)]));
          dEcrdx_z /= dx[0];

          dEcrdy_z = mcd(
              mcd(cr[ELT(i, j + 1, k)] - cr[ELT(i, j, k)], cr[ELT(i, j, k)] - cr[ELT(i, j - 1, k)]),
              mcd(cr[ELT(i, j + 1, k - 1)] - cr[ELT(i, j, k - 1)],
                  cr[ELT(i, j, k - 1)] - cr[ELT(i, j - 1, k - 1)]));
          dEcrdy_z /= dx[1];

          BdotDelEcr[idx] += bz_zface * dEcrdz[idx];
          BdotDelEcr_tan[idx] += (bx_zface * dEcrdx_z + by_zface * dEcrdy_z);
        }

      }  // end triple for

  for (Eint dim = 0; dim < GridRank; dim++) {
    GridEnd[dim]--;
  }

  for (k = GridStart[2]; k <= GridEnd[2]; k++)
    for (j = GridStart[1]; j <= GridEnd[1]; j++)
      for (i = GridStart[0]; i <= GridEnd[0]; i++) {
        idx = ELT(i, j, k);
        crOld = cr[idx];

        B2 = Bx[idx] * Bx[idx] + By[idx] * By[idx] + Bz[idx] * Bz[idx];
        // if negligibly weak or zero B-field, approximate isotropic diffusion
        if (B2 < tiny_number) {
          dCRdt = (dEcrdx[ELT(i + 1, j, k)] - dEcrdx[idx]) / dx[0];
          if (GridRank > 1)
            dCRdt += (dEcrdy[ELT(i, j + 1, k)] - dEcrdy[idx]) / dx[1];
          if (GridRank > 2)
            dCRdt += (dEcrdz[ELT(i, j, k + 1)] - dEcrdz[idx]) / dx[2];
        }

        // else, do anisotropic diffusion
        else {
          dCRdt =
              (bx[ELT(i + 1, j, k)] * BdotDelEcr[ELT(i + 1, j, k)] - bx[idx] * BdotDelEcr[idx]) /
              dx[0];
          if (GridRank > 1)
            dCRdt +=
                (by[ELT(i, j + 1, k)] * BdotDelEcr[ELT(i, j + 1, k)] - by[idx] * BdotDelEcr[idx]) /
                dx[1];
          if (GridRank > 2)
            dCRdt +=
                (bz[ELT(i, j, k + 1)] * BdotDelEcr[ELT(i, j, k + 1)] - bz[idx] * BdotDelEcr[idx]) /
                dx[2];
        }

        BaryonField[CRNum][idx] += kappa * dCRdt * dtFixed;

        // if traditional anisotropic diffusion approach gives unphysical flux, then apply tangential component
        if (BaryonField[CRNum][idx] < 0) {
          dCRdt_tan = (bx[ELT(i + 1, j, k)] * BdotDelEcr_tan[ELT(i + 1, j, k)] -
                       bx[idx] * BdotDelEcr_tan[idx]) /
                      dx[0];
          if (GridRank > 1)
            dCRdt_tan += (by[ELT(i, j + 1, k)] * BdotDelEcr_tan[ELT(i, j + 1, k)] -
                          by[idx] * BdotDelEcr_tan[idx]) /
                         dx[1];
          if (GridRank > 2)
            dCRdt_tan += (bz[ELT(i, j, k + 1)] * BdotDelEcr_tan[ELT(i, j, k + 1)] -
                          bz[idx] * BdotDelEcr_tan[idx]) /
                         dx[2];
          BaryonField[CRNum][idx] += kappa * dCRdt_tan * dtFixed;
        }

        if ((cr[idx] < 0) || isnan(cr[idx])) {
          enzo::print(
              "CR = {:e} < 0 (after diff), i,j,k = ({}, {}, {}), \
                      grid lims = ({}, {}, {}), ({}, {}, {})\n",
              cr[idx], i, j, k, GridStart[0], GridStart[1], GridStart[2], GridEnd[0], GridEnd[1],
              GridEnd[2]);
          enzo::print("\t\t>> Old CR: {:e}\n", crOld);
          cr[idx] = tiny_number;
        }  // end err if
      }  // triple for loop

  delete[] dx;
  delete[] dEcrdx;
  delete[] dEcrdy;
  delete[] dEcrdz;
  delete[] BdotDelEcr;
  delete[] BdotDelEcr_tan;
  delete[] bx;
  delete[] by;
  delete[] bz;
  return SUCCESS;
}

/* monotonized central difference limiter - Van Leer 1977. Uses minmod                                                                   
   limiter for convenience. */
static Real mcd(Real var1, Real var2) {
  Real limited, temp;
  temp = 2.0 * minmod(var1, var2);
  limited = minmod(temp, (var1 + var2) / 2.0);
  return limited;
}

/* minmod limiter (Roe 1986) */
static Real minmod(Real var1, Real var2) {
  /*if the variables are of the same sign, return the minimum,                                                                           
   *if the variables are of opposite sign, return zero*/
  Real limited;
  if (var1 * var2 > 0.0) {
    if (fabs(var1) > fabs(var2))
      limited = var2;
    else
      limited = var1;
  } else
    limited = 0.0;
  return limited;
}
