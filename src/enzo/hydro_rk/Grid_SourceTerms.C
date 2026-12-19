/***********************************************************************
/
/  GRID CLASS (ADD SOURCE TERMS)
/
/  written by: Peng Wang
/  date:       May, 2007
/  modified1:
/
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <unistd.h>
#include <math.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "TopGridData.h"
#include "Grid.h"
#include "EOS.h"
#include "HydroMHDRK2Common.h"

Eint grid::SourceTerms(Real **dU, Real min_coeff) {
  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  this->RequireOnHost(enzo::target::kBaryons | enzo::target::kAccel,
                      enzo::target::AccessMode::kReadOnly);

  Eint DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, B1Num = 0,
       B2Num = 0, B3Num = 0;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    enzo::print(stderr, "Error in IdentifyPhysicalQuantities.\n");
    return FAIL;
  }

  /* If using comoving coordinates, multiply dx by a(n+1/2).
       In one fell swoop, this recasts the equations solved by solver
       in comoving form (except for the expansion terms which are taken
       care of elsewhere). */

  FLOAT a = 1, dadt;
  if (ComovingCoordinates)
    if (CosmologyComputeExpansionFactor(Time + 0.5 * dtFixed, &a, &dadt) == FAIL) {
      ENZO_FAIL("Error in CsomologyComputeExpansionFactors.");
    }

  if (DualEnergyFormalism) {
    if (Coordinate == Cartesian) {
      enzo::rk::AddCartesianDualEnergyPdV(BaryonField, dU, DensNum, GENum, Vel1Num, Vel2Num,
                                          Vel3Num, GridRank, GridDimension, GridStartIndex,
                                          GridEndIndex, CellWidth, dtFixed, a, min_coeff);
    }

    if (Coordinate == Spherical) {
      Eint igrid, ip1, im1, jp1, jm1, kp1, km1;
      FLOAT xl, xc, xr, yl, yc, yr;
      FLOAT dx = CellWidth[0][0], dy = (GridRank > 1) ? CellWidth[1][0] : 1.0,
            dz = (GridRank > 2) ? CellWidth[2][0] : 1.0;
      FLOAT dtdx = 0.5 * dtFixed / dx, dtdy = (GridRank > 1) ? 0.5 * dtFixed / dy : 0.0,
            dtdz = (GridRank > 2) ? 0.5 * dtFixed / dz : 0.0;
      Real rho, eint, p = 0.0, divVdt, h, cs, dpdrho, dpde;
      Eint n = 0;
      for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
        for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
          for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, n++) {
            igrid = i + (j + k * GridDimension[1]) * GridDimension[0];
            xl = CellLeftEdge[0][i] - 0.5 * dx;
            xc = xl + dx;
            xr = xc + dx;
            yl = (GridRank > 1) ? CellLeftEdge[1][j] - 0.5 * dy : 0.0;
            yc = yl + dy;
            yr = yc + dy;
            ip1 = igrid + 1;
            im1 = igrid - 1;
            jp1 = (GridRank > 1) ? i + GridDimension[0] * (j + 1 + k * GridDimension[1]) : 0;
            jm1 = (GridRank > 1) ? i + GridDimension[0] * (j - 1 + k * GridDimension[1]) : 0;
            kp1 = (GridRank > 2) ? i + GridDimension[0] * (j + (k + 1) * GridDimension[1]) : 0;
            km1 = (GridRank > 2) ? i + GridDimension[0] * (j + (k - 1) * GridDimension[1]) : 0;
            divVdt =
                dtdx * (xr * xr * BaryonField[Vel1Num][ip1] - xl * xl * BaryonField[Vel1Num][im1]) /
                    (xc * xc) +
                dtdy * (sin(yr) * BaryonField[Vel2Num][jp1] - sin(yl) * BaryonField[Vel2Num][jm1]) /
                    (xc * sin(yc)) +
                dtdz * (BaryonField[Vel3Num][kp1] - BaryonField[Vel3Num][km1]) / (xc * sin(yc));
            rho = BaryonField[DensNum][igrid];
            eint = BaryonField[GENum][igrid];
            EOS(p, rho, eint, h, cs, dpdrho, dpde, EOSType, 2, Time);
            dU[iEint][n] -= p * divVdt;
          }
        }
      }
    }
  }

  if (Coordinate == Spherical) {
    Real rho, eint, vx, vy, vz, h, cs, p = 0.0, dpdrho, dpde, coty;
    FLOAT x, y, dtxinv;
    Real pi = 4.0 * atan(1.0);
    Eint n = 0, igrid;
    for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
      for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
        for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, n++) {
          igrid = i + (j + k * GridDimension[1]) * GridDimension[0];
          x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
          y = (GridRank > 1) ? CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] : pi * 0.5;
          rho = BaryonField[DensNum][igrid];
          vx = BaryonField[Vel1Num][igrid];
          vy = BaryonField[Vel2Num][igrid];
          vz = BaryonField[Vel3Num][igrid];
          eint = enzo::eos::extract_internal_energy(
              BaryonField[TENum][igrid],
              DualEnergyFormalism ? BaryonField[GENum][igrid] : static_cast<Real>(0.0), rho, vx, vy,
              vz, static_cast<Real>(0.0), static_cast<Real>(0.0), static_cast<Real>(0.0),
              DualEnergyFormalism != 0, false);

          EOS(p, rho, eint, h, cs, dpdrho, dpde, EOSType, 2, Time);

          coty = 1.0 / tan(y);  // if GridRank = 1, assume theta = pi/2

          dtxinv = dtFixed / x;
          dU[iS1][n] += dtxinv * (2.0 * p + rho * (vy * vy + vz * vz));
          dU[iS2][n] +=
              (GridRank > 1) ? dtxinv * (coty * p + rho * (vz * vz * coty - vx * vy)) : 0.0;
          dU[iS3][n] += (GridRank > 2) ? -dtxinv * rho * vz * (vx + vy * coty) : 0.0;
        }
      }
    }
  }

  if ((SelfGravity) || ExternalGravity || UniformGravity || (PointSourceGravity > 0)) {
    enzo::rk::AddGravitySourceTerms(BaryonField, AccelerationField, dU, DensNum, Vel1Num, Vel2Num,
                                    Vel3Num, GridRank, GridDimension, GridStartIndex, GridEndIndex,
                                    dtFixed);
  }

  /* Apply external driving force */

  if (UseDrivingField) {
    Eint Drive1Num, Drive2Num, Drive3Num;
    if (IdentifyDrivingFields(Drive1Num, Drive2Num, Drive3Num) == FAIL) {
      enzo::print("grid::SourceTerms: cannot identify driving fields.\n");
      return FAIL;
    }
    enzo::rk::AddDrivingSourceTerms(BaryonField, dU, DensNum, Vel1Num, Vel2Num, Vel3Num, Drive1Num,
                                    Drive2Num, Drive3Num, GridDimension, GridStartIndex,
                                    GridEndIndex, dtFixed);
  }

  if (UseSGSModel) {
    if (enzo::rk::AddSGSSourceTerms<false>(this, BaryonField, dU, Vel1Num, Vel2Num, Vel3Num, B1Num,
                                           B2Num, B3Num, "grid::SourceTerms") == FAIL) {
      return FAIL;
    }
  }

  /* Add centrifugal force for the shearing box */

  if ((ProblemType == 35 || ProblemType == 36 || ProblemType == 37) &&
      ShearingBoxProblemType != 0) {
    enzo::rk::AddShearingBoxSourceTerms(BaryonField, FieldType, NumberOfBaryonFields, dU, GridRank,
                                        GridDimension, GridStartIndex, GridEndIndex, CellLeftEdge,
                                        CellWidth, dtFixed);
  }

  return SUCCESS;
}
