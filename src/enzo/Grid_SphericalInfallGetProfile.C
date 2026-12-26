/***********************************************************************
/
/  GRID CLASS (FIND AND SAVE PROFILE FOR THE SPHERICAL INFALL TEST)
/
/  written by: Greg Bryan
/  date:       December, 1995
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "CosmologyParameters.h"
#include "Grid.h"
#include "SphericalInfall.h"

// Computes summary kinematics and optional 1D x-axis radial profiles for the spherical
// infall test on the grid-owning processor, writing to SphericalInfallReport (ReportLevel == 1)
// or per-step SphericalInfallProfile.L<level>.<seq> files (ReportLevel > 1, level > 0).
//
// Evaluates cosmological expansion factor a (1 if non-comoving), angular momentum
// L around SphericalInfallCenter, maximum central-difference velocity divergence
// |div v| / (2 a dx) and CFL ratio dtFixed * MaxDivVel over interior cells, velocity/density
// extrema, and minimum entropy proxy e_gas / rho^(Gamma - 1) in code units.
//
// Algorithm steps:
//   Step 1: Check ownership, sync kBaryons to host (kReadOnly), and filter ReportLevel/level.
//   Step 2: Identify baryon field indices and compute expansion factor a.
//   Step 3: Compute angular momentum L, interior max |div v|, and field extrema.
//   Step 4: Advance static profile counter, open report/profile file, and write header line.
//   Step 5: Locate SphericalInfallCenter cell, emit x-axis profile if > 1, and close.
//
// Host-only read-only diagnostic; not multi-processor safe (uses file-static sequence
// counters assuming serial or single-rank grid ownership).
int grid::SphericalInfallGetProfile(int level, int ReportLevel) {
  // Step 1: Return if not on owning rank, sync baryon fields to host, and gate ReportLevel.

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  static int SphericalInfallGetProfileNumber = 0;
  static int SphericalInfallGetProfileLowestLevel = 0;

  /* ReportLevel == 0 means no reporting. */

  if (ReportLevel == 0 || NumberOfBaryonFields == 0)
    return SUCCESS;

  /* For ReportLevel > 1, ignore level 0. */

  if (level == 0 && ReportLevel > 1)
    return SUCCESS;

  /* declarations */

  int i, j, k, n, dim, Index[MAX_DIMENSION] = {0, 0, 0};
  const char *SphericalInfallReportName;
  char ProfileName[MAX_LINE_LENGTH];
  FILE *fptr;

  // Step 2: Identify density, energy, and velocity field slots.

  int DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }

  /* If using comoving coordinates, compute the expansion factor a.  Otherwise,
     set it to one. */

  FLOAT a = 1, dadt;
  if (ComovingCoordinates)
    CosmologyComputeExpansionFactor(Time, &a, &dadt);

  // Step 3: Compute angular momentum L around SphericalInfallCenter.

  Real AngularMomentum[MAX_DIMENSION], MeanVelocity[MAX_DIMENSION], DMVelocity[MAX_DIMENSION];
  FLOAT CenterOfMass[MAX_DIMENSION], DMCofM[MAX_DIMENSION];
  this->CalculateAngularMomentum(SphericalInfallCenter, AngularMomentum, MeanVelocity, DMVelocity,
                                 CenterOfMass, DMCofM);
  Real LMod =
      sqrt(AngularMomentum[0] * AngularMomentum[0] + AngularMomentum[1] * AngularMomentum[1] +
           AngularMomentum[2] * AngularMomentum[2]);

  /* Calculate Div-v. */

  int index, offset1 = GridDimension[0], offset2 = offset1 * GridDimension[1];
  Real DivVel, MaxDivVel = 0;
  for (k = GridStartIndex[2] + 1; k <= GridEndIndex[2] - 1; k++)
    for (j = GridStartIndex[1] + 1; j <= GridEndIndex[1] - 1; j++) {
      index = (j + k * GridDimension[1]) * GridDimension[0] + GridStartIndex[0];
      for (i = GridStartIndex[0] + 1; i <= GridEndIndex[0] - 1; i++) {
        DivVel = BaryonField[Vel1Num][index + 1] - BaryonField[Vel1Num][index - 1];
        if (GridRank > 1)
          DivVel += BaryonField[Vel2Num][index + offset1] - BaryonField[Vel2Num][index - offset1];
        if (GridRank > 2)
          DivVel += BaryonField[Vel3Num][index + offset2] - BaryonField[Vel3Num][index - offset2];
        MaxDivVel = enzo::max(MaxDivVel, fabs(DivVel));
      }
    }
  MaxDivVel /= 2.0 * a * CellWidth[0][0];

  /* Compute max/min vel x,y,z. */

  Real MinVel[MAX_DIMENSION], MaxVel[MAX_DIMENSION];
  for (dim = 0; dim < GridRank; dim++) {
    MinVel[dim] = MaxVel[dim] = 0;
    for (i = 0; i < GridDimension[0] * GridDimension[1] * GridDimension[2]; i++) {
      MinVel[dim] = enzo::min(MinVel[dim], BaryonField[Vel1Num + dim][i]);
      MaxVel[dim] = enzo::max(MaxVel[dim], BaryonField[Vel1Num + dim][i]);
    }
  }
  Real MaxDens = 0, MinEntropy = huge_number, MaxDensVel = 0;
  for (i = 0; i < GridDimension[0] * GridDimension[1] * GridDimension[2]; i++) {
    MaxDens = enzo::max(MaxDens, BaryonField[DensNum][i]);
    if (MaxDens == BaryonField[DensNum][i])
      MaxDensVel = BaryonField[Vel1Num][i];
    MinEntropy = enzo::min(MinEntropy,
                           BaryonField[GENum][i] / enzo::pow(BaryonField[DensNum][i], Gamma - 1));
  }

  // Step 4: Advance static sequence counter, open report/profile file, and print header line.

  enzo::format_to_buf(ProfileName, "{}.L{:01d}.{:04d}", "SphericalInfallProfile", level,
                      SphericalInfallGetProfileNumber);

  if (level >= SphericalInfallGetProfileLowestLevel) {
    SphericalInfallGetProfileLowestLevel = level;
    SphericalInfallGetProfileNumber++;
  }

  const char *mode;
  if (ReportLevel == 1) {
    mode = "a";
    SphericalInfallReportName = "SphericalInfallReport";
  } else {
    mode = "w";
    SphericalInfallReportName = ProfileName;
  }

  if ((fptr = fopen(SphericalInfallReportName, mode)) == FAIL) {
    ENZO_VFAIL("Error opening {}.\n", SphericalInfallReportName)
  }

  enzo::print(fptr,
              "# l {} t = {:f} L = {:g} {:g} {:g} {:g} d(max) = {:g} S(min) = {:g} v_dmax = {:g} "
              "div_v_max = {:g}  dt/dt_divv = {:g}\n",
              level, Time, AngularMomentum[0], AngularMomentum[1], AngularMomentum[2], LMod,
              MaxDens, MinEntropy, MaxDensVel, MaxDivVel, MaxDivVel * dtFixed);
  //	  MaxVel[0], MaxVel[1], MaxVel[2], MinVel[0], MinVel[1], MinVel[2]);

  // Step 5: Locate SphericalInfallCenter index, write 1D x-axis profile if > 1, and close.

  for (dim = 0; dim < GridRank; dim++) {
    Index[dim] = int((SphericalInfallCenter[dim] - *CellLeftEdge[dim]) / *CellWidth[dim]);
    if (Index[dim] < 0 || Index[dim] >= GridDimension[dim]) {
      fclose(fptr);
      return SUCCESS;
    }
  }

  /* Loop from center to right edge of grid. */

  if (ReportLevel > 1) {
    int Offset = GridDimension[0] * (Index[1] + Index[2] * GridDimension[1]);
    for (i = Index[0]; i < GridDimension[0]; i++) {
      enzo::print(fptr, "{:f} ",
                  CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - SphericalInfallCenter[0]);
      for (n = 0; n < NumberOfBaryonFields; n++)
        enzo::print(fptr, "{:e} ", BaryonField[n][i + Offset]);
      enzo::print(fptr, "\n");
    }
  }

  /* Close file. */

  fclose(fptr);

  return SUCCESS;
}
