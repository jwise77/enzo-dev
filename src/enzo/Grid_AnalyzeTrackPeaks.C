/***********************************************************************
/
/  GRID CLASS (ANALYZE DENSITY FIELD FOR PEAKS AND RECORD)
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
#include "EnzoScratchPool.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "CosmologyParameters.h"
#include "Grid.h"

#define MAX_PEAKS 200

/*
 * Purpose:
 *   Scans a 3D grid at AMR level `level` for local baryon density maxima above a
 *   refinement-scaled threshold and appends peak diagnostics to `PeakData.L<level>`.
 *
 * Physics & Discretization:
 *   Marks active cells exceeding all 26 immediate neighbors and above
 *   0.9 * MinimumMassForRefinement[0] / (dx*dy*dz) (scaled by RefineBy^(-GridRank) for
 *   level > 0, and restricted to RefineRegionLeftEdge..RightEdge on level 0). Tracks
 *   up to MAX_PEAKS persistent peaks per level in static arrays, matching positions within
 *   1.9 * CellWidth[0] and cross-referencing parent peaks on coarser levels l < level.
 *
 * Algorithm Steps:
 *   Step 1: Allocate scratch temperature field and resolve physical baryon field indices.
 *   Step 2: Open PeakData.L<level> and compute the level-scaled minimum peak density.
 *   Step 3: Scan active 3D cells for 26-neighbor maxima and match/register in PeakPosition.
 *   Step 4: Emit cross-level parent tags, time, density, temperature, entropy proxy,
 *           gravitating particle mass, peak coordinates, and baryon fields to PeakData.
 *
 * Residency & MPI Invariants:
 *   Not multi-processor safe: uses file-scope static peak arrays and writes directly to
 *   PeakData.L<level> on the owning rank. Requires host read-only residency for baryons
 *   and GravitatingMassFieldParticles via RequireOnHost.
 */
int grid::AnalyzeTrackPeaks(int level, int ReportLevel) {
  static int PeakActive[MAX_DEPTH_OF_HIERARCHY][MAX_PEAKS];
  static Real PeakDensity[MAX_DEPTH_OF_HIERARCHY][MAX_PEAKS];
  static FLOAT PeakPosition[MAX_DEPTH_OF_HIERARCHY][MAX_PEAKS][MAX_DIMENSION];

  /* Return if this grid is not on this processor
     (this routine is not multi-processor safe). */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  if (ReportLevel == 0 || NumberOfBaryonFields == 0 || GridRank != 3)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons | enzo::target::kGravMassParticles,
                      enzo::target::AccessMode::kReadOnly);

  /* For ReportLevel > 1, ignore level 0. */

  //  if (level == 0 && ReportLevel > 1)
  //    return SUCCESS;

  /* declarations */

  int dim, n, i, j, k, i1, j1, k1, l, index, index1, FoundIt, OutputAlready[MAX_PEAKS];
  FLOAT pos[MAX_DIMENSION], radius;
  FILE *fptr;
  char PeakOutputName[MAX_LINE_LENGTH];

  for (n = 0; n < MAX_PEAKS; n++)
    OutputAlready[n] = FALSE;

  if (MyProcessorNumber != ProcessorNumber || GridRank != 3)
    return SUCCESS;

  /* Step 1: Allocate scratch temperature field and identify physical field indices. */

  int size = GridDimension[0] * GridDimension[1] * GridDimension[2];
  enzo::ScratchScope scratch;
  Real *temperature = scratch.alloc<Real>(static_cast<std::size_t>(size));
  if (this->ComputeTemperatureField(temperature) == FAIL) {
    ENZO_FAIL("Error in grid->ComputeTemperatureField.\n");
  }

  /* Find fields: density, total energy, velocity1-3. */

  int DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }

  /* Step 2: Open PeakData.L<level> and compute level-scaled minimum peak density. */

  enzo::format_to_buf(PeakOutputName, "{}.L{:01d}", "PeakData", level);

  if ((fptr = fopen(PeakOutputName, "a")) == FAIL) {
    ENZO_VFAIL("Error opening {}.\n", PeakOutputName)
  }

  Real MinimumPeakDensity =
      0.9 * MinimumMassForRefinement[0] / (CellWidth[0][0] * CellWidth[1][0] * CellWidth[2][0]);
  if (level > 0)
    MinimumPeakDensity /= enzo::pow(Real(RefineBy), GridRank);

  /* Step 3: Scan active 3D cells for 26-neighbor density maxima and track peaks. */

  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++)
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
        index = (k * GridDimension[1] + j) * GridDimension[0] + i;

        /* If the density is too low, ignore it. */

        if (BaryonField[DensNum][index] < MinimumPeakDensity)
          continue;

        /* For level 0, make sure it is in the allowed refined region. */

        if (level == 0)
          if (CellLeftEdge[0][i] < RefineRegionLeftEdge[0] ||
              CellLeftEdge[1][j] < RefineRegionLeftEdge[1] ||
              CellLeftEdge[2][k] < RefineRegionLeftEdge[2] ||
              CellLeftEdge[0][i + 1] > RefineRegionRightEdge[0] ||
              CellLeftEdge[1][j + 1] > RefineRegionRightEdge[1] ||
              CellLeftEdge[2][k + 1] > RefineRegionRightEdge[2])
            continue;

        /* Check to see if it is a local max. */

        for (k1 = -1; k1 <= 1; k1++)
          for (j1 = -1; j1 <= 1; j1++)
            for (i1 = -1; i1 <= 1; i1++) {
              index1 = index + (k1 * GridDimension[1] + j1) * GridDimension[0] + i1;

              if (BaryonField[DensNum][index1] >= BaryonField[DensNum][index] && index != index1)
                goto NotLocalMax;
            }

        pos[0] = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        pos[1] = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
        pos[2] = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k];

        /* Found a local maxima, check if we already have it in the list */

        FoundIt = FALSE;
        for (n = 0; n < MAX_PEAKS; n++)
          if (PeakActive[level][n] == TRUE) {
            radius = 0;
            for (dim = 0; dim < GridRank; dim++)
              radius += (pos[dim] - PeakPosition[level][n][dim]) *
                        (pos[dim] - PeakPosition[level][n][dim]);
            radius = sqrt(radius);

            /* Found it */

            if (radius < 1.9 * CellWidth[0][i]) {
              FoundIt = TRUE;
              break;
            }

          }  // end: loop over peaks

        /* If we didn't find it, add it (if possible) to the list. */

        if (FoundIt == FALSE)
          for (n = 0; n < MAX_PEAKS; n++)
            if (PeakActive[level][n] == FALSE) {
              PeakActive[level][n] = TRUE;
              FoundIt = TRUE;
              break;
            }

        /* Step 4: Record matched or new peak and append diagnostics to PeakData.L<level>. */

        if (FoundIt == TRUE && OutputAlready[n] == FALSE) {
          OutputAlready[n] = TRUE;
          for (dim = 0; dim < GridRank; dim++)
            PeakPosition[level][n][dim] = pos[dim];
          PeakDensity[level][n] = BaryonField[DensNum][index];

          enzo::print(fptr, "peak={} ", n);

          for (l = 0; l < level; l++)
            for (int n1 = 0; n1 < MAX_PEAKS; n1++)
              if (PeakActive[l][n1] == TRUE) {
                radius = 0;
                for (dim = 0; dim < GridRank; dim++)
                  radius +=
                      (pos[dim] - PeakPosition[l][n1][dim]) * (pos[dim] - PeakPosition[l][n1][dim]);
                radius = sqrt(radius);

                if (radius < CellWidth[0][0] * enzo::pow(Real(RefineBy), level - l))
                  enzo::print(fptr, "{}l{} ", l, n1);
              }

          enzo::print(fptr, "! {} ", enzo::full_prec(Time));

          enzo::print(fptr, "{:g} {:g} {:g} ", PeakDensity[level][n], temperature[index],
                      temperature[index] / enzo::pow(BaryonField[DensNum][index], Gamma - 1));

          /* Sample gravitating particle mass field at nearest cell when SelfGravity is on. */
          if (SelfGravity && GravitatingMassFieldParticles != NULL) {
            int gdims[3], gindex;
            for (dim = 0; dim < 3; dim++)
              gdims[dim] = enzo::nint((pos[dim] - GravitatingMassFieldParticlesLeftEdge[dim]) /
                                      GravitatingMassFieldParticlesCellSize);
            gindex = (gdims[2] * GravitatingMassFieldParticlesDimension[1] + gdims[1]) *
                         GravitatingMassFieldParticlesDimension[0] +
                     gdims[0];
            enzo::print(fptr, "{:g} ", GravitatingMassFieldParticles[gindex]);
          } else
            enzo::print(fptr, "{:g} ", tiny_number);

          enzo::print(fptr, "{} {} {} ", enzo::full_prec(PeakPosition[level][n][0]),
                      enzo::full_prec(PeakPosition[level][n][1]),
                      enzo::full_prec(PeakPosition[level][n][2]));

          for (l = 1; l < NumberOfBaryonFields; l++)
            enzo::print(fptr, "{:g} ", BaryonField[l][index]);

          enzo::print(fptr, "\n");
        }

      NotLocalMax:
        FoundIt = FALSE;

      }  // end: loop over grid

  /* Close file. */

  fclose(fptr);
  return SUCCESS;
}
