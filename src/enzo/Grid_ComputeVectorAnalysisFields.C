/***********************************************************************
/
/  GRID CLASS (COMPUTE CURL AND DIVERGENCE OF A VECTOR FIELD)
/
/  written by: Fen Zhao
/  date:       Sometime between 2005 and 2009
/  modified1:  Matthew Turk, November 2009
/
/  PURPOSE:
/
/   This computes the gradient and divergence of vector fields.
/   NOTE that while this ALLOCATES memory, it is up to the calling
/   function to de-allocate.
/
************************************************************************/

#include <hdf5.h>
#include <string.h>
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
#include "Grid.h"

// Compute second-order central finite-difference divergence (div) and curl (curl_x, curl_y,
// curl_z) of vector baryon field (fx, fy, fz) over active cells in code units ([field]/length).
// Allocates div and curl_z (plus curl_x and curl_y for GridRank == 3) via new Real[size]; caller
// owns and must delete[] them, and ghost zones / 1D grids remain uninitialized. Calls
// RequireOnHost(kBaryons, kReadWrite) on owning rank; requires >= 1 ghost zone for stencils.
int grid::ComputeVectorAnalysisFields(field_type fx, field_type fy, field_type fz, Real *&curl_x,
                                      Real *&curl_y, Real *&curl_z, Real *&div) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }
  int F1Num, F2Num, F3Num;
  F1Num = FindField(fx, FieldType, NumberOfBaryonFields);
  F2Num = FindField(fy, FieldType, NumberOfBaryonFields);
  F3Num = FindField(fz, FieldType, NumberOfBaryonFields);

  int size = 1;
  for (int dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  if (GridRank == 3) {
    curl_x = new Real[size];
    curl_y = new Real[size];
  }

  curl_z = new Real[size];
  div = new Real[size];

  FLOAT dx = CellWidth[0][0], dy = CellWidth[1][0], dz = 0.0;
  if (GridRank > 2)
    dz = CellWidth[2][0];

  /* Copy active part of field into grid */
  int igrid, igridyp1, igridym1, igridzp1, igridzm1;
  for (int k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    for (int j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      for (int i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
        igrid = (k * GridDimension[1] + j) * GridDimension[0] + i;
        igridyp1 = (k * GridDimension[1] + j + 1) * GridDimension[0] + i;
        igridym1 = (k * GridDimension[1] + j - 1) * GridDimension[0] + i;
        igridzp1 = ((k + 1) * GridDimension[1] + j) * GridDimension[0] + i;
        igridzm1 = ((k - 1) * GridDimension[1] + j) * GridDimension[0] + i;

        if (GridRank == 3) {
          div[igrid] =
              Real((0.5 * (BaryonField[F1Num][igrid + 1] - BaryonField[F1Num][igrid - 1]) / dx +
                    0.5 * (BaryonField[F2Num][igridyp1] - BaryonField[F2Num][igridym1]) / dy +
                    0.5 * (BaryonField[F3Num][igridzp1] - BaryonField[F3Num][igridzm1]) / dz));
          curl_x[igrid] =
              Real((0.5 * (BaryonField[F3Num][igridyp1] - BaryonField[F3Num][igridym1]) / dy -
                    0.5 * (BaryonField[F2Num][igridzp1] - BaryonField[F2Num][igridzm1]) / dz));
          curl_y[igrid] =
              Real((0.5 * (BaryonField[F1Num][igridzp1] - BaryonField[F1Num][igridzm1]) / dz -
                    0.5 * (BaryonField[F3Num][igrid + 1] - BaryonField[F3Num][igrid - 1]) / dx));
          curl_z[igrid] =
              Real((0.5 * (BaryonField[F2Num][igrid + 1] - BaryonField[F2Num][igrid - 1]) / dx -
                    0.5 * (BaryonField[F1Num][igridyp1] - BaryonField[F1Num][igridym1]) / dy));
        }

        if (GridRank == 2) {
          div[igrid] =
              Real((0.5 * (BaryonField[F1Num][igrid + 1] - BaryonField[F1Num][igrid - 1]) / dx +
                    0.5 * (BaryonField[F2Num][igridyp1] - BaryonField[F2Num][igridym1]) / dy));

          curl_z[igrid] =
              Real((0.5 * (BaryonField[F2Num][igrid + 1] - BaryonField[F2Num][igrid - 1]) / dx -
                    0.5 * (BaryonField[F1Num][igridyp1] - BaryonField[F1Num][igridym1]) / dy));
        }
      }
    }
  }

  return SUCCESS;
}
