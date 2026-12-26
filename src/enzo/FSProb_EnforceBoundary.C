/*****************************************************************************
 *                                                                           *
 * Copyright 2009 Daniel R. Reynolds                                         *
 *                                                                           *
 * This software is released under the terms of the "Enzo Public License"    *
 * in the accompanying LICENSE file.                                         *
 *                                                                           *
 *****************************************************************************/
/***********************************************************************
/
/  Free-streaming Radiation Implicit Problem Class
/  EnforceBoundary routine
/
/  written by: Daniel Reynolds
/  date:       December 2009
/  modified1:
/
************************************************************************/
#ifdef TRANSFER
#include "FSProb.h"

/*
 * Enforces external domain Dirichlet and Neumann boundary conditions on an `EnzoVector`
 * `u` across locally owned boundary faces (`OnBdry[dim][face]`).
 *
 * Physics & unit normalization:
 *   `BdryVals` stores physical CGS boundary values (or outward-normal derivatives),
 *   while `u` stores comoving normalized radiation energy density `E_comoving / EUnits`.
 *   Dirichlet boundaries (`BdryType == 1`) fill all ghost zones on the face with
 *   `BdryVals / EUnits`. Neumann boundaries (`BdryType == 2`) populate the first ghost
 *   layer adjacent to the active domain via a first-order one-sided difference using
 *   comoving cell width `dx[dim] * LenUnits / a` (`LenUnits` converts code length to
 *   proper cm, so dividing by scale factor `a` yields comoving cm).
 *
 * Algorithm steps:
 *   Step 1: Validate `u` active dimensions (`LocDims`) and species count (must be 1).
 *   Step 2: Apply Dirichlet or Neumann conditions on x0 faces (`rank >= 1`).
 *   Step 3: Apply x1 (`rank > 1`) and x2 (`rank > 2`) face boundary conditions.
 *
 * Residency: Rank-local CPU routine on subdomain ghost buffers; periodic faces
 * (`BdryType == 0`) are left to inter-rank ghost exchanges.
 */
int FSProb::EnforceBoundary(EnzoVector *u) {
  // Step 1: Validate vector active dimensions and species count against LocDims.
  int i, i2, j, j2, k, k2, idx, idx2, idxbc;
  int udims[4], ugh[3][2];
  u->size(&udims[0], &udims[1], &udims[2], &udims[3], &ugh[0][0], &ugh[0][1], &ugh[1][0],
          &ugh[1][1], &ugh[2][0], &ugh[2][1]);
  if (udims[0] != LocDims[0]) {
    enzo::print(stderr, "p{} EnforceBC: mismatched x0 dims {}!={}\n", MyProcessorNumber, udims[0],
                LocDims[0]);
    return FAIL;
  }
  if (udims[1] != LocDims[1]) {
    enzo::print(stderr, "p{} EnforceBC: mismatched x1 dims {}!={}\n", MyProcessorNumber, udims[1],
                LocDims[1]);
    return FAIL;
  }
  if (udims[2] != LocDims[2]) {
    enzo::print(stderr, "p{} EnforceBC: mismatched x2 dims {}!={}\n", MyProcessorNumber, udims[2],
                LocDims[2]);
    return FAIL;
  }
  if (udims[3] != 1) {
    enzo::print(stderr, "p{} EnforceBC: mismatched nspecies {}!=1\n", MyProcessorNumber, udims[3]);
    return FAIL;
  }

  // set some shortcuts for the EnzoVector dimensions, scaling
  int x0len = udims[0] + ugh[0][0] + ugh[0][1];
  int x1len = udims[1] + ugh[1][0] + ugh[1][1];

  Real *udata = u->GetData(0);
  // Step 2: Enforce x0 boundary faces (dxa converts code dx to comoving cm).
  Real dxa = dx[0] * LenUnits / a;
  // x0 left boundary
  //   Dirichlet
  if (OnBdry[0][0] && (BdryType[0][0] == 1))
    for (k = 0; k < LocDims[2]; k++)
      for (j = 0; j < LocDims[1]; j++)
        for (i = 0; i < ugh[0][0]; i++) {
          idxbc = k * LocDims[1] + j;
          idx = ((k + ugh[2][0]) * x1len + j + ugh[1][0]) * x0len + i;
          udata[idx] = BdryVals[0][0][idxbc] / EUnits;
        }
  //   Neumann
  if (OnBdry[0][0] && (BdryType[0][0] == 2)) {
    i = -1;
    i2 = i + 1;
    for (k = 0; k < LocDims[2]; k++)
      for (j = 0; j < LocDims[1]; j++) {
        idx = ((k + ugh[2][0]) * x1len + j + ugh[1][0]) * x0len + i + ugh[0][0];
        idx2 = ((k + ugh[2][0]) * x1len + j + ugh[1][0]) * x0len + i2 + ugh[0][0];
        idxbc = k * LocDims[1] + j;
        udata[idx] = udata[idx2] + dxa * BdryVals[0][0][idxbc] / EUnits;
      }
  }

  // x0 right boundary
  //   Dirichlet
  if (OnBdry[0][1] && (BdryType[0][1] == 1))
    for (k = 0; k < LocDims[2]; k++)
      for (j = 0; j < LocDims[1]; j++)
        for (i = ArrDims[0] - ugh[0][1]; i < ArrDims[0]; i++) {
          idxbc = k * LocDims[1] + j;
          idx = ((k + ugh[2][0]) * x1len + j + ugh[1][0]) * x0len + i;
          udata[idx] = BdryVals[0][1][idxbc] / EUnits;
        }
  //   Neumann
  if (OnBdry[0][1] && (BdryType[0][1] == 2)) {
    i = LocDims[0];
    i2 = i - 1;
    for (k = 0; k < LocDims[2]; k++)
      for (j = 0; j < LocDims[1]; j++) {
        idx = ((k + ugh[2][0]) * x1len + j + ugh[1][0]) * x0len + i + ugh[0][0];
        idx2 = ((k + ugh[2][0]) * x1len + j + ugh[1][0]) * x0len + i2 + ugh[0][0];
        idxbc = k * LocDims[1] + j;
        udata[idx] = udata[idx2] + dxa * BdryVals[0][1][idxbc] / EUnits;
      }
  }

  // Step 3: Enforce x1 and x2 boundary faces for 2D/3D domains.
  if (rank > 1) {
    Real dya = dx[1] * LenUnits / a;
    // x1 left boundary
    //   Dirichlet
    if (OnBdry[1][0] && (BdryType[1][0] == 1))
      for (k = 0; k < LocDims[2]; k++)
        for (j = 0; j < ugh[1][0]; j++)
          for (i = 0; i < LocDims[0]; i++) {
            idx = ((k + ugh[2][0]) * x1len + j) * x0len + i + ugh[0][0];
            idxbc = i * LocDims[2] + k;
            udata[idx] = BdryVals[1][0][idxbc] / EUnits;
          }
    //   Neumann
    if (OnBdry[1][0] && (BdryType[1][0] == 2)) {
      j = -1;
      j2 = j + 1;
      for (k = 0; k < LocDims[2]; k++)
        for (i = 0; i < LocDims[0]; i++) {
          idx = ((k + ugh[2][0]) * x1len + j + ugh[1][0]) * x0len + i + ugh[0][0];
          idx2 = ((k + ugh[2][0]) * x1len + j2 + ugh[1][0]) * x0len + i + ugh[0][0];
          idxbc = i * LocDims[2] + k;
          udata[idx] = udata[idx2] + dya * BdryVals[1][0][idxbc] / EUnits;
        }
    }

    // x1 right boundary
    //   Dirichlet
    if (OnBdry[1][1] && (BdryType[1][1] == 1))
      for (k = 0; k < LocDims[2]; k++)
        for (j = ArrDims[1] - ugh[1][1]; j < ArrDims[1]; j++)
          for (i = 0; i < LocDims[0]; i++) {
            idx = ((k + ugh[2][0]) * x1len + j) * x0len + i + ugh[0][0];
            idxbc = i * LocDims[2] + k;
            udata[idx] = BdryVals[1][1][idxbc] / EUnits;
          }
    //   Neumann
    if (OnBdry[1][1] && (BdryType[1][1] == 2)) {
      j = LocDims[1];
      j2 = j - 1;
      for (k = 0; k < LocDims[2]; k++)
        for (i = 0; i < LocDims[0]; i++) {
          idx = ((k + ugh[2][0]) * x1len + j + ugh[1][0]) * x0len + i + ugh[0][0];
          idx2 = ((k + ugh[2][0]) * x1len + j2 + ugh[1][0]) * x0len + i + ugh[0][0];
          idxbc = i * LocDims[2] + k;
          udata[idx] = udata[idx2] + dya * BdryVals[1][1][idxbc] / EUnits;
        }
    }
  }  // end if rank > 1

  if (rank > 2) {
    Real dza = dx[2] * LenUnits / a;
    // x2 left boundary
    //   Dirichlet
    if (OnBdry[2][0] && (BdryType[2][0] == 1))
      for (k = 0; k < ugh[2][0]; k++)
        for (j = 0; j < LocDims[1]; j++)
          for (i = 0; i < LocDims[0]; i++) {
            idx = (k * x1len + j + ugh[1][0]) * x0len + i + ugh[0][0];
            idxbc = j * LocDims[0] + i;
            udata[idx] = BdryVals[2][0][idxbc] / EUnits;
          }
    //   Neumann
    if (OnBdry[2][0] && (BdryType[2][0] == 2)) {
      k = -1;
      k2 = k + 1;
      for (j = 0; j < LocDims[1]; j++)
        for (i = 0; i < LocDims[0]; i++) {
          idx = ((k + ugh[2][0]) * x1len + j + ugh[1][0]) * x0len + i + ugh[0][0];
          idx2 = ((k2 + ugh[2][0]) * x1len + j + ugh[1][0]) * x0len + i + ugh[0][0];
          idxbc = j * LocDims[0] + i;
          udata[idx] = udata[idx2] + dza * BdryVals[2][0][idxbc] / EUnits;
        }
    }

    // x2 right boundary
    //   Dirichlet
    if (OnBdry[2][1] && (BdryType[2][1] == 1))
      for (k = ArrDims[2] - ugh[2][1]; k < ArrDims[2]; k++)
        for (j = 0; j < LocDims[1]; j++)
          for (i = 0; i < LocDims[0]; i++) {
            idx = (k * x1len + j + ugh[1][0]) * x0len + i + ugh[0][0];
            idxbc = j * LocDims[0] + i;
            udata[idx] = BdryVals[2][1][idxbc] / EUnits;
          }
    //   Neumann
    if (OnBdry[2][1] && (BdryType[2][1] == 2)) {
      k = LocDims[2];
      k2 = k - 1;
      for (j = 0; j < LocDims[1]; j++)
        for (i = 0; i < LocDims[0]; i++) {
          idx = ((k + ugh[2][0]) * x1len + j + ugh[1][0]) * x0len + i + ugh[0][0];
          idx2 = ((k2 + ugh[2][0]) * x1len + j + ugh[1][0]) * x0len + i + ugh[0][0];
          idxbc = j * LocDims[0] + i;
          udata[idx] = udata[idx2] + dza * BdryVals[2][1][idxbc] / EUnits;
        }
    }
  }  // end if rank > 2

  return SUCCESS;
}
#endif
