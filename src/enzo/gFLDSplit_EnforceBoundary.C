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
/  Gray Flux-Limited Diffusion Split Implicit Problem Class 
/  EnforceBoundary routine
/
/  written by: Daniel Reynolds
/  date:       July 2009
/  modified1:  
/
/  PURPOSE: Enforces boundary conditions on a FLD problem vector.
/
/           Note: Neumann values are enforced on the first 
/                 layer of ghost zones using a first-order central 
/                 difference approximation to the first (outward-normal) 
/                 derivative.
/           Note: Since the internal radiation variables are comoving 
/                 and normalized, we renormalize the boundary conditions 
/                 as they are enforced to match the internal units.
/
************************************************************************/
#ifdef TRANSFER
#include "gFLDSplit.h"

// Purpose & pipeline role:
//   Enforces external domain boundary conditions on radiation energy component 0 of the
//   host-resident EnzoVector u prior to or following split FLD linear solves.
//
// Governing discretization & units:
//   Dirichlet faces (BdryType == 1) overwrite all ghost layers with BdryVals / ErUnits.
//   Neumann faces (BdryType == 2) populate the first adjacent ghost layer via a first-order
//   outward-normal difference u_ghost = u_int + da * BdryVals / ErUnits, where
//   da = dx[d] * LenUnits matches the physical CGS units of BdryVals while u stores
//   radiation energy scaled by ErUnits. Boundary arrays use cyclic face packing:
//   x0: k*LocDims[1] + j, x1: i*LocDims[2] + k, x2: j*LocDims[0] + i.
//
// Algorithm steps (matching inline Step markers):
//   Step 1: Validate u dimensions against LocDims and 2 + Nchem, and cache padded strides.
//   Step 2: Apply Dirichlet/Neumann BCs on x0 left/right external faces (OnBdry[0][0..1]).
//   Step 3: For rank > 1, apply Dirichlet/Neumann BCs on x1 external faces (OnBdry[1][0..1]).
//   Step 4: For rank > 2, apply Dirichlet/Neumann BCs on x2 external faces (OnBdry[2][0..1]).
//
// Residency & invariants:
//   Host-only rank-local writes with no MPI calls; internal/periodic faces are skipped via
//   OnBdry[d][f] and must be exchanged separately via EnzoVector::exchange*. Only component 0
//   (radiation energy) is modified; gas energy correction and chemistry remain unchanged.
int gFLDSplit::EnforceBoundary(EnzoVector *u) {
  //   if (debug)
  //     printf("Entering gFLDSplit::EnforceBoundary routine\n");

  // Step 1: validate u dims against LocDims/BC dims and compute padded array strides.
  int i, i2, j, j2, k, k2, idx, idx2, idxbc;
  int udims[4], ugh[3][2];
  u->size(&udims[0], &udims[1], &udims[2], &udims[3], &ugh[0][0], &ugh[0][1], &ugh[1][0],
          &ugh[1][1], &ugh[2][0], &ugh[2][1]);
  if (udims[0] != LocDims[0])
    ENZO_FAIL(" EnforceBC: mismatched x0 dims");
  if (udims[1] != LocDims[1])
    ENZO_FAIL(" EnforceBC: mismatched x1 dims");
  if (udims[2] != LocDims[2])
    ENZO_FAIL(" EnforceBC: mismatched x2 dims");
  if (udims[3] != (2 + Nchem))
    ENZO_FAIL(" EnforceBC: mismatched nspecies dims");

  // set some shortcuts for the EnzoVector dimensions, scaling
  int x0len = udims[0] + ugh[0][0] + ugh[0][1];
  int x1len = udims[1] + ugh[1][0] + ugh[1][1];

  Real *udata = u->GetData(0);
  Real dxa = dx[0] * LenUnits;
  // Step 2: enforce x0 left/right external boundary faces (starting with x0 left Dirichlet).
  if (OnBdry[0][0] && (BdryType[0][0] == 1)) {
    for (k = 0; k < LocDims[2]; k++)
      for (j = 0; j < LocDims[1]; j++)
        for (i = 0; i < ugh[0][0]; i++) {
          idxbc = k * LocDims[1] + j;
          idx = ((k + ugh[2][0]) * x1len + j + ugh[1][0]) * x0len + i;
          udata[idx] = BdryVals[0][0][idxbc] / ErUnits;
        }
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
        udata[idx] = udata[idx2] + dxa * BdryVals[0][0][idxbc] / ErUnits;
      }
  }

  // x0 right boundary
  //   Dirichlet
  if (OnBdry[0][1] && (BdryType[0][1] == 1)) {
    for (k = 0; k < LocDims[2]; k++)
      for (j = 0; j < LocDims[1]; j++)
        for (i = ArrDims[0] - ugh[0][1]; i < ArrDims[0]; i++) {
          idxbc = k * LocDims[1] + j;
          idx = ((k + ugh[2][0]) * x1len + j + ugh[1][0]) * x0len + i;
          udata[idx] = BdryVals[0][1][idxbc] / ErUnits;
        }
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
        udata[idx] = udata[idx2] + dxa * BdryVals[0][1][idxbc] / ErUnits;
      }
  }

  // Step 3: enforce x1 left/right external boundary faces when rank > 1.
  if (rank > 1) {
    Real dya = dx[1] * LenUnits;
    // x1 left boundary
    //   Dirichlet
    if (OnBdry[1][0] && (BdryType[1][0] == 1)) {
      for (k = 0; k < LocDims[2]; k++)
        for (j = 0; j < ugh[1][0]; j++)
          for (i = 0; i < LocDims[0]; i++) {
            idx = ((k + ugh[2][0]) * x1len + j) * x0len + i + ugh[0][0];
            idxbc = i * LocDims[2] + k;
            udata[idx] = BdryVals[1][0][idxbc] / ErUnits;
          }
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
          udata[idx] = udata[idx2] + dya * BdryVals[1][0][idxbc] / ErUnits;
        }
    }

    // x1 right boundary
    //   Dirichlet
    if (OnBdry[1][1] && (BdryType[1][1] == 1)) {
      for (k = 0; k < LocDims[2]; k++)
        for (j = ArrDims[1] - ugh[1][1]; j < ArrDims[1]; j++)
          for (i = 0; i < LocDims[0]; i++) {
            idx = ((k + ugh[2][0]) * x1len + j) * x0len + i + ugh[0][0];
            idxbc = i * LocDims[2] + k;
            udata[idx] = BdryVals[1][1][idxbc] / ErUnits;
          }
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
          udata[idx] = udata[idx2] + dya * BdryVals[1][1][idxbc] / ErUnits;
        }
    }
  }  // end if rank > 1

  // Step 4: enforce x2 left/right external boundary faces when rank > 2.
  if (rank > 2) {
    Real dza = dx[2] * LenUnits;
    // x2 left boundary
    //   Dirichlet
    if (OnBdry[2][0] && (BdryType[2][0] == 1)) {
      for (k = 0; k < ugh[2][0]; k++)
        for (j = 0; j < LocDims[1]; j++)
          for (i = 0; i < LocDims[0]; i++) {
            idx = (k * x1len + j + ugh[1][0]) * x0len + i + ugh[0][0];
            idxbc = j * LocDims[0] + i;
            udata[idx] = BdryVals[2][0][idxbc] / ErUnits;
          }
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
          udata[idx] = udata[idx2] + dza * BdryVals[2][0][idxbc] / ErUnits;
        }
    }

    // x2 right boundary
    //   Dirichlet
    if (OnBdry[2][1] && (BdryType[2][1] == 1)) {
      for (k = ArrDims[2] - ugh[2][1]; k < ArrDims[2]; k++)
        for (j = 0; j < LocDims[1]; j++)
          for (i = 0; i < LocDims[0]; i++) {
            idx = (k * x1len + j + ugh[1][0]) * x0len + i + ugh[0][0];
            idxbc = j * LocDims[0] + i;
            udata[idx] = BdryVals[2][1][idxbc] / ErUnits;
          }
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
          udata[idx] = udata[idx2] + dza * BdryVals[2][1][idxbc] / ErUnits;
        }
    }
  }  // end if rank > 2

  //   if (debug)
  //     printf("Exiting gFLDSplit::EnforceBoundary routine\n");

  // return success
  return SUCCESS;
}
#endif
