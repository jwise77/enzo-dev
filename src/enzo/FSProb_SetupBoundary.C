/*****************************************************************************
 *                                                                           *
 * Copyright 2009 Daniel R. Reynolds                                         *
 *                                                                           *
 * This software is released under the terms of the "Enzo Public License"    *
 * in the accompanying LICENSE file.                                         *
 *                                                                           *
 *****************************************************************************/
/*
/  Free-streaming Radiation Implicit Problem Class
/  SetupBoundary Routine
/
/  written by: Daniel Reynolds
/  date:       March, 2009
/
************************************************************************/
#ifdef TRANSFER
#include "FSProb.h"

/* Allocates and populates BdryVals[Dim][Face] (code radiation units) on the host CPU from either
   a scalar (*BdryData when BdryConst != 0) or a column-major 2D face array (fast index: x1 for
   Dim=0, x2 for Dim=1, x0 for Dim=2). For Dirichlet BCs BdryData holds exterior ghost values; for
   Neumann/Mixed BCs it holds face flux/RHS values (Mixed coefficients are applied in
   EnforceBoundary). Returns SUCCESS or FAIL. */
int FSProb::SetupBoundary(int Dim, int Face, int BdryConst, Real *BdryData) {
  // local variables
  int size, facesize, index, i;

  // Error check
  if ((Dim < 0) || (Dim >= rank)) {
    enzo::print(stderr, "SetupBoundary: Dim {} out of bounds.\n", Dim);
    return FAIL;
  }
  if ((Face != 0) && (Face != 1)) {
    enzo::print(stderr, "SetupBoundary: Face {} != {{0,1}}.\n", Face);
    return FAIL;
  }

  // compute size of local mesh and relevant faces
  size = 1;
  for (i = 0; i < rank; i++)
    size *= LocDims[i];
  facesize = size / LocDims[Dim];

  // delete previous boundary values arrays
  if (BdryVals[Dim][Face] != NULL)
    delete[] BdryVals[Dim][Face];

  // initialize and set boundary conditions
  BdryVals[Dim][Face] = new Real[facesize];

  // set constant face conditions
  if (BdryConst) {
    for (index = 0; index < facesize; index++)
      BdryVals[Dim][Face][index] = *BdryData;
  }

  // set spatially-varying face conditions
  else {
    for (index = 0; index < facesize; index++)
      BdryVals[Dim][Face][index] = BdryData[index];
  }

  return SUCCESS;
}
#endif
