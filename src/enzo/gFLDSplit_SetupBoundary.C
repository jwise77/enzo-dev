/***********************************************************************
/
/  Gray Flux-Limited Diffusion Split Implicit Problem Class
/  SetupBoundary routine
/
/  written by: Daniel Reynolds
/  date:       July 2009
/  modified1:  Unified via EnzoFLDCommon.h
/
************************************************************************/
#ifdef TRANSFER
#include "gFLDSplit.h"
#include "EnzoFLDCommon.h"

int gFLDSplit::SetupBoundary(int Dim, int Face, int BdryConst, Real *BdryData) {
  return enzo::fld::SetupBoundaryFace(rank, LocDims, BdryVals, Dim, Face, BdryConst, BdryData,
                                      "gFLDSplit_SetupBoundary");
}
#endif
