/***********************************************************************
/
/  Gray Flux-Limited Diffusion Implicit Problem Class SetupBoundary
/  Routine
/
/  written by: Daniel Reynolds
/  date:       August, 2006
/  modified1:  Unified via EnzoFLDCommon.h
/
************************************************************************/
#ifdef TRANSFER
#include "gFLDProblem.h"
#include "EnzoFLDCommon.h"

Eint gFLDProblem::SetupBoundary(Eint Dim, Eint Face, Eint BdryConst, Real *BdryData) {
  return enzo::fld::SetupBoundaryFace(rank, LocDims, EBdryVals, Dim, Face, BdryConst, BdryData,
                                      "gFLDProblem_SetupBoundary");
}
#endif
