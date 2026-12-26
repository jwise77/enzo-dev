/*****************************************************************************
 *                                                                           *
 * Copyright 2009 John H. Wise                                               *
 *                                                                           *
 * This software is released under the terms of the "Enzo Public License"    *
 * in the accompanying LICENSE file.                                         *
 *                                                                           *
 *****************************************************************************/
/***********************************************************************
/
/  Free-streaming Radiation Implicit Problem Class
/  Compute spatially-dependent opacity for Lyman-Werner radiation
/
/  written by: John Wise
/  date:       September, 2009
/  modified:
/
************************************************************************/
#ifdef TRANSFER
#include "FSProb.h"
#include "phys_constants.h"

/*
 * Computes the spatially dependent Lyman-Werner (11.2-13.6 eV) H2 self-shielding
 * absorption coefficient `kappa = H2Density * (DenUnits / mh) * sigmaH2I_LW` [cm^-1]
 * across the local subdomain (`ArrDims`), returning immediately if `kappa_h2on == 0`.
 * Input `H2Density` is in code mass density units; rank-local CPU routine.
 */
int FSProb::ComputeOpacityLW(Real *H2Density) {
  const double factor = sigmaH2I_LW * (static_cast<double>(DenUnits) / mh);

  int i, dim, size;

  if (kappa_h2on == 0)
    return SUCCESS;

  for (dim = 0, size = 1; dim < rank; dim++)
    size *= ArrDims[dim];

  Real *opacity = kappa->GetData(0);
  for (i = 0; i < size; i++)
    opacity[i] = H2Density[i] * factor;

  return SUCCESS;
}
#endif  // TRANSFER
