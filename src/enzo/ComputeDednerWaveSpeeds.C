/***********************************************************************
/
/  COMPUTE DEDNER WAVE SPEEDS
/
/  written by: Tom Abel
/  date:       October 2009
/
/  =======================================================================
/  This routine computes the wave speeds used for the Dedner formalism.
/
/       Reference: e.g.  Matsumoto, PASJ, 2007, 59, 905
/
/  Output: C_h and C_p global variables defined in global_data.h
/
************************************************************************/

#include <stdio.h>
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
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "rk/RkTypes.h"

// Compute Dedner GLM-MHD hyperbolic cleaning speed C_h and parabolic damping
// rate C_p (Matsumoto 2007, PASJ 59, 905) in code velocity units for
// HydroMethod == MHD_RK. Uses finest cell width h_min at
// MaximumRefinementLevel and top-grid timestep dt0 (code units), or
// IsothermalSoundSpeed for isothermal EOSType 3/4/5, writing globals C_h, C_p.
int ComputeDednerWaveSpeeds(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level,
                            FLOAT dt0) {
  /* Count the number of grids on this level. */

  if (HydroMethod != MHD_RK)
    return SUCCESS;

  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, 1.0);

  int lmax;
  LevelHierarchyEntry *Temp;
  // Determine current maximum level
  for (lmax = MAX_DEPTH_OF_HIERARCHY - 1; lmax >= 0; lmax--) {
    Temp = LevelArray[lmax];
    if (Temp != NULL)
      break;
  }

  //      lmax = 0; // <- Pengs version had lmax = 6

  // using this for a cosmology run ...
  lmax = MaximumRefinementLevel;
  FLOAT dx0, dy0, dz0, h_min;

  dx0 = (DomainRightEdge[0] - DomainLeftEdge[0]) / MetaData->TopGridDims[0];
  dy0 = (MetaData->TopGridRank > 1)
            ? (DomainRightEdge[1] - DomainLeftEdge[1]) / MetaData->TopGridDims[1]
            : 1e8;
  dz0 = (MetaData->TopGridRank > 2)
            ? (DomainRightEdge[2] - DomainLeftEdge[2]) / MetaData->TopGridDims[2]
            : 1e8;
  h_min = enzo::min(dx0, dy0, dz0);
  h_min /= pow(RefineBy, lmax);
  const Real eff_cfl =
      enzo::rk::effective_rk_cfl(MetaData->CourantSafetyNumber, true, TimeStepping);
  C_h = 0.3 * eff_cfl * (h_min / dt0);
  //  C_h = min( C_h, 1e6/VelocityUnits); // never faster than __ cm/s (for very small dt0 a problems)
  if (EOSType == 3)  // for isothermal runs just use the constant sound speed
    C_h = IsothermalSoundSpeed;
  if (EOSType == 4 || EOSType == 5)  // for isothermal runs just use the constant sound speed
    C_h = IsothermalSoundSpeed;

  C_p = sqrt(0.18 * DivBDampingLength * C_h);

  return SUCCESS;
}
