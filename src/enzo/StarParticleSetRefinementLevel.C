/***********************************************************************
/
/  SET MINIMUM REFINEMENT LEVEL FOR METALLICITY
/
/  written by: John Wise
/  date:       April, 2010
/  modified1:
/
/  PURPOSE: 
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Star.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "CommunicationUtilities.h"

double CalculateBlastWaveRadius(double Mass, double n0, double Time);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);

Eint StarParticleSetRefinementLevel(Star *AllStars) {
  if (PopIIISupernovaMustRefine == FALSE)
    return SUCCESS;

  // End metallicity refinement after 1% of the star's lifetime
  const Real EndRefineAtTime = 1.01;
  const Real AmbientDensity = 1.0;

  FLOAT GridTime;
  Eint RefinementLevel = -1;
  Real factor, Diameter, DesiredResolution;
  Real LengthUnits, TimeUnits, TemperatureUnits, VelocityUnits, DensityUnits;
  Star *cstar;

  for (cstar = AllStars; cstar; cstar = cstar->NextStar) {
    // CurrentGrid is NULL if the grid is not on this processor.
    if (cstar->ReturnCurrentGrid() == NULL)
      continue;

    // Find Pop III stars that have just gone supernova (lifetime,
    // mass range, near-zero mass)

    if (cstar->ReturnType() == PopIII) {
      GridTime = cstar->ReturnCurrentGrid()->ReturnTime();
      factor = (GridTime - cstar->ReturnBirthtime()) / cstar->ReturnLifetime();
      if (factor > 1 && factor < EndRefineAtTime && cstar->ReturnMass() <= 1e-9) {
        GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                 GridTime);

        Diameter = 2.0 * Real(CalculateBlastWaveRadius(cstar->ReturnFinalMass(), AmbientDensity,
                                                       (factor - 1) * TimeUnits) /
                              double(LengthUnits));

        // Given how many cells we want to resolve the diameter,
        // calculate the refinement level
        DesiredResolution = Diameter / PopIIISupernovaMustRefineResolution;

        RefinementLevel = enzo::nint(ceil(logf(TopGridDx[0] / DesiredResolution) / logf(RefineBy)));

        enzo::print("Diameter = {:g}, factor = {:f}, Need_dx = {:g} (lvl {}), MustRefineTo = {}\n",
                    Diameter, factor, DesiredResolution, cstar->ReturnLevel(), RefinementLevel);
        RefinementLevel = enzo::min(enzo::max(RefinementLevel, 0), RefinementLevel);

      }  // ENDIF recent SN
    }  // ENDIF PopIII star

  }  // ENDFOR stars

  MetallicityRefinementMinLevel = CommunicationMaxValue(RefinementLevel);

  return SUCCESS;
}
