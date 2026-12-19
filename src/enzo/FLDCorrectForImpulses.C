/***********************************************************************
/
/  ADD 1/R^2 RADIATION FIELD FOR SOURCES CREATED SINCE THE LAST FS 
/  SOLVER CALL
/
/  written by: John Wise
/  date:       July, 2009
/  modified1:
/
/ PURPOSE: 
/          
/
************************************************************************/
#include "preincludes.h"

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "CommunicationUtilities.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "RadiationSource.h"
#include "Star.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "StarParticleData.h"
#include "ImplicitProblemABC.h"

Eint FLDCorrectForImpulses(Eint field, LevelHierarchyEntry *LevelArray[], Eint level,
                           Star *AllStars, FLOAT FLDTime, Real dtFLD) {
  RadiationSourceEntry *RS = NULL;
  Star *cstar = NULL;

  Eint nbins;
  FLOAT BirthTime, *Position;
  double Luminosity, LConv, LL[MAX_ENERGY_BINS], sigma;
  Real TimeFraction, Lifetime, energies[MAX_ENERGY_BINS];
  LevelHierarchyEntry *Temp;

  switch (field) {
    case kdissH2I:
      sigma = 3.71e-18;
      break;
    default:
      if (debug)
        enzo::print(stderr, "radiation field = {}\n", field);
      ENZO_FAIL("Free-streaming radiation field not recognized.");
      break;
  }

  /* Loop over stars or sources, looking for ones that were created
     after the last FLD call */

  if (ProblemType == 50)
    RS = GlobalRadiationSources->NextSource;
  else
    cstar = AllStars;

  /* If using cosmology, get units. */

  Real TemperatureUnits, DensityUnits, LengthUnits, VelocityUnits, TimeUnits;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, PhotonTime);

  // Convert from #/s to RT units
  LConv = (double)TimeUnits / pow(LengthUnits, 3);

  if (dtFLD <= Real(0.0)) {
    return SUCCESS;
  }

  while ((ProblemType == 50) ? (RS != NULL) : (cstar != NULL)) {
    if (ProblemType == 50) {
      RadiationSourceEntry *cur_rs = RS;
      RS = RS->NextSource;
      // Check if this source was created since the last FLD timestep.
      // Only add its flux once!
      if (cur_rs->AddedEmissivity || cur_rs->CreationTime < FLDTime - dtFLD)
        continue;
      BirthTime = cur_rs->CreationTime;
      Position = cur_rs->Position;
      Luminosity = cur_rs->Luminosity * cur_rs->SED[3] / LConv;
      TimeFraction = (enzo::min(cur_rs->CreationTime + cur_rs->LifeTime, FLDTime) -
                      enzo::max(cur_rs->CreationTime, FLDTime - dtFLD)) /
                     dtFLD;
      cur_rs->AddedEmissivity = true;
    } else {
      Star *cur_star = cstar;
      cstar = cstar->NextStar;
      BirthTime = cur_star->ReturnBirthTime();
      if (cur_star->ReturnEmissivityFlag() || BirthTime < FLDTime - dtFLD)
        continue;
      Lifetime = cur_star->ReturnLifetime();
      Position = cur_star->ReturnPosition();
      cur_star->ComputePhotonRates(TimeUnits, nbins, energies, LL);
      Luminosity = LL[3];
      TimeFraction =
          (enzo::min(BirthTime + Lifetime, FLDTime) - enzo::max(BirthTime, FLDTime - dtFLD)) /
          dtFLD;
      cur_star->AddEmissivityFlag();
    }

    Luminosity *= TimeFraction;
    for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
      for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel)
        Temp->GridData->AddRadiationImpulse(field, Luminosity, sigma, BirthTime, Position);
  }  // ENDWHILE sources/stars

  return SUCCESS;
}
