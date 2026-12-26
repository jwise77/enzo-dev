/***********************************************************************
/
/  REFLECTS CHANGES IN STAR PARTICLE IN NORMAL PARTICLE
/
/  written by: John Wise
/  date:       March, 2009
/  modified1:
/
************************************************************************/
#include <stdlib.h>
#include <stdio.h>
#include <assert.h>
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
#include "StarTypeDescriptors.h"
#include "phys_constants.h"
#include "particles/RankParticleStore.h"

/* Mirror updated Star attributes (pos, vel, Mass, type, BirthTime, LifeTime, Metallicity)
   back into the matching grid particle or RankParticleStore slice.
   Units: Mass [Msun] is divided by MassConversion (cell_volume_cgs * DensityUnits / Msun);
   NormalStar LifeTime is divided by ActiveStarLifetimeFactor (12) to store t_dyn.
   Residency: Tries store-backed update first; otherwise reads host kParticles read-only
   and upgrades to kReadWrite only if at least one field actually changed. */
void Star::MirrorToParticle(void) {
  if (CurrentGrid == NULL)
    return;

  int i, dim, place = -1;
  Real MassConversion;

  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
           CurrentGrid->Time);

  double dx = LengthUnits * CurrentGrid->CellWidth[0][0];
  MassConversion = (Real)(dx * dx * dx * double(DensityUnits) / SolarMass);
  const Real new_mass = (Real)(this->Mass) / MassConversion;
  const Real life_factor =
      enzo::star::ActiveStarLifetimeFactor(this->type, UseMagneticSupernovaFeedback != 0);
  const Real attr_life =
      (life_factor > static_cast<Real>(0)) ? (this->LifeTime / life_factor) : this->LifeTime;
  const Real attrs[3] = {static_cast<Real>(this->BirthTime), attr_life, this->Metallicity};

  if (CurrentGrid->IsStoreBackedParticleSlice()) {
    if (enzo::particles::RankParticleStore::instance().mirror_update_special(
            this->Identifier, CurrentGrid, this->pos, this->vel, new_mass, this->type, attrs)) {
      return;
    }
  }

  CurrentGrid->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);

  // Find where this star particle is stored in main arrays
  for (i = 0; i < CurrentGrid->NumberOfParticles; i++)
    if (CurrentGrid->ParticleNumber[i] == this->Identifier) {
      place = i;
      break;
    }

  if (place < 0) {
    enzo::print(
        "star::MTP: CurrentGrid->NumberOfParticles = {}, level = {}, place ={}, Mass = {:f}, "
        "GridID = {}\n",
        CurrentGrid->NumberOfParticles, level, place, Mass, GridID);
    enzo::print("star::MTP: LeftEdge // RightEdge = {:f} {:f} {:f} // {:f} {:f} {:f}\n",
                CurrentGrid->GridLeftEdge[0], CurrentGrid->GridLeftEdge[1],
                CurrentGrid->GridLeftEdge[2], CurrentGrid->GridRightEdge[0],
                CurrentGrid->GridRightEdge[1], CurrentGrid->GridRightEdge[2]);
    this->PrintInfo();
    ENZO_FAIL("Cannot find matching particle for this star.");
  }
  //assert(place >= 0);

  // Only dirty kParticles on host when at least one particle field actually changes.
  bool changed = (CurrentGrid->ParticleMass[place] != new_mass) ||
                 (CurrentGrid->ParticleType[place] != this->type) ||
                 (CurrentGrid->ParticleAttribute[0][place] != this->BirthTime) ||
                 (CurrentGrid->ParticleAttribute[1][place] != attr_life) ||
                 (CurrentGrid->ParticleAttribute[2][place] != this->Metallicity);
  if (!changed) {
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      if (CurrentGrid->ParticlePosition[dim][place] != this->pos[dim] ||
          CurrentGrid->ParticleVelocity[dim][place] != this->vel[dim]) {
        changed = true;
        break;
      }
    }
  }
  if (!changed) {
    return;
  }

  CurrentGrid->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);

  // Change all particle data in favor of updated Star particle
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    CurrentGrid->ParticlePosition[dim][place] = this->pos[dim];
    CurrentGrid->ParticleVelocity[dim][place] = this->vel[dim];
  }
  CurrentGrid->ParticleMass[place] = new_mass;
  CurrentGrid->ParticleType[place] = this->type;
  CurrentGrid->ParticleAttribute[0][place] = this->BirthTime;
  CurrentGrid->ParticleAttribute[1][place] = attr_life;
  CurrentGrid->ParticleAttribute[2][place] = this->Metallicity;

  return;
}
