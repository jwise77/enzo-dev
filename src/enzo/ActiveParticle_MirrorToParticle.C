/***********************************************************************
/
/  REFLECTS CHANGES IN STAR PARTICLE IN NORMAL PARTICLE
/
/  written by: John Wise
/  date:       March, 2009
/  modified1:  November, 2011 (JHW) -- porting to active particles
/
************************************************************************/
#include "preincludes.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "EnzoPhysConstants.h"
#include "ActiveParticle.h"
#include "particles/RankParticleStore.h"

// Mirrors this active particle's updated state (pos, vel, Mass, type, BirthTime,
// DynamicalTime, Metallicity) back into the matching ParticleNumber entry on CurrentGrid.
// No-op when CurrentGrid is NULL.
//
// Units: Mass is stored in solar masses here and converted to code density via
// MassConversion = (LengthUnits * CellWidth)^3 * DensityUnits / SolarMass at
// CurrentGrid->Time; pos and vel are copied directly in code units.
//
// Residency & fast path: tries RankParticleStore::mirror_update_special first for
// store-backed particle slices, falling back to RequireOnHost (kParticles, kReadWrite)
// and a linear scan of CurrentGrid->ParticleNumber (calling ENZO_FAIL if missing).
void ActiveParticleType::MirrorToParticle(void) {
  if (CurrentGrid == NULL)
    return;

  const double Msun = enzo::phys::SolarMass;
  int i, dim, place = -1;
  Real MassConversion;

  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
           CurrentGrid->Time);

  double dx = LengthUnits * CurrentGrid->CellWidth[0][0];
  // Convert solar-mass active particle mass to grid code density at CurrentGrid->Time.
  MassConversion = (Real)(dx * dx * dx * double(DensityUnits) / Msun);
  const Real new_mass = (Real)(this->Mass) / MassConversion;
  const Real attrs[3] = {this->BirthTime, this->DynamicalTime, this->Metallicity};

  // Fast path: update store-backed particle slice without host materialization.
  if (CurrentGrid->IsStoreBackedParticleSlice()) {
    if (enzo::particles::RankParticleStore::instance().mirror_update_special(
            this->Identifier, CurrentGrid, this->pos, this->vel, new_mass, this->type, attrs)) {
      return;
    }
  }

  CurrentGrid->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);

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

  // Change all particle data in favor of updated Star particle
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    CurrentGrid->ParticlePosition[dim][place] = this->pos[dim];
    CurrentGrid->ParticleVelocity[dim][place] = this->vel[dim];
  }
  CurrentGrid->ParticleMass[place] = (Real)(this->Mass) / MassConversion;
  CurrentGrid->ParticleType[place] = this->type;
  CurrentGrid->ParticleAttribute[0][place] = this->BirthTime;
  CurrentGrid->ParticleAttribute[1][place] = this->DynamicalTime;
  CurrentGrid->ParticleAttribute[2][place] = this->Metallicity;

  return;
}
