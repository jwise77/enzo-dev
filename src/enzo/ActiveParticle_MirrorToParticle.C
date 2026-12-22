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
  MassConversion = (Real)(dx * dx * dx * double(DensityUnits) / Msun);
  const Real new_mass = (Real)(this->Mass) / MassConversion;
  const Real attrs[3] = {this->BirthTime, this->DynamicalTime, this->Metallicity};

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
