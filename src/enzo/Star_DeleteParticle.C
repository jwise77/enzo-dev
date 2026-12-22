/***********************************************************************
/
/  REMOVE THE ASSOCIATED NORMAL PARTICLE
/
/  written by: John Wise
/  date:       March, 2009
/  modified1: shouldn't be used any more in general, instead try 
/             Star_DisableParticle
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif
#include <stdlib.h>
#include <stdio.h>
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
#include "phys_constants.h"
#include "particles/RankParticleStore.h"

int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);

int Star::DeleteParticle(LevelHierarchyEntry *LevelArray[]) {
  int i, NumberOfGrids, changedGrid = INT_UNDEFINED, found = FALSE;
  HierarchyEntry **Grids;

  NumberOfGrids = GenerateGridArray(LevelArray, this->level, &Grids);
  for (i = 0; i < NumberOfGrids; i++) {
    grid *gd = Grids[i]->GridData;
    found = gd->RemoveParticle(this->Identifier);
    if (found) {
      changedGrid = i;
      Real dens_u = 1.0, len_u = 1.0, temp_u = 1.0, time_u = 1.0, vel_u = 1.0;
      GetUnits(&dens_u, &len_u, &temp_u, &time_u, &vel_u, gd->ReturnTime());
      const double dx = static_cast<double>(len_u) * static_cast<double>(gd->GetCellWidthSafe(0));
      const double raw_conv = (dx > 0.0 && dens_u > Real(0))
                                  ? (dx * dx * dx * static_cast<double>(dens_u) / SolarMass)
                                  : 1.0;
      const double mass_conv = (raw_conv > 0.0) ? raw_conv : 1.0;
      enzo::particles::DeletedParticleRecordPOD rec{};
      rec.id = this->Identifier;
      rec.merged_into_id = this->ReturnMergedIntoID();
      for (int d = 0; d < 3; ++d) {
        rec.pos[d] = this->pos[d];
        rec.vel[d] = this->vel[d];
      }
      rec.birth_time = static_cast<Coord>(this->BirthTime);
      rec.death_time = gd->ReturnTime();
      rec.stellar_mass_msun = static_cast<Real>(this->Mass);
      rec.particle_mass = static_cast<Real>(this->Mass / mass_conv);
      rec.lifetime = this->LifeTime;
      rec.metallicity = this->Metallicity;
      rec.particle_type = static_cast<std::int32_t>(this->ReturnOriginalTypeForLedger());
      rec.death_level = static_cast<std::int32_t>(this->level);
      rec.death_cycle = static_cast<std::int32_t>(LevelCycleCount[0]);
      rec.reason = (this->ReturnDeletionReason() != 0)
                       ? this->ReturnDeletionReason()
                       : static_cast<std::uint8_t>(
                             enzo::particles::ParticleDeletionReason::kExplicitRemoval);
      enzo::particles::RankParticleStore::instance().record_deleted_particle(rec);
      break;
    }
  }  // ENDFOR grids

  /* Now clean up deleted particle on the local processor and adjust
     NumberOfParticles and live star/other particle counts across all ranks. */

#ifdef USE_MPI
  CommunicationAllReduceValues(&changedGrid, 1, MPI_MAX);
#endif

  if (changedGrid == INT_UNDEFINED) {
    if (debug)
      enzo::print(stdout, "RemoveParticles: WARNING -- particle {} not found...\n",
                  this->Identifier);
    delete[] Grids;
    return SUCCESS;
  }

  if (found)  // meaning that the grid is on this processor
    Grids[changedGrid]->GridData->CompactMarkedParticles();
  else
    Grids[changedGrid]->GridData->NumberOfParticles--;

  Grids[changedGrid]->GridData->NumberOfStars--;
  const int orig_type = this->ReturnOriginalTypeForLedger();
  if (enzo::particles::is_star_counter_particle_type(orig_type)) {
    NumberOfStarParticles--;
  } else {
    NumberOfOtherParticles--;
  }
  NumberOfDeletedParticles++;

  delete[] Grids;

  return SUCCESS;
}
