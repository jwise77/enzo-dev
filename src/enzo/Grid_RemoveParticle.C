/***********************************************************************
/
/  REMOVE A PARTICLE BY ITS POSITION AND TYPE
/
/  written by: John Wise
/  date:       June, 2006
/  modified1:
/
/  RETURNS: 0 = not found; 1 = removed
/
************************************************************************/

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
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "particles/RankParticleStore.h"

int grid::RemoveParticle(PINT ID, bool disable) {
  int i, found = FALSE;

  if (MyProcessorNumber != ProcessorNumber)
    return found;

  if (this->IsStoreBackedParticleSlice()) {
    auto &store = enzo::particles::RankParticleStore::instance();
    const int slice_begin = this->GetParticleSliceBegin();
    const int slice_end = slice_begin + NumberOfParticles;
    int global_slot = store.find_special_slot(ID);
    if (global_slot >= slice_begin && global_slot < slice_end) {
      this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
      const int local_i = global_slot - slice_begin;
      if (disable) {
        ParticleType[local_i] = PARTICLE_TYPE_DARK_MATTER;
        ParticleMass[local_i] = tiny_number;
        store.unregister_special_id(ID);
      } else {
        store.mark_deleted_slot(global_slot, nullptr, false);
      }
      return TRUE;
    }
  }

  if (NumberOfParticles > 0)
    this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);

  for (i = 0; i < NumberOfParticles; i++)
    if (ParticleNumber[i] == ID) {
      if (disable) {
        ParticleType[i] = PARTICLE_TYPE_DARK_MATTER;
        ParticleMass[i] = tiny_number;
        if (this->IsStoreBackedParticleSlice()) {
          enzo::particles::RankParticleStore::instance().unregister_special_id(ID);
        }
      } else if (this->IsStoreBackedParticleSlice()) {
        enzo::particles::RankParticleStore::instance().mark_deleted_slot(
            this->GetParticleSliceBegin() + i, nullptr, false);
      } else {
        ParticleMass[i] = FLOAT_UNDEFINED;
      }
      found = TRUE;
      break;
    }

  return found;
}
