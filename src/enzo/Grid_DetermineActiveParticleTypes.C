
/***********************************************************************
/
/  Determine the types of active particles we need to create to 
/  replace the star objects. 
/
/  written by: John Regan
/  date:       May, 2018
/  modified1:  
/
/  PURPOSE:
/
************************************************************************/
#include "preincludes.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "fortran.def"
#include "CosmologyParameters.h"
#include "ActiveParticle.h"

/*
 * Scan particles on this grid for legacy star types (PARTICLE_TYPE_SINGLE_STAR and
 * PARTICLE_TYPE_CLUSTER), record per-type counts via SetActiveParticleTypeCounts,
 * populate ActiveParticleType[ptype] with the corresponding active particle name
 * ("PopIII" or "CenOstriker"), and return the number of distinct active types found.
 * Requires host residency of kParticles when particles exist on the owning rank.
 */
int grid::DetermineActiveParticleTypes(char **ActiveParticleType) {
  if (MyProcessorNumber == ProcessorNumber && NumberOfParticles > 0) {
    this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
  }
  bool present = false;
  int numtypes = 0;

  // Check each supported legacy star type across all particles on the grid.
  for (int ptype = 0; ptype < MAX_ACTIVE_PARTICLE_TYPES; ptype++) {
    present = false;
    int count_this_type = 0;
    switch (ptype) {
      case PARTICLE_TYPE_SINGLE_STAR:
        for (int part = 0; part < NumberOfParticles; part++) {
          if (ParticleType == NULL || ParticleType[part] != ptype)
            continue;
          if (ParticleType[part] == ptype) {
            present = true;
            count_this_type++;
          }
        }
        // Map single stars to PopIII active particles and store the grid count.
        if (present == true) {
          enzo::copy_str(ActiveParticleType[ptype], MAX_LINE_LENGTH, "PopIII");
          SetActiveParticleTypeCounts(ptype, count_this_type);
          numtypes++;
        }
        break;

      case PARTICLE_TYPE_CLUSTER:
        for (int part = 0; part < NumberOfParticles; part++) {
          if (ParticleType == NULL || ParticleType[part] != ptype)
            continue;
          if (ParticleType[part] == ptype) {
            present = true;
            count_this_type++;
          }
        }
        // Map cluster particles to CenOstriker active particles and store the count.
        if (present == true) {
          enzo::copy_str(ActiveParticleType[ptype], MAX_LINE_LENGTH, "CenOstriker");
          SetActiveParticleTypeCounts(ptype, count_this_type);
          numtypes++;
        }
        break;
    }
  }

  return numtypes;
}
