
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

Eint grid::DetermineActiveParticleTypes(char **ActiveParticleType) {
  if (MyProcessorNumber == ProcessorNumber && NumberOfParticles > 0) {
    this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
  }
  bool present = false;
  Eint numtypes = 0;

  for (Eint ptype = 0; ptype < MAX_ACTIVE_PARTICLE_TYPES; ptype++) {
    present = false;
    Eint count_this_type = 0;
    switch (ptype) {
      case PARTICLE_TYPE_SINGLE_STAR:
        for (Eint part = 0; part < NumberOfParticles; part++) {
          if (ParticleType == NULL || ParticleType[part] != ptype)
            continue;
          if (ParticleType[part] == ptype) {
            present = true;
            count_this_type++;
          }
        }
        if (present == true) {
          enzo::copy_str(ActiveParticleType[ptype], MAX_LINE_LENGTH, "PopIII");
          SetActiveParticleTypeCounts(ptype, count_this_type);
          numtypes++;
        }
        break;

      case PARTICLE_TYPE_CLUSTER:
        for (Eint part = 0; part < NumberOfParticles; part++) {
          if (ParticleType == NULL || ParticleType[part] != ptype)
            continue;
          if (ParticleType[part] == ptype) {
            present = true;
            count_this_type++;
          }
        }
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
