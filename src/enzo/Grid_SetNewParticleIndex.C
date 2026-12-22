/***********************************************************************
/
/  GRID CLASS (SEARCH FOR ALL STAR PARTICLES AND RETURN HOW MANY)
/
/  written by: Greg Bryan
/  date:       September, 2000
/  modified1:  JHK & JHW (2009)
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <iostream>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ActiveParticle.h"

namespace {
inline bool is_star_index_particle_type(int ptype) noexcept {
  const int abstype = enzo::abs(ptype);
  return abstype == PARTICLE_TYPE_STAR ||
         (abstype >= PARTICLE_TYPE_MUST_REFINE && abstype != PARTICLE_TYPE_MBH);
}
}  // namespace

void grid::CountUnindexedParticles(int &NewStarCount, int &NewOtherCount) {
  NewStarCount = 0;
  NewOtherCount = 0;
  if (MyProcessorNumber != ProcessorNumber || NumberOfParticles <= 0)
    return;
  this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
  for (int n = 0; n < NumberOfParticles; n++) {
    if (ParticleNumber[n] == INT_UNDEFINED) {
      if (is_star_index_particle_type(ParticleType[n]))
        NewStarCount++;
      else
        NewOtherCount++;
    }
  }
}

void grid::SetNewParticleIndex(int &NumberCount1, PINT &NumberCount2) {
  if (MyProcessorNumber != ProcessorNumber)
    return;
  HasNewParticlesForIndex = false;
  RecordedNumberOfParticles = NumberOfParticles;
  if (NumberOfParticles <= 0)
    return;
  this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
  for (int n = 0; n < NumberOfParticles; n++)
    if (ParticleNumber[n] == INT_UNDEFINED) {
      if (is_star_index_particle_type(ParticleType[n]))
        ParticleNumber[n] = NumberCount1++ + NumberCount2;
      else
        ParticleNumber[n] = NumberCount1 + NumberCount2++;
      //      printf("New star particle index = %" ISYM " (%" ISYM " %" ISYM ")\n",
      //	     ParticleNumber[n], NumberCount1, NumberCount2);
    }
  return;
}

#define NO_DEBUG

void grid::SetNewActiveParticleIndex(PINT &next_id) {
  int n;

  for (n = 0; n < NumberOfActiveParticles; n++)
    if (ActiveParticles[n]->Identifier == INT_UNDEFINED) {
      ActiveParticles[n]->Identifier = next_id++;
#ifdef DEBUG
      std::cout << "SNPI[" << MyProcessorNumber << "] " << "GridID: " << this->ID
                << " APID: " << ActiveParticles[n]->Identifier << std::endl;
#endif
    }

  return;
}
