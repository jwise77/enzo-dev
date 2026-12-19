/***********************************************************************
/
/  GRID: RETURN PARTICLE INFORMATIONS
/
/  written by: Peng Wang
/  date:       January, 2009
/  modified1:
/
/  PURPOSE: return particle informations in structure array
/
************************************************************************/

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

Eint grid::ReturnParticleEntry(ParticleEntry *List) {
  if (NumberOfParticles > 0) {
    this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
  }
  for (Eint i = 0; i < NumberOfParticles; i++) {
    List->Number = ParticleNumber[i];
    List->Type = ParticleType[i];
    List->Mass = ParticleMass[i] * pow(CellWidth[0][0], 3);
    for (Eint dim = 0; dim < GridRank; dim++) {
      List->Position[dim] = ParticlePosition[dim][i];
      List->Velocity[dim] = ParticleVelocity[dim][i];
    }
    for (Eint n = 0; n < NumberOfParticleAttributes; n++)
      List->Attribute[n] = ParticleAttribute[n][i];
    List++;
  }

  return NumberOfParticles;
}

void grid::RemoveMergedParticles(ParticleEntry *List, const Eint &Size, Eint *Flag) {
  if (NumberOfParticles > 0) {
    this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
  }
  for (Eint i = 0; i < NumberOfParticles; i++) {
    /* for every particle, check the global list whether it will be merged */

    Eint id = ParticleNumber[i];
    for (Eint j = 0; j < Size; j++) {
      if (id == List[j].Number) {
        if (Flag[j] >= 0) {
          if (ParticleType[i] == PARTICLE_TYPE_MUST_REFINE)
            ParticleMass[i] = FLOAT_UNDEFINED;
          else
            ParticleMass[i] = tiny_number;
          ParticleType[i] = PARTICLE_TYPE_DARK_MATTER;
        }
      }
    }
  }
}
