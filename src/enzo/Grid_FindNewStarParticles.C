/***********************************************************************
/
/  CREATES STAR PARTICLES FROM EXISTING PARTICLES
/
/  written by: John Wise
/  date:       March, 2009
/  modified1:
/
/  NOTES:  negative types mark particles that have just been before 
/          and not been converted into a star particle.
/
************************************************************************/
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Star.h"

void InsertStarAfter(Star *&Node, Star *&NewNode);

Eint grid::FindNewStarParticles(Eint level) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  if (NumberOfParticles == 0)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);

  Eint i;
  Star *NewStar, *cstar;
  bool exists;

  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
  if (inner_nt > 1 && NumberOfParticles >= 8192) {
    Eint has_candidate = 0;
    const bool rad_fb = (StarParticleRadiativeFeedback == TRUE);
#ifdef _OPENMP
#pragma omp parallel for reduction(| : has_candidate) schedule(static)
#endif
    for (Eint pi = 0; pi < NumberOfParticles; pi++) {
      const Eint pt = ParticleType[pi];
      if (pt == -PARTICLE_TYPE_SINGLE_STAR || pt == -PARTICLE_TYPE_BLACK_HOLE ||
          pt == -PARTICLE_TYPE_CLUSTER || pt == -PARTICLE_TYPE_COLOR_STAR ||
          pt == -PARTICLE_TYPE_SIMPLE_SOURCE || enzo::abs(pt) == PARTICLE_TYPE_MBH ||
          (rad_fb && pt == PARTICLE_TYPE_STAR)) {
        has_candidate = 1;
      }
    }
    if (!has_candidate)
      return SUCCESS;
  }

  for (i = 0; i < NumberOfParticles; i++)
    if (ParticleType[i] == -PARTICLE_TYPE_SINGLE_STAR ||
        ParticleType[i] == -PARTICLE_TYPE_BLACK_HOLE || ParticleType[i] == -PARTICLE_TYPE_CLUSTER ||
        ParticleType[i] == -PARTICLE_TYPE_COLOR_STAR ||
        ParticleType[i] == -PARTICLE_TYPE_SIMPLE_SOURCE ||
        enzo::abs(ParticleType[i]) == PARTICLE_TYPE_MBH ||
        (StarParticleRadiativeFeedback == TRUE && ParticleType[i] == PARTICLE_TYPE_STAR)) {
      // Check if it already exists (wasn't activated on the last
      // timestep, usually because of insufficient mass)
      exists = false;
      for (cstar = Stars; cstar; cstar = cstar->NextStar)
        if (cstar->Identifier == ParticleNumber[i]) {
          cstar->SetLevel(level);
          exists = true;
          break;
        }

      if (!exists) {
        NewStar = new Star(this, i, level);

        /* If using an IMF for Pop III stars, assign the mass after
	   merging new (massless) star particles to avoid unnecessary
	   calls to the IMF. */

        if (ParticleType[i] == -PARTICLE_TYPE_SINGLE_STAR) {
          if (PopIIIInitialMassFunction == FALSE) {
            if (ProblemType != 252) {
              NewStar->AssignFinalMass(PopIIIStarMass);
            }
          }
        }
        if (ParticleType[i] == -PARTICLE_TYPE_SIMPLE_SOURCE)
          NewStar->AssignFinalMass(PopIIIStarMass);
        InsertStarAfter(Stars, NewStar);
        NumberOfStars++;
      }
    }

  return SUCCESS;
}
