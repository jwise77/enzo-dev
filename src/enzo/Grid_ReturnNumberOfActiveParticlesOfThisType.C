/***********************************************************************
/
/  ACTIVE PARTICLE HELPER ROUTINE:
/   Return Number of Active Particles with ID = ActiveParticleIDToFind
/
/  written by: Nathan Goldbaum
/  date:       March 2012
/
*************************************************************************/

#ifdef USE_MPI
#endif /* USE_MPI */

#include "preincludes.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ActiveParticle.h"
#include "SortCompareFunctions.h"

/*
 * Counts active particles on this grid whose enabled type ID matches
 * ActiveParticleIDToFind. Host-only scan of ActiveParticles; returns 0 on
 * non-owning MPI ranks.
 */
int grid::ReturnNumberOfActiveParticlesOfThisType(int ActiveParticleIDToFind) {
  // Return if this does not concern us
  if (MyProcessorNumber != ProcessorNumber)
    return 0;

  int NumberOfActiveParticlesOfThisType = 0;
  for (int j = 0; j < NumberOfActiveParticles; j++) {
    int apid = this->ActiveParticles[j]->GetEnabledParticleID();
    if (apid == ActiveParticleIDToFind) {
      NumberOfActiveParticlesOfThisType++;
    }
  }
  return NumberOfActiveParticlesOfThisType;
}
