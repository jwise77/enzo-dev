/***********************************************************************
/
/  WRITES A STAR PARTICLE DATA
/
/  written by: Greg Bryan
/  date:       March, 1997
/  modified1: Ji-hoon Kim - added additional outputs
/             November, 2009
/  modified2: Michael Kuhlen - moved Ji-hoon's additional output to
/                              [Group_]WriteAllData.C, since this routine
/                              is no longer called when
/                              HierarchyFileInputFormat=0.
/             December 2010
/
/  PURPOSE:
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

#include <stdio.h>
#include <string.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "TopGridData.h"
#include "StarParticleData.h"

/* Write global star, active-particle, and other-particle counts and IDs to fptr on
   ROOT_PROCESSOR when star creation/feedback or active particles are enabled. Note: not
   invoked when HierarchyFileInputFormat == 0. Host-only I/O routine. */
int WriteStarParticleData(FILE *fptr, TopGridData &MetaData) {
  if (StarParticleCreation == FALSE && StarParticleFeedback == FALSE &&
      EnabledActiveParticlesCount == 0)
    return SUCCESS;

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    /* Write out particle number data. */

    enzo::print(fptr, "\n");
    enzo::print(fptr, "NumberOfStarParticles      = {}\n", NumberOfStarParticles);
    enzo::print(fptr, "NumberOfActiveParticles    = {}\n", NumberOfActiveParticles);
    enzo::print(fptr, "NextActiveParticleID       = {}\n", NextActiveParticleID);
    enzo::print(fptr, "NumberOfOtherParticles     = {}\n", NumberOfOtherParticles);
    enzo::print(fptr, "NextParticleID             = {}\n", NextParticleID);

    /* mqk 12/04/2010: moved MBH particle data output to
       (Group_)WriteAllData, since this routine is not called when
       HierarchyFileInputFormat=0. */
  }

  return SUCCESS;
}
