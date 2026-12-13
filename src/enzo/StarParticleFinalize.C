/***********************************************************************
/
/  STAR PARTICLE INITIALIZATION
/
/  written by: John Wise
/  date:       March, 2009
/  modified1:
/
/  PURPOSE: Contains all routines to finalize the star particles.
/
************************************************************************/
#ifdef USE_MPI
#include "mpi.h"
#endif
#include <stdlib.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "performance.h"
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

#define NO_DEATH 0
#define KILL_STAR 1
#define KILL_ALL 2

Eint StarParticleSetRefinementLevel(Star *AllStars);
Eint CommunicationUpdateStarParticleCount(HierarchyEntry *Grids[], TopGridData *MetaData,
                                          Eint NumberOfGrids,
                                          Eint TotalStarParticleCountPrevious[]);
Eint StarParticleAddFeedback(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level,
                             Star *&AllStars, bool *&AddedFeedback);
Eint StarParticleAccretion(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level,
                           Star *&AllStars);
Eint StarParticleSubtractAccretedMass(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[],
                                      Eint level, Star *&AllStars);
Eint StarParticleDeath(LevelHierarchyEntry *LevelArray[], Eint level, Star *&AllStars);
Eint CommunicationMergeStarParticle(HierarchyEntry *Grids[], Eint NumberOfGrids);
void DeleteStarList(Star *&Node);

Eint StarParticleFinalize(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                          LevelHierarchyEntry *LevelArray[], Eint level, Star *&AllStars,
                          Eint TotalStarParticleCountPrevious[], Eint &OutputNow) {
  if (!StarParticleCreation && !StarParticleFeedback)
    return SUCCESS;

  Eint l, NumberOfStars;
  Real TotalMass;
  Star *ThisStar;
  LevelHierarchyEntry *Temp;
  FLOAT TimeNow = LevelArray[level]->GridData->ReturnTime();
  Real Timestep = LevelArray[level]->GridData->ReturnTimeStep();

  NumberOfStars = 0;
  for (ThisStar = AllStars; ThisStar; ThisStar = ThisStar->NextStar)
    NumberOfStars++;

  if (STARMAKE_METHOD(SINK_PARTICLE) && level == MaximumRefinementLevel)
    BigStarFormationDone = CommunicationMaxValue(BigStarFormationDone);

  LCAPERF_START("StarParticleFinalize");

  /* Update the star particle counters. */

  CommunicationUpdateStarParticleCount(Grids, MetaData, NumberOfGrids,
                                       TotalStarParticleCountPrevious);

  if (AllStars == NULL) {
    OutputNow = FALSE;
    if (STARMAKE_METHOD(SINK_PARTICLE) && level == MaximumRefinementLevel) {
      if (CommunicationMergeStarParticle(Grids, NumberOfGrids) == FAIL) {
        enzo::print("CommunicationMergeStarParticle failed.\n");
        return FAIL;
      }
    }
    LCAPERF_STOP("StarParticleFinalize");
    return SUCCESS;
  }

  bool *AddedFeedback = new bool[NumberOfStars];

  /* Update position and velocity of star particles from the actual
     particles */

  for (ThisStar = AllStars; ThisStar; ThisStar = ThisStar->NextStar)
    ThisStar->UpdatePositionVelocity();

  /* Apply any stellar feedback onto the grids and add any gas to the
     accretion rates of the star particles */

  StarParticleAddFeedback(MetaData, LevelArray, level, AllStars, AddedFeedback);

  /* Update star particles for any accretion */

  StarParticleAccretion(MetaData, LevelArray, level, AllStars);

  /* Collect all sink particles and report the total mass to STDOUT */

  if (STARMAKE_METHOD(SINK_PARTICLE) && level == MaximumRefinementLevel) {
    TotalMass = 0.0;
    for (l = 0; l <= MaximumRefinementLevel; l++)
      for (Temp = LevelArray[l]; Temp; Temp = Temp->NextGridThisLevel)
        TotalMass += Temp->GridData->ReturnTotalSinkMass();
#ifdef USE_MPI
    CommunicationReduceValues(&TotalMass, 1, MPI_SUM);
#endif
    if (debug)
      enzo::print(stdout, "SinkParticle: Time = {}, TotalMass = {:g}\n", enzo::full_prec(TimeNow),
                  TotalMass);
  }

  /* Subtract gas from the grids that has accreted on to the star particles */

  StarParticleSubtractAccretedMass(MetaData, LevelArray, level, AllStars);

  /* Check for any stellar deaths */

  StarParticleDeath(LevelArray, level, AllStars);

  /* 
     If the new particles are above a specified mass threshold,
     "activate" them.  Then check for any stellar deaths.

     Sync all star and normal particles that are stored in the grids
     to the global list (AllStars) so these changes are reflected
     there. 
  */

  Eint count = 0;
  Eint mbh_particle_io_count = 0;
  OutputNow = FALSE;
  for (ThisStar = AllStars; ThisStar; ThisStar = ThisStar->NextStar, count++) {
    //TimeNow = LevelArray[ThisStar->ReturnLevel()]->GridData->ReturnTime();
    //    if (debug) {
    //      printf("AddedFeedback[%" ISYM "] = %" ISYM "\n", count, AddedFeedback[count]);
    //     ThisStar->PrintInfo();
    //    }
    if (AddedFeedback[count]) {
      ThisStar->ActivateNewStar(TimeNow, Timestep);
      if (ThisStar->ReturnType() == PopIII && PopIIIOutputOnFeedback == TRUE)
        OutputNow = TRUE;
    }
    ThisStar->ResetAccretion();
    ThisStar->CopyToGrid();
    ThisStar->MirrorToParticle();

    // The pointers have been copied to the grid copy above, so we can
    // set the pointers in the global copy to NULL before deleting the stars.
    ThisStar->ResetAccretionPointers();

    // If you use MBHParticleIO, copy some info to MBHParticleIOTemp[][]
    // for later use.  - Ji-hoon Kim, Nov.2009
    if (MBHParticleIO == TRUE && ThisStar->ReturnType() == PARTICLE_TYPE_MBH) {
      MBHParticleIOTemp[mbh_particle_io_count][0] = (double)(ThisStar->ReturnID());
      MBHParticleIOTemp[mbh_particle_io_count][1] = ThisStar->ReturnMass();
      for (Eint dim = 0; dim < MAX_DIMENSION; dim++)
        MBHParticleIOTemp[mbh_particle_io_count][2 + dim] =
            (double)(ThisStar->ReturnAccretedAngularMomentum()[dim]);
      MBHParticleIOTemp[mbh_particle_io_count][5] = ThisStar->ReturnNotEjectedMass();
      mbh_particle_io_count++;
    }

  }  // ENDFOR stars

  if (PopIIIOutputOnFeedback)
    OutputNow = CommunicationMaxValue(OutputNow);

  /* Merge star particles */

  if (STARMAKE_METHOD(SINK_PARTICLE) && level == MaximumRefinementLevel) {
    if (CommunicationMergeStarParticle(Grids, NumberOfGrids) == FAIL) {
      enzo::print("CommunicationMergeStarParticle failed.\n");
      return FAIL;
    }
  }

  /* Set minimum refinement level for metallicity if desired */

  StarParticleSetRefinementLevel(AllStars);

  /* Delete the global star particle list, AllStars */

  DeleteStarList(AllStars);
  delete[] AddedFeedback;

  LCAPERF_STOP("StarParticleFinalize");
  return SUCCESS;
}
