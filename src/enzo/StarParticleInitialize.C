/***********************************************************************
/
/  STAR PARTICLE INITIALIZATION
/
/  written by: John Wise
/  date:       March, 2009
/  modified1:
/
/  PURPOSE: Contains all routines to initialize the star particles.
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include "performance.h"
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

Eint StarParticlePopIII_IMFInitialize(void);
Eint StarParticleFindAll(LevelHierarchyEntry *LevelArray[], Star *&AllStars);
Eint StarParticleMergeNew(LevelHierarchyEntry *LevelArray[], Star *&AllStars);
Eint StarParticleMergeMBH(LevelHierarchyEntry *LevelArray[], Star *&AllStars);
Eint FindTotalNumberOfParticles(LevelHierarchyEntry *LevelArray[]);
void RecordTotalStarParticleCount(HierarchyEntry *Grids[], Eint NumberOfGrids,
                                  Eint TotalStarParticleCountPrevious[]);

Eint StarParticleInitialize(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                            LevelHierarchyEntry *LevelArray[], Eint ThisLevel, Star *&AllStars,
                            Eint TotalStarParticleCountPrevious[]) {
  /* Return if this does not concern us */
  if (!(StarParticleCreation || StarParticleFeedback))
    return SUCCESS;

  LCAPERF_START("StarParticleInitialize");

  /* Set MetaData->NumberOfParticles and prepare TotalStarParticleCountPrevious
     these are to be used in CommunicationUpdateStarParticleCount 
     in StarParticleFinalize */

  MetaData->NumberOfParticles = FindTotalNumberOfParticles(LevelArray);
  NumberOfOtherParticles = MetaData->NumberOfParticles - NumberOfStarParticles;
  if (NumberOfProcessors > 1)
    RecordTotalStarParticleCount(Grids, NumberOfGrids, TotalStarParticleCountPrevious);

  /* Initialize the IMF lookup table if requested and not defined */

  if (PopIIIInitialMassFunction)
    StarParticlePopIII_IMFInitialize();

  Eint level;
  Star *cstar;
  LevelHierarchyEntry *Temp;
  FLOAT TimeNow = LevelArray[ThisLevel]->GridData->ReturnTime();

  /* Initialize all star particles if this is a restart */

  if (MetaData->FirstTimestepAfterRestart)
    for (level = 0; level < MAX_DEPTH_OF_HIERARCHY - 1; level++)
      for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel)
        if (Temp->GridData->FindAllStarParticles(level) == FAIL) {
          ENZO_FAIL("Error in grid::FindAllStarParticles.");
        }

  /* Create a master list of all star particles */

  if (StarParticleFindAll(LevelArray, AllStars) == FAIL) {
    ENZO_FAIL("Error in StarParticleFindAll.");
  }

  if (MetaData->FirstTimestepAfterRestart == FALSE && AllStars != NULL) {
    /* Merge any newly created, clustered particles */

    if (StarParticleMergeNew(LevelArray, AllStars) == FAIL) {
      ENZO_FAIL("Error in StarParticleMergeNew.");
    }

    /* Merge MBH particles that are close enough.  Ji-hoon Kim, Sep.2009 */

    if (StarParticleMergeMBH(LevelArray, AllStars) == FAIL) {
      ENZO_FAIL("Error in StarParticleMergeMBH.\n");
    }

  }  // ENDIF !restart && AllStars != NULL

  /* 
     Set feedback flags.  

     Sync all star and normal particles that are stored in the grids
     to the global list (AllStars) so these changes are reflected
     there.
  */

  //  if (MyProcessorNumber == ROOT_PROCESSOR) {

  //    for (cstar = AllStars; cstar; cstar = cstar->NextStar)
  //      cstar->PrintInfo();
  //  }

  for (cstar = AllStars; cstar; cstar = cstar->NextStar) {
    cstar->SetFeedbackFlag(TimeNow);
    cstar->CopyToGrid();
    cstar->MirrorToParticle();
  }

  //  fprintf(stdout, "\nin StarParticleInitialize.C \n", MetaData->NumberOfParticles);
  //  fprintf(stdout, "MetaData->NumberOfParticles = %" ISYM "\n", MetaData->NumberOfParticles);
  //  fprintf(stdout, "NumberOfStarParticles now = %" ISYM "\n", NumberOfStarParticles);
  //  fprintf(stdout, "NumberOfOtherParticles now = %" ISYM "\n", NumberOfOtherParticles);

  LCAPERF_STOP("StarParticleInitialize");
  return SUCCESS;
}
