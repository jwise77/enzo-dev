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

int StarParticlePopIII_IMFInitialize(void);
int StarParticleFindAll(LevelHierarchyEntry *LevelArray[], Star *&AllStars);
int StarParticleMergeNew(LevelHierarchyEntry *LevelArray[], Star *&AllStars);
int StarParticleMergeMBH(LevelHierarchyEntry *LevelArray[], Star *&AllStars);
PINT FindTotalNumberOfParticles(LevelHierarchyEntry *LevelArray[]);
void RecordTotalStarParticleCount(HierarchyEntry *Grids[], int NumberOfGrids,
                                  int TotalStarParticleCountPrevious[]);

int StarParticleInitialize(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                           LevelHierarchyEntry *LevelArray[], int ThisLevel, Star *&AllStars,
                           int TotalStarParticleCountPrevious[]) {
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

  int level;
  Star *cstar;
  LevelHierarchyEntry *Temp;
  FLOAT TimeNow = LevelArray[ThisLevel]->GridData->ReturnTime();

  /* Initialize all star particles if this is a restart */

  if (MetaData->FirstTimestepAfterRestart) {
    enzo::stars::InvalidateStarCache();
    for (level = 0; level < MAX_DEPTH_OF_HIERARCHY - 1; level++)
      for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel)
        if (Temp->GridData->FindAllStarParticles(level) == FAIL) {
          ENZO_FAIL("Error in grid::FindAllStarParticles.");
        }
  }

  /* Create a master list of all star particles */

  if (StarParticleFindAll(LevelArray, AllStars) == FAIL) {
    ENZO_FAIL("Error in StarParticleFindAll.");
  }

  if (MetaData->FirstTimestepAfterRestart == FALSE && AllStars != NULL) {
    /* Merge any newly created, clustered particles (invalidates cache only if modified). */

    if (StarParticleMergeNew(LevelArray, AllStars) == FAIL) {
      ENZO_FAIL("Error in StarParticleMergeNew.");
    }

    /* Merge MBH particles that are close enough.  Ji-hoon Kim, Sep.2009 */

    if (StarParticleMergeMBH(LevelArray, AllStars) == FAIL) {
      ENZO_FAIL("Error in StarParticleMergeMBH.\n");
    }
    MetaData->NumberOfParticles = NumberOfStarParticles + NumberOfOtherParticles;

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

  bool any_flag_changed = false;
  for (cstar = AllStars; cstar; cstar = cstar->NextStar) {
    const int prev_flag = cstar->ReturnFeedbackFlag();
    cstar->SetFeedbackFlag(TimeNow);
    if (cstar->ReturnFeedbackFlag() != prev_flag || MetaData->FirstTimestepAfterRestart) {
      cstar->CopyToGrid();
      cstar->MirrorToParticle();
      any_flag_changed = true;
    }
  }
  if (any_flag_changed) {
    enzo::stars::InvalidateStarCache();
  }

  //  fprintf(stdout, "\nin StarParticleInitialize.C \n", MetaData->NumberOfParticles);
  //  fprintf(stdout, "MetaData->NumberOfParticles = %" ISYM "\n", MetaData->NumberOfParticles);
  //  fprintf(stdout, "NumberOfStarParticles now = %" ISYM "\n", NumberOfStarParticles);
  //  fprintf(stdout, "NumberOfOtherParticles now = %" ISYM "\n", NumberOfOtherParticles);

  LCAPERF_STOP("StarParticleInitialize");
  return SUCCESS;
}
