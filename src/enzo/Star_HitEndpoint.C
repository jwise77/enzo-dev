/***********************************************************************
/
/  FROM THE ATTRIBUTES, DETERMINE WHETHER THE STAR DIES
/
/  written by: John Wise
/  date:       April, 2009
/  modified1:
/
************************************************************************/
#include <stdlib.h>
#include <stdio.h>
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
#include "StarTypeDescriptors.h"
#include "particles/RankParticleStore.h"

#define NO_DEATH 0
#define KILL_STAR 1
#define KILL_ALL 2

int Star::HitEndpoint(FLOAT Time) {
  /* First check if the star's past its active lifetime (unified with
     enzo::star::ActiveStarEndTime across runtime and checkpoint restart). */

  int result = NO_DEATH;
  if ((Time > static_cast<FLOAT>(this->BirthTime) + static_cast<FLOAT>(this->LifeTime)) &&
      this->type >= 0)
    result = KILL_STAR;
  else
    return result;

  switch (this->type) {
    case PopIII:
      // If a Pop III star is going supernova, only kill it after it has
      // applied its feedback sphere
      if (enzo::star::WillPopIIIExplode(this->Mass, PopIIISupernovaExplosions == TRUE)) {
        if (this->FeedbackFlag == DEATH) {
          // Set lifetime so the time of death is exactly now.
          this->LifeTime = Time - this->BirthTime;
          if (StarParticleTrueDeletion == TRUE) {
            // Preserve true pre-explosion stellar mass (never multiply by tiny_number!)
            // for <output>.deleted_particles graveyard logging before true deletion.
            this->SetDeletionReason(static_cast<std::uint8_t>(
                enzo::particles::ParticleDeletionReason::kPairInstabilitySN));
            result = KILL_ALL;
          } else {
            // Legacy non-zero zombie retention mode (StarParticleTrueDeletion == 0).
            this->Mass *= tiny_number;
            result = KILL_STAR;
          }
        } else {
          result = NO_DEATH;
        }

        // Check mass: Don't want to kill tracer SN particles formed
        // (above) in the previous timesteps.

      } else if (this->Mass > 1e-9) {
        // Turn particle into a black hole (either radiative or tracer)
        if (PopIIIBlackHoles) {
          this->type = BlackHole;
          this->LifeTime = huge_number;
          this->FeedbackFlag = NO_FEEDBACK;
          result = NO_DEATH;
        } else {
          this->type = PARTICLE_TYPE_DARK_MATTER;
          result = KILL_STAR;
        }
      } else  // SN tracers (must refine)
        result = NO_DEATH;

      if (debug)
        enzo::print(
            "HitEndpoint[{}]: type = {}, mass = {}, result = {}, feedback = {}, Time = {:f}/{:f}\n",
            this->Identifier, this->type, enzo::full_prec(this->Mass), result, this->FeedbackFlag,
            Time, this->BirthTime + this->LifeTime);

      break;

    case PopII:
      break;

    case BlackHole:
      break;

    case MBH:
      break;

    case PopIII_CF:
      break;

  }  // ENDSWITCH

  return result;
}
