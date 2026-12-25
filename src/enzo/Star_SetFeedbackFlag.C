/***********************************************************************
/
/  FROM THE ATTRIBUTES, DETERMINE THE STAR TYPE AND FEEDBACK MODE
/
/  written by: John Wise
/  date:       November, 2005
/  modified1: Ji-hoon Kim
/             July, 2009
/
/  NOTES:  When the star particle is created, it is assigned the 
/          ParticleType from the grid.  Change this to represent the 
/          proper star_type (typedefs.h)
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
#include "phys_constants.h"
#include "StarTypeDescriptors.h"
#include "star/IndividualStarParams.h"
#include "star/PopIIINSMPhysics.h"

namespace {

double ActivePopIIIProgenitorMass(const Star &s, bool is_individual) noexcept {
  const auto bstage = static_cast<enzo::star::PopIIIBinaryStage>(s.GetBinaryStageValue());
  if (bstage == enzo::star::PopIIIBinaryStage::kSecondaryAlive &&
      s.GetSecondaryBirthMassValue() > static_cast<Real>(0)) {
    return static_cast<double>(s.GetSecondaryBirthMassValue());
  }
  if (bstage == enzo::star::PopIIIBinaryStage::kBothAlive &&
      s.GetBirthMassValue() > static_cast<Real>(0)) {
    return static_cast<double>(s.GetBirthMassValue());
  }
  return is_individual ? static_cast<double>(s.GetBirthMassValue())
                       : static_cast<double>(s.GetMassValue());
}

}  // namespace

void Star::SetFeedbackFlag(int flag) {
  this->FeedbackFlag = flag;
  return;
}

int Star::SetFeedbackFlag(FLOAT Time) {
  int abs_type;
  Real AgeInMyr;

  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);

  abs_type = enzo::abs(this->type);
  switch (abs_type) {
    case IndividualStar: {
      if (this->FeedbackFlag == INDIVIDUAL_STAR_SN_COMPLETE) {
        break;
      }
      this->FeedbackFlag = NO_FEEDBACK;
      if (this->type <= 0 || !STARFEED_METHOD(INDIVIDUAL_STAR)) {
        break;
      }
      this->EnsureIndividualStarProperties();
      const auto &params = enzo::star::GlobalIndividualStarParams();
      const Real dt_star =
          (this->CurrentGrid != NULL) ? this->CurrentGrid->ReturnTimeStep() : static_cast<Real>(0);
      const double age_code = static_cast<double>(Time - this->BirthTime);
      const double life_code = static_cast<double>(this->LifeTime);
      const double mproj = static_cast<double>(this->BirthMass);

      if (params.stellar_winds != 0) {
        const double wind_start_code = (mproj < static_cast<double>(params.agb_threshold))
                                           ? (this->AgbStartSec / static_cast<double>(TimeUnits))
                                           : 0.0;
        if (age_code <= life_code &&
            age_code + 2.5 * static_cast<double>(dt_star) > wind_start_code) {
          this->FeedbackFlag = INDIVIDUAL_STAR_STELLAR_WIND;
        }
      }
      // Final AGB envelope dump when intermediate-mass star crosses LifeTime before WD transition
      // (runs unconditionally when feedback is active, even if continuous winds were disabled),
      // or final stellar-wind completion handshake for direct-collapse progenitors.
      if (age_code > life_code && mproj >= static_cast<double>(params.wd_min_mass) &&
          mproj <= static_cast<double>(params.wd_max_mass)) {
        this->FeedbackFlag = INDIVIDUAL_STAR_STELLAR_WIND;
      } else if (params.stellar_winds != 0 && age_code > life_code &&
                 mproj >= static_cast<double>(params.direct_collapse_threshold)) {
        this->FeedbackFlag = INDIVIDUAL_STAR_STELLAR_WIND;
      }

      if (age_code > life_code && mproj >= static_cast<double>(params.snii_mass_cutoff) &&
          mproj < static_cast<double>(params.direct_collapse_threshold)) {
        this->FeedbackFlag =
            (params.stellar_winds != 0) ? INDIVIDUAL_STAR_WIND_AND_SN : INDIVIDUAL_STAR_SNII;
      }
      break;
    }

    case IndividualStarPopIII: {
      if (this->FeedbackFlag == INDIVIDUAL_STAR_SN_COMPLETE) {
        break;
      }
      this->FeedbackFlag = NO_FEEDBACK;
      if (this->type <= 0 || !STARFEED_METHOD(INDIVIDUAL_STAR) ||
          PopIIISupernovaExplosions != TRUE) {
        break;
      }
      const auto &params = enzo::star::GlobalIndividualStarParams();
      const double mproj = ActivePopIIIProgenitorMass(*this, /*is_individual=*/true);
      const bool explodes = (mproj >= static_cast<double>(params.type2_lower_mass) &&
                             mproj <= static_cast<double>(params.type2_upper_mass)) ||
                            (mproj >= static_cast<double>(params.pisn_lower_mass) &&
                             mproj <= static_cast<double>(params.pisn_upper_mass));
      if (explodes &&
          Time > static_cast<FLOAT>(this->BirthTime) + static_cast<FLOAT>(this->LifeTime)) {
        this->FeedbackFlag = INDIVIDUAL_STAR_POPIIISN;
      }
      break;
    }

    case NSBinary: {
      if (this->FeedbackFlag == INDIVIDUAL_STAR_SN_COMPLETE) {
        break;
      }
      this->FeedbackFlag = NO_FEEDBACK;
      if (this->type > 0 && (STARFEED_METHOD(INDIVIDUAL_STAR) || STARFEED_METHOD(POP3_STAR)) &&
          this->Mass > static_cast<Real>(0) &&
          Time > static_cast<FLOAT>(this->BirthTime) + static_cast<FLOAT>(this->LifeTime)) {
        this->FeedbackFlag = INDIVIDUAL_STAR_NSM;
      }
      break;
    }

    case IndividualStarWD: {
      if (this->FeedbackFlag == INDIVIDUAL_STAR_SN_COMPLETE) {
        break;
      }
      this->FeedbackFlag = NO_FEEDBACK;
      if (this->type > 0 && STARFEED_METHOD(INDIVIDUAL_STAR) && this->Mass > static_cast<Real>(0) &&
          this->SNIaChannel >= 0 &&
          Time > static_cast<FLOAT>(this->BirthTime) + static_cast<FLOAT>(this->LifeTime)) {
        this->FeedbackFlag = INDIVIDUAL_STAR_SNIA;
      }
      break;
    }

    case IndividualStarRemnant:
    case IndividualStarUnresolved:
      this->FeedbackFlag = NO_FEEDBACK;
      break;

    case PopIII:
      if (this->FeedbackFlag == DEATH || this->FeedbackFlag == INDIVIDUAL_STAR_SN_COMPLETE) {
        break;
      }
      if (this->type < 0)  // birth
        this->FeedbackFlag = FORMATION;
      else if (Time > this->BirthTime + this->LifeTime) {  // endpoint
        const double mproj = ActivePopIIIProgenitorMass(*this, /*is_individual=*/false);
        const bool can_fb = (!this->HasBinaryState() || STARFEED_METHOD(POP3_STAR));
        if (can_fb && enzo::star::WillPopIIIExplode(mproj, PopIIISupernovaExplosions == TRUE))
          this->FeedbackFlag = SUPERNOVA;
        else
          this->FeedbackFlag = NO_FEEDBACK;  // BH formation
      } else                                 // main sequence
        this->FeedbackFlag = NO_FEEDBACK;
      break;

    case SimpleSource:
      if (this->type < 0)  // birth
        this->FeedbackFlag = FORMATION;
      else
        this->FeedbackFlag = NO_FEEDBACK;
      break;

    case PopII:
      AgeInMyr = (Time - BirthTime) * TimeUnits / Myr_s;
      if (this->type > 0)
        if ((AgeInMyr > enzo::star::kStarClusterSNeStartMyr &&
             AgeInMyr < enzo::star::kStarClusterSNeEndMyr) ||
            StarClusterUnresolvedModel)
          this->FeedbackFlag = CONT_SUPERNOVA;
        else
          this->FeedbackFlag = NO_FEEDBACK;
      else
        this->FeedbackFlag = FORMATION;
      break;

    case BlackHole:
      this->FeedbackFlag = NO_FEEDBACK;
      break;

    case PopIII_CF:
      if (this->type < 0)
        this->FeedbackFlag = COLOR_FIELD;
      else
        this->FeedbackFlag = NO_FEEDBACK;
      break;

    /* For MBH particle. Even with the NO_FEEDBACK flag, 
     the particle still can act as a Radiation Source if RadiativeTransfer = 1. */
    case MBH:
      AgeInMyr = (Time - BirthTime) * TimeUnits / Myr_s;
      if (this->type > 0 && AgeInMyr > 0 && MBHFeedback > 0) {
        if (MBHFeedback == 1)
          this->FeedbackFlag = MBH_THERMAL;
        if (MBHFeedback >= 2 && MBHFeedback <= 5)
          this->FeedbackFlag = MBH_JETS;
      } else
        this->FeedbackFlag = NO_FEEDBACK;  //It could still be a Radiation Source.

#define NOT_SEDOV_TEST
#ifdef SEDOV_TEST
      //if (this->type > 0 && AgeInMyr > 0 && AgeInMyr < 0.001)  //for Sedov test (injecting for 1kyr)
      if (this->type > 0 && AgeInMyr > 0)  //for Ostriker & McKee test (injecting continuously)
        this->FeedbackFlag = MBH_THERMAL;
      else
        this->FeedbackFlag = NO_FEEDBACK;
#endif
      break;

    default:
      this->FeedbackFlag = NO_FEEDBACK;
      break;

      //this->type = abs_type;
  }

  return SUCCESS;
}
