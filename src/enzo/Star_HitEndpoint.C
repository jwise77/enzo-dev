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
#include <algorithm>
#include "EnzoChemicalRegistry.h"
#include "StarTypeDescriptors.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarChemicalTable.h"
#include "star/IndividualStarParams.h"
#include "star/IndividualStarTables.h"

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

    case IndividualStar: {
      this->EnsureIndividualStarProperties();
      const auto &params = enzo::star::GlobalIndividualStarParams();
      const auto &chem_cfg = enzo::chem::GlobalConfig();
      auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
      const double mproj = static_cast<double>(this->BirthMass);
      const bool do_fb = (STARFEED_METHOD(INDIVIDUAL_STAR) != 0);

      if (mproj >= static_cast<double>(params.snii_mass_cutoff) &&
          mproj < static_cast<double>(params.direct_collapse_threshold)) {
        if (do_fb && this->FeedbackFlag != INDIVIDUAL_STAR_SN_COMPLETE) {
          this->FeedbackFlag =
              (params.stellar_winds != 0) ? INDIVIDUAL_STAR_WIND_AND_SN : INDIVIDUAL_STAR_SNII;
          result = NO_DEATH;
        } else {
          this->type = IndividualStarRemnant;
          this->FeedbackFlag = NO_FEEDBACK;
          chem_tbl.update_lifecycle_state(this->Identifier, PARTICLE_TYPE_INDIVIDUAL_STAR_REMNANT,
                                          -1, this->PopIIIFlag);
          result = KILL_STAR;
        }
      } else if (mproj >= static_cast<double>(params.direct_collapse_threshold)) {
        if (do_fb && params.stellar_winds != 0 && this->WindMassEjected <= static_cast<Real>(0) &&
            this->FeedbackFlag != INDIVIDUAL_STAR_STELLAR_WIND) {
          this->FeedbackFlag = INDIVIDUAL_STAR_STELLAR_WIND;
          result = NO_DEATH;
        } else {
          this->type = IndividualStarRemnant;
          this->FeedbackFlag = NO_FEEDBACK;
          chem_tbl.update_lifecycle_state(this->Identifier, PARTICLE_TYPE_INDIVIDUAL_STAR_REMNANT,
                                          -1, this->PopIIIFlag);
          result = KILL_STAR;
        }
      } else if (mproj >= static_cast<double>(params.wd_min_mass) &&
                 mproj <= static_cast<double>(params.wd_max_mass)) {
        if (do_fb && this->FeedbackFlag != INDIVIDUAL_STAR_SN_COMPLETE) {
          this->FeedbackFlag = INDIVIDUAL_STAR_STELLAR_WIND;
          result = NO_DEATH;
        } else {
          const bool follow_yields = (chem_cfg.follow_stellar_yields != 0 && MultiMetals == 2);
          if (!do_fb) {
            this->Mass = static_cast<Real>(enzo::star::ComputeCummings2019WDMassMsun(mproj));
          } else if (follow_yields) {
            // Keep post-yield remaining star mass as M_WD (avoids dual competing IFMRs).
            this->Mass = std::max(this->Mass, static_cast<Real>(1.0e-6));
          } else {
            const double m_wd_cum = enzo::star::ComputeCummings2019WDMassMsun(mproj);
            this->Mass = static_cast<Real>(std::min(static_cast<double>(this->Mass), m_wd_cum));
          }
          this->type = IndividualStarWD;
          this->FeedbackFlag = NO_FEEDBACK;

          Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1,
               VelocityUnits = 1;
          GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                   Time);
          const double dt_code = (this->CurrentGrid != NULL)
                                     ? static_cast<double>(this->CurrentGrid->ReturnTimeStep())
                                     : 0.0;
          const double age_code = std::max(0.0, static_cast<double>(Time - this->BirthTime));
          const auto draw = enzo::star::SampleWhiteDwarfSNIaFate(
              this->Identifier, mproj, age_code, dt_code, static_cast<double>(TimeUnits),
              chem_cfg.snia_model, params);

          if (do_fb && draw.will_explode) {
            this->SNIaChannel =
                (draw.snia_channel >= 0) ? draw.snia_channel : static_cast<std::int8_t>(0);
            this->LifeTime = static_cast<Real>(draw.total_lifetime_code);
            chem_tbl.update_lifecycle_state(this->Identifier, PARTICLE_TYPE_INDIVIDUAL_STAR_WD,
                                            this->SNIaChannel, this->PopIIIFlag);
            result = NO_DEATH;
          } else {
            // Non-SNIa WDs (~95.7%) keep LifeTime = tau_MS (< Time - BirthTime) and demote
            // immediately out of RankStarTable so they remain strictly passive across restarts.
            this->SNIaChannel = -1;
            chem_tbl.update_lifecycle_state(this->Identifier, PARTICLE_TYPE_INDIVIDUAL_STAR_WD, -1,
                                            this->PopIIIFlag);
            result = KILL_STAR;
          }
        }
      } else {
        this->type = IndividualStarRemnant;
        this->FeedbackFlag = NO_FEEDBACK;
        chem_tbl.update_lifecycle_state(this->Identifier, PARTICLE_TYPE_INDIVIDUAL_STAR_REMNANT, -1,
                                        this->PopIIIFlag);
        result = KILL_STAR;
      }
      break;
    }

    case IndividualStarWD: {
      if (STARFEED_METHOD(INDIVIDUAL_STAR) && this->FeedbackFlag != INDIVIDUAL_STAR_SN_COMPLETE) {
        this->FeedbackFlag = INDIVIDUAL_STAR_SNIA;
        result = NO_DEATH;
      } else {
        this->LifeTime = static_cast<Real>(Time - this->BirthTime);
        auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
        if (StarParticleTrueDeletion == TRUE) {
          if (!(this->Mass > static_cast<Real>(0))) {
            this->Mass = static_cast<Real>(
                enzo::star::ComputeCummings2019WDMassMsun(static_cast<double>(this->BirthMass)));
          }
          this->SetDeletionReason(
              static_cast<std::uint8_t>(enzo::particles::ParticleDeletionReason::kTypeIaSN));
          chem_tbl.retire_to_deleted_ledger(this->Identifier, static_cast<Coord>(Time));
          result = KILL_ALL;
        } else {
          this->Mass = static_cast<Real>(enzo::star::ComputeCummings2019WDMassMsun(
                           static_cast<double>(this->BirthMass))) *
                       static_cast<Real>(tiny_number);
          this->type = IndividualStarRemnant;
          this->FeedbackFlag = NO_FEEDBACK;
          chem_tbl.update_lifecycle_state(this->Identifier, PARTICLE_TYPE_INDIVIDUAL_STAR_REMNANT,
                                          this->SNIaChannel, this->PopIIIFlag);
          result = KILL_STAR;
        }
      }
      break;
    }

    case IndividualStarPopIII: {
      const auto &params = enzo::star::GlobalIndividualStarParams();
      auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
      const double mproj = static_cast<double>(this->BirthMass);
      const bool is_type2 = (mproj >= static_cast<double>(params.type2_lower_mass) &&
                             mproj <= static_cast<double>(params.type2_upper_mass));
      const bool is_pisn = (mproj >= static_cast<double>(params.pisn_lower_mass) &&
                            mproj <= static_cast<double>(params.pisn_upper_mass));

      if ((is_type2 || is_pisn) && PopIIISupernovaExplosions == TRUE &&
          STARFEED_METHOD(INDIVIDUAL_STAR)) {
        if (this->FeedbackFlag != INDIVIDUAL_STAR_SN_COMPLETE) {
          this->FeedbackFlag = INDIVIDUAL_STAR_POPIIISN;
          result = NO_DEATH;
        } else {
          this->LifeTime = static_cast<Real>(Time - this->BirthTime);
          if (is_pisn) {
            if (StarParticleTrueDeletion == TRUE) {
              if (!(this->Mass > static_cast<Real>(0))) {
                this->Mass = this->BirthMass;
              }
              this->SetDeletionReason(static_cast<std::uint8_t>(
                  enzo::particles::ParticleDeletionReason::kPairInstabilitySN));
              chem_tbl.retire_to_deleted_ledger(this->Identifier, static_cast<Coord>(Time));
              result = KILL_ALL;
            } else {
              this->Mass = this->BirthMass * static_cast<Real>(tiny_number);
              this->type = IndividualStarRemnant;
              this->FeedbackFlag = NO_FEEDBACK;
              chem_tbl.update_lifecycle_state(this->Identifier,
                                              PARTICLE_TYPE_INDIVIDUAL_STAR_REMNANT, -1, 1U);
              result = KILL_STAR;
            }
          } else {
            this->type = IndividualStarRemnant;
            this->FeedbackFlag = NO_FEEDBACK;
            chem_tbl.update_lifecycle_state(this->Identifier, PARTICLE_TYPE_INDIVIDUAL_STAR_REMNANT,
                                            -1, 1U);
            result = KILL_STAR;
          }
        }
      } else {
        this->type = IndividualStarRemnant;
        this->FeedbackFlag = NO_FEEDBACK;
        chem_tbl.update_lifecycle_state(this->Identifier, PARTICLE_TYPE_INDIVIDUAL_STAR_REMNANT, -1,
                                        1U);
        result = KILL_STAR;
      }
      break;
    }

    case IndividualStarRemnant:
    case IndividualStarUnresolved:
      this->FeedbackFlag = NO_FEEDBACK;
      result = KILL_STAR;
      break;

  }  // ENDSWITCH

  return result;
}
