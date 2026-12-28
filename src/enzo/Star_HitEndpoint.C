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
#include "phys_constants.h"
#include "star/IndividualStarParams.h"
#include "star/IndividualStarTables.h"
#include "star/PopIIINSMPhysics.h"

#define NO_DEATH 0
#define KILL_STAR 1
#define KILL_ALL 2

namespace {

/* Purpose & Pipeline Role:
   Advances the two-component evolutionary state machine for Pop III binary stars
   (classic PopIII and IndividualStarPopIII) inside Star::HitEndpoint when the currently
   active component reaches the end of its lifetime.

   Governing Astrophysics & State Transitions:
   - kBothAlive: Primary M1 finishes first; triggers primary SN feedback if exploding,
     otherwise stores RemnantMass1 = M1 (BH), evaluates secondary M2 Schaerer (2002)
     lifetime tau2_code, sets Mass = RemnantMass1 + M2, and enters kSecondaryAlive.
   - kSecondaryAlive: Secondary M2 finishes; triggers secondary SN feedback if exploding,
     otherwise stores RemnantMass2 = M2 (BH). If both remnants are NS (kNS), NSM is
     enabled, and DrawNSMBinarySurvivesKicks succeeds, promotes particle to NSBinary
     (kNSBinary) with sampled inspiral delay_code. If both suffered total PISN disruption
     (kNone), retires via KILL_ALL (when StarParticleTrueDeletion is true) or leaves a
     tiny-mass remnant (KILL_STAR). Otherwise converts surviving non-NSM pairs to
     IndividualStarRemnant, active BlackHole (PopIIIBlackHoles), or dark matter.

   Algorithm Steps:
   - Step 1: Load IndividualStarParams, PopIIINSMParams, RankStarChemicalTable, and define
     explosion-eligibility and chemical-table synchronization helpers.
   - Step 2: Advance kBothAlive primary endpoint to feedback or kSecondaryAlive.
   - Step 3: Advance kSecondaryAlive endpoint to feedback, NSBinary, PISN deletion, or
     terminal compact-remnant state.
   - Step 4: Fallback demotion for already-merged/dead binary stages.

   Residency & Invariants:
   Host-only; synchronizes every surviving transition to RankStarChemicalTable via
   update_binary_state and logs true PISN deletions via retire_to_deleted_ledger before
   returning KILL_ALL. */
int AdvancePopIIIBinaryEndpoint(Star &star, FLOAT Time, bool is_individual_star) {
  // Step 1: Load parameter singletons, chemical table, and component transition helpers.
  const auto &params = enzo::star::GlobalIndividualStarParams();
  const auto &nsm_params = enzo::star::GlobalPopIIINSMParams();
  auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
  const bool fb_enabled = is_individual_star ? (STARFEED_METHOD(INDIVIDUAL_STAR) != 0)
                                             : (STARFEED_METHOD(POP3_STAR) != 0);

  auto will_component_explode = [&](double mc) noexcept -> bool {
    if (PopIIISupernovaExplosions != TRUE) {
      return false;
    }
    if (is_individual_star) {
      return (mc >= static_cast<double>(params.type2_lower_mass) &&
              mc <= static_cast<double>(params.type2_upper_mass)) ||
             (mc >= static_cast<double>(params.pisn_lower_mass) &&
              mc <= static_cast<double>(params.pisn_upper_mass));
    }
    return enzo::star::WillPopIIIExplode(mc, true);
  };

  auto sync_binary_chem = [&]() {
    chem_tbl.update_binary_state(
        star.ReturnID(), static_cast<std::int32_t>(star.ReturnType()), star.GetBirthMassValue(),
        star.ReturnBirthTime(), star.ReturnMetallicity(), star.GetBinaryStageValue(),
        star.GetSecondaryBirthMassValue(), star.GetRemnantMass1Value(), star.GetRemnantMass2Value(),
        star.GetPrimaryRemnantKindValue(), star.GetSecondaryRemnantKindValue(),
        star.GetOriginIndividualStarValue(), 1U);
  };

  const auto stage = static_cast<enzo::star::PopIIIBinaryStage>(star.GetBinaryStageValue());
  const bool fb_done = (star.ReturnFeedbackFlag() == DEATH ||
                        star.ReturnFeedbackFlag() == INDIVIDUAL_STAR_SN_COMPLETE);

  // Step 2: Handle primary endpoint in kBothAlive (arm SN or transition to kSecondaryAlive).
  if (stage == enzo::star::PopIIIBinaryStage::kBothAlive) {
    const double m1 = static_cast<double>((star.GetBirthMassValue() > static_cast<Real>(0))
                                              ? star.GetBirthMassValue()
                                              : star.ReturnMass());
    const double m2 = static_cast<double>(star.GetSecondaryBirthMassValue());
    if (fb_enabled && will_component_explode(m1) && !fb_done) {
      star.SetFeedbackFlag(is_individual_star ? INDIVIDUAL_STAR_POPIIISN : SUPERNOVA);
      return NO_DEATH;
    }
    if (!fb_done) {
      star.SetRemnantMass1(static_cast<Real>(m1));
      star.SetPrimaryRemnantKind(static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kBH));
    }

    // Reset LifeTime to secondary's Schaerer (2002) lifetime and sync combined mass.
    Real du = 1, lu = 1, tu = 1, time_u = 1, vu = 1;
    GetUnits(&du, &lu, &tu, &time_u, &vu, Time);
    const Real tau2_code = static_cast<Real>(enzo::star::ComputePopIIILifetimeSeconds(m2) /
                                             static_cast<double>(time_u));
    star.SetBinaryStage(static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kSecondaryAlive));
    star.SetLifetime(tau2_code);
    star.SetMass(star.GetRemnantMass1Value() + static_cast<Real>(m2));
    star.SetFeedbackFlag(NO_FEEDBACK);
    sync_binary_chem();
    return NO_DEATH;
  }

  // Step 3: Handle secondary endpoint in kSecondaryAlive (SN, NSBinary, PISN, or remnant).
  if (stage == enzo::star::PopIIIBinaryStage::kSecondaryAlive) {
    const double m2 = static_cast<double>(star.GetSecondaryBirthMassValue());
    if (fb_enabled && will_component_explode(m2) && !fb_done) {
      star.SetFeedbackFlag(is_individual_star ? INDIVIDUAL_STAR_POPIIISN : SUPERNOVA);
      return NO_DEATH;
    }
    if (!fb_done) {
      star.SetRemnantMass2(static_cast<Real>(m2));
      star.SetSecondaryRemnantKind(static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kBH));
    }

    const Real rem_total = star.GetRemnantMass1Value() + star.GetRemnantMass2Value();
    const auto rk1 = static_cast<enzo::star::PopIIIRemnantKind>(star.GetPrimaryRemnantKindValue());
    const auto rk2 =
        static_cast<enzo::star::PopIIIRemnantKind>(star.GetSecondaryRemnantKindValue());

    // Bound NS+NS pairs surviving natal kicks transition to inspiraling NSBinary.
    if (nsm_params.enabled != 0 && rk1 == enzo::star::PopIIIRemnantKind::kNS &&
        rk2 == enzo::star::PopIIIRemnantKind::kNS &&
        enzo::star::DrawNSMBinarySurvivesKicks(star.ReturnID(), nsm_params)) {
      Real du = 1, lu = 1, tu = 1, time_u = 1, vu = 1;
      GetUnits(&du, &lu, &tu, &time_u, &vu, Time);
      const double delay_myr = enzo::star::SampleNSMDelayTimeMyr(star.ReturnID(), nsm_params);
      const Real delay_code =
          static_cast<Real>(delay_myr * 1.0e6 * yr_s / static_cast<double>(time_u));
      star.SetType(NSBinary);
      star.SetBinaryStage(static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kNSBinary));
      star.SetBirthTime(Time);
      star.SetLifetime(delay_code);
      star.SetMass(rem_total);
      star.SetFeedbackFlag(NO_FEEDBACK);
      sync_binary_chem();
      return NO_DEATH;
    }

    if (rk1 == enzo::star::PopIIIRemnantKind::kNone &&
        rk2 == enzo::star::PopIIIRemnantKind::kNone) {
      // Double PISN: total disruption (0 remnant mass).
      star.SetLifetime(static_cast<Real>(Time - star.ReturnBirthTime()));
      star.SetBinaryStage(static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kMergedOrDead));
      const Real pre_birth_tot = star.GetBirthMassValue() + star.GetSecondaryBirthMassValue();
      if (StarParticleTrueDeletion == TRUE) {
        if (!(star.ReturnMass() > static_cast<Real>(0))) {
          star.SetMass(pre_birth_tot);
        }
        star.SetDeletionReason(
            static_cast<std::uint8_t>(enzo::particles::ParticleDeletionReason::kPairInstabilitySN));
        chem_tbl.retire_to_deleted_ledger(star.ReturnID(), static_cast<Coord>(Time));
        return KILL_ALL;
      }
      star.SetMass(pre_birth_tot * static_cast<Real>(tiny_number));
      star.SetType(is_individual_star ? IndividualStarRemnant : PARTICLE_TYPE_DARK_MATTER);
      star.SetFeedbackFlag(NO_FEEDBACK);
      sync_binary_chem();
      return KILL_STAR;
    }

    // Surviving non-NSB remnant (BH+BH, BH+NS, PISN+BH/NS, or kick-unbound NS+NS).
    star.SetMass(rem_total);
    star.SetBinaryStage(static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kMergedOrDead));
    star.SetFeedbackFlag(NO_FEEDBACK);
    if (is_individual_star) {
      star.SetLifetime(static_cast<Real>(Time - star.ReturnBirthTime()));
      star.SetType(IndividualStarRemnant);
      sync_binary_chem();
      return KILL_STAR;
    }
    if (PopIIIBlackHoles) {
      star.SetType(BlackHole);
      star.SetLifetime(static_cast<Real>(huge_number));
      sync_binary_chem();
      return NO_DEATH;
    }
    star.SetType(PARTICLE_TYPE_DARK_MATTER);
    sync_binary_chem();
    return KILL_STAR;
  }

  // Step 4: Fallback for already-merged/dead binary state.
  star.SetFeedbackFlag(NO_FEEDBACK);
  if (is_individual_star) {
    star.SetType(IndividualStarRemnant);
  } else {
    star.SetType(PARTICLE_TYPE_DARK_MATTER);
  }
  sync_binary_chem();
  return KILL_STAR;
}

}  // namespace

/* Purpose & Pipeline Role:
   Determines whether an active Star particle has reached the end of its evolutionary or
   inspiral lifetime at simulation code time Time, arming final feedback or transitioning
   the star into a remnant, compact object, or deleted-particle ledger entry.

   Governing Astrophysics & Lifecycle Channels:
   - PopIII: Delegates binaries to AdvancePopIIIBinaryEndpoint; handles single-star
     multi-element SN remnants, legacy WillPopIIIExplode bubbles, PopIIIBlackHoles
     conversion, and sub-1e-9 Msun SN tracer preservation.
   - IndividualStar: Classifies BirthMass [Msun] into SN II ([snii_mass_cutoff,
     direct_collapse_threshold)), direct collapse (>= direct_collapse_threshold), or
     AGB/WD ([wd_min_mass, wd_max_mass]), applying Cummings et al. (2019) IFMR (or
     yield-subtracted remaining mass) and SampleWhiteDwarfSNIaFate (~95.7% passive WDs).
   - IndividualStarWD / IndividualStarPopIII / NSBinary: Arms SNIa, PopIIISN, or NSM
     feedback before retiring via KILL_ALL (preserving pre-explosion Mass for graveyard
     logging when StarParticleTrueDeletion == TRUE) or demoting via KILL_STAR.

   Algorithm Steps:
   - Step 1: Check active lifetime horizon BirthTime + LifeTime; exit early if alive.
   - Step 2: Process classic PopIII endpoints (binaries, multi-element/legacy SNe, BHs).
   - Step 3: Process IndividualStar endpoints (SN II, direct collapse, AGB/WD + SN Ia).
   - Step 4: Process IndividualStarWD, IndividualStarPopIII, NSBinary, and remnants.

   Residency & Invariants:
   Host-only; returns NO_DEATH (0), KILL_STAR (1, demote from active star list), or
   KILL_ALL (2, true particle deletion). Synchronizes RankStarChemicalTable on every
   individual-star or binary lifecycle transition. */
int Star::HitEndpoint(FLOAT Time) {
  /* First check if the star's past its active lifetime (unified with
     enzo::star::ActiveStarEndTime across runtime and checkpoint restart). */

  // Step 1: Check whether active star (type >= 0) has passed BirthTime + LifeTime.
  int result = NO_DEATH;
  if ((Time > static_cast<FLOAT>(this->BirthTime) + static_cast<FLOAT>(this->LifeTime)) &&
      this->type >= 0)
    result = KILL_STAR;
  else
    return result;

  // Step 2: Dispatch classic PopIII lifecycle endpoints (binaries, SNe, BHs, tracers).
  switch (this->type) {
    case PopIII:
      if (this->HasBinaryState()) {
        result = AdvancePopIIIBinaryEndpoint(*this, Time, /*is_individual_star=*/false);
        break;
      }
      // Single classic PopIII routed through multi-element feedback already subtracted
      // ejecta mass (leaving 0 for PISN or M_rem < FinalMass for CCSN) and set DEATH.
      if (this->FeedbackFlag == DEATH && this->FinalMass > static_cast<Real>(1.0e-9) &&
          this->Mass < this->FinalMass - static_cast<Real>(1.0e-6)) {
        this->LifeTime = Time - this->BirthTime;
        if (!(this->Mass > static_cast<Real>(1.0e-9))) {
          if (StarParticleTrueDeletion == TRUE) {
            this->Mass = this->FinalMass;
            this->SetDeletionReason(static_cast<std::uint8_t>(
                enzo::particles::ParticleDeletionReason::kPairInstabilitySN));
            result = KILL_ALL;
          } else {
            this->Mass = this->FinalMass * tiny_number;
            this->FeedbackFlag = NO_FEEDBACK;
            result = KILL_STAR;
          }
        } else {
          this->FeedbackFlag = NO_FEEDBACK;
          if (PopIIIBlackHoles) {
            this->type = BlackHole;
            this->LifeTime = huge_number;
            result = NO_DEATH;
          } else {
            this->type = PARTICLE_TYPE_DARK_MATTER;
            result = KILL_STAR;
          }
        }
        break;
      }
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

    // Step 3: Classify IndividualStar endpoint by ZAMS BirthMass and sync chem table.
    case IndividualStar: {
      this->EnsureIndividualStarProperties();
      const auto &params = enzo::star::GlobalIndividualStarParams();
      const auto &chem_cfg = enzo::chem::GlobalConfig();
      auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
      const double mproj = static_cast<double>(this->BirthMass);
      const bool do_fb = (STARFEED_METHOD(INDIVIDUAL_STAR) != 0);

      // Branch on SN II vs direct-collapse BH vs AGB/WD progenitor mass windows.
      if (mproj >= static_cast<double>(params.snii_mass_cutoff) &&
          mproj < static_cast<double>(params.direct_collapse_threshold)) {
        if (do_fb && this->FeedbackFlag != INDIVIDUAL_STAR_SN_COMPLETE) {
          this->FeedbackFlag =
              (params.stellar_winds != 0) ? INDIVIDUAL_STAR_WIND_AND_SN : INDIVIDUAL_STAR_SNII;
          result = NO_DEATH;
        } else {
          this->LifeTime = static_cast<Real>(Time - this->BirthTime);
          this->type = IndividualStarRemnant;
          this->FeedbackFlag = NO_FEEDBACK;
          chem_tbl.update_lifecycle_state(this->Identifier, PARTICLE_TYPE_INDIVIDUAL_STAR_REMNANT,
                                          -1, this->PopIIIFlag);
          result = KILL_STAR;
        }
      } else if (mproj >= static_cast<double>(params.direct_collapse_threshold)) {
        if (do_fb && params.stellar_winds != 0 &&
            this->FeedbackFlag != INDIVIDUAL_STAR_SN_COMPLETE) {
          this->FeedbackFlag = INDIVIDUAL_STAR_STELLAR_WIND;
          result = NO_DEATH;
        } else {
          this->LifeTime = static_cast<Real>(Time - this->BirthTime);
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

          // Draw SN Ia channel and delay time; non-exploding WDs demote immediately.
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
        this->LifeTime = static_cast<Real>(Time - this->BirthTime);
        this->type = IndividualStarRemnant;
        this->FeedbackFlag = NO_FEEDBACK;
        chem_tbl.update_lifecycle_state(this->Identifier, PARTICLE_TYPE_INDIVIDUAL_STAR_REMNANT, -1,
                                        this->PopIIIFlag);
        result = KILL_STAR;
      }
      break;
    }

    // Step 4: Dispatch post-MS endpoints (IndividualStarWD, IndividualStarPopIII, NSBinary).
    case IndividualStarWD: {
      if (STARFEED_METHOD(INDIVIDUAL_STAR) && this->FeedbackFlag != INDIVIDUAL_STAR_SN_COMPLETE) {
        this->FeedbackFlag = INDIVIDUAL_STAR_SNIA;
        result = NO_DEATH;
      } else {
        // Retire SN Ia particle completely under StarParticleTrueDeletion or demote.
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

    // Single or binary IndividualStarPopIII endpoint (type II / PISN / silent remnant).
    case IndividualStarPopIII: {
      if (this->HasBinaryState()) {
        result = AdvancePopIIIBinaryEndpoint(*this, Time, /*is_individual_star=*/true);
        break;
      }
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
          // Retire PISN with pre-explosion Mass logged, or demote CCSN to remnant.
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
        this->LifeTime = static_cast<Real>(Time - this->BirthTime);
        this->type = IndividualStarRemnant;
        this->FeedbackFlag = NO_FEEDBACK;
        chem_tbl.update_lifecycle_state(this->Identifier, PARTICLE_TYPE_INDIVIDUAL_STAR_REMNANT, -1,
                                        1U);
        result = KILL_STAR;
      }
      break;
    }

    // Inspiraling NS+NS binary reaches merger: arm NSM feedback, then demote to remnant/BH.
    case NSBinary: {
      const bool do_fb = (STARFEED_METHOD(INDIVIDUAL_STAR) != 0 || STARFEED_METHOD(POP3_STAR) != 0);
      if (do_fb && this->FeedbackFlag != INDIVIDUAL_STAR_SN_COMPLETE) {
        this->FeedbackFlag = INDIVIDUAL_STAR_NSM;
        result = NO_DEATH;
      } else {
        auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
        this->BinaryStage = static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kMergedOrDead);
        this->FeedbackFlag = NO_FEEDBACK;
        if (this->OriginIndividualStar != 0U) {
          this->LifeTime = static_cast<Real>(Time - this->BirthTime);
          this->type = IndividualStarRemnant;
          result = KILL_STAR;
        } else if (PopIIIBlackHoles) {
          this->type = BlackHole;
          this->LifeTime = static_cast<Real>(huge_number);
          result = NO_DEATH;
        } else {
          this->type = PARTICLE_TYPE_DARK_MATTER;
          result = KILL_STAR;
        }
        chem_tbl.update_binary_state(
            this->Identifier, static_cast<std::int32_t>(this->type), this->BirthMass,
            this->BirthTime, this->Metallicity, this->BinaryStage, this->SecondaryBirthMass,
            this->RemnantMass1, this->RemnantMass2, this->PrimaryRemnantKind,
            this->SecondaryRemnantKind, this->OriginIndividualStar, 1U);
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
