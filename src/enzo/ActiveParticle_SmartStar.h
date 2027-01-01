#ifndef ACTIVE_PARTICLE_SMART_STAR_H_
#define ACTIVE_PARTICLE_SMART_STAR_H_

/***********************************************************************
/
/ Smart Star Particle
/ Author: John Regan
/         Based on previous active particle code from many authors
/ Date: Early 2017
/
************************************************************************/

#ifdef USE_MPI
#endif

#include <vector>
#include "preincludes.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "units.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ActiveParticle.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "CommunicationUtilities.h"
#include "communication.h"
#include "phys_constants.h"
#include "particles/RankActiveParticleTable.h"
#define DEBUG 0
/* Every how many times will the accretion rate be updated */
#define MAXACCRETIONRADIUS 128 /* Times the minimum cell width (currently not used) */
#define ACCRETIONRADIUS 4
#define NUMRADIATIONBINS 5
#define CRITICAL_ACCRETION_RATE 0.005  // Msolar/yr (Haemmerle et al. 2018)
#define TIMEGAP 1                      // * timestep
#define POPIII_RESOLUTION 0.1          // pc
#define SMS_RESOLUTION 1.0             // pc
/* Prototypes */

static Real R_ISCO(Real a);
//Particle Classes
#define POPIII 0
#define SMS 1
#define BH 2
#define POPII 3

//Accretion Modes
#define SPHERICAL_BONDI_HOYLE_FORMALISM 1
#define ANGULAR_MOMENTUM_LIMITED_ACCRETION 4
#define SPHERICAL_BONDI_HOYLE_FORMALISM_WITH_VORTICITY 5
#define VISCOUS_ANGULAR_MOMENTUM_TRANSPORT 6
#define ALPHA_DISK_CEN_2012 7
#define CONVERGING_MASS_FLOW 8
#define CONVERGING_MASS_FLOW_GAUSS 9

class ActiveParticleType_SmartStar : public ActiveParticleType {
 public:
  // Constructors
  ActiveParticleType_SmartStar(void) : ActiveParticleType() {
    AccretionRadius = -1;
    RadiationLifetime = 0.0;
    StellarAge = 0.0;
    ParticleClass = 0;
    NotEjectedMass = 0;
    MassToBeEjected = 0;
    SMSEjectedMass = 0;
    eta_disk = 1 - sqrt(1 - 2.0 / (3.0 * R_ISCO(SmartStarSpin)));
    mass_in_accretion_sphere = 0;
    epsilon_deltat = 1.0;
    beta_jet = 0.0;
    InfluenceRadius = 0.0;
    for (int i = 0; i < 3; i++) {
      Accreted_angmom[i] = 0.0;
    }
    TimeIndex = -1;
    oldmass = -1;
    LastStellarEvalTime = 0.0;
  };
  // Copy-constructs a SmartStar particle from an existing instance, duplicating accretion
  // history, stellar age/lifetime, ejecta buffers, angular momentum, and influence radius.
  // Recomputes radiative disk efficiency eta_disk from the active SmartStarSpin via R_ISCO.
  ActiveParticleType_SmartStar(ActiveParticleType_SmartStar *part)
      : ActiveParticleType(static_cast<ActiveParticleType *>(part)) {
    AccretionRadius = part->AccretionRadius;
    RadiationLifetime = part->RadiationLifetime;
    StellarAge = part->StellarAge;
    ParticleClass = part->ParticleClass;
    for (int i = 0; i < 3; i++) {
      Accreted_angmom[i] = part->Accreted_angmom[i];
    }

    TimeIndex = part->TimeIndex;
    oldmass = part->oldmass;
    AccretionRateTime = part->AccretionRateTime;
    AccretionRate = part->AccretionRate;
    NotEjectedMass = part->NotEjectedMass;
    MassToBeEjected = part->MassToBeEjected;
    SMSEjectedMass = part->SMSEjectedMass;
    eta_disk = 1 - sqrt(1 - 2.0 / (3.0 * R_ISCO(SmartStarSpin)));
    epsilon_deltat = part->epsilon_deltat;
    beta_jet = part->beta_jet;
    mass_in_accretion_sphere = part->mass_in_accretion_sphere;
    InfluenceRadius = part->InfluenceRadius;
    LastStellarEvalTime = part->LastStellarEvalTime;
  };
  ActiveParticleType *clone() {
    return static_cast<ActiveParticleType *>(new ActiveParticleType_SmartStar(this));
  };
  static int EvaluateFormation(grid *thisgrid_orig, ActiveParticleFormationData &data);
  static void DescribeSupplementalData(ActiveParticleFormationDataFlags &flags);
  static int EvaluateFeedback(grid *thisgrid_orig, ActiveParticleFormationData &data);
  template <class active_particle_class>
  static int BeforeEvolveLevel(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                               LevelHierarchyEntry *LevelArray[], int ThisLevel,
                               bool CallEvolvePhotons, int TotalStarParticleCountPrevious[],
                               int SmartStarID);
  template <class active_particle_class>
  static int AfterEvolveLevel(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                              LevelHierarchyEntry *LevelArray[], int ThisLevel,
                              int TotalStarParticleCountPrevious[], int SmartStarID);
  static int SetFlaggingField(LevelHierarchyEntry *LevelArray[], int level, int TopGridDims[],
                              int ActiveParticleID);

  static int SmartStarParticleFeedback(FLOAT dx, LevelHierarchyEntry *LevelArray[], int ThisLevel,
                                       int SmartStarID);

  static int InitializeParticleType();
  void SmartMerge(ActiveParticleType_SmartStar *a);
  void AssignMassFromIMF();
  int CalculateAccretedAngularMomentum();
  int SmartStarAddFeedbackSphere();
  int DetermineSEDParameters(FLOAT Time, FLOAT dx);
  FLOAT ComputeFeedbackRadius(FLOAT Time, FLOAT dx, Real LengthUnits, Real TimeUnits) const;
  ENABLED_PARTICLE_ID_ACCESSOR
  bool IsARadiationSource(FLOAT Time);

  Real CurrentAccretionRate() const {
    if (TimeIndex >= 0 && static_cast<std::size_t>(TimeIndex) < AccretionRate.size()) {
      return AccretionRate[static_cast<std::size_t>(TimeIndex)];
    }
    return Real(0.0);
  }

  Real CurrentAccretionRateTime() const {
    if (TimeIndex >= 0 && static_cast<std::size_t>(TimeIndex) < AccretionRateTime.size()) {
      return AccretionRateTime[static_cast<std::size_t>(TimeIndex)];
    }
    return BirthTime;
  }

  void PushAccretionSample(Real rate, Real sample_time) {
    AccretionRate.push_back(rate);
    AccretionRateTime.push_back(sample_time);
    TimeIndex = static_cast<int>(AccretionRate.size()) - 1;
  }

  // sink helper routines

  static int Accrete(FLOAT dx, LevelHierarchyEntry *LevelArray[], int ThisLevel, int SmartStarID);

  static int UpdateAccretionRateStats(FLOAT dx, LevelHierarchyEntry *LevelArray[], int ThisLevel,
                                      int SmartStarID);

  static int UpdateRadiationLifetimes(FLOAT dx, LevelHierarchyEntry *LevelArray[], int ThisLevel,
                                      int SmartStarID);

  static int RemoveMassFromGridAfterFormation(FLOAT dx, LevelHierarchyEntry *LevelArray[],
                                              int ThisLevel, int SmartStarID);

  static Real EjectedMassThreshold;
  FLOAT AccretionRadius;  // in units of CellWidth on the maximum refinement level
  static double LuminosityPerSolarMass;
  static int RadiationSEDNumberOfBins;
  static Real *RadiationEnergyBins;
  static Real *RadiationSED;
  double RadiationLifetime, StellarAge;
  //float acc[3];
  int ParticleClass;

  std::vector<Real> AccretionRate;
  std::vector<Real> AccretionRateTime;
  int TimeIndex;
  Real oldmass;  //To calculate accmass do accmass = mass - oldmass; oldmass = mass;

  static int FeedbackDistTotalCells, FeedbackDistRadius, FeedbackDistCellStep;
  Real NotEjectedMass, eta_disk, mass_in_accretion_sphere, MassToBeEjected;
  Real SMSEjectedMass;  // Cumulative SMS wind/envelope mass ejected [Msun] (AMR-level invariant)
  Real beta_jet, epsilon_deltat;
  Real Accreted_angmom[MAX_DIMENSION];
  Real InfluenceRadius;
  FLOAT LastStellarEvalTime;
  static std::vector<ParticleAttributeHandler *> AttributeHandlers;
};

int CalculateAccretedAngularMomentum();

// Post-step driver executed collectively on MaximumRefinementLevel after hydro evolution.
// Orchestrates newborn mass removal, 2-pass spatial-hash + 1-hop NBX FOF merging (with
// SmartMerge older-ID swap), multi-grid accretion, accretion-rate statistics, radiation
// lifetime updates, collective low-mass deletion (< 1e-10 code mass), and feedback plus
// PISN deletion. Returns early when no SmartStar particles exist globally on the hierarchy.
template <class active_particle_class>
int ActiveParticleType_SmartStar::AfterEvolveLevel(HierarchyEntry *Grids[], TopGridData *MetaData,
                                                   int NumberOfGrids,
                                                   LevelHierarchyEntry *LevelArray[], int ThisLevel,
                                                   int TotalStarParticleCountPrevious[],
                                                   int SmartStarID) {
  /* SmartStar particles live on the maximum refinement level.  If we are on a lower level, this does not concern us */

  if (ThisLevel == MaximumRefinementLevel) {
    auto &ap_table = enzo::particles::RankActiveParticleTable::instance();
    if (ap_table.global_count(LevelArray, SmartStarID) == 0)
      return SUCCESS;

    const FLOAT dx = ActiveParticleType::FinestLevelCellWidth(MetaData);

    /* Remove mass from grid for newly formed particles */
    if (RemoveMassFromGridAfterFormation(dx, LevelArray, ThisLevel, SmartStarID) == FAIL) {
      ENZO_FAIL("SmartStar RemoveMassFromGridAfterFormation failed.\n");
    }

    const int n_before_merge = ap_table.global_count(LevelArray, SmartStarID);
    if (n_before_merge == 0)
      return SUCCESS;

    if (debug) {
      enzo::print("Number of particles before merging: {}\n", n_before_merge);
    }

    /* Distributed 2-pass spatial-hash + 1-hop NBX FOF merge (preserving SmartMerge older-ID swap) */
    const Real MergingRadius = static_cast<Real>(
        FLOAT(1.5) * LevelArray[ThisLevel]->GridData->GetCellWidth(0, 0) * ACCRETIONRADIUS);
    if (ap_table.double_fof_merge(LevelArray, ThisLevel, SmartStarID, MergingRadius,
                                  [](ActiveParticleType *a, ActiveParticleType *b) {
                                    static_cast<active_particle_class *>(a)->SmartMerge(
                                        static_cast<active_particle_class *>(b));
                                  }) == FAIL) {
      return FAIL;
    }

    if (ap_table.global_count(LevelArray, SmartStarID) == 0)
      return SUCCESS;

    /* Distributed multi-grid accretion via DistributedSphereEngine */
    if (Accrete(dx, LevelArray, ThisLevel, SmartStarID) == FAIL)
      ENZO_FAIL("SmartStar Particle accretion failed. \n");

    if (UpdateAccretionRateStats(dx, LevelArray, ThisLevel, SmartStarID) == FAIL)
      ENZO_FAIL("Failed to update accretion rate stats. \n");

    if (UpdateRadiationLifetimes(dx, LevelArray, ThisLevel, SmartStarID) == FAIL)
      ENZO_FAIL("Failed to update radiation lifetimes. \n");

    /* Collectively delete and log any particles whose mass fell below 1e-10
       (even when SmartStarFeedback == FALSE). */
    {
      const FLOAT cur_time = LevelArray[ThisLevel]->GridData->ReturnTime();
      Real du = 1, lu = 1, tu = 1, tiu = 1, vu = 1;
      GetUnits(&du, &lu, &tu, &tiu, &vu, cur_time);
      const double mconv_msun = static_cast<double>(dx * dx * dx) * static_cast<double>(du) *
                                std::pow(static_cast<double>(lu), 3) / SolarMass;
      std::vector<enzo::particles::ActiveParticleRemovalAction> low_mass_rem;
      for (ActiveParticleType *base_ap : ap_table.entries(SmartStarID)) {
        if (base_ap != nullptr && base_ap->ReturnMass() < 1.0e-10) {
          enzo::particles::ActiveParticleRemovalAction act{};
          act.id = base_ap->ReturnID();
          act.merged_into_id = -1;
          act.death_time = cur_time;
          act.pre_death_mass_msun = static_cast<Real>(base_ap->ReturnMass() * mconv_msun);
          act.pre_death_code_mass = static_cast<Real>(base_ap->ReturnMass());
          act.enabled_type_id = SmartStarID;
          act.reason = enzo::particles::ParticleDeletionReason::kExplicitRemoval;
          low_mass_rem.push_back(act);
        }
      }
      ap_table.apply_removals_collective(low_mass_rem, LevelArray, ThisLevel);
    }

    if (ap_table.global_count(LevelArray, SmartStarID) == 0)
      return SUCCESS;

    /* Distributed multi-grid feedback + PISN true deletion */
    if (SmartStarParticleFeedback(dx, LevelArray, ThisLevel, SmartStarID) == FAIL)
      ENZO_FAIL("SmartStar Particle Feedback failed. \n");
  }

  return SUCCESS;
}

/* Calculate the Innermost stable orbit (Abramowicz & Fragile (2013) Eqn 32) */
Real R_ISCO(Real a) {
  Real z1 = 1 + enzo::pow((1 - a * a), 1.0 / 3.0) *
                    (enzo::pow((1 + a), 1.0 / 3.0) + enzo::pow((1 - a), 1.0 / 3.0));
  Real z2 = sqrt(3 * a * a + z1 * z1);
  Real Z = 3 + z2 - sqrt((3 - z1) * (3 + z1 + 2 * z2));
  return Z;
}
Real MadauFit(Real a, Real mdot, Real medddot);

#endif  // ACTIVE_PARTICLE_SMART_STAR_H_
