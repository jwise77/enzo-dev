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
#include "FofLib.h"
#define DEBUG 0
/* Every how many times will the accretion rate be updated */
#define FREQUENCY 100
#define MAXACCRETIONRADIUS 128 /* Times the minimum cell width */
#define ACCRETIONRADIUS 4
#define NUMRADIATIONBINS 5
#define CRITICAL_ACCRETION_RATE 0.04  //Msolar/yr
#define TIMEGAP 900                   //yrs
/* Prototypes */

static Real R_ISCO(Real a);
//Particle Classes
#define POPIII 0
#define SMS 1
#define BH 2

//Accretion Modes
#define SPHERICAL_BONDI_HOYLE_FORMALISM 1
#define ANGULAR_MOMENTUM_LIMITED_ACCRETION 4
#define SPHERICAL_BONDI_HOYLE_FORMALISM_WITH_VORTICITY 5
#define VISCOUS_ANGULAR_MOMENTUM_TRANSPORT 6
#define ALPHA_DISK_CEN_2012 7
#define CONVERGING_MASS_FLOW 8

class ActiveParticleType_SmartStar : public ActiveParticleType {
 public:
  // Constructors
  ActiveParticleType_SmartStar(void) : ActiveParticleType() {
    AccretionRadius = -1;
    ParticleClass = 0;
    NotEjectedMass = 0;
    MassToBeEjected = 0;
    eta_disk = 1 - sqrt(1 - 2.0 / (3.0 * R_ISCO(SmartStarSpin)));
    mass_in_accretion_sphere = 0;
    epsilon_deltat = 1.0;
    beta_jet = 0.0;
    for (Eint i = 0; i < 3; i++) {
      Accreted_angmom[i] = 0.0;
    }
    TimeIndex = -1;
    oldmass = -1;
    for (Eint i = 0; i < NTIMES; i++) {
      AccretionRateTime[i] = -222222;
      AccretionRate[i] = -222222;
    }
  };
  ActiveParticleType_SmartStar(ActiveParticleType_SmartStar *part)
      : ActiveParticleType(static_cast<ActiveParticleType *>(part)) {
    AccretionRadius = part->AccretionRadius;
    ParticleClass = part->ParticleClass;
    for (Eint i = 0; i < 3; i++) {
      Accreted_angmom[i] = 0.0;
    }

    TimeIndex = part->TimeIndex;
    oldmass = part->oldmass;
    for (Eint i = 0; i < NTIMES; i++) {
      AccretionRateTime[i] = part->AccretionRateTime[i];
      AccretionRate[i] = part->AccretionRate[i];
    }
    NotEjectedMass = part->NotEjectedMass;
    MassToBeEjected = part->MassToBeEjected;
    eta_disk = 1 - sqrt(1 - 2.0 / (3.0 * R_ISCO(SmartStarSpin)));
    epsilon_deltat = part->epsilon_deltat;
    beta_jet = part->beta_jet;
    mass_in_accretion_sphere = part->mass_in_accretion_sphere;
  };
  ActiveParticleType *clone() {
    return static_cast<ActiveParticleType *>(new ActiveParticleType_SmartStar(this));
  };
  static Eint EvaluateFormation(grid *thisgrid_orig, ActiveParticleFormationData &data);
  static void DescribeSupplementalData(ActiveParticleFormationDataFlags &flags);
  static Eint EvaluateFeedback(grid *thisgrid_orig, ActiveParticleFormationData &data);
  template <class active_particle_class>
  static Eint BeforeEvolveLevel(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                                LevelHierarchyEntry *LevelArray[], Eint ThisLevel,
                                bool CallEvolvePhotons, Eint TotalStarParticleCountPrevious[],
                                Eint SmartStarID);
  template <class active_particle_class>
  static Eint AfterEvolveLevel(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                               LevelHierarchyEntry *LevelArray[], Eint ThisLevel,
                               Eint TotalStarParticleCountPrevious[], Eint SmartStarID);
  static Eint SetFlaggingField(LevelHierarchyEntry *LevelArray[], Eint level, Eint TopGridDims[],
                               Eint ActiveParticleID);

  static Eint SmartStarParticleFeedback(Eint nParticles,
                                        ActiveParticleList<ActiveParticleType> &ParticleList,
                                        FLOAT dx, LevelHierarchyEntry *LevelArray[],
                                        Eint ThisLevel);

  static Eint InitializeParticleType();
  void SmartMerge(ActiveParticleType_SmartStar *a);
  Eint CalculateAccretedAngularMomentum();
  Eint SmartStarAddFeedbackSphere();
  ENABLED_PARTICLE_ID_ACCESSOR
  bool IsARadiationSource(FLOAT Time);

  // sink helper routines

  static Eint Accrete(Eint nParticles, ActiveParticleList<ActiveParticleType> &ParticleList,
                      FLOAT AccretionRadius, FLOAT dx, LevelHierarchyEntry *LevelArray[],
                      Eint ThisLevel);

  static Eint UpdateAccretionRateStats(Eint nParticles,
                                       ActiveParticleList<ActiveParticleType> &ParticleList,
                                       FLOAT dx, LevelHierarchyEntry *LevelArray[], Eint ThisLevel);

  static Real EjectedMassThreshold;
  FLOAT AccretionRadius;  // in units of CellWidth on the maximum refinement level
  static Eint RadiationParticle;
  static double LuminosityPerSolarMass;
  static Eint RadiationSEDNumberOfBins;
  static Real *RadiationEnergyBins;
  static Real *RadiationSED;
  static Real RadiationLifetime;
  //float acc[3];
  Eint ParticleClass;

  Real AccretionRate[NTIMES];
  Real AccretionRateTime[NTIMES];
  Eint TimeIndex;
  Real oldmass;  //To calculate accmass do accmass = mass - oldmass; oldmass = mass;

  static Eint FeedbackDistTotalCells, FeedbackDistRadius, FeedbackDistCellStep;
  Real NotEjectedMass, eta_disk, mass_in_accretion_sphere, MassToBeEjected;
  Real beta_jet, epsilon_deltat;
  Real Accreted_angmom[MAX_DIMENSION];
  static std::vector<ParticleAttributeHandler *> AttributeHandlers;
};

Eint CalculateAccretedAngularMomentum();

template <class active_particle_class>
Eint ActiveParticleType_SmartStar::AfterEvolveLevel(HierarchyEntry *Grids[], TopGridData *MetaData,
                                                    Eint NumberOfGrids,
                                                    LevelHierarchyEntry *LevelArray[],
                                                    Eint ThisLevel,
                                                    Eint TotalStarParticleCountPrevious[],
                                                    Eint SmartStarID) {
  /* SmartStar particles live on the maximum refinement level.  If we are on a lower level, this does not concern us */

  if (ThisLevel == MaximumRefinementLevel) {
    /* Generate a list of all sink particles in the simulation box */
    Eint nParticles = 0, NumberOfMergedParticles = 0;
    ActiveParticleList<ActiveParticleType> ParticleList;
    FLOAT accradius = -10.0;  //dummy

    ActiveParticleFindAll(LevelArray, &nParticles, SmartStarID, ParticleList);

    /* Return if there are no smartstar particles */

    if (nParticles == 0)
      return SUCCESS;

    /* Calculate CellWidth on maximum refinement level */

    // This assumes a cubic box and may not work for simulations with MinimumMassForRefinementLevelExponent
    FLOAT dx = ActiveParticleType::FinestLevelCellWidth(MetaData);

    /* Do double FOF merging and reassign particles to grids */
    const FLOAT MergingRadius =
        (LevelArray[ThisLevel]->GridData->GetCellWidth(0, 0) * ACCRETIONRADIUS) * 3.0;
    if (ActiveParticleHelpers::DoubleMergeAndAssignToGrids<active_particle_class>(
            nParticles, NumberOfMergedParticles, ParticleList, MergingRadius, LevelArray, ThisLevel,
            SmartStarID,
            [](active_particle_class *a, active_particle_class *b) { a->SmartMerge(b); }) == FAIL) {
      return FAIL;
    }

    /* Do accretion */

    if (Accrete(nParticles, ParticleList, accradius, dx, LevelArray, ThisLevel) == FAIL)
      ENZO_FAIL("SmartStar Particle accretion failed. \n");

    if (UpdateAccretionRateStats(nParticles, ParticleList, dx, LevelArray, ThisLevel) == FAIL)
      ENZO_FAIL("Failed to update accretion rate stats. \n");

    /* Apply feedback */
    if (SmartStarParticleFeedback(nParticles, ParticleList, dx, LevelArray, ThisLevel) == FAIL)
      ENZO_FAIL("SmartStar Particle Feedback failed. \n");
    /* This applies all of the updates made above */
    if (AssignActiveParticlesToGrids(ParticleList, NumberOfMergedParticles, LevelArray) == FAIL)
      return FAIL;

    ParticleList.clear();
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
