/***********************************************************************
/
/ Accreting Particle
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
#include "FofLib.h"

/* Prototypes */

class ActiveParticleType_AccretingParticle : public ActiveParticleType {
 public:
  // Constructors
  ActiveParticleType_AccretingParticle(void) : ActiveParticleType() { AccretionRate = 0; };
  ActiveParticleType_AccretingParticle(ActiveParticleType_AccretingParticle *part)
      : ActiveParticleType(static_cast<ActiveParticleType *>(part)) {
    AccretionRate = part->AccretionRate;
  };
  ActiveParticleType *clone() {
    return static_cast<ActiveParticleType *>(new ActiveParticleType_AccretingParticle(this));
  };
  static int EvaluateFormation(grid *thisgrid_orig, ActiveParticleFormationData &data);
  static void DescribeSupplementalData(ActiveParticleFormationDataFlags &flags);
  static int EvaluateFeedback(grid *thisgrid_orig, ActiveParticleFormationData &data);
  template <class active_particle_class>
  static int BeforeEvolveLevel(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                               LevelHierarchyEntry *LevelArray[], int ThisLevel,
                               bool CallEvolvePhotons, int TotalStarParticleCountPrevious[],
                               int AccretingParticleID);
  template <class active_particle_class>
  static int AfterEvolveLevel(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                              LevelHierarchyEntry *LevelArray[], int ThisLevel,
                              int TotalStarParticleCountPrevious[], int AccretingParticleID);
  static int SetFlaggingField(LevelHierarchyEntry *LevelArray[], int level, int TopGridDims[],
                              int ActiveParticleID);
  static int InitializeParticleType();
  ENABLED_PARTICLE_ID_ACCESSOR
  bool IsARadiationSource(FLOAT Time);

  // sink helper routines

  static int Accrete(int nParticles, ActiveParticleList<ActiveParticleType> &ParticleList,
                     int AccretionRadius, FLOAT dx, LevelHierarchyEntry *LevelArray[],
                     int ThisLevel);

  static int AccreteOntoAccretingParticle(grid *AccretionZone,
                                          ActiveParticleType_AccretingParticle *ThisParticle,
                                          FLOAT AccretionRadius);

  static Real OverflowFactor;
  static int AccretionRadius;  // in units of CellWidth on the maximum refinement level
  static int LinkingLength;    // Should be equal to AccretionRadius
  static int RadiationParticle;
  static double LuminosityPerSolarMass;
  static int RadiationSEDNumberOfBins;
  static Real *RadiationEnergyBins;
  static Real *RadiationSED;
  static Real RadiationLifetime;
  Real AccretionRate;
  static std::vector<ParticleAttributeHandler *> AttributeHandlers;
};

template <class active_particle_class>
int ActiveParticleType_AccretingParticle::AfterEvolveLevel(HierarchyEntry *Grids[],
                                                           TopGridData *MetaData, int NumberOfGrids,
                                                           LevelHierarchyEntry *LevelArray[],
                                                           int ThisLevel,
                                                           int TotalStarParticleCountPrevious[],
                                                           int AccretingParticleID) {
  /* Accreting particles live on the maximum refinement level.  If we are on a lower level, this does not concern us */

  if (ThisLevel == MaximumRefinementLevel) {
    /* Generate a list of all sink particles in the simulation box */
    int nParticles = 0, NumberOfMergedParticles = 0;
    ActiveParticleList<ActiveParticleType> ParticleList;

    ActiveParticleFindAll(LevelArray, &nParticles, AccretingParticleID, ParticleList);

    /* Return if there are no accreting particles */

    if (nParticles == 0)
      return SUCCESS;

    /* Calculate CellWidth on maximum refinement level */

    // This assumes a cubic box and may not work for simulations with MinimumMassForRefinementLevelExponent
    FLOAT dx = ActiveParticleType::FinestLevelCellWidth(MetaData);

    /* Do double FOF merging and reassign particles to grids */
    if (ActiveParticleHelpers::DoubleMergeAndAssignToGrids<active_particle_class>(
            nParticles, NumberOfMergedParticles, ParticleList, LinkingLength * dx, LevelArray,
            ThisLevel, AccretingParticleID,
            [](active_particle_class *a, active_particle_class *b) { a->Merge(b); }) == FAIL) {
      return FAIL;
    }

    /* Do accretion */
    if (Accrete(nParticles, ParticleList, AccretionRadius, dx, LevelArray, ThisLevel) == FAIL)
      ENZO_FAIL("Accreting Particle accretion failed. \n");

    if (AssignActiveParticlesToGrids(ParticleList, nParticles, LevelArray) == FAIL)
      return FAIL;

    ParticleList.clear();
  }

  return SUCCESS;
}
