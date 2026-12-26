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
#include "particles/RankActiveParticleTable.h"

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

  static int Accrete(int AccretionRadius, FLOAT dx, LevelHierarchyEntry *LevelArray[],
                     int ThisLevel, int AccretingParticleID);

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

// Post-level hook active only on MaximumRefinementLevel when at least one accreting particle
// exists globally. Runs distributed 2-pass spatial-hash + 1-hop NBX FOF merging with linking
// length LinkingLength * dx_finest, re-checks global count, and executes multi-grid Bondi-Hoyle
// accretion via Accrete (aborting via ENZO_FAIL on failure). Host-only; MPI-collective.
template <class active_particle_class>
int ActiveParticleType_AccretingParticle::AfterEvolveLevel(HierarchyEntry *Grids[],
                                                           TopGridData *MetaData, int NumberOfGrids,
                                                           LevelHierarchyEntry *LevelArray[],
                                                           int ThisLevel,
                                                           int TotalStarParticleCountPrevious[],
                                                           int AccretingParticleID) {
  /* Accreting particles live on the maximum refinement level.  If we are on a lower level, this does not concern us */

  if (ThisLevel == MaximumRefinementLevel) {
    auto &ap_table = enzo::particles::RankActiveParticleTable::instance();
    if (ap_table.global_count(LevelArray, AccretingParticleID) == 0)
      return SUCCESS;

    const FLOAT dx = ActiveParticleType::FinestLevelCellWidth(MetaData);

    /* Distributed 2-pass spatial-hash + 1-hop NBX FOF merge with true deletion */
    if (ap_table.double_fof_merge(
            LevelArray, ThisLevel, AccretingParticleID, static_cast<Real>(LinkingLength * dx),
            [](ActiveParticleType *a, ActiveParticleType *b) { a->Merge(b); }) == FAIL) {
      return FAIL;
    }

    if (ap_table.global_count(LevelArray, AccretingParticleID) == 0)
      return SUCCESS;

    /* Distributed multi-grid Gaussian accretion via DistributedSphereEngine */
    if (Accrete(AccretionRadius, dx, LevelArray, ThisLevel, AccretingParticleID) == FAIL)
      ENZO_FAIL("Accreting Particle accretion failed. \n");
  }

  return SUCCESS;
}
