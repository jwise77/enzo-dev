#ifndef ACTIVE_PARTICLE_GALAXY_PARTICLE_H_
#define ACTIVE_PARTICLE_GALAXY_PARTICLE_H_

/***********************************************************************
/
/  GALAXY PARTICLE TYPE
/
/  written by: Stephen Skory
/  date:       August, 2012
/
/  PURPOSE:
/
************************************************************************/

#include <vector>
#include "preincludes.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "EventHooks.h"
#include "ActiveParticle.h"
#include "particles/RankActiveParticleTable.h"

class ActiveParticleType_GalaxyParticle : public ActiveParticleType {
 public:
  // Constructors
  ActiveParticleType_GalaxyParticle(void) : ActiveParticleType() {
    Radius = 0;
    initialized = 0;
  };
  ActiveParticleType_GalaxyParticle(ActiveParticleType_GalaxyParticle *part)
      : ActiveParticleType(static_cast<ActiveParticleType *>(part)) {
    Radius = part->Radius;
    initialized = part->initialized;
  };
  ActiveParticleType *clone() {
    return static_cast<ActiveParticleType *>(new ActiveParticleType_GalaxyParticle(this));
  }
  // Static members
  static int EvaluateFormation(grid *thisgrid_orig, ActiveParticleFormationData &data);
  static void DescribeSupplementalData(ActiveParticleFormationDataFlags &flags);
  template <class active_particle_class>
  static int BeforeEvolveLevel(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                               LevelHierarchyEntry *LevelArray[], int ThisLevel,
                               bool CallEvolvePhotons, int TotalStarParticleCountPrevious[],
                               int GalaxyParticleID);
  template <class active_particle_class>
  static int AfterEvolveLevel(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                              LevelHierarchyEntry *LevelArray[], int ThisLevel,
                              int TotalStarParticleCountPrevious[], int GalaxyParticleID);
  template <class active_particle_class>
  static int DepositMass(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                         LevelHierarchyEntry *LevelArray[], int ThisLevel, int GalaxyParticleID);
  static int SetFlaggingField(LevelHierarchyEntry *LevelArray[], int level, int TopGridDims[],
                              int ActiveParticleID);

  // Galaxy Particle helper routines.
  static int SubtractMassFromGrid(int nParticles,
                                  ActiveParticleList<ActiveParticleType> &ParticleList,
                                  LevelHierarchyEntry *LevelArray[], FLOAT dx, int ThisLevel);
  static int InitializeParticleType(void);
  static int LoadCycleFormationTable(int cycle);
  static void GatherGlobalGalaxyParticles(LevelHierarchyEntry *LevelArray[], int GalaxyParticleID,
                                          ActiveParticleList<ActiveParticleType> &OutList);
  static int GalaxyParticleFeedback(int nParticles,
                                    ActiveParticleList<ActiveParticleType> &ParticleList, FLOAT dx,
                                    LevelHierarchyEntry *LevelArray[], int ThisLevel,
                                    FLOAT period[3]);

  static int GalaxyParticleGravity(int nParticles,
                                   ActiveParticleList<ActiveParticleType> &ParticleList, FLOAT dx,
                                   LevelHierarchyEntry *LevelArray[], int ThisLevel,
                                   FLOAT period[3]);

  static std::vector<ParticleAttributeHandler *> AttributeHandlers;
  ENABLED_PARTICLE_ID_ACCESSOR

  // Galaxy Particle specific stuff.
  Real Radius;
  int initialized;  // Unused right now...
};

// Preloads the root-grid cycle formation table (gpNNNN.txt) once per cycle.
// Collective across MPI ranks via LoadCycleFormationTable (rank-0 read + broadcast);
// hook arguments other than LevelCycleCount[0] are unused by this particle type.
template <class active_particle_class>
int ActiveParticleType_GalaxyParticle::BeforeEvolveLevel(HierarchyEntry *Grids[],
                                                         TopGridData *MetaData, int NumberOfGrids,
                                                         LevelHierarchyEntry *LevelArray[],
                                                         int ThisLevel, bool CallEvolvePhotons,
                                                         int TotalStarParticleCountPrevious[],
                                                         int GalaxyParticleID) {
  return LoadCycleFormationTable(LevelCycleCount[0]);
}

// Applies galaxy-particle feedback across finest-level grids overlapping each particle.
// No-op on coarser levels or when global_count is zero; on MaximumRefinementLevel it
// gathers all particles collectively via GatherGlobalGalaxyParticles, computes finest-level
// cell width dx and box period[3] in code length units, and invokes GalaxyParticleFeedback
// (collective distribution of ALL_FIELDS feedback zones).
template <class active_particle_class>
int ActiveParticleType_GalaxyParticle::AfterEvolveLevel(HierarchyEntry *Grids[],
                                                        TopGridData *MetaData, int NumberOfGrids,
                                                        LevelHierarchyEntry *LevelArray[],
                                                        int ThisLevel,
                                                        int TotalStarParticleCountPrevious[],
                                                        int GalaxyParticleID) {
  /* Galaxy particles live on the maximum refinement level.
     If we are on a lower level, this does not concern us */

  if (ThisLevel == MaximumRefinementLevel) {
    const int nParticles = enzo::particles::RankActiveParticleTable::instance().global_count(
        LevelArray, GalaxyParticleID);
    if (nParticles == 0)
      return SUCCESS;

    ActiveParticleList<ActiveParticleType> ParticleList;
    GatherGlobalGalaxyParticles(LevelArray, GalaxyParticleID, ParticleList);

    FLOAT dx = ActiveParticleType::FinestLevelCellWidth(MetaData);
    FLOAT period[3];
    for (int dim = 0; dim < 3; dim++) {
      period[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
    }

    /* Apply feedback */
    if (GalaxyParticleFeedback(ParticleList.size(), ParticleList, dx, LevelArray, ThisLevel,
                               period) == FAIL)
      ENZO_FAIL("Galaxy Particle Feedback failed. \n");
  }

  return SUCCESS;
}

// Deposits galaxy-particle mass onto GRAVITATING_MASS_FIELD on the finest AMR level.
// No-op on coarser levels or when global_count is zero; on MaximumRefinementLevel it
// gathers all particles collectively via GatherGlobalGalaxyParticles, computes finest-level
// cell width dx and box period[3] in code length units, and invokes GalaxyParticleGravity
// (collective distribution of GRAVITATING_MASS_FIELD zones).
template <class active_particle_class>
int ActiveParticleType_GalaxyParticle::DepositMass(HierarchyEntry *Grids[], TopGridData *MetaData,
                                                   int NumberOfGrids,
                                                   LevelHierarchyEntry *LevelArray[], int ThisLevel,
                                                   int GalaxyParticleID) {
  if (ThisLevel == MaximumRefinementLevel) {
    const int nParticles = enzo::particles::RankActiveParticleTable::instance().global_count(
        LevelArray, GalaxyParticleID);
    if (nParticles == 0)
      return SUCCESS;

    ActiveParticleList<ActiveParticleType> ParticleList;
    GatherGlobalGalaxyParticles(LevelArray, GalaxyParticleID, ParticleList);

    FLOAT dx = ActiveParticleType::FinestLevelCellWidth(MetaData);
    FLOAT period[3];
    for (int dim = 0; dim < 3; dim++) {
      period[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
    }

    /* Apply gravity */
    if (GalaxyParticleGravity(ParticleList.size(), ParticleList, dx, LevelArray, ThisLevel,
                              period) == FAIL)
      ENZO_FAIL("Galaxy Particle Gravity failed. \n");
  }

  return SUCCESS;
}

#endif  // ACTIVE_PARTICLE_GALAXY_PARTICLE_H_
