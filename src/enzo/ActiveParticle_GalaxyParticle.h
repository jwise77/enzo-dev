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
  static Eint EvaluateFormation(grid *thisgrid_orig, ActiveParticleFormationData &data);
  static void DescribeSupplementalData(ActiveParticleFormationDataFlags &flags);
  static Eint EvaluateFeedback(grid *thisgrid_orig, ActiveParticleFormationData &data);
  template <class active_particle_class>
  static Eint BeforeEvolveLevel(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                                LevelHierarchyEntry *LevelArray[], Eint ThisLevel,
                                bool CallEvolvePhotons, Eint TotalStarParticleCountPrevious[],
                                Eint GalaxyParticleID);
  template <class active_particle_class>
  static Eint AfterEvolveLevel(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                               LevelHierarchyEntry *LevelArray[], Eint ThisLevel,
                               Eint TotalStarParticleCountPrevious[], Eint GalaxyParticleID);
  template <class active_particle_class>
  static Eint DepositMass(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                          LevelHierarchyEntry *LevelArray[], Eint ThisLevel, Eint GalaxyParticleID);
  static Eint SetFlaggingField(LevelHierarchyEntry *LevelArray[], Eint level, Eint TopGridDims[],
                               Eint ActiveParticleID);

  static Eint ResetAcceleration(Real *ActiveParticleAcceleration);
  static Eint CreateParticle(grid *thisgrid_orig, ActiveParticleFormationData &supp_data,
                             Eint particle_index);
  // Galaxy Particle helper routines.
  static Eint SubtractMassFromGrid(Eint nParticles,
                                   ActiveParticleList<ActiveParticleType> &ParticleList,
                                   LevelHierarchyEntry *LevelArray[], FLOAT dx, Eint ThisLevel);
  static Eint InitializeParticleType(void);
  static Eint LoadCycleFormationTable(Eint cycle);
  static Eint GalaxyParticleFeedback(Eint nParticles,
                                     ActiveParticleList<ActiveParticleType> &ParticleList, FLOAT dx,
                                     LevelHierarchyEntry *LevelArray[], Eint ThisLevel,
                                     FLOAT period[3]);

  static Eint GalaxyParticleGravity(Eint nParticles,
                                    ActiveParticleList<ActiveParticleType> &ParticleList, FLOAT dx,
                                    LevelHierarchyEntry *LevelArray[], Eint ThisLevel,
                                    FLOAT period[3]);

  static std::vector<ParticleAttributeHandler *> AttributeHandlers;
  ENABLED_PARTICLE_ID_ACCESSOR

  // Galaxy Particle specific stuff.
  Real Radius;
  Eint initialized;  // Unused right now...
};

Eint GenerateGridArray(LevelHierarchyEntry *LevelArray[], Eint level, HierarchyEntry **Grids[]);
Eint AssignActiveParticlesToGrids(ActiveParticleList<ActiveParticleType> &ParticleList,
                                  Eint nParticles, LevelHierarchyEntry *LevelArray[]);

template <class active_particle_class>
Eint ActiveParticleType_GalaxyParticle::BeforeEvolveLevel(HierarchyEntry *Grids[],
                                                          TopGridData *MetaData, Eint NumberOfGrids,
                                                          LevelHierarchyEntry *LevelArray[],
                                                          Eint ThisLevel, bool CallEvolvePhotons,
                                                          Eint TotalStarParticleCountPrevious[],
                                                          Eint GalaxyParticleID) {
  return LoadCycleFormationTable(LevelCycleCount[0]);
}

template <class active_particle_class>
Eint ActiveParticleType_GalaxyParticle::AfterEvolveLevel(HierarchyEntry *Grids[],
                                                         TopGridData *MetaData, Eint NumberOfGrids,
                                                         LevelHierarchyEntry *LevelArray[],
                                                         Eint ThisLevel,
                                                         Eint TotalStarParticleCountPrevious[],
                                                         Eint GalaxyParticleID) {
  /* Galaxy particles live on the maximum refinement level.
     If we are on a lower level, this does not concern us */

  if (ThisLevel == MaximumRefinementLevel) {
    /* Generate a list of all galaxy particles in the simulation box */
    Eint nParticles;
    ActiveParticleList<ActiveParticleType> ParticleList;

    ActiveParticleFindAll(LevelArray, &nParticles, GalaxyParticleID, ParticleList);

    /* Return if there are no galaxy particles */

    if (nParticles == 0)
      return SUCCESS;

    /* Calculate CellWidth on maximum refinement level */

    // This assumes a cubic box and may not work for simulations with
    // MinimumMassForRefinementLevelExponent
    FLOAT dx =
        (DomainRightEdge[0] - DomainLeftEdge[0]) /
        (MetaData->TopGridDims[0] * enzo::pow(FLOAT(RefineBy), FLOAT(MaximumRefinementLevel)));
    // Find the period of the box.
    // I'm going to be cheap here because galaxy particles are only ever
    // meant to be run in 3D.
    FLOAT period[3];
    for (Eint dim = 0; dim < 3; dim++) {
      period[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
    }

    /* Apply feedback */
    if (GalaxyParticleFeedback(nParticles, ParticleList, dx, LevelArray, ThisLevel, period) == FAIL)
      ENZO_FAIL("Galaxy Particle Feedback failed. \n");
  }

  return SUCCESS;
}

template <class active_particle_class>
Eint ActiveParticleType_GalaxyParticle::DepositMass(HierarchyEntry *Grids[], TopGridData *MetaData,
                                                    Eint NumberOfGrids,
                                                    LevelHierarchyEntry *LevelArray[],
                                                    Eint ThisLevel, Eint GalaxyParticleID) {
  if (ThisLevel == MaximumRefinementLevel) {
    /* Generate a list of all galaxy particles in the simulation box */
    Eint nParticles;
    ActiveParticleList<ActiveParticleType> ParticleList;

    ActiveParticleFindAll(LevelArray, &nParticles, GalaxyParticleID, ParticleList);

    /* Return if there are no galaxy particles */

    if (nParticles == 0)
      return SUCCESS;

    /* Calculate CellWidth on maximum refinement level */

    // This assumes a cubic box and may not work for simulations with
    // MinimumMassForRefinementLevelExponent
    FLOAT dx =
        (DomainRightEdge[0] - DomainLeftEdge[0]) /
        (MetaData->TopGridDims[0] * enzo::pow(FLOAT(RefineBy), FLOAT(MaximumRefinementLevel)));
    // Find the period of the box.
    // I'm going to be cheap here because galaxy particles are only ever
    // meant to be run in 3D.
    FLOAT period[3];
    for (Eint dim = 0; dim < 3; dim++) {
      period[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
    }

    /* Apply feedback */
    if (GalaxyParticleGravity(nParticles, ParticleList, dx, LevelArray, ThisLevel, period) == FAIL)
      ENZO_FAIL("Galaxy Particle Gravity failed. \n");
  }

  return SUCCESS;
}
