/***********************************************************************
/
/  SPRINGEL & HERNQUIST STAR FORMATION
/
/  written by: Stephen Skory
/  date:       October, 2011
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

#include "phys_constants.h"

class ActiveParticleType_SpringelHernquist : public ActiveParticleType {
 public:
  // Constructors
  ActiveParticleType_SpringelHernquist(void) : ActiveParticleType() {};
  ActiveParticleType_SpringelHernquist(ActiveParticleType_SpringelHernquist *part)
      : ActiveParticleType(static_cast<ActiveParticleType *>(part)) {};
  ActiveParticleType *clone() {
    return static_cast<ActiveParticleType *>(new ActiveParticleType_SpringelHernquist(this));
  };

  // Static members
  static Eint EvaluateFormation(grid *thisgrid_orig, ActiveParticleFormationData &data);
  static void DescribeSupplementalData(ActiveParticleFormationDataFlags &flags);
  static Eint EvaluateFeedback(grid *thisgrid_orig, ActiveParticleFormationData &data);
  template <class active_particle_class>
  static Eint BeforeEvolveLevel(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                                LevelHierarchyEntry *LevelArray[], Eint ThisLevel,
                                bool CallEvolvePhotons, Eint TotalStarParticleCountPrevious[],
                                Eint SpringelHernquistID) {
    return SUCCESS;
  };
  template <class active_particle_class>
  static Eint AfterEvolveLevel(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                               LevelHierarchyEntry *LevelArray[], Eint ThisLevel,
                               Eint TotalStarParticleCountPrevious[], Eint SpringelHernquistID) {
    return SUCCESS;
  };
  template <class active_particle_class>
  static Eint DepositMass(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                          LevelHierarchyEntry *LevelArray[], Eint ThisLevel,
                          Eint GalaxyParticleID) {
    return SUCCESS;
  };
  static Eint SetFlaggingField(LevelHierarchyEntry *LevelArray[], Eint level, Eint TopGridDims[],
                               Eint ActiveParticleID);
  static Eint ResetAcceleration(Real *ActiveParticleAcceleration);
  static Eint CreateParticle(grid *thisgrid_orig, ActiveParticleFormationData &supp_data,
                             Eint particle_index);
  static Eint InitializeParticleType(void);
  static std::vector<ParticleAttributeHandler *> AttributeHandlers;
  ENABLED_PARTICLE_ID_ACCESSOR
  static Real OverDensityThreshold, PhysicalDensityThreshold, MinimumDynamicalTime, MinimumMass;
};
