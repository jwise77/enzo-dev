/***********************************************************************
/
/  Cen & Ostriker star formation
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

class ActiveParticleType_CenOstriker : public ActiveParticleType {
 public:
  // Constructors
  ActiveParticleType_CenOstriker(void) : ActiveParticleType() {};
  ActiveParticleType_CenOstriker(ActiveParticleType *part)
      : ActiveParticleType(static_cast<ActiveParticleType *>(part)) {};
  ActiveParticleType *clone() {
    return static_cast<ActiveParticleType *>(new ActiveParticleType_CenOstriker(this));
  }
  static Eint EvaluateFormation(grid *thisgrid_orig, ActiveParticleFormationData &data);
  static Eint EvaluateFeedback(grid *thisgrid_orig, ActiveParticleFormationData &data);
  static void DescribeSupplementalData(ActiveParticleFormationDataFlags &flags);
  template <class active_particle_class>
  static Eint BeforeEvolveLevel(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                                LevelHierarchyEntry *LevelArray[], Eint ThisLevel,
                                bool CallEvolvePhotons, Eint TotalActiveParticleCountPrevious[],
                                Eint CenOstrikerID) {
    return SUCCESS;
  };
  template <class active_particle_class>
  static Eint AfterEvolveLevel(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                               LevelHierarchyEntry *LevelArray[], Eint ThisLevel,
                               Eint TotalActiveParticleCountPrevious[], Eint CenOstrikerID) {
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
  static Eint InitializeParticleType();
  ENABLED_PARTICLE_ID_ACCESSOR
  Real GetMinFormationDensityThreshold(Real /*DensityUnits*/) const { return OverdensityThreshold; }

  static Real OverdensityThreshold, MassEfficiency, MinimumDynamicalTime, MinimumStarMass,
      MassEjectionFraction, EnergyToThermalFeedback, MetalYield;

  static Eint FeedbackDistTotalCells, FeedbackDistRadius, FeedbackDistCellStep;

  static bool JeansMassCriterion, StochasticStarFormation, UnigridVelocities, PhysicalOverdensity,
      dtDependence;

  static std::vector<ParticleAttributeHandler *> AttributeHandlers;
};
