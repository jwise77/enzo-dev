/***********************************************************************
/
/  A particle that represents a Pop III star.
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
#include "phys_constants.h"
#include "FofLib.h"

class ActiveParticleType_PopIII;

class ActiveParticleType_PopIII : public ActiveParticleType {
 public:
  // Constructors
  ActiveParticleType_PopIII(void) : ActiveParticleType() { Lifetime = 0; };
  ActiveParticleType_PopIII(ActiveParticleType_PopIII *part)
      : ActiveParticleType(static_cast<ActiveParticleType *>(part)) {
    this->Lifetime = part->Lifetime;
  };
  ActiveParticleType *clone() {
    return static_cast<ActiveParticleType *>(new ActiveParticleType_PopIII(this));
  }

  static Eint EvaluateFormation(grid *thisgrid_orig, ActiveParticleFormationData &supp_data);
  static void DescribeSupplementalData(ActiveParticleFormationDataFlags &flags);
  static Eint EvaluateFeedback(grid *thisgrid_orig, ActiveParticleFormationData &data);
  template <class active_particle_class>
  static Eint BeforeEvolveLevel(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                                LevelHierarchyEntry *LevelArray[], Eint ThisLevel,
                                bool CallEvolvePhotons, Eint TotalStarParticleCountPrevious[],
                                Eint PopIIIParticleID) {
    return SUCCESS;
  };
  template <class active_particle_class>
  static Eint AfterEvolveLevel(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                               LevelHierarchyEntry *LevelArray[], Eint ThisLevel,
                               Eint TotalStarParticleCountPrevious[], Eint PopIIIParticleID) {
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
  static Eint InitializeParticleType();
  bool IsARadiationSource(FLOAT Time);
  static Eint ResetAcceleration(Real *ActiveParticleAcceleration);
  static Eint CreateParticle(grid *thisgrid_orig, ActiveParticleFormationData &supp_data,
                             Eint particle_index);
  ENABLED_PARTICLE_ID_ACCESSOR
  Real GetMinFormationDensityThreshold(Real /*DensityUnits*/) const { return OverDensityThreshold; }

  // Pop III specific active particle parameters
  static Real OverDensityThreshold, MetalCriticalFraction, H2CriticalFraction, StarMass;

  Real Lifetime;

  static std::vector<ParticleAttributeHandler *> AttributeHandlers;
};
