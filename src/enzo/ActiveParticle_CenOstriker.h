/***********************************************************************
/
/  Cen & Ostriker star formation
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

class ActiveParticleType_CenOstriker : public ActiveParticleType {
 public:
  // Constructors
  ActiveParticleType_CenOstriker(void) : ActiveParticleType() {};
  ActiveParticleType_CenOstriker(ActiveParticleType *part)
      : ActiveParticleType(static_cast<ActiveParticleType *>(part)) {};
  ActiveParticleType *clone() {
    return static_cast<ActiveParticleType *>(new ActiveParticleType_CenOstriker(this));
  }
  static int EvaluateFormation(grid *thisgrid_orig, ActiveParticleFormationData &data);
  static int EvaluateFeedback(grid *thisgrid_orig, ActiveParticleFormationData &data);
  static void DescribeSupplementalData(ActiveParticleFormationDataFlags &flags);
  static int CreateParticle(grid *thisgrid_orig, ActiveParticleFormationData &supp_data,
                            int particle_index);
  static int InitializeParticleType();
  ENABLED_PARTICLE_ID_ACCESSOR
  Real GetMinFormationDensityThreshold(Real /*DensityUnits*/) const { return OverdensityThreshold; }
  int GetFeedbackDistRadius(void) const { return FeedbackDistRadius; }
  int GetFeedbackDistCellStep(void) const { return FeedbackDistCellStep; }

  static Real OverdensityThreshold, MassEfficiency, MinimumDynamicalTime, MinimumStarMass,
      MassEjectionFraction, EnergyToThermalFeedback, MetalYield;

  static int FeedbackDistTotalCells, FeedbackDistRadius, FeedbackDistCellStep;

  static bool JeansMassCriterion, StochasticStarFormation, UnigridVelocities, PhysicalOverdensity,
      dtDependence;

  static std::vector<ParticleAttributeHandler *> AttributeHandlers;
};
