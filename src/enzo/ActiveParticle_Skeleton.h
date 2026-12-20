/***********************************************************************
/
/  A "skeleton" active particle that compiles but doesn't do much.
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

class ActiveParticleType_Skeleton : public ActiveParticleType {
 public:
  /*
   * Static variables should be defined here.  Since they are static, there is
   * only one copy of these variables for all instances of the class.  This is
   * useful for storing the value of a runtime parameter, for example.
   */
  static Real OverdensityThreshold, MassEfficiency;

  /*
   * Instance variables should be defined here. Each instance of the particle
   * class will have its own version of these variables.
   */
  Real AccretionRate;

  // void constructor (no arguments)
  ActiveParticleType_Skeleton(void)
      : ActiveParticleType() {
          // Initialize any instance (i.e. not static) member variables here
        };

  // copy constructor
  ActiveParticleType_Skeleton(ActiveParticleType_Skeleton *part)
      : ActiveParticleType(static_cast<ActiveParticleType *>(part)) {
    // Copy values of instance members using data from the particle instance
    // that is passed as an argument to this function
  }

  // Needed to Create a copy of a particle when only a pointer to the base
  // class is available.
  ActiveParticleType *clone() {
    return static_cast<ActiveParticleType *>(new ActiveParticleType_Skeleton(this));
  }

  /*
   * Run an algorithm to determine whether a particle forms in a grid.
   *
   * This is called inside the grid::ActiveParticleHandler function, which is in
   *   turn called just after the grids take a hydro timestep in EvolveLevel.
   */
  static Eint EvaluateFormation(grid *thisgrid_orig, ActiveParticleFormationData &data);

  /*
   * Run an algorithm to do feedback local to the grid the particle lives in.
   *
   * This is called inside the grid::ActiveParticleHandler function, which is in
   * turn called just after the grids take a hydro timestep in EvolveLevel.
   */
  static Eint EvaluateFeedback(grid *thisgrid_orig, ActiveParticleFormationData &data);

  /*
   * Optional lifecycle hooks (DescribeSupplementalData, BeforeEvolveLevel,
   * AfterEvolveLevel, DepositMass, SetFlaggingField, ResetAcceleration,
   * CreateParticle) inherit default no-op implementations from ActiveParticleType;
   * override only the hooks your particle type needs.
   */

  /*
   * Register class-level metadata about your particle type.  This includes
   * reading in parameter values, any class-level activities that only happen
   * once at the beginning of the simulation, and registering instance members
   * with the AttributeHandler.
   *
   * This is called inside the EnableActiveParticleType function which is itself
   * called inside ReadParameterFile.
   */
  static Eint InitializeParticleType();

  /*
   * This must appear unchanged in all particle types.  It is a macro that
   * returns a unique ID for the particle type.  The ID may be different from
   * simulation to simulation.
   */
  ENABLED_PARTICLE_ID_ACCESSOR

  /*
   * The AttributeHandler is used to save active particles to output files and
   * communitcate active particles over MPI.  Instance variables need to be
   * registered with the attribute handler.
   */
  static std::vector<ParticleAttributeHandler *> AttributeHandlers;
};
