/***********************************************************************
/
/  FORWARD DECLARATIONS FOR PRE-LOOP GRID PHYSICS CONTEXT
/
/  PURPOSE:
/    Lightweight header included by Grid.h so consumers that do not
/    build or inspect context bundles avoid parsing EnzoGridContext.h.
/
************************************************************************/

#ifndef ENZO_GRID_CONTEXT_FWD_DEFINED__
#define ENZO_GRID_CONTEXT_FWD_DEFINED__

namespace enzo {
namespace ctx {

enum class TimeEvalPolicy {
  AtGridTime,
  AtHalfStep,
  AtCustomTime,
};

struct HydroFieldIndices;
struct MHDFieldIndices;
struct SpeciesFieldIndices;
struct ColourFieldIndices;
struct RTFieldIndices;
struct CosmoUnitContext;
struct PhysicsContextOptions;
struct GridPhysicsContext;

}  // namespace ctx
}  // namespace enzo

#endif  // ENZO_GRID_CONTEXT_FWD_DEFINED__
