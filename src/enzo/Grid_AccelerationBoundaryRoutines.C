/***********************************************************************
/
/  SET ACCELERATION BOUNDARY ROUTINE
/
/  PURPOSE:
/    Synchronizes subgrid AccelerationField ghost zones (prolongation
/    from parent OldAccelerationField/AccelerationField, sibling halo
/    exchange, and external reflecting boundary sign negation) via the
/    explicit BoundaryFieldTarget::Acceleration pipeline without mutating
/    grid::BaryonField[], FieldType[], or ConservativeInterpolation.
/
************************************************************************/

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
#include "LevelHierarchy.h"

int SetBoundaryConditions(
    HierarchyEntry *Grids[], int NumberOfGrids, SiblingGridList SiblingList[], int level,
    TopGridData *MetaData, ExternalBoundary *Exterior, LevelHierarchyEntry *Level,
    enzo::amr::BoundaryFieldTarget target = enzo::amr::BoundaryFieldTarget::Baryons);

int SetAccelerationBoundary(HierarchyEntry *Grids[], int NumberOfGrids,
                            SiblingGridList SiblingList[], int level, TopGridData *MetaData,
                            [[maybe_unused]] ExternalBoundary *Exterior, LevelHierarchyEntry *Level,
                            [[maybe_unused]] int CycleNumber) {
  if (!((SelfGravity || UniformGravity || PointSourceGravity || DiskGravity) && level > 0)) {
    return SUCCESS;
  }
  if (NumberOfGrids <= 0 || Grids[0] == nullptr || Grids[0]->GridData == nullptr ||
      Grids[0]->GridData->ReturnNumberOfBaryonFields() == 0) {
    return SUCCESS;
  }
  if (SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, nullptr, Level,
                            enzo::amr::BoundaryFieldTarget::Acceleration) == FAIL) {
    ENZO_FAIL("SetBoundaryConditions(Acceleration) failed!\n");
  }
  return SUCCESS;
}
