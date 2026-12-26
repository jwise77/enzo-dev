/***********************************************************************
/
/  INITIALIZE A 2D FOUR-QUADRANT RIEMANN PROBLEM (ProblemType = 15)
/
/  PURPOSE:
/    Initializes a general four-quadrant 2D Riemann problem on a 2D or 3D
/    domain. Default quadrant states match the four-rarefaction (R-R-R-R)
/    test described as Case 1 in Liska & Wendroff (2003, SIAM J. Sci.
/    Comput. 25, 995) and Configuration 2 in Lax & Liu (1998, SIAM J.
/    Sci. Comput. 19, 319).
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

#include <cstdio>
#include <cstring>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "EnzoProblemInitHelpers.h"
#include "Riemann2DParameters.h"

// Initializes the 2D four-quadrant Riemann problem (ProblemType = 15) on a 2D or 3D
// domain. Parses Riemann2D* parameters (Riemann2DCenter in code length units; 4-element
// density, pressure, and velocity arrays in code units), validates rank/Gamma/bounds,
// populates TopGrid and optional AMR subgrids, registers the shock-tube field schema, and
// echoes parameters to Outfptr on ROOT_PROCESSOR. Collective across all MPI ranks.
int Riemann2DInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData) {
  enzo::init::Riemann2DParameters params;
  char line[MAX_LINE_LENGTH];

  while (fgets(line, MAX_LINE_LENGTH, fptr) != nullptr) {
    int ret = 0;
    ret += enzo::read_param(line, "Riemann2DRefineAtStart", params.refine_at_start);
    ret += enzo::read_param_array(line, "Riemann2DCenter", params.center, 2);
    ret += enzo::read_param_array(line, "Riemann2DDensity", params.density, 4);
    ret += enzo::read_param_array(line, "Riemann2DPressure", params.pressure, 4);
    ret += enzo::read_param_array(line, "Riemann2DVelocityX", params.vel_x, 4);
    ret += enzo::read_param_array(line, "Riemann2DVelocityY", params.vel_y, 4);

    if (ret == 0 && std::strstr(line, "=") != nullptr &&
        std::strstr(line, "Riemann2D") != nullptr && line[0] != '#' &&
        MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);
    }
  }

  // Validate rank, adiabatic Gamma, interior center, and positive quadrant states.
  const char *err = nullptr;
  if (!params.validate(MetaData.TopGridRank, Gamma, DomainLeftEdge, DomainRightEdge, err)) {
    ENZO_VFAIL("Riemann2DInitialize: {}\n", err);
  }

  if (TopGrid.GridData->Riemann2DInitializeGrid(params) == FAIL) {
    ENZO_FAIL("Error in Riemann2DInitializeGrid.\n");
  }

  enzo::init::SetDefaultMinMassForRefinement(MetaData);

  if (params.refine_at_start != FALSE && MaximumRefinementLevel > 0) {
    if (enzo::init::RefineHierarchyAtStart(MetaData, TopGrid,
                                           [&](grid *subgrid, int /*child_level*/) {
                                             return subgrid->Riemann2DInitializeGrid(params);
                                           }) == FAIL) {
      ENZO_FAIL("Error in RefineHierarchyAtStart (Riemann2D).\n");
    }
  }

  // Register shock-tube field labels and write configured parameters on rank 0.
  enzo::init::RegisterGlobalFieldSchema(
      enzo::init::BuildHydroShockTubesFieldSchema(MetaData.TopGridRank), false);

  if (MyProcessorNumber == ROOT_PROCESSOR && Outfptr != nullptr) {
    enzo::write_param(Outfptr, "Riemann2DRefineAtStart", params.refine_at_start);
    enzo::write_param_array(Outfptr, "Riemann2DCenter", params.center, 2);
    enzo::write_param_array(Outfptr, "Riemann2DDensity", params.density, 4);
    enzo::write_param_array(Outfptr, "Riemann2DPressure", params.pressure, 4);
    enzo::write_param_array(Outfptr, "Riemann2DVelocityX", params.vel_x, 4);
    enzo::write_param_array(Outfptr, "Riemann2DVelocityY", params.vel_y, 4);
  }

  return SUCCESS;
}
