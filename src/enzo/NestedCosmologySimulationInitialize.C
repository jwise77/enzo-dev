/***********************************************************************
/
/  INITIALIZE A NESTED COSMOLOGY SIMULATION
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:  Robert Harkness
/  date:       July 2003
/
/  PURPOSE:  Initialize for partitioned nested cosmology simulations.
/      Delegates shared setup, hierarchy creation, and ParallelRootGridIO
/      re-initialization to CosmologySimulationHelpers.
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

#include <stdio.h>

#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "CosmologySimulationHelpers.h"

static enzo::cosmo_init::CosmologySimulationConfig s_nested_cosmo_cfg;

Eint NestedCosmologySimulationInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                         TopGridData &MetaData) {
  return enzo::cosmo_init::CosmologySimulationInitializeImpl(true, s_nested_cosmo_cfg, fptr,
                                                             Outfptr, TopGrid, MetaData);
}

Eint NestedCosmologySimulationReInitialize(HierarchyEntry *TopGrid, TopGridData &MetaData) {
  return enzo::cosmo_init::CosmologySimulationReInitializeImpl(true, s_nested_cosmo_cfg, TopGrid,
                                                               MetaData);
}
