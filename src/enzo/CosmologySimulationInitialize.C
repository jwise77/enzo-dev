/***********************************************************************
/
/  INITIALIZE A COSMOLOGY SIMULATION
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified:   Robert Harkness
/  date:       September 2004
/
/  PURPOSE:  Initialize for cosmology simulations.  Delegates shared
/      setup, hierarchy creation, and ParallelRootGridIO re-initialization
/      to CosmologySimulationHelpers.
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

static enzo::cosmo_init::CosmologySimulationConfig s_cosmo_cfg;

Eint CosmologySimulationInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                   TopGridData &MetaData) {
  return enzo::cosmo_init::CosmologySimulationInitializeImpl(false, s_cosmo_cfg, fptr, Outfptr,
                                                             TopGrid, MetaData);
}

Eint CosmologySimulationReInitialize(HierarchyEntry *TopGrid, TopGridData &MetaData) {
  return enzo::cosmo_init::CosmologySimulationReInitializeImpl(false, s_cosmo_cfg, TopGrid,
                                                               MetaData);
}

void RecursivelySetParticleCount(HierarchyEntry *GridPoint, PINT *Count) {
  enzo::cosmo_init::RecursivelySetCosmologyParticleCount(GridPoint, Count, false);
}
