/***********************************************************************
/
/  GRID CLASS (READ 3D-GRID PARTICLES FROM POSITION AND VELOCITY FILES)
/
/  written by: John H. Wise
/  date:       August, 2010
/  modified1:  Delegates to shared grid::CosmologyReadGridParticlesImpl.
/
/  PURPOSE:
/    Initialize particles from 1-component 3D position and velocity IC files.
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

/* Delegate to CosmologyReadGridParticlesImpl (calculate_positions = false) to
   load 1-component 3D particle position/velocity/mass/type ICs at Offset (in
   top-grid cells) and AMR level; returns SUCCESS or FAIL. */
int grid::CosmologyReadParticles3D(char *CosmologySimulationParticleVelocityName,
                                   char *CosmologySimulationParticleMassName,
                                   char *CosmologySimulationParticleTypeName,
                                   char *CosmologySimulationParticlePositionNames[],
                                   char *CosmologySimulationParticleVelocityNames[],
                                   Real CosmologySimulationOmegaBaryonNow, int *Offset, int level) {
  return this->CosmologyReadGridParticlesImpl(
      false, CosmologySimulationParticleVelocityName, NULL, CosmologySimulationParticleMassName,
      CosmologySimulationParticleTypeName, CosmologySimulationParticlePositionNames,
      CosmologySimulationParticleVelocityNames, NULL, CosmologySimulationOmegaBaryonNow, Offset,
      level);
}
