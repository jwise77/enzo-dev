/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE GRID FOR A NESTED COSMOLOGY SIMULATION)
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:  Robert Harkness
/  date:       July 2003
/  modified2:  Delegates to shared grid::CosmologySimulationInitializeGridImpl.
/
/  PURPOSE:
/    Initializes partitioned nested cosmology simulation grids.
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

/*
 * Initializes a nested cosmology grid by delegating to CosmologySimulationInitializeGridImpl
 * with nested-grid mode enabled (first argument true), no separate particle attribute file,
 * and zero initial radiation field when TRANSFER is enabled. Forwarded quantities are in code
 * units except species mass fractions; MPI rank filtering is handled by the shared helper.
 */
int grid::NestedCosmologySimulationInitializeGrid(
    int InitialGridNumber, Real CosmologySimulationOmegaBaryonNow,
    Real CosmologySimulationOmegaCDMNow, Real CosmologySimulationInitialTemperature,
    char *CosmologySimulationDensityName, char *CosmologySimulationTotalEnergyName,
    char *CosmologySimulationGasEnergyName, char *CosmologySimulationVelocityNames[],
    char *CosmologySimulationParticlePositionName, char *CosmologySimulationParticleVelocityName,
    char *CosmologySimulationParticleDisplacementName, char *CosmologySimulationParticleMassName,
    char *CosmologySimulationParticleTypeName, char *CosmologySimulationParticleVelocityNames[],
    char *CosmologySimulationParticleDisplacementNames[], int CosmologySimulationSubgridsAreStatic,
    int TotalRefinement, Real CosmologySimulationInitialFractionHII,
    Real CosmologySimulationInitialFractionHeII, Real CosmologySimulationInitialFractionHeIII,
    Real CosmologySimulationInitialFractionHM, Real CosmologySimulationInitialFractionH2I,
    Real CosmologySimulationInitialFractionH2II, Real CosmologySimulationInitialFractionMetal,
    Real CosmologySimulationInitialFractionMetalIa, int UseMetallicityField,
    PINT &CurrentParticleNumber, int CosmologySimulationManuallySetParticleMassRatio,
    Real CosmologySimulationManualParticleMassRatio, int CosmologySimulationCalculatePositions,
    FLOAT SubDomainLeftEdge[], FLOAT SubDomainRightEdge[],
    Real CosmologySimulationInitialUniformBField[]) {
  return this->CosmologySimulationInitializeGridImpl(
      true, InitialGridNumber, CosmologySimulationOmegaBaryonNow, CosmologySimulationOmegaCDMNow,
      CosmologySimulationInitialTemperature, CosmologySimulationDensityName,
      CosmologySimulationTotalEnergyName, CosmologySimulationGasEnergyName,
      CosmologySimulationVelocityNames, CosmologySimulationParticlePositionName,
      CosmologySimulationParticleVelocityName, CosmologySimulationParticleDisplacementName,
      CosmologySimulationParticleMassName, CosmologySimulationParticleTypeName, NULL,
      CosmologySimulationParticleVelocityNames, CosmologySimulationParticleDisplacementNames,
      CosmologySimulationSubgridsAreStatic, TotalRefinement, CosmologySimulationInitialFractionHII,
      CosmologySimulationInitialFractionHeII, CosmologySimulationInitialFractionHeIII,
      CosmologySimulationInitialFractionHM, CosmologySimulationInitialFractionH2I,
      CosmologySimulationInitialFractionH2II, CosmologySimulationInitialFractionMetal,
      CosmologySimulationInitialFractionMetalIa,
#ifdef TRANSFER
      Real(0.0),
#endif
      UseMetallicityField, CurrentParticleNumber, CosmologySimulationManuallySetParticleMassRatio,
      CosmologySimulationManualParticleMassRatio, CosmologySimulationCalculatePositions,
      SubDomainLeftEdge, SubDomainRightEdge, CosmologySimulationInitialUniformBField);
}
