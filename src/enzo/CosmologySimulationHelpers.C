/***********************************************************************
/
/  SHARED COSMOLOGY & NESTED COSMOLOGY SIMULATION INITIALIZATION HELPERS
/
/  PURPOSE:
/    Unifies parameter parsing, validation, initial grid hierarchy setup,
/    stack-buffered multi-grid IC filename resolution, parameter writing,
/    ParallelRootGridIO re-initialization, and parent-link rebuilding
/    shared by CosmologySimulationInitialize and
/    NestedCosmologySimulationInitialize.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <math.h>
#include <stdio.h>
#include <string.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "LevelHierarchy.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"
#include "fortran.def"
#include "CommunicationUtilities.h"
#include "EnzoProblemInitHelpers.h"
#include "CosmologySimulationHelpers.h"
#include "phys_constants.h"

void WriteListOfFloats(FILE *fptr, Eint N, Real floats[]);
void WriteListOfFloats(FILE *fptr, Eint N, FLOAT floats[]);
void WriteListOfInts(FILE *fptr, Eint N, Eint nums[]);
void PrintMemoryUsage(const char *str);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, Eint level);
Eint InitializeRateData(FLOAT Time);

extern Eint MustCollectParticlesToLevelZero;

namespace enzo {
namespace cosmo_init {

namespace {

void FlagMustRefineParticlesOnGrid(grid *GridData) {
  if (MustRefineParticlesCreateParticles == 1 && MustRefineParticlesRefineToLevel != -1) {
    if (MustRefineParticlesRightEdge[0] != 0.0 || MustRefineParticlesRightEdge[1] != 0.0 ||
        MustRefineParticlesRightEdge[2] != 0.0) {
      GridData->MustRefineParticlesFlagInRegion();
    }
    if (MustRefineParticlesRightEdge[0] == 0.0 && MustRefineParticlesRightEdge[1] == 0.0 &&
        MustRefineParticlesRightEdge[2] == 0.0) {
      GridData->MustRefineParticlesFlagFromList();
    }
  }
}

Eint InvokeGridInitializer(bool is_nested, grid *GridData, Eint gridnum,
                           const CosmologySimulationConfig &cfg,
                           const CosmologyGridFileNames &files, Eint SubgridsAreStatic,
                           Eint TotalRefinement, PINT &ParticleCount) {
  if (is_nested) {
    if (GridData->NestedCosmologySimulationInitializeGrid(
            gridnum, cfg.OmegaBaryonNow, cfg.OmegaCDMNow, cfg.InitialTemperature, files.DensityName,
            files.TotalEnergyName, files.GasEnergyName, const_cast<char **>(files.VelocityNames),
            files.ParticlePositionName, files.ParticleVelocityName, files.ParticleDisplacementName,
            files.ParticleMassName, files.ParticleTypeName,
            const_cast<char **>(files.ParticleVelocityNames),
            const_cast<char **>(files.ParticleDisplacementNames), SubgridsAreStatic,
            TotalRefinement, cfg.InitialFractionHII, cfg.InitialFractionHeII,
            cfg.InitialFractionHeIII, cfg.InitialFractionHM, cfg.InitialFractionH2I,
            cfg.InitialFractionH2II, cfg.InitialFractionMetal, cfg.InitialFractionMetalIa,
            cfg.UseMetallicityField, ParticleCount, cfg.ManuallySetParticleMassRatio,
            cfg.ManualParticleMassRatio, cfg.CalculatePositions,
            const_cast<FLOAT *>(cfg.GridLeftEdge[gridnum]),
            const_cast<FLOAT *>(cfg.GridRightEdge[gridnum]),
            const_cast<Real *>(cfg.InitialUniformBField)) == FAIL) {
      ENZO_FAIL("Error in grid->NestedCosmologySimulationInitializeGrid.\n");
    }
  } else {
    if (GridData->CosmologySimulationInitializeGrid(
            gridnum, cfg.OmegaBaryonNow, cfg.OmegaCDMNow, cfg.InitialTemperature, files.DensityName,
            files.TotalEnergyName, files.GasEnergyName, const_cast<char **>(files.VelocityNames),
            files.ParticlePositionName, files.ParticleVelocityName, files.ParticleDisplacementName,
            files.ParticleMassName, files.ParticleTypeName,
            const_cast<char **>(files.ParticlePositionNames),
            const_cast<char **>(files.ParticleVelocityNames),
            const_cast<char **>(files.ParticleDisplacementNames), SubgridsAreStatic,
            TotalRefinement, cfg.InitialFractionHII, cfg.InitialFractionHeII,
            cfg.InitialFractionHeIII, cfg.InitialFractionHM, cfg.InitialFractionH2I,
            cfg.InitialFractionH2II, cfg.InitialFractionMetal, cfg.InitialFractionMetalIa,
#ifdef TRANSFER
            cfg.RadHydroInitialRadiationEnergy,
#endif
            cfg.UseMetallicityField, ParticleCount, cfg.ManuallySetParticleMassRatio,
            cfg.ManualParticleMassRatio, cfg.CalculatePositions,
            const_cast<Real *>(cfg.InitialUniformBField)) == FAIL) {
      ENZO_FAIL("Error in grid->CosmologySimulationInitializeGrid.\n");
    }
  }
  return SUCCESS;
}

void WriteCosmologySimParameters(bool is_nested, FILE *Outfptr,
                                 const CosmologySimulationConfig &cfg, const TopGridData &MetaData,
                                 Real MagneticUnits) {
  enzo::print(Outfptr, "CosmologySimulationOmegaBaryonNow       = {:f}\n", cfg.OmegaBaryonNow);
  enzo::print(Outfptr, "CosmologySimulationOmegaCDMNow          = {:f}\n", cfg.OmegaCDMNow);
  enzo::print(Outfptr, "CosmologySimulationInitialTemperature   = {:f}\n\n",
              cfg.InitialTemperature);

  enzo::print(Outfptr, "CosmologySimulationDensityName          = {}\n", cfg.DensityName);
  if (cfg.TotalEnergyName)
    enzo::print(Outfptr, "CosmologySimulationTotalEnergyName      = {}\n", cfg.TotalEnergyName);
  if (cfg.GasEnergyName)
    enzo::print(Outfptr, "CosmologySimulationGasEnergyName        = {}\n", cfg.GasEnergyName);
  enzo::print(Outfptr, "CosmologySimulationVelocity1Name        = {}\n", cfg.VelocityNames[0]);
  enzo::print(Outfptr, "CosmologySimulationVelocity2Name        = {}\n", cfg.VelocityNames[1]);
  enzo::print(Outfptr, "CosmologySimulationVelocity3Name        = {}\n", cfg.VelocityNames[2]);
  if (cfg.ParticlePositionName)
    enzo::print(Outfptr, "CosmologySimulationParticlePositionName = {}\n",
                cfg.ParticlePositionName);
  if (cfg.ParticleVelocityName)
    enzo::print(Outfptr, "CosmologySimulationParticleVelocityName = {}\n",
                cfg.ParticleVelocityName);
  if (cfg.ParticleDisplacementName)
    enzo::print(Outfptr, "CosmologySimulationParticleDisplacementName = {}\n",
                cfg.ParticleDisplacementName);

  if (is_nested) {
    if (cfg.ParticleMassName)
      enzo::print(Outfptr, "CosmologySimulationParticleMassName     = {}\n", cfg.ParticleMassName);
    if (cfg.ParticleTypeName)
      enzo::print(Outfptr, "CosmologySimulationParticleTypeName     = {}\n\n",
                  cfg.ParticleTypeName);
    enzo::print(Outfptr, "CosmologySimulationParticleVelocity1Name = {}\n", cfg.VelocityNames[0]);
    enzo::print(Outfptr, "CosmologySimulationParticleVelocity2Name = {}\n", cfg.VelocityNames[1]);
    enzo::print(Outfptr, "CosmologySimulationParticleVelocity3Name = {}\n", cfg.VelocityNames[2]);
    if (cfg.ParticleDisplacementNames[0]) {
      enzo::print(Outfptr, "CosmologySimulationParticleDisplacement1Name = {}\n",
                  cfg.ParticleDisplacementNames[0]);
      enzo::print(Outfptr, "CosmologySimulationParticleDisplacement2Name = {}\n",
                  cfg.ParticleDisplacementNames[1]);
      enzo::print(Outfptr, "CosmologySimulationParticleDisplacement3Name = {}\n",
                  cfg.ParticleDisplacementNames[2]);
    }
  } else {
    if (cfg.ParticleMassName)
      enzo::print(Outfptr, "CosmologySimulationParticleMassName     = {}\n\n",
                  cfg.ParticleMassName);
    enzo::print(Outfptr, "CosmologySimulationParticlePosition1Name        = {}\n",
                cfg.ParticlePositionNames[0]);
    enzo::print(Outfptr, "CosmologySimulationParticlePosition2Name        = {}\n",
                cfg.ParticlePositionNames[1]);
    enzo::print(Outfptr, "CosmologySimulationParticlePosition3Name        = {}\n",
                cfg.ParticlePositionNames[2]);
    enzo::print(Outfptr, "CosmologySimulationParticleVelocity1Name        = {}\n",
                cfg.ParticleVelocityNames[0]);
    enzo::print(Outfptr, "CosmologySimulationParticleVelocity2Name        = {}\n",
                cfg.ParticleVelocityNames[1]);
    enzo::print(Outfptr, "CosmologySimulationParticleVelocity3Name        = {}\n",
                cfg.ParticleVelocityNames[2]);
    enzo::print(Outfptr, "CosmologySimulationParticleDisplacement1Name    = {}\n",
                cfg.ParticleDisplacementNames[0]);
    enzo::print(Outfptr, "CosmologySimulationParticleDisplacement2Name    = {}\n",
                cfg.ParticleDisplacementNames[1]);
    enzo::print(Outfptr, "CosmologySimulationParticleDisplacement3Name    = {}\n",
                cfg.ParticleDisplacementNames[2]);
  }

  enzo::print(Outfptr, "CosmologySimulationNumberOfInitialGrids = {}\n",
              CosmologySimulationNumberOfInitialGrids);
  enzo::print(Outfptr, "CosmologySimulationSubgridsAreStatic    = {}\n", cfg.SubgridsAreStatic);
  enzo::print(Outfptr, "CosmologySimulationCalculatePositions   = {}\n", cfg.CalculatePositions);

  for (Eint gridnum = 1; gridnum < CosmologySimulationNumberOfInitialGrids; gridnum++) {
    enzo::print(Outfptr, "CosmologySimulationGridLeftEdge[{}]     = ", gridnum);
    WriteListOfFloats(Outfptr, MetaData.TopGridRank,
                      const_cast<FLOAT *>(cfg.GridLeftEdge[gridnum]));
    enzo::print(Outfptr, "CosmologySimulationGridRightEdge[{}]    = ", gridnum);
    WriteListOfFloats(Outfptr, MetaData.TopGridRank,
                      const_cast<FLOAT *>(cfg.GridRightEdge[gridnum]));
    enzo::print(Outfptr, "CosmologySimulationGridDimension[{}]    = ", gridnum);
    WriteListOfInts(Outfptr, MetaData.TopGridRank, const_cast<Eint *>(cfg.GridDimension[gridnum]));
  }
  enzo::print(Outfptr, "\n");

  enzo::print(Outfptr, "CosmologySimulationInitialFractionHII   = {:g}\n", cfg.InitialFractionHII);
  enzo::print(Outfptr, "CosmologySimulationInitialFractionHeII  = {:g}\n", cfg.InitialFractionHeII);
  enzo::print(Outfptr, "CosmologySimulationInitialFractionHeIII = {:g}\n",
              cfg.InitialFractionHeIII);
  enzo::print(Outfptr, "CosmologySimulationInitialFractionHM    = {:g}\n", cfg.InitialFractionHM);
  enzo::print(Outfptr, "CosmologySimulationInitialFractionH2I   = {:g}\n", cfg.InitialFractionH2I);
  enzo::print(Outfptr, "CosmologySimulationInitialFractionH2II  = {:g}\n", cfg.InitialFractionH2II);
  enzo::print(Outfptr, "CosmologySimulationInitialFractionMetal = {:g}\n",
              cfg.InitialFractionMetal);
  enzo::print(Outfptr, "CosmologySimulationInitialFractionMetalIa = {:g}\n",
              cfg.InitialFractionMetalIa);
  enzo::print(Outfptr, "CosmologySimulationUseMetallicityField  = {}\n\n", cfg.UseMetallicityField);

  Real CSBField[MAX_DIMENSION];
  for (Eint dim = 0; dim < MAX_DIMENSION; dim++)
    CSBField[dim] = cfg.InitialUniformBField[dim] * MagneticUnits;
  enzo::print(Outfptr, "CosmologySimulationInitialUniformBField = ");
  WriteListOfFloats(Outfptr, 3, CSBField);
}

void RebuildNestedInitialParentLinks(HierarchyEntry *TopGrid) {
  Eint Rank, TempDims[MAX_DIMENSION];
  FLOAT GridCenter[MAX_DIMENSION];
  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY];
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];
  FLOAT LeftParent[MAX_DIMENSION], RightParent[MAX_DIMENSION];

  for (Eint level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
    LevelArray[level] = NULL;
  AddLevel(LevelArray, TopGrid, 0);

  for (Eint level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    for (LevelHierarchyEntry *CArray = LevelArray[level]; CArray;
         CArray = CArray->NextGridThisLevel) {
      if (level > 0)
        CArray->GridHierarchyEntry->NextGridThisLevel = NULL;
      CArray->GridHierarchyEntry->NextGridNextLevel = NULL;
      CArray->GridHierarchyEntry->ParentGrid = NULL;
    }
  }

  for (Eint level = 1; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    for (LevelHierarchyEntry *CArray = LevelArray[level]; CArray;
         CArray = CArray->NextGridThisLevel) {
      HierarchyEntry *Current = CArray->GridHierarchyEntry;
      Current->GridData->ReturnGridInfo(&Rank, TempDims, LeftEdge, RightEdge);
      for (Eint dim = 0; dim < Rank; dim++)
        GridCenter[dim] = 0.5 * (LeftEdge[dim] + RightEdge[dim]);

      for (LevelHierarchyEntry *PArray = LevelArray[level - 1]; PArray;
           PArray = PArray->NextGridThisLevel) {
        HierarchyEntry *Parent = PArray->GridHierarchyEntry;
        Parent->GridData->ReturnGridInfo(&Rank, TempDims, LeftParent, RightParent);

        bool match = true;
        for (Eint dim = 0; dim < Rank; dim++)
          match &= (GridCenter[dim] >= LeftParent[dim]) && (GridCenter[dim] <= RightParent[dim]);

        if (match) {
          Current->ParentGrid = Parent;
          Current->NextGridThisLevel = Parent->NextGridNextLevel;
          Parent->NextGridNextLevel = Current;
          break;
        }
      }
    }
  }
}

}  // namespace

Eint CosmologySimulationInitializeImpl(bool is_nested, CosmologySimulationConfig &cfg, FILE *fptr,
                                       FILE *Outfptr, HierarchyEntry &TopGrid,
                                       TopGridData &MetaData) {
  char line[MAX_LINE_LENGTH];
  Eint i, dim, gridnum, ret, SubgridsAreStatic, region;

  cfg = CosmologySimulationConfig{};
  for (i = 0; i < kMaxCosmologyInitialGrids; i++)
    cfg.GridLevel[i] = 1;
  for (dim = 0; dim < MetaData.TopGridRank; dim++) {
    cfg.GridLeftEdge[0][dim] = DomainLeftEdge[dim];
    cfg.GridRightEdge[0][dim] = DomainRightEdge[dim];
    cfg.GridDimension[0][dim] = MetaData.TopGridDims[dim];
  }
  cfg.GridLevel[0] = 0;

  if (!ComovingCoordinates) {
    ENZO_FAIL("ComovingCoordinates must be TRUE!\n");
  }

  if (DualEnergyFormalism == FALSE && HydroMethod != Zeus_Hydro)
    enzo::print(stderr, "CosmologySimulation: DualEnergyFormalism is off!\n");
  if (!SelfGravity)
    enzo::print(stderr, "CosmologySimulation: gravity is off!?!\n");

  /* Read cosmology simulation parameters from file. */

  char *dummy = new char[MAX_LINE_LENGTH];
  dummy[0] = 0;
  Eint comment_count = 0;

  while ((fgets(line, MAX_LINE_LENGTH, fptr) != NULL) && (is_nested || comment_count < 2)) {
    ret = 0;

    ret += enzo::read_param(line, "CosmologySimulationOmegaBaryonNow", cfg.OmegaBaryonNow);
    ret += enzo::read_param(line, "CosmologySimulationOmegaCDMNow", cfg.OmegaCDMNow);
    ret += enzo::read_param(line, "CosmologySimulationInitialTemperature", cfg.InitialTemperature);

    if (enzo::read_param_str(line, "CosmologySimulationDensityName", dummy, MAX_LINE_LENGTH) == 1)
      cfg.DensityName = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationTotalEnergyName", dummy, MAX_LINE_LENGTH) ==
        1)
      cfg.TotalEnergyName = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationGasEnergyName", dummy, MAX_LINE_LENGTH) == 1)
      cfg.GasEnergyName = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationVelocity1Name", dummy, MAX_LINE_LENGTH) == 1)
      cfg.VelocityNames[0] = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationVelocity2Name", dummy, MAX_LINE_LENGTH) == 1)
      cfg.VelocityNames[1] = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationVelocity3Name", dummy, MAX_LINE_LENGTH) == 1)
      cfg.VelocityNames[2] = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationParticlePositionName", dummy,
                             MAX_LINE_LENGTH) == 1)
      cfg.ParticlePositionName = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationParticleVelocityName", dummy,
                             MAX_LINE_LENGTH) == 1)
      cfg.ParticleVelocityName = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationParticleDisplacementName", dummy,
                             MAX_LINE_LENGTH) == 1)
      cfg.ParticleDisplacementName = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationParticleMassName", dummy, MAX_LINE_LENGTH) ==
        1)
      cfg.ParticleMassName = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationParticleTypeName", dummy, MAX_LINE_LENGTH) ==
        1)
      cfg.ParticleTypeName = dummy;
    if (!is_nested) {
      if (enzo::read_param_str(line, "CosmologySimulationParticlePosition1Name", dummy,
                               MAX_LINE_LENGTH) == 1)
        cfg.ParticlePositionNames[0] = dummy;
      if (enzo::read_param_str(line, "CosmologySimulationParticlePosition2Name", dummy,
                               MAX_LINE_LENGTH) == 1)
        cfg.ParticlePositionNames[1] = dummy;
      if (enzo::read_param_str(line, "CosmologySimulationParticlePosition3Name", dummy,
                               MAX_LINE_LENGTH) == 1)
        cfg.ParticlePositionNames[2] = dummy;
    }
    if (enzo::read_param_str(line, "CosmologySimulationParticleVelocity1Name", dummy,
                             MAX_LINE_LENGTH) == 1)
      cfg.ParticleVelocityNames[0] = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationParticleVelocity2Name", dummy,
                             MAX_LINE_LENGTH) == 1)
      cfg.ParticleVelocityNames[1] = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationParticleVelocity3Name", dummy,
                             MAX_LINE_LENGTH) == 1)
      cfg.ParticleVelocityNames[2] = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationParticleDisplacement1Name", dummy,
                             MAX_LINE_LENGTH) == 1)
      cfg.ParticleDisplacementNames[0] = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationParticleDisplacement2Name", dummy,
                             MAX_LINE_LENGTH) == 1)
      cfg.ParticleDisplacementNames[1] = dummy;
    if (enzo::read_param_str(line, "CosmologySimulationParticleDisplacement3Name", dummy,
                             MAX_LINE_LENGTH) == 1)
      cfg.ParticleDisplacementNames[2] = dummy;

    ret += enzo::read_param(line, "CosmologySimulationNumberOfInitialGrids",
                            CosmologySimulationNumberOfInitialGrids);
    ret += enzo::read_param(line, "CosmologySimulationSubgridsAreStatic", cfg.SubgridsAreStatic);

    ret +=
        enzo::read_param_indexed_array(line, "CosmologySimulationGridLeftEdge", cfg.GridLeftEdge);
    ret +=
        enzo::read_param_indexed_array(line, "CosmologySimulationGridRightEdge", cfg.GridRightEdge);
    ret +=
        enzo::read_param_indexed_array(line, "CosmologySimulationGridDimension", cfg.GridDimension);
    ret += enzo::read_param_indexed(line, "CosmologySimulationGridLevel", cfg.GridLevel);

    ret += enzo::read_param(line, "CosmologySimulationInitialFractionHII", cfg.InitialFractionHII);
    ret +=
        enzo::read_param(line, "CosmologySimulationInitialFractionHeII", cfg.InitialFractionHeII);
    ret +=
        enzo::read_param(line, "CosmologySimulationInitialFractionHeIII", cfg.InitialFractionHeIII);
    ret += enzo::read_param(line, "CosmologySimulationInitialFractionHM", cfg.InitialFractionHM);
    ret += enzo::read_param(line, "CosmologySimulationInitialFractionH2I", cfg.InitialFractionH2I);
    ret +=
        enzo::read_param(line, "CosmologySimulationInitialFractionH2II", cfg.InitialFractionH2II);
    ret +=
        enzo::read_param(line, "CosmologySimulationInitialFractionMetal", cfg.InitialFractionMetal);
    ret += enzo::read_param(line, "CosmologySimulationInitialFractionMetalIa",
                            cfg.InitialFractionMetalIa);
    ret +=
        enzo::read_param(line, "CosmologySimulationUseMetallicityField", cfg.UseMetallicityField);

    ret += enzo::read_param(line, "CosmologySimulationManuallySetParticleMassRatio",
                            cfg.ManuallySetParticleMassRatio);
    ret += enzo::read_param(line, "CosmologySimulationManualParticleMassRatio",
                            cfg.ManualParticleMassRatio);

    ret += enzo::read_param(line, "CosmologySimulationCalculatePositions", cfg.CalculatePositions);

    ret += enzo::read_param_array(line, "CosmologySimulationInitialUniformBField",
                                  cfg.InitialUniformBField, 3);

    if (dummy[0] != 0) {
      dummy = new char[MAX_LINE_LENGTH];
      dummy[0] = 0;
      ret++;
    }

    if (!is_nested && strstr(line, "\"\"\""))
      comment_count++;

    if (ret == 0 && strstr(line, "=") && strstr(line, "CosmologySimulation") && line[0] != '#' &&
        MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);
    }
  }

#ifdef TRANSFER
  if (!is_nested && RadiativeTransferFLD > 1) {
    if (MetaData.RadHydroParameterFname != NULL) {
      FILE *RHfptr = fopen(MetaData.RadHydroParameterFname, "r");
      if (RHfptr != NULL) {
        while (fgets(line, MAX_LINE_LENGTH, RHfptr) != NULL) {
          ret = 0;
          ret +=
              enzo::read_param(line, "RadHydroRadiationEnergy", cfg.RadHydroInitialRadiationEnergy);
        }
        fclose(RHfptr);
      }
    }

    if (CoolData.ceHI == NULL) {
      if (InitializeRateData(MetaData.Time) == FAIL) {
        enzo::print(stderr, "Error in InitializeRateData.\n");
        delete[] dummy;
        return FAIL;
      }
    }
  }
#endif

  /* Parameter validation. */

  if (cfg.DensityName == NULL &&
      (cfg.ParticlePositionName == NULL && cfg.ParticlePositionNames[0] == NULL &&
       cfg.ParticleDisplacementName == NULL && cfg.ParticleDisplacementNames[0] == NULL &&
       !cfg.CalculatePositions)) {
    ENZO_FAIL("Missing initial data.\n");
  }

  if (cfg.DensityName != NULL && CellFlaggingMethod[0] != 2) {
    if (is_nested || MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(stderr, "CosmologySimulation: check CellFlaggingMethod.\n");
  }

  if (cfg.DensityName == NULL && CellFlaggingMethod[0] != 4) {
    if (is_nested || MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(stderr, "CosmologySimulation: check CellFlaggingMethod.\n");
  }

  if (CosmologySimulationNumberOfInitialGrids > kMaxCosmologyInitialGrids) {
    ENZO_FAIL("Too many InitialGrids! increase MAX_INITIAL_GRIDS\n");
  }

  if (cfg.DensityName == NULL && MultiSpecies + RadiativeCooling > 0) {
    enzo::print(stderr, "warning: no density field; setting MultiSpecies/RadiativeCooling = 0\n");
    MultiSpecies = RadiativeCooling = 0;
  }

  if (cfg.ParticleVelocityNames[0] != NULL &&
      (is_nested ? !cfg.CalculatePositions
                 : (cfg.ParticlePositionNames[0] == NULL && !cfg.CalculatePositions))) {
    ENZO_FAIL(
        "CosmologySimulation: 1-component files only valid for use with "
        "CosmologySimulationCalculatePositions or 1-component particle "
        "position files.\n");
  }

  if (Mu != 0.6) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(
          stderr,
          "warning: mu = 0.6 assumed in initialization; setting mu = 0.6 for consistency.\n");
    Mu = 0.6;
  }

  OmegaDarkMatterNow = cfg.OmegaCDMNow;

  if (cfg.InitialTemperature == FLOAT_UNDEFINED) {
    cfg.InitialTemperature = 550.0 * enzo::pow((1.0 + InitialRedshift) / (1.0 + 200), 2);
  }

  /* Convert uniform B-field from proper Gauss to code units. */

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1,
       PressureUnits = 1., MagneticUnits = 1.;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               InitialTimeInCodeUnits) == FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }
  PressureUnits = DensityUnits * VelocityUnits * VelocityUnits;
  MagneticUnits = sqrt(PressureUnits * 4.0 * pi);

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    if (cfg.InitialUniformBField[dim] != 0.0 && HydroMethod != 4 && HydroMethod != 6)
      ENZO_FAIL("UniformBField requested with a non-MHD solver. Please use one of the MHD solvers");
    cfg.InitialUniformBField[dim] /= MagneticUnits;
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("magnetic field: dim {}, {:f} {:e} \n", dim, MagneticUnits,
                  cfg.InitialUniformBField[dim]);
  }

  /* Generate the initial grids and set up the hierarchy. */

  HierarchyEntry *GridsList[kMaxCosmologyInitialGrids];
  GridsList[0] = &TopGrid;

  if (is_nested && MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print("Start loop creating initial grid hierarchy entries, from one\n");

  for (gridnum = 1; gridnum < CosmologySimulationNumberOfInitialGrids; gridnum++) {
    if (is_nested && MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("Create hierarchy entry for initial grid {}\n", gridnum);

    HierarchyEntry *Subgrid = new HierarchyEntry;

    Eint ParentGrid = INT_UNDEFINED;
    for (i = 0; i < gridnum; i++) {
      if (cfg.GridLevel[i] == cfg.GridLevel[gridnum] - 1) {
        for (dim = 0; dim < MetaData.TopGridRank; dim++) {
          if (cfg.GridLeftEdge[gridnum][dim] < cfg.GridLeftEdge[i][dim] ||
              cfg.GridRightEdge[gridnum][dim] > cfg.GridRightEdge[i][dim])
            break;
          ParentGrid = i;
        }
      }
    }

    if (ParentGrid == INT_UNDEFINED) {
      ENZO_VFAIL("Grid {} has no valid parent.\n", gridnum)
    }

    GridsList[gridnum] = Subgrid;
    Subgrid->NextGridNextLevel = NULL;
    Subgrid->NextGridThisLevel = GridsList[ParentGrid]->NextGridNextLevel;
    Subgrid->ParentGrid = GridsList[ParentGrid];
    GridsList[ParentGrid]->NextGridNextLevel = Subgrid;

    for (dim = 0; dim < MetaData.TopGridRank; dim++) {
      FLOAT SubgridCellSize =
          (DomainRightEdge[dim] - DomainLeftEdge[dim]) /
          FLOAT(MetaData.TopGridDims[dim] * enzo::pow(FLOAT(RefineBy), cfg.GridLevel[gridnum]));
      if (debug1) {
        enzo::print("{}\n", enzo::full_prec(SubgridCellSize));
        enzo::print("{:g}\n", enzo::pow(FLOAT(RefineBy), cfg.GridLevel[gridnum]));
        enzo::print("{} {}\n", MetaData.TopGridDims[dim], dim);
        enzo::print("{} {}\n", enzo::full_prec(cfg.GridRightEdge[gridnum][dim]),
                    enzo::full_prec(cfg.GridLeftEdge[gridnum][dim]));
        enzo::print("{}\n",
                    enzo::nint((cfg.GridRightEdge[gridnum][dim] - cfg.GridLeftEdge[gridnum][dim]) /
                               SubgridCellSize));
      }

      if (enzo::nint((cfg.GridRightEdge[gridnum][dim] - cfg.GridLeftEdge[gridnum][dim]) /
                     SubgridCellSize) != cfg.GridDimension[gridnum][dim]) {
        enzo::print(stderr, "Subgrid inconsistency: grid {}, dim {}\n", gridnum, dim);
        enzo::print(stderr, " subgrid: {} -> {}, CellSize = {}\n",
                    enzo::full_prec(cfg.GridLeftEdge[gridnum][dim]),
                    enzo::full_prec(cfg.GridRightEdge[gridnum][dim]),
                    enzo::full_prec(SubgridCellSize));
        ENZO_FAIL("Subgrid Inconsistency!");
      }

      if (enzo::nint((cfg.GridLeftEdge[gridnum][dim] - cfg.GridLeftEdge[ParentGrid][dim]) /
                     SubgridCellSize) %
                  RefineBy !=
              0 ||
          enzo::nint((cfg.GridRightEdge[gridnum][dim] - cfg.GridLeftEdge[ParentGrid][dim]) /
                     SubgridCellSize) %
                  RefineBy !=
              0) {
        enzo::print(stderr, "Subgrid inconsistency: grid {}, dim {}\n", gridnum, dim);
        enzo::print(stderr, "left or right edges are not on parent cell edge.\n");
        ENZO_FAIL("Subgrid Inconsistency!");
      }

      cfg.GridDimension[gridnum][dim] += 2 * NumberOfGhostZones;
    }

    Subgrid->GridData = new grid;
    Subgrid->GridData->InheritProperties(Subgrid->ParentGrid->GridData);
    Subgrid->GridData->PrepareGrid(MetaData.TopGridRank, cfg.GridDimension[gridnum],
                                   cfg.GridLeftEdge[gridnum], cfg.GridRightEdge[gridnum], 0);

    if (cfg.SubgridsAreStatic == TRUE) {
      for (region = 0; region < MAX_STATIC_REGIONS; region++) {
        if (StaticRefineRegionLevel[region] == INT_UNDEFINED) {
          StaticRefineRegionLevel[region] = cfg.GridLevel[gridnum] - 1;
          for (dim = 0; dim < MetaData.TopGridRank; dim++) {
            StaticRefineRegionLeftEdge[region][dim] = cfg.GridLeftEdge[gridnum][dim];
            StaticRefineRegionRightEdge[region][dim] = cfg.GridRightEdge[gridnum][dim];
          }
          for (dim = MetaData.TopGridRank; dim < MAX_DIMENSION; dim++) {
            StaticRefineRegionLeftEdge[region][dim] = DomainLeftEdge[dim];
            StaticRefineRegionRightEdge[region][dim] = DomainRightEdge[dim];
          }
          break;
        }
      }
      if (region == MAX_STATIC_REGIONS) {
        ENZO_FAIL("Out of static refine regions\n");
      }
    }

    for (dim = 0; dim < MetaData.TopGridRank; dim++)
      cfg.GridDimension[gridnum][dim] -= 2 * NumberOfGhostZones;
  }

  /* Initialize the previously-generated grids. */

  if (ParallelRootGridIO != TRUE && MustRefineParticlesCreateParticles == 1 &&
      MustRefineParticlesRefineToLevel != -1 && MustRefineParticlesRightEdge[0] == 0.0 &&
      MustRefineParticlesRightEdge[1] == 0.0 && MustRefineParticlesRightEdge[2] == 0.0) {
    InitializeMustRefineParticlesFlaggingList();
  }

  if (is_nested && MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print("Start loop initializing generated grids, from zero\n");

  const bool multi_grid_suffix = (CosmologySimulationNumberOfInitialGrids > 1);
  for (gridnum = 0; gridnum < CosmologySimulationNumberOfInitialGrids; gridnum++) {
    if (is_nested && MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("RH: CosmologySimulation: Initializing grid {}\n", gridnum);
    if (multi_grid_suffix && MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("CosmologySimulation: Initializing grid {}\n", gridnum);

    CosmologyGridFileNames files;
    files.resolve(cfg, gridnum, multi_grid_suffix, MetaData.TopGridRank);

    SubgridsAreStatic =
        (GridsList[gridnum]->NextGridNextLevel == NULL) ? FALSE : cfg.SubgridsAreStatic;

    Eint TotalRefinement = enzo::nint(enzo::pow(FLOAT(RefineBy), cfg.GridLevel[gridnum]));
    if (is_nested && MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print("Call CSIG for gridnum {} with TR {} and Dname {}\n", gridnum, TotalRefinement,
                  files.DensityName);

    if (InvokeGridInitializer(is_nested, GridsList[gridnum]->GridData, gridnum, cfg, files,
                              SubgridsAreStatic, TotalRefinement,
                              MetaData.NumberOfParticles) == FAIL) {
      return FAIL;
    }

    if (ParallelRootGridIO != TRUE) {
      FlagMustRefineParticlesOnGrid(GridsList[gridnum]->GridData);
    }
  }

  if (is_nested && MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print("End of loop over initial grids\n");

  enzo::init::SetDefaultCosmoMinMassForRefinement(MetaData, cfg.OmegaBaryonNow, cfg.OmegaCDMNow,
                                                  OmegaMatterNow);

  if (is_nested) {
    enzo::init::RegisterGlobalFieldSchema(
        enzo::init::BuildNestedCosmologySimulationFieldSchema(
            MetaData.TopGridRank, cfg.DensityName != NULL, cfg.UseMetallicityField != 0),
        true);
  } else {
    enzo::init::RegisterGlobalFieldSchema(
        enzo::init::BuildCosmologySimulationFieldSchema(cfg.UseMetallicityField != 0));
  }

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    WriteCosmologySimParameters(is_nested, Outfptr, cfg, MetaData, MagneticUnits);
  }

  delete[] dummy;
  return SUCCESS;
}

Eint CosmologySimulationReInitializeImpl(bool is_nested, const CosmologySimulationConfig &cfg,
                                         HierarchyEntry *TopGrid, TopGridData &MetaData) {
  const bool multi_grid_suffix = (CosmologySimulationNumberOfInitialGrids > 1);
  const Eint num_reinit_grids = is_nested ? CosmologySimulationNumberOfInitialGrids : 1;

  if (MustRefineParticlesCreateParticles == 1 && MustRefineParticlesRefineToLevel != -1 &&
      MustRefineParticlesRightEdge[0] == 0.0 && MustRefineParticlesRightEdge[1] == 0.0 &&
      MustRefineParticlesRightEdge[2] == 0.0) {
    InitializeMustRefineParticlesFlaggingList();
  }

  HierarchyEntry *CurrentGrid = TopGrid;
  PINT ParticleCount = 0;

  for (Eint gridnum = 0; gridnum < num_reinit_grids; gridnum++) {
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      if (is_nested)
        enzo::print("NestedCosmologySimulation: ReInitializing grid {}\n", gridnum);
      else
        enzo::print("CosmologySimulation: ReInitializing grid {}\n", gridnum);
    }

    CosmologyGridFileNames files;
    files.resolve(cfg, gridnum, multi_grid_suffix, MAX_DIMENSION);

    Eint SubgridsAreStatic =
        (CurrentGrid->NextGridNextLevel == NULL) ? FALSE : cfg.SubgridsAreStatic;
    Eint TotalRefinement = -1;

    if (!is_nested)
      PrintMemoryUsage("Call G_CSIG");

    HierarchyEntry *Temp = CurrentGrid;
    while (Temp != NULL) {
      PINT &count_ref = is_nested ? ParticleCount : MetaData.NumberOfParticles;
      if (InvokeGridInitializer(is_nested, Temp->GridData, gridnum, cfg, files, SubgridsAreStatic,
                                TotalRefinement, count_ref) == FAIL) {
        return FAIL;
      }
      FlagMustRefineParticlesOnGrid(Temp->GridData);
      Temp = Temp->NextGridThisLevel;
    }

    if (!is_nested)
      PrintMemoryUsage("Called G_CSIG");

    if (is_nested) {
      CurrentGrid = CurrentGrid->NextGridNextLevel;
      CommunicationBarrier();
    }
  }

  /* Create tracer particles on top grid. */

  if (!is_nested || TracerParticleCreationSpacing > 0) {
    if (is_nested && ParallelRootGridIO)
      enzo::print("Warning: Tracer particles with parallel IO not tested.\n");

    PINT DummyNumberOfParticles = 0;
    HierarchyEntry *Temp = TopGrid;
    while (Temp != NULL) {
      if (Temp->GridData->TracerParticleCreateParticles(
              TracerParticleCreationLeftEdge, TracerParticleCreationRightEdge,
              TracerParticleCreationSpacing, DummyNumberOfParticles) == FAIL) {
        ENZO_FAIL("Error in grid->TracerParticleCreateParticles\n");
      }
      Temp = Temp->NextGridThisLevel;
    }
  }

  /* Synchronize global particle counts across processors. */

  ParticleCount = 0;
  CurrentGrid = TopGrid;
  while (CurrentGrid != NULL) {
    HierarchyEntry *Temp = CurrentGrid;
    while (Temp != NULL) {
      Eint LocalNumberOfParticles = Temp->GridData->ReturnNumberOfParticles();
#ifdef USE_MPI
      CommunicationAllReduceValues(&LocalNumberOfParticles, 1, MPI_SUM);
#endif /* USE_MPI */
      Temp->GridData->SetNumberOfParticles(LocalNumberOfParticles);
      ParticleCount += LocalNumberOfParticles;
      Temp = Temp->NextGridThisLevel;
    }
    CurrentGrid = is_nested ? CurrentGrid->NextGridNextLevel : NULL;
  }

  if (!is_nested)
    PrintMemoryUsage("Local pc set");

  /* Assign global particle IDs (or defer collection on non-ring nested runs). */

  if (!is_nested) {
    ParticleCount = 0;
    RecursivelySetCosmologyParticleCount(TopGrid, &ParticleCount, false);
  } else if (ParallelParticleIO || cfg.CalculatePositions) {
    ParticleCount = 0;
    RecursivelySetCosmologyParticleCount(TopGrid, &ParticleCount, true);
  } else {
    MustCollectParticlesToLevelZero = TRUE;
  }

  if (debug)
    enzo::print("FinalParticleCount = {}\n", ParticleCount);

  MetaData.NumberOfParticles = ParticleCount;

  if (!is_nested) {
    PrintMemoryUsage("Recursive pc set");
  } else {
    RebuildNestedInitialParentLinks(TopGrid);
  }

  return SUCCESS;
}

void RecursivelySetCosmologyParticleCount(HierarchyEntry *GridPoint, PINT *Count,
                                          bool broadcast_count) {
  GridPoint->GridData->AddToParticleNumber(Count);

  if (GridPoint->NextGridThisLevel != NULL)
    RecursivelySetCosmologyParticleCount(GridPoint->NextGridThisLevel, Count, broadcast_count);

  if (GridPoint->NextGridNextLevel != NULL)
    RecursivelySetCosmologyParticleCount(GridPoint->NextGridNextLevel, Count, broadcast_count);

  if (broadcast_count)
    CommunicationBroadcastValue(Count, ROOT_PROCESSOR);
}

}  // namespace cosmo_init
}  // namespace enzo
