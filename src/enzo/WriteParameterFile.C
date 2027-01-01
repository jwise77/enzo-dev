/***********************************************************************
/
/  WRITES A PARAMETER FILE (i.e. TopGrid data)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Robert Harkness
/  date:       February 29th, 2008
/
/  PURPOSE:
/    Writes simulation parameters organized by functional subsystem with
/    section headers and per-section aligned equal signs.
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

#include "preincludes.h"
#include <time.h>
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "EnzoChemicalRegistry.h"
#include "cooling/CoupledDust.h"
#include "EnzoHydroConfig.h"
#include "star/IndividualStarParams.h"
#include "star/PopIIINSMPhysics.h"
#include "typedefs.h"
#include "global_data.h"
#include "HPRefinementParameters.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "StochasticForcing.h"
#include "TopGridData.h"
#include "ActiveParticle.h"
#include "lb/EnzoLoadBalanceConfig.h"

/* function prototypes */

int CosmologyWriteParameters(FILE *fptr, FLOAT StopTime, FLOAT CurrentTime);
int WriteUnits(FILE *fptr);
void get_uuid(char *buffer);
#ifdef TRANSFER
int RadiativeTransferWriteParameters(FILE *fptr);
int WritePhotonSources(FILE *fptr, FLOAT CurrentTime);
#endif /* TRANSFER */
int GrackleWriteParameters(FILE *fptr);

/***********************************************************************
/
/  PURPOSE:
/    Serialize simulation metadata and global parameters to fptr across
/    21 subsystem-grouped enzo::ParamSection blocks plus delegated
/    writers (cosmology/units, Grackle, hp-refinement, chemistry/stars,
/    and radiative transfer) for restart and diagnostic round-tripping.
/
/  UNITS & SCALING INVARIANTS:
/    Calls GetUnits at MetaData.Time for CGS conversion factors. Temporarily
/    scales MustRefineParticlesMinimumMass by mrp_mass_scale (refined
/    top-grid cell volume fraction) and, when UsePhysicalUnit is enabled,
/    converts selected code-unit globals to physical units before writing,
/    restoring them before return so live evolution stays in code units.
/    MinimumMassForRefinement is copied into a local array instead of
/    mutating the global array to preserve FLOAT_UNDEFINED sentinels.
/
/  ALGORITHM STEPS:
/    Step 1: Compute CGS unit factors at MetaData.Time and temporarily
/            rescale selected parameters into output units.
/    Step 2: Emit ParamSection blocks 1-21 and call subsystem writers.
/            CellFlaggingMethod (Sec. 7) must precede
/            AppendActiveParticleType (Sec. 16) for restart parsing.
/    Step 3: Restore temporarily scaled globals back to code units.
/
/  MPI / OPENMP / GPU & OUTPUT INVARIANTS:
/    Host-only serialization invoked without MPI collectives or device
/    accesses (typically on ROOT_PROCESSOR). Emits #-prefixed unit
/    comments and clamps negative CLI-flagged toggles (OutputCoolingTime,
/    OutputDustTemperature, OutputSmoothedDarkMatter) to 0 so one-shot
/    flags do not persist across restarts.
/
************************************************************************/
int WriteParameterFile(FILE *fptr, TopGridData &MetaData, char * /*name*/ = NULL) {
  const Real mrp_mass_scale =
      enzo::pow(1 / (Real(MetaData.TopGridDims[0]) *
                     enzo::pow(Real(RefineBy), Real(MustRefineParticlesRefineToLevel))),
                3);
  MustRefineParticlesMinimumMass *= mrp_mass_scale;

  int dim;
  const auto rank = static_cast<std::size_t>(MetaData.TopGridRank);

  /* Step 1: Compute CGS unit conversions at MetaData.Time. */

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  double MassUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               &MassUnits, MetaData.Time) == FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  Real rhou = 1.0, lenu = 1.0, tempu = 1.0, tu = 1.0, velu = 1.0;
  double massu = 1.0;
  if (UsePhysicalUnit) {
    GetUnits(&rhou, &lenu, &tempu, &tu, &velu, &massu, MetaData.Time);

    /* Convert code-unit parameters back into physical units for output. */
    MustRefineParticlesMinimumMass *= massu;
    StarMakerOverDensityThreshold *= rhou;
    if (SinkMergeDistance > 1.0)
      SinkMergeDistance *= lenu;
    DensityFloor *= rhou;
    TemperatureFloor *= tempu;
    IsothermalSoundSpeed *= velu;
  }

  /* ==========================================================================
     Step 2: Emit Subsystem Parameter Sections (1-21) & Delegated Writers
     1. Simulation State, Time, & Stopping Control
     ========================================================================== */
  {
    enzo::ParamSection sec(fptr, "Simulation State, Time, & Stopping Control");
    sec.write("InitialCycleNumber", MetaData.CycleNumber);
    sec.write_full("InitialTime", MetaData.Time);
    sec.write("InitialCPUTime", MetaData.CPUTime);
    sec.write("CheckpointRestart", CheckpointRestart);
    sec.write_full("StopTime", MetaData.StopTime);
    sec.write("StopCycle", MetaData.StopCycle);
    sec.write("StopCPUTime", MetaData.StopCPUTime);
    sec.write("StopFirstTimeAtLevel", MetaData.StopFirstTimeAtLevel);
    sec.write("StopFirstTimeAtDensity", StopFirstTimeAtDensity);
    sec.write("StopFirstTimeAtMetalEnrichedDensity", StopFirstTimeAtMetalEnrichedDensity);
    sec.write("EnrichedMetalFraction", EnrichedMetalFraction);
    sec.write("NumberOfOutputsBeforeExit", MetaData.NumberOfOutputsBeforeExit);
    sec.write("ResubmitOn", MetaData.ResubmitOn);
    sec.write_if_set("ResubmitCommand", MetaData.ResubmitCommand);
    sec.write("MaximumTopGridTimeStep", MetaData.MaximumTopGridTimeStep);
  }

  /* ==========================================================================
     2. Problem Initialization & Domain Geometry
     ========================================================================== */
  {
    enzo::ParamSection sec(fptr, "Problem Initialization & Domain Geometry");
    sec.write("ProblemType", ProblemType);
#ifdef NEW_PROBLEM_TYPES
    sec.write_if_set("ProblemTypeName", ProblemTypeName);
#endif
    sec.write("TopGridRank", MetaData.TopGridRank);
    sec.write_array("TopGridDimensions", MetaData.TopGridDims, rank);
    sec.write_array("DomainLeftEdge", DomainLeftEdge, rank);
    sec.write_array("DomainRightEdge", DomainRightEdge, rank);
    sec.write_array("LeftFaceBoundaryCondition", (int *)MetaData.LeftFaceBoundaryCondition, rank);
    sec.write_array("RightFaceBoundaryCondition", (int *)MetaData.RightFaceBoundaryCondition, rank);
    sec.write_if_set("BoundaryConditionName", MetaData.BoundaryConditionName);
    sec.write("NumberOfGhostZones", NumberOfGhostZones);
    sec.write_array("GridVelocity", GridVelocity, rank);
    sec.write("Unigrid", Unigrid);
    sec.write("UnigridTranspose", UnigridTranspose);
    sec.write("NumberOfRootGridTilesPerDimensionPerProcessor",
              NumberOfRootGridTilesPerDimensionPerProcessor);
    sec.write_array("UserDefinedRootGridLayout", UserDefinedRootGridLayout, 3);
    sec.write("UsePhysicalUnit", UsePhysicalUnit);
    sec.write("ComovingCoordinates", ComovingCoordinates);
    sec.write("huge_number", huge_number);
    sec.write("tiny_number", tiny_number);
  }

  /* ==========================================================================
     3. Output, Checkpointing, & Streaming Movies
     ========================================================================== */
  {
    enzo::ParamSection sec(fptr, "Output, Checkpointing, & Streaming Movies");
    sec.write("TimeLastRestartDump", MetaData.TimeLastRestartDump);
    sec.write("dtRestartDump", MetaData.dtRestartDump);
    sec.write_full("TimeLastDataDump", MetaData.TimeLastDataDump);
    sec.write_full("dtDataDump", MetaData.dtDataDump);
    sec.write_full("TimeLastInterpolatedDataDump", MetaData.TimeLastInterpolatedDataDump);
    sec.write_full("dtInterpolatedDataDump", MetaData.dtInterpolatedDataDump);
    sec.write_full("TimeLastTracerParticleDump", MetaData.TimeLastTracerParticleDump);
    sec.write_full("dtTracerParticleDump", MetaData.dtTracerParticleDump);
    sec.write("CycleLastRestartDump", MetaData.CycleLastRestartDump);
    sec.write("CycleSkipRestartDump", MetaData.CycleSkipRestartDump);
    sec.write("CycleLastDataDump", MetaData.CycleLastDataDump);
    sec.write("CycleSkipDataDump", MetaData.CycleSkipDataDump);
    sec.write("CycleSkipGlobalDataDump", MetaData.CycleSkipGlobalDataDump);
    sec.write("SubcycleNumber", MetaData.SubcycleNumber);
    sec.write("SubcycleSkipDataDump", MetaData.SubcycleSkipDataDump);
    sec.write("SubcycleLastDataDump", MetaData.SubcycleLastDataDump);
    sec.write("OutputFirstTimeAtLevel", MetaData.OutputFirstTimeAtLevel);
    sec.write("OutputOnDensity", OutputOnDensity);
    sec.write("CurrentDensityOutput", CurrentDensityOutput);
    sec.write("IncrementDensityOutput", IncrementDensityOutput);
    // Output routing, hierarchy format, dump counters, and parallel/ghost I/O flags.
    sec.write("FileDirectedOutput", FileDirectedOutput);
    sec.write("HierarchyFileInputFormat", HierarchyFileInputFormat);
    sec.write("HierarchyFileOutputFormat", HierarchyFileOutputFormat);
    sec.write("RestartDumpNumber", MetaData.RestartDumpNumber);
    sec.write("DataDumpNumber", MetaData.DataDumpNumber);
    sec.write("TimeDumpNumber", MetaData.TimeDumpNumber);
    sec.write("TracerParticleDumpNumber", MetaData.TracerParticleDumpNumber);
    sec.write_if_set("RestartDumpName", MetaData.RestartDumpName);
    sec.write_if_set("DataDumpName", MetaData.DataDumpName);
    sec.write_if_set("TimeDumpName", MetaData.TimeDumpName);
    sec.write_if_set("TracerParticleDumpName", MetaData.TracerParticleDumpName);
    sec.write_if_set("RedshiftDumpName", MetaData.RedshiftDumpName);
    sec.write_if_set("RestartDumpDir", MetaData.RestartDumpDir);
    sec.write_if_set("DataDumpDir", MetaData.DataDumpDir);
    sec.write_if_set("TimeDumpDir", MetaData.TimeDumpDir);
    sec.write_if_set("RedshiftDumpDir", MetaData.RedshiftDumpDir);
    sec.write_if_set("LocalDir", MetaData.LocalDir);
    sec.write_if_set("GlobalDir", MetaData.GlobalDir);
    sec.write("ParallelRootGridIO", ParallelRootGridIO);
    sec.write("ParallelParticleIO", ParallelParticleIO);
    sec.write("PartitionNestedGrids", PartitionNestedGrids);
    sec.write("WriteGhostZones", WriteGhostZones);
    sec.write("ReadGhostZones", ReadGhostZones);
    sec.write("WriteBoundary", WriteBoundary);
    sec.write("OutputParticleTypeGrouping", OutputParticleTypeGrouping);
    // Negative number means that it was flagged from the command line. Don't propagate.
    sec.write("OutputCoolingTime", (OutputCoolingTime < 0) ? 0 : OutputCoolingTime);
    sec.write("OutputTemperature", OutputTemperature);
    sec.write("OutputDustTemperature", (OutputDustTemperature < 0) ? 0 : OutputDustTemperature);
    sec.write("OutputSmoothedDarkMatter",
              (OutputSmoothedDarkMatter < 0) ? 0 : OutputSmoothedDarkMatter);
    sec.write("SmoothedDarkMatterNeighbors", SmoothedDarkMatterNeighbors);
    sec.write("VelAnyl", VelAnyl);
    sec.write("BAnyl", BAnyl);
    sec.write("CubeDumpEnabled", CubeDumpEnabled);
    for (dim = 0; dim < MAX_CUBE_DUMPS; dim++) {
      if (CubeDumps[dim] != NULL) {
        sec.write_indexed("CubeDump", dim, CubeDumps[dim]);
      }
    }
    sec.write_array("ExtraOutputs", ExtraOutputs, static_cast<std::size_t>(MAX_EXTRA_OUTPUTS));
    sec.write("StoreDomainBoundaryMassFlux", StoreDomainBoundaryMassFlux);
    sec.write_if_set("BoundaryMassFluxFilename", BoundaryMassFluxFilename);
    for (dim = 0; dim < MAX_NUMBER_OF_BARYON_FIELDS; dim++) {
      if (BoundaryMassFluxFieldNumbers[dim] >= 0) {
        sec.write_indexed("BoundaryMassFluxFieldNumbers", dim, BoundaryMassFluxFieldNumbers[dim]);
        sec.write_indexed("BoundaryMassFluxContainer", dim, BoundaryMassFluxContainer[dim]);
      }
    }
    sec.write_array("NewMovieLeftEdge", MetaData.NewMovieLeftEdge, rank);
    sec.write_array("NewMovieRightEdge", MetaData.NewMovieRightEdge, rank);
    sec.write("MovieSkipTimestep", MovieSkipTimestep);
    sec.write("Movie3DVolumes", Movie3DVolumes);
    sec.write("MovieVertexCentered", MovieVertexCentered);
    sec.write("NewMovieParticleOn", NewMovieParticleOn);
    sec.write_array("MovieDataField", MovieDataField, static_cast<std::size_t>(MAX_MOVIE_FIELDS));
    sec.write("NewMovieDumpNumber", NewMovieDumpNumber);
    sec.write_if_set("NewMovieName", NewMovieName);
    sec.write("MovieTimestepCounter", MetaData.MovieTimestepCounter);
  }

  /* ==========================================================================
     4 & 5. Cosmology or Physical Units
     ========================================================================== */
  if (ComovingCoordinates) {
    if (CosmologyWriteParameters(fptr, MetaData.StopTime, MetaData.Time) == FAIL) {
      ENZO_FAIL("Error in CosmologyWriteParameters.\n");
    }
  } else {
    if (WriteUnits(fptr) == FAIL) {
      ENZO_FAIL("Error in WriteUnits.\n");
    }
  }

  /* ==========================================================================
     6. Baryon & MHD Field Labels & CGS Conversion Factors
     ========================================================================== */
  {
    enzo::ParamSection sec(fptr, "Baryon & MHD Field Labels & CGS Conversion Factors");
    for (dim = 0; dim < MAX_NUMBER_OF_BARYON_FIELDS; dim++) {
      if (DataLabel[dim])
        sec.write_indexed("DataLabel", dim, DataLabel[dim]);
      if (DataUnits[dim])
        sec.write_indexed("DataUnits", dim, DataUnits[dim]);
      if (DataLabel[dim]) {
        if ((strstr(DataLabel[dim], "Density") != NULL) ||
            (strstr(DataLabel[dim], "Colour") != NULL)) {
          if (strstr(DataLabel[dim], "CR") != NULL) {
            sec.write_indexed("#DataCGSConversionFactor", dim,
                              VelocityUnits * VelocityUnits * DensityUnits);
          } else {
            sec.write_indexed("#DataCGSConversionFactor", dim, DensityUnits);
          }
        }
        if (strstr(DataLabel[dim], "velocity") != NULL) {
          sec.write_indexed_full("#DataCGSConversionFactor", dim, VelocityUnits);
        }
      }
    }
    for (dim = 0; dim < 3; dim++) {
      if (MHDLabel[dim] != NULL)
        sec.write_indexed("MHDLabel", dim, MHDLabel[dim]);
      if (MHDUnits[dim] != NULL)
        sec.write_indexed("MHDUnits", dim, MHDUnits[dim]);
      if (MHDeLabel[dim] != NULL)
        sec.write_indexed("MHDeLabel", dim, MHDeLabel[dim]);
      if (MHDeUnits[dim] != NULL)
        sec.write_indexed("MHDeUnits", dim, MHDeUnits[dim]);
    }
    sec.write_full("#TimeUnits", TimeUnits);
    sec.write_full("#TemperatureUnits", TemperatureUnits);
  }

  /* ==========================================================================
     7. Mesh Refinement & Hierarchy Control
     (CellFlaggingMethod must precede AppendActiveParticleType for restarts.)
     ========================================================================== */
  {
    enzo::ParamSection sec(fptr, "Mesh Refinement & Hierarchy Control");
    sec.write("StaticHierarchy", MetaData.StaticHierarchy);
    sec.write("RefineBy", RefineBy);
    sec.write("MaximumRefinementLevel", MaximumRefinementLevel);
    sec.write("MaximumGravityRefinementLevel", MaximumGravityRefinementLevel);
    sec.write("MaximumParticleRefinementLevel", MaximumParticleRefinementLevel);
    sec.write_array("CellFlaggingMethod", CellFlaggingMethod,
                    static_cast<std::size_t>(MAX_FLAGGING_METHODS));
    sec.write("MinimumEfficiency", MinimumEfficiency);
    sec.write("SubgridSizeAutoAdjust", SubgridSizeAutoAdjust);
    sec.write("OptimalSubgridsPerProcessor", OptimalSubgridsPerProcessor);
    sec.write("OptimalStaticSubgridsPerProcessor", OptimalStaticSubgridsPerProcessor);
    sec.write("SubgridSizeAutoAdjustMinCells", SubgridSizeAutoAdjustMinCells);
    sec.write("SubgridSizeAutoAdjustMaxCells", SubgridSizeAutoAdjustMaxCells);
    sec.write("SubgridSizeAutoAdjustCoresPerUnit", SubgridSizeAutoAdjustCoresPerUnit);
    sec.write("MinimumSubgridEdge", MinimumSubgridEdge);
    sec.write("MaximumSubgridSize", MaximumSubgridSize);
    sec.write("CriticalGridRatio", CriticalGridRatio);
    sec.write("NumberOfBufferZones", NumberOfBufferZones);
    sec.write("ProperNestingBufferZones", ProperNestingBufferZones);
    sec.write("FastSiblingLocatorEntireDomain", FastSiblingLocatorEntireDomain);
    for (dim = 0; dim < MAX_DEPTH_OF_HIERARCHY; dim++) {
      if (RebuildHierarchyCycleSkip[dim] != 1) {
        sec.write_indexed("RebuildHierarchyCycleSkip", dim, RebuildHierarchyCycleSkip[dim]);
      }
    }
    // Flagging thresholds; scale MinimumMassForRefinement copy to keep FLOAT_UNDEFINED intact.
    sec.write_array("SlopeFlaggingFields", SlopeFlaggingFields,
                    static_cast<std::size_t>(MAX_FLAGGING_METHODS));
    sec.write_array("MinimumSlopeForRefinement", MinimumSlopeForRefinement,
                    static_cast<std::size_t>(MAX_FLAGGING_METHODS));
    sec.write_array("SecondDerivativeFlaggingFields", SecondDerivativeFlaggingFields,
                    static_cast<std::size_t>(MAX_FLAGGING_METHODS));
    sec.write_array("MinimumSecondDerivativeForRefinement", MinimumSecondDerivativeForRefinement,
                    static_cast<std::size_t>(MAX_FLAGGING_METHODS));
    sec.write("SecondDerivativeEpsilon", SecondDerivativeEpsilon);
    sec.write_array("MinimumOverDensityForRefinement", MinimumOverDensityForRefinement,
                    static_cast<std::size_t>(MAX_FLAGGING_METHODS));
    {
      double scaled_min_mass[MAX_FLAGGING_METHODS];
      for (int k = 0; k < MAX_FLAGGING_METHODS; k++)
        scaled_min_mass[k] = (MinimumMassForRefinement[k] != FLOAT_UNDEFINED)
                                 ? MinimumMassForRefinement[k] * massu
                                 : FLOAT_UNDEFINED;
      sec.write_array("MinimumMassForRefinement", scaled_min_mass);
    }
    sec.write_array("MinimumMassForRefinementLevelExponent", MinimumMassForRefinementLevelExponent,
                    static_cast<std::size_t>(MAX_FLAGGING_METHODS));
    // Shear, shock, Jeans/resistive-length, and metallicity refinement criteria.
    sec.write("MinimumShearForRefinement", MinimumShearForRefinement);
    sec.write("OldShearMethod", OldShearMethod);
    sec.write("MinimumPressureJumpForRefinement", MinimumPressureJumpForRefinement);
    sec.write("MinimumEnergyRatioForRefinement", MinimumEnergyRatioForRefinement);
    sec.write("ShockwaveRefinementMinMach", ShockwaveRefinementMinMach);
    sec.write("ShockwaveRefinementMinVelocity", ShockwaveRefinementMinVelocity);
    sec.write("ShockwaveRefinementMaxLevel", ShockwaveRefinementMaxLevel);
    sec.write("RefineByJeansLengthSafetyFactor", RefineByJeansLengthSafetyFactor);
    sec.write("JeansRefinementColdTemperature", JeansRefinementColdTemperature);
    sec.write("RefineByResistiveLengthSafetyFactor", RefineByResistiveLengthSafetyFactor);
    sec.write("MetallicityRefinementMinLevel", MetallicityRefinementMinLevel);
    sec.write("MetallicityRefinementMinMetallicity", MetallicityRefinementMinMetallicity);
    sec.write("MetallicityRefinementMinDensity", MetallicityRefinementMinDensity);
    // Dynamic, must-refine, and cooling regions; MRP min mass already carries mrp_mass_scale.
    sec.write("RefineRegionAutoAdjust", RefineRegionAutoAdjust);
    sec.write_array("RefineRegionLeftEdge", RefineRegionLeftEdge, rank);
    sec.write_array("RefineRegionRightEdge", RefineRegionRightEdge, rank);
    sec.write("RefineRegionTimeType", RefineRegionTimeType);
    sec.write_if_set("RefineRegionFile", RefineRegionFile);
    sec.write("MustRefineRegionMinRefinementLevel", MustRefineRegionMinRefinementLevel);
    sec.write_array("MustRefineRegionLeftEdge", MustRefineRegionLeftEdge, rank);
    sec.write_array("MustRefineRegionRightEdge", MustRefineRegionRightEdge, rank);
    sec.write("MustRefineRegionTimeType", MustRefineRegionTimeType);
    sec.write_if_set("MustRefineRegionFile", MustRefineRegionFile);
    sec.write("MustRefineParticlesRefineToLevel", MustRefineParticlesRefineToLevel);
    sec.write("MustRefineParticlesCreateParticles", MustRefineParticlesCreateParticles);
    sec.write("MustRefineParticlesRefineToLevelAutoAdjust",
              MustRefineParticlesRefineToLevelAutoAdjust);
    sec.write("MustRefineParticlesMinimumMass", MustRefineParticlesMinimumMass);
    sec.write_array("MustRefineParticlesLeftEdge", MustRefineParticlesLeftEdge, rank);
    sec.write_array("MustRefineParticlesRightEdge", MustRefineParticlesRightEdge, rank);
    sec.write("UseCoolingRefineRegion", UseCoolingRefineRegion);
    sec.write_array("CoolingRefineRegionLeftEdge", CoolingRefineRegionLeftEdge, rank);
    sec.write_array("CoolingRefineRegionRightEdge", CoolingRefineRegionRightEdge, rank);
    sec.write("CoolingRefineRegionTimeType", CoolingRefineRegionTimeType);
    sec.write_if_set("CoolingRefineRegionFile", CoolingRefineRegionFile);
    // Emit active avoid-refine slots (INT_UNDEFINED marks unused entries).
    for (int ireg = 0; ireg < MAX_STATIC_REGIONS; ireg++) {
      if (AvoidRefineRegionLevel[ireg] != INT_UNDEFINED) {
        sec.write_indexed("AvoidRefineRegionLevel", ireg, AvoidRefineRegionLevel[ireg]);
        sec.write_indexed_array("AvoidRefineRegionLeftEdge", ireg, AvoidRefineRegionLeftEdge[ireg],
                                static_cast<std::size_t>(MAX_DIMENSION));
        sec.write_indexed_array("AvoidRefineRegionRightEdge", ireg,
                                AvoidRefineRegionRightEdge[ireg],
                                static_cast<std::size_t>(MAX_DIMENSION));
      }
    }
    sec.write("MultiRefineRegionMaximumOuterLevel", MultiRefineRegionMaximumOuterLevel);
    sec.write("MultiRefineRegionMinimumOuterLevel", MultiRefineRegionMinimumOuterLevel);
    // Emit active multi-refine (geometry >= 0) and static-refine (!= INT_UNDEFINED) slots.
    for (int ireg = 0; ireg < MAX_STATIC_REGIONS; ireg++) {
      if (MultiRefineRegionGeometry[ireg] >= 0) {
        sec.write_indexed("MultiRefineRegionMaximumLevel", ireg,
                          MultiRefineRegionMaximumLevel[ireg]);
        sec.write_indexed("MultiRefineRegionMinimumLevel", ireg,
                          MultiRefineRegionMinimumLevel[ireg]);
        sec.write_indexed("MultiRefineRegionGeometry", ireg, MultiRefineRegionGeometry[ireg]);
        sec.write_indexed_full("MultiRefineRegionRadius", ireg, MultiRefineRegionRadius[ireg]);
        sec.write_indexed_full("MultiRefineRegionWidth", ireg, MultiRefineRegionWidth[ireg]);
        sec.write_indexed_full("MultiRefineRegionStaggeredRefinement", ireg,
                               MultiRefineRegionStaggeredRefinement[ireg]);
        sec.write_indexed_array("MultiRefineRegionLeftEdge", ireg, MultiRefineRegionLeftEdge[ireg],
                                static_cast<std::size_t>(MAX_DIMENSION));
        sec.write_indexed_array("MultiRefineRegionRightEdge", ireg,
                                MultiRefineRegionRightEdge[ireg],
                                static_cast<std::size_t>(MAX_DIMENSION));
        sec.write_indexed_array("MultiRefineRegionCenter", ireg, MultiRefineRegionCenter[ireg],
                                static_cast<std::size_t>(MAX_DIMENSION));
        sec.write_indexed_array("MultiRefineRegionOrientation", ireg,
                                MultiRefineRegionOrientation[ireg],
                                static_cast<std::size_t>(MAX_DIMENSION));
      }
    }
    for (int ireg = 0; ireg < MAX_STATIC_REGIONS; ireg++) {
      if (StaticRefineRegionLevel[ireg] != INT_UNDEFINED) {
        sec.write_indexed("StaticRefineRegionLevel", ireg, StaticRefineRegionLevel[ireg]);
        sec.write_indexed_array("StaticRefineRegionLeftEdge", ireg,
                                StaticRefineRegionLeftEdge[ireg],
                                static_cast<std::size_t>(MAX_DIMENSION));
        sec.write_indexed_array("StaticRefineRegionRightEdge", ireg,
                                StaticRefineRegionRightEdge[ireg],
                                static_cast<std::size_t>(MAX_DIMENSION));
      }
    }
  }

  /* ==========================================================================
     8. Load Balancing & Parallel Decomposition
     ========================================================================== */
  {
    enzo::ParamSection sec(fptr, "Load Balancing & Parallel Decomposition");
    sec.write("LoadBalancing", LoadBalancing);
    sec.write("ResetLoadBalancing", ResetLoadBalancing);
    sec.write("LoadBalancingMinLevel", LoadBalancingMinLevel);
    sec.write("LoadBalancingMaxLevel", LoadBalancingMaxLevel);
    enzo::lb::WriteLoadBalanceConfigParams(sec, enzo::lb::GlobalLoadBalanceConfig());
    sec.write("HybridParallelRootGridSplit", HybridParallelRootGridSplit);
    sec.write("RepartitionRootGridsOnRestart", RepartitionRootGridsOnRestart);
    sec.write("OptimalRootGridsPerComputeUnit", OptimalRootGridsPerComputeUnit);
  }

  /* ==========================================================================
     9. Hydrodynamics, EOS, Floors, & Magnetohydrodynamics
     ========================================================================== */
  {
    enzo::ParamSection sec(fptr, "Hydrodynamics, EOS, Floors, & Magnetohydrodynamics");
    sec.write("HydroMethod", HydroMethod);
    sec.write("Gamma", Gamma);
    sec.write("Mu", Mu);
    sec.write("PressureFree", PressureFree);
    sec.write("CourantSafetyNumber", MetaData.CourantSafetyNumber);
    sec.write("RootGridCourantSafetyNumber", RootGridCourantSafetyNumber);
    sec.write("FluxCorrection", FluxCorrection);
    sec.write("CorrectParentBoundaryFlux", CorrectParentBoundaryFlux);
    sec.write("InterpolationMethod", InterpolationMethod);
    sec.write("ConservativeInterpolation", ConservativeInterpolation);
    sec.write("DualEnergyFormalism", DualEnergyFormalism);
    sec.write("DualEnergyFormalismEta1", DualEnergyFormalismEta1);
    sec.write("DualEnergyFormalismEta2", DualEnergyFormalismEta2);
    sec.write("PPMFlatteningParameter", MetaData.PPMFlatteningParameter);
    sec.write("PPMDiffusionParameter", MetaData.PPMDiffusionParameter);
    sec.write("PPMSteepeningParameter", MetaData.PPMSteepeningParameter);
    sec.write("ZEUSLinearArtificialViscosity", ZEUSLinearArtificialViscosity);
    sec.write("ZEUSQuadraticArtificialViscosity", ZEUSQuadraticArtificialViscosity);
    sec.write("RiemannSolver", RiemannSolver);
    sec.write("RiemannSolverFallback", RiemannSolverFallback);
    sec.write("ReconstructionMethod", ReconstructionMethod);
    sec.write("ConservativeReconstruction", ConservativeReconstruction);
    if (UseGpuGraphs != 0) {
      sec.write("UseGpuGraphs", UseGpuGraphs);
    }
    sec.write("TimeStepping", TimeStepping);
    sec.write("Theta_Limiter", Theta_Limiter);
    // Coordinate, EOS, and floors; omit unset MHD-CT floor defaults to avoid locking them in.
    sec.write("Coordinate", Coordinate);
    sec.write("EOSType", EOSType);
    sec.write("IsothermalSoundSpeed", IsothermalSoundSpeed);
    sec.write("EOSCriticalDensity", EOSCriticalDensity);
    sec.write("EOSGamma", EOSGamma);
    if (!enzo::hydro::is_mhd_ct(HydroMethod) || DensityFloorExplicit) {
      sec.write("DensityFloor", DensityFloor);
    }
    if (!enzo::hydro::is_mhd_ct(HydroMethod) || TemperatureFloorExplicit) {
      sec.write("TemperatureFloor", TemperatureFloor);
    }
    sec.write("UseMinimumPressureSupport", UseMinimumPressureSupport);
    sec.write("MinimumPressureSupportParameter", MinimumPressureSupportParameter);
    sec.write("UseDrivingField", UseDrivingField);
    sec.write("DrivingEfficiency", DrivingEfficiency);
    sec.write("RandomForcing", RandomForcing);
    sec.write_full("RandomForcingEdot", RandomForcingEdot);
    sec.write("RandomForcingMachNumber", RandomForcingMachNumber);
    sec.write("DrivenFlowProfile", DrivenFlowProfile);
    if (DrivenFlowProfile)
      Forcing.WriteParameters(sec);
    sec.write("UseViscosity", UseViscosity);
    sec.write("ViscosityCoefficient", ViscosityCoefficient);
    sec.write("UseAmbipolarDiffusion", UseAmbipolarDiffusion);
    sec.write("UseResistivity", UseResistivity);
    sec.write("UseGasDrag", UseGasDrag);
    sec.write("GasDragCoefficient", GasDragCoefficient);
    // Divergence cleaning controls and constrained-transport (MHD-CT) options.
    sec.write("DivBDampingLength", DivBDampingLength);
    sec.write("UsePoissonDivergenceCleaning", UsePoissonDivergenceCleaning);
    sec.write("PoissonDivergenceCleaningBoundaryBuffer", PoissonDivergenceCleaningBoundaryBuffer);
    sec.write("PoissonDivergenceCleaningThreshold", PoissonDivergenceCleaningThreshold);
    sec.write("PoissonApproximationThreshold", PoissonApproximationThreshold);
    sec.write("PoissonBoundaryType", PoissonBoundaryType);
    sec.write("MHD_CT_Method", MHD_CT_Method);
    sec.write("CT_AthenaDissipation", CT_AthenaDissipation);
    sec.write("MHDCTSlopeLimiter", MHDCTSlopeLimiter);
    sec.write("MHDCTDualEnergyMethod", MHDCTDualEnergyMethod);
    sec.write("MHDCTPowellSource", MHDCTPowellSource);
    sec.write("MHD_WriteElectric", MHD_WriteElectric);
    sec.write("MHD_ProjectB", MHD_ProjectB);
    sec.write("MHD_ProjectE", MHD_ProjectE);
    sec.write("ResetMagneticField", ResetMagneticField);
    sec.write_array("ResetMagneticFieldAmplitude", ResetMagneticFieldAmplitude, 3);
  }

  /* ==========================================================================
     10. Hybrid hp-Refinement (emitted only when non-default)
     ========================================================================== */
  enzo::hp::WriteHPParams(fptr, HPParams);
  enzo::hydro::WriteHighOrderSolverParams(fptr, HighOrderParams);

  /* ==========================================================================
     11. Gravity & External Potentials
     ========================================================================== */
  {
    enzo::ParamSection sec(fptr, "Gravity & External Potentials");
    sec.write("SelfGravity", SelfGravity);
    sec.write("SelfGravityGasOff", SelfGravityGasOff);
    sec.write("GravitationalConstant", GravitationalConstant);
    sec.write("TopGridGravityBoundary", MetaData.GravityBoundary);
    sec.write("ComputePotential", ComputePotential);
    sec.write("PotentialIterations", PotentialIterations);
    sec.write("WritePotential", WritePotential);
    sec.write("WriteAcceleration", WriteAcceleration);
    sec.write("WriteExternalAccel", WriteExternalAccel);
    sec.write("ParticleSubgridDepositMode", ParticleSubgridDepositMode);
    sec.write("UniformGravity", UniformGravity);
    sec.write("UniformGravityDirection", UniformGravityDirection);
    sec.write_array("UniformGravityConstant", UniformGravityConstant, 3);
    sec.write("PointSourceGravity", PointSourceGravity);
    sec.write_array("PointSourceGravityPosition", PointSourceGravityPosition, rank);
    sec.write("PointSourceGravityConstant", PointSourceGravityConstant);
    sec.write("PointSourceGravityCoreRadius", PointSourceGravityCoreRadius);
    // Analytic disk/bulge/DM halo potential (NFW or B95 profile) and generic external gravity.
    sec.write("DiskGravity", DiskGravity);
    sec.write_array("DiskGravityPosition", DiskGravityPosition, rank);
    sec.write_array("DiskGravityAngularMomentum", DiskGravityAngularMomentum, rank);
    sec.write("DiskGravityStellarDiskMass", DiskGravityStellarDiskMass);
    sec.write("DiskGravityStellarDiskScaleHeightR", DiskGravityStellarDiskScaleHeightR);
    sec.write("DiskGravityStellarDiskScaleHeightz", DiskGravityStellarDiskScaleHeightz);
    sec.write("DiskGravityStellarBulgeMass", DiskGravityStellarBulgeMass);
    sec.write("DiskGravityStellarBulgeR", DiskGravityStellarBulgeR);
    sec.write("DiskGravityDarkMatterUseNFW", DiskGravityDarkMatterUseNFW);
    sec.write("DiskGravityDarkMatterMass", DiskGravityDarkMatterMass);
    sec.write("DiskGravityDarkMatterConcentration", DiskGravityDarkMatterConcentration);
    sec.write("DiskGravityDarkMatterUseB95", DiskGravityDarkMatterUseB95);
    sec.write("DiskGravityDarkMatterR", DiskGravityDarkMatterR);
    sec.write("DiskGravityDarkMatterDensity", DiskGravityDarkMatterDensity);
    sec.write("ExternalGravity", ExternalGravity);
    sec.write("ExternalGravityConstant", ExternalGravityConstant);
    sec.write("ExternalGravityRadius", ExternalGravityRadius);
    sec.write("ExternalGravityDensity", ExternalGravityDensity);
    sec.write_array("ExternalGravityPosition", ExternalGravityPosition, rank);
  }

  /* ==========================================================================
     12. Chemistry, Radiative Cooling, & Grackle
     ========================================================================== */
  {
    enzo::ParamSection sec(fptr, "Chemistry & Radiative Cooling");
    sec.write("use_grackle", use_grackle);
    sec.write("RadiativeCooling", RadiativeCooling);
    sec.write("RadiativeCoolingModel", RadiativeCoolingModel);
    sec.write("UseCoolingTimestep", UseCoolingTimestep);
    sec.write("CoolingTimestepSafetyFactor", CoolingTimestepSafetyFactor);
    sec.write("GadgetEquilibriumCooling", GadgetEquilibriumCooling);
    sec.write("MultiSpecies", MultiSpecies);
    sec.write("MetalCooling", MetalCooling);
    sec.write_if_set("MetalCoolingTable", MetalCoolingTable);
    sec.write("MultiMetals", MultiMetals);
    sec.write("CIECooling", CIECooling);
    sec.write("H2OpticalDepthApproximation", H2OpticalDepthApproximation);
    sec.write("H2ChemistryTimestepLimiter", H2ChemistryTimestepLimiter);
    sec.write("ChemistrySolver", ChemistrySolver);
    sec.write("ChemistryRosenbrockSwitchIters", ChemistryRosenbrockSwitchIters);
    sec.write("ChemistryRosenbrockMaxSubcycles", ChemistryRosenbrockMaxSubcycles);
    sec.write("ChemistryRosenbrockRTol", ChemistryRosenbrockRTol);
    sec.write("ChemistryRosenbrockATol", ChemistryRosenbrockATol);
    sec.write("ChemistryStrangSplit", ChemistryStrangSplit);
    sec.write("ThreeBodyRate", ThreeBodyRate);
    sec.write("H2FormationOnDust", H2FormationOnDust);
    sec.write("CloudyCoolingGridFile", CloudyCoolingData.CloudyCoolingGridFile);
    sec.write("IncludeCloudyHeating", CloudyCoolingData.IncludeCloudyHeating);
    sec.write("CMBTemperatureFloor", CloudyCoolingData.CMBTemperatureFloor);
    sec.write("CloudyElectronFractionFactor", CloudyCoolingData.CloudyElectronFractionFactor);
    // CoolData/RateData species fractions, table bin bounds, X-ray/H2 toggles, and PE heating.
    sec.write("HydrogenFractionByMass", CoolData.HydrogenFractionByMass);
    sec.write("DeuteriumToHydrogenRatio", CoolData.DeuteriumToHydrogenRatio);
    sec.write("SolarMetalFractionByMass", CoolData.SolarMetalFractionByMass);
    sec.write("NumberOfTemperatureBins", CoolData.NumberOfTemperatureBins);
    sec.write("TemperatureStart", CoolData.TemperatureStart);
    sec.write("TemperatureEnd", CoolData.TemperatureEnd);
    sec.write("CoolDataIh2co", CoolData.ih2co);
    sec.write("CoolDataIpiht", CoolData.ipiht);
    sec.write("CoolDataCompXray", CoolData.comp_xray);
    sec.write("CoolDataTempXray", CoolData.temp_xray);
    sec.write("RateDataCaseBRecombination", RateData.CaseBRecombination);
    sec.write("NumberOfDustTemperatureBins", RateData.NumberOfDustTemperatureBins);
    sec.write("DustTemperatureStart", RateData.DustTemperatureStart);
    sec.write("DustTemperatureEnd", RateData.DustTemperatureEnd);
    sec.write("PhotoelectricHeating", PhotoelectricHeating);
    sec.write("PhotoelectricHeatingRate", PhotoelectricHeatingRate);
  }
  if (GrackleWriteParameters(fptr) == FAIL) {
    ENZO_FAIL("Error in GrackleWriteParameters.\n");
  }

  /* ==========================================================================
     13. Particles
     ========================================================================== */
  {
    enzo::ParamSection sec(fptr, "Particles");
    sec.write_raw("NumberOfParticles",
                  enzo::format("{} (do not modify)", MetaData.NumberOfParticles));
    sec.write("ParticleBoundaryType", MetaData.ParticleBoundaryType);
    sec.write("ParticleCourantSafetyNumber", ParticleCourantSafetyNumber);
    sec.write("ParticleTypeInFile", ParticleTypeInFile);
    sec.write("ParticleIOFormat", ParticleIOFormat);
    sec.write("ParticleMortonSort", ParticleMortonSort);
    sec.write("NumberOfParticleAttributes", NumberOfParticleAttributes);
    sec.write("TracerParticleOn", TracerParticleOn);
    sec.write("TracerParticleOutputVelocity", TracerParticleOutputVelocity);
    sec.write("MonteCarloTracerParticlesOn", MCTracerParams.Enabled);
    if (MCTracerParams.Enabled) {
      sec.write("NumberOfMonteCarloTracerParticlesPerCell", MCTracerParams.ParticlesPerCell);
      sec.write("MonteCarloTracerTargetMass", MCTracerParams.TargetPacketMass);
      sec.write("MonteCarloTracerTargetCount", MCTracerParams.TargetTotalCount);
      sec.write_array("MonteCarloTracerCreationLeftEdge", MCTracerParams.CreationLeftEdge,
                      static_cast<std::size_t>(MetaData.TopGridRank));
      sec.write_array("MonteCarloTracerCreationRightEdge", MCTracerParams.CreationRightEdge,
                      static_cast<std::size_t>(MetaData.TopGridRank));
      sec.write("MonteCarloTracerRecordHistory", MCTracerParams.RecordHistory);
      sec.write("NumberOfMonteCarloTracerParticleAttributes",
                MCTracerParams.effective_num_attributes());
      // Hardcode FALSE so restart loads do not re-seed duplicate Monte Carlo tracer packets.
      sec.write("MonteCarloTracerParticlesAddToRestart", FALSE);
      sec.write("MonteCarloTracerIOFormat", MCTracerParams.IOFormat);
      sec.write("MonteCarloTracerRandomSeed", MCTracerParams.RandomSeed);
    }
    sec.write("ParticleSplitterIterations", ParticleSplitterIterations);
    sec.write("ParticleSplitterRandomSeed", ParticleSplitterRandomSeed);
    sec.write("ParticleSplitterChildrenParticleSeparation",
              ParticleSplitterChildrenParticleSeparation);
    for (int d = 0; d < MAX_DIMENSION; d++) {
      sec.write_indexed_array("ParticleSplitterFraction", d, ParticleSplitterFraction[d],
                              static_cast<std::size_t>(MAX_SPLIT_ITERATIONS));
    }
    sec.write_array("ParticleSplitterCenter", ParticleSplitterCenter,
                    static_cast<std::size_t>(MAX_DIMENSION));
    for (int d = 0; d < MAX_DIMENSION; d++) {
      sec.write_indexed_array("ParticleSplitterCenterRegion", d, ParticleSplitterCenterRegion[d],
                              static_cast<std::size_t>(MAX_SPLIT_ITERATIONS));
    }
    sec.write("ParticleSplitterMustRefine", ParticleSplitterMustRefine);
    sec.write_if_set("ParticleSplitterMustRefineIDFile", ParticleSplitterMustRefineIDFile);
    sec.write("ParticleSplitterMustRefineOnly", ParticleSplitterMustRefineOnly);
  }

  /* ==========================================================================
     14. Star Formation & Stellar Feedback
     ========================================================================== */
  {
    enzo::ParamSection sec(fptr, "Star Formation & Stellar Feedback");
    sec.write("StarParticleCreation", StarParticleCreation);
    sec.write("StarParticleFeedback", StarParticleFeedback);
    sec.write("StarParticleRadiativeFeedback", StarParticleRadiativeFeedback);
    sec.write("StarParticleTrueDeletion", StarParticleTrueDeletion);
    sec.write("StarOverlapMode", StarOverlapMode);
    sec.write("StarFormationOncePerRootGridTimeStep", StarFormationOncePerRootGridTimeStep);
    sec.write("StarMakerOverDensityThreshold", StarMakerOverDensityThreshold);
    sec.write("StarMakerUseOverDensityThreshold", StarMakerUseOverDensityThreshold);
    sec.write("StarMakerMaximumFractionCell", StarMakerMaximumFractionCell);
    sec.write("StarMakerSHDensityThreshold", StarMakerSHDensityThreshold);
    sec.write("StarMakerTimeIndependentFormation", StarMakerTimeIndependentFormation);
    sec.write("StarMakerMassEfficiency", StarMakerMassEfficiency);
    sec.write("StarMakerMinimumMass", StarMakerMinimumMass);
    sec.write("StarMakerMinimumDynamicalTime", StarMakerMinimumDynamicalTime);
    sec.write("StarMassEjectionFraction", StarMassEjectionFraction);
    sec.write("StarMetalYield", StarMetalYield);
    sec.write("StarEnergyToThermalFeedback", StarEnergyToThermalFeedback);
    sec.write("StarEnergyToStellarUV", StarEnergyToStellarUV);
    sec.write("StarEnergyToQuasarUV", StarEnergyToQuasarUV);
    sec.write("StarFeedbackKineticFraction", StarFeedbackKineticFraction);
    sec.write("StarMakerExplosionDelayTime", StarMakerExplosionDelayTime);
    sec.write("StarFeedbackDistRadius", StarFeedbackDistRadius);
    sec.write("StarFeedbackDistCellStep", StarFeedbackDistCellStep);
    // Eligibility criteria, metal/PN yields, and time-ramped mass/thermal-efficiency controls.
    sec.write("StarMakerUseJeansMass", StarMakerUseJeansMass);
    sec.write("StarMakerVelDivCrit", StarMakerVelDivCrit);
    sec.write("StarMakerSelfBoundCrit", StarMakerSelfBoundCrit);
    sec.write("StarMakerThermalCrit", StarMakerThermalCrit);
    sec.write("StarMakerH2Crit", StarMakerH2Crit);
    sec.write("StarMakerTemperatureThreshold", StarMakerTemperatureThreshold);
    sec.write("StarMakerTypeIaSNe", StarMakerTypeIaSNe);
    sec.write("StarMakerTypeIISNeMetalField", StarMakerTypeIISNeMetalField);
    sec.write("StarMakerPlanetaryNebulae", StarMakerPlanetaryNebulae);
    sec.write("StarMakerMinimumMassRamp", StarMakerMinimumMassRamp);
    sec.write("StarMakerMinimumMassRampStartTime", StarMakerMinimumMassRampStartTime);
    sec.write("StarMakerMinimumMassRampStartMass", StarMakerMinimumMassRampStartMass);
    sec.write("StarMakerMinimumMassRampEndTime", StarMakerMinimumMassRampEndTime);
    sec.write("StarMakerMinimumMassRampEndMass", StarMakerMinimumMassRampEndMass);
    sec.write("StarFeedbackThermalEfficiencyRamp", StarFeedbackThermalEfficiencyRamp);
    sec.write("StarFeedbackThermalEfficiencyRampStartTime",
              StarFeedbackThermalEfficiencyRampStartTime);
    sec.write("StarFeedbackThermalEfficiencyRampStartValue",
              StarFeedbackThermalEfficiencyRampStartValue);
    sec.write("StarFeedbackThermalEfficiencyRampEndTime", StarFeedbackThermalEfficiencyRampEndTime);
    sec.write("StarFeedbackThermalEfficiencyRampEndValue",
              StarFeedbackThermalEfficiencyRampEndValue);
    // H2-regulated star formation, sink merging/accretion, stellar winds, and magnetic SNe.
    sec.write("H2StarMakerEfficiency", H2StarMakerEfficiency);
    sec.write("H2StarMakerNumberDensityThreshold", H2StarMakerNumberDensityThreshold);
    sec.write("H2StarMakerMinimumMass", H2StarMakerMinimumMass);
    sec.write("H2StarMakerMinimumH2FractionForStarFormation",
              H2StarMakerMinimumH2FractionForStarFormation);
    sec.write("H2StarMakerStochastic", H2StarMakerStochastic);
    sec.write("H2StarMakerUseSobolevColumn", H2StarMakerUseSobolevColumn);
    sec.write("H2StarMakerSigmaOverR", H2StarMakerSigmaOverR);
    sec.write("H2StarMakerAssumeColdWarmPressureBalance", H2StarMakerAssumeColdWarmPressureBalance);
    sec.write("H2StarMakerH2DissociationFlux_MW", H2StarMakerH2DissociationFlux_MW);
    sec.write("H2StarMakerH2FloorInColdGas", H2StarMakerH2FloorInColdGas);
    sec.write("H2StarMakerColdGasTemperature", H2StarMakerColdGasTemperature);
    sec.write("BigStarFormation", BigStarFormation);
    sec.write("BigStarFormationDone", BigStarFormationDone);
    sec.write("BigStarSeparation", BigStarSeparation);
    sec.write("SimpleQ", SimpleQ);
    sec.write("SimpleRampTime", SimpleRampTime);
    sec.write("SinkMergeDistance", SinkMergeDistance);
    sec.write("SinkMergeMass", SinkMergeMass);
    sec.write("AccretionKernal", AccretionKernal);
    sec.write("StellarWindFeedback", StellarWindFeedback);
    sec.write("StellarWindTurnOnMass", StellarWindTurnOnMass);
    sec.write("MSStellarWindTurnOnMass", MSStellarWindTurnOnMass);
    sec.write("StellarWindSpeed", StellarWindSpeed);
    sec.write("StellarWindDensity", StellarWindDensity);
    sec.write("StellarWindRadius", StellarWindRadius);
    sec.write("StellarWindTemperature", StellarWindTemperature);
    sec.write_array("StellarWindCenterPosition", StellarWindCenterPosition, rank);
    sec.write("UseMagneticSupernovaFeedback", UseMagneticSupernovaFeedback);
    sec.write("MagneticSupernovaRadius", MagneticSupernovaRadius);
    sec.write("MagneticSupernovaEnergy", MagneticSupernovaEnergy);
    sec.write("MagneticSupernovaDuration", MagneticSupernovaDuration);
    // Unresolved star cluster feedback, Pop III IMF/SN/BH physics, and old-star/SNIa yields.
    sec.write("StarClusterUseMetalField", StarClusterUseMetalField);
    sec.write("StarClusterUnresolvedModel", StarClusterUnresolvedModel);
    sec.write("StarClusterMinDynamicalTime", StarClusterMinDynamicalTime);
    sec.write("StarClusterIonizingLuminosity", StarClusterIonizingLuminosity);
    sec.write("StarClusterHeliumIonization", StarClusterHeliumIonization);
    sec.write("StarClusterSNEnergy", StarClusterSNEnergy);
    sec.write("StarClusterSNRadius", StarClusterSNRadius);
    sec.write("StarClusterFormEfficiency", StarClusterFormEfficiency);
    sec.write("StarClusterMinimumMass", StarClusterMinimumMass);
    sec.write("StarClusterCombineRadius", StarClusterCombineRadius);
    sec.write_array("StarClusterRegionLeftEdge", StarClusterRegionLeftEdge, 3);
    sec.write_array("StarClusterRegionRightEdge", StarClusterRegionRightEdge, 3);
    sec.write("PopIIIStarMass", PopIIIStarMass);
    sec.write("PopIIIInitialMassFunction", PopIIIInitialMassFunction);
    sec.write("PopIIIInitialMassFunctionSeed", PopIIIInitialMassFunctionSeed);
    sec.write("PopIIIInitialMassFunctionCalls", PopIIIInitialMassFunctionCalls);
    sec.write_multi("PopIIIMassRange", PopIIILowerMassCutoff, PopIIIUpperMassCutoff);
    sec.write("PopIIIInitialMassFunctionSlope", PopIIIInitialMassFunctionSlope);
    sec.write("PopIIIHeliumIonization", PopIIIHeliumIonization);
    sec.write("PopIIIBlackHoles", PopIIIBlackHoles);
    sec.write("PopIIIBHLuminosityEfficiency", PopIIIBHLuminosityEfficiency);
    sec.write("PopIIIOverDensityThreshold", PopIIIOverDensityThreshold);
    sec.write("PopIIIH2CriticalFraction", PopIIIH2CriticalFraction);
    sec.write("PopIIIMetalCriticalFraction", PopIIIMetalCriticalFraction);
    sec.write("PopIIISupernovaExplosions", PopIIISupernovaExplosions);
    sec.write("PopIIISupernovaRadius", PopIIISupernovaRadius);
    sec.write("PopIIISupernovaUseColour", PopIIISupernovaUseColour);
    sec.write("PopIIIColorDensityThreshold", PopIIIColorDensityThreshold);
    sec.write("PopIIIColorMass", PopIIIColorMass);
    sec.write("PopIIIUseHypernova", PopIIIUseHypernova);
    sec.write("PopIIIOutputOnFeedback", PopIIIOutputOnFeedback);
    sec.write("PopIIIRotating", PopIIIRotating);
    sec.write("OldStarFeedbackAlpha", OldStarFeedbackAlpha);
    sec.write("SNIaFeedbackEnergy", SNIaFeedbackEnergy);
  }

  enzo::chem::WriteChemicalRegistryParams(fptr);
  enzo::dust::WriteCoupledDustParams(fptr);
  enzo::star::WriteIndividualStarParams(fptr);
  enzo::star::WritePopIIINSMParams(fptr);

  /* ==========================================================================
     15. Massive Black Holes & Cluster SMBH Feedback
     ========================================================================== */
  {
    enzo::ParamSection sec(fptr, "Massive Black Holes & Cluster SMBH Feedback");
    sec.write("MBHAccretion", MBHAccretion);
    sec.write("MBHAccretionRadius", MBHAccretionRadius);
    sec.write("MBHAccretingMassRatio", MBHAccretingMassRatio);
    sec.write("MBHAccretionFixedTemperature", MBHAccretionFixedTemperature);
    sec.write("MBHAccretionFixedRate", MBHAccretionFixedRate);
    sec.write("MBHTurnOffStarFormation", MBHTurnOffStarFormation);
    sec.write("MBHCombineRadius", MBHCombineRadius);
    sec.write("MBHMinDynamicalTime", MBHMinDynamicalTime);
    sec.write("MBHFeedback", MBHFeedback);
    sec.write("MBHFeedbackRadiativeEfficiency", MBHFeedbackRadiativeEfficiency);
    sec.write("MBHFeedbackEnergyCoupling", MBHFeedbackEnergyCoupling);
    sec.write("MBHFeedbackMassEjectionFraction", MBHFeedbackMassEjectionFraction);
    sec.write("MBHFeedbackMetalYield", MBHFeedbackMetalYield);
    sec.write("MBHFeedbackThermalRadius", MBHFeedbackThermalRadius);
    sec.write("MBHFeedbackJetsThresholdMass", MBHFeedbackJetsThresholdMass);
    sec.write("MBHParticleIO", MBHParticleIO);
    sec.write_if_set("MBHParticleIOFilename", MBHParticleIOFilename);
    sec.write_if_set("MBHInsertLocationFilename", MBHInsertLocationFilename);
    // Cluster-scale SMBH jet launching, cold-gas accretion trigger, and galaxy profile params.
    sec.write("ClusterSMBHFeedback", ClusterSMBHFeedback);
    sec.write("ClusterSMBHJetMdot", ClusterSMBHJetMdot);
    sec.write("ClusterSMBHJetRadius", ClusterSMBHJetRadius);
    sec.write("ClusterSMBHJetLaunchOffset", ClusterSMBHJetLaunchOffset);
    sec.write("ClusterSMBHStartTime", ClusterSMBHStartTime);
    sec.write("ClusterSMBHTramp", ClusterSMBHTramp);
    sec.write("ClusterSMBHJetOpenAngleRadius", ClusterSMBHJetOpenAngleRadius);
    sec.write("ClusterSMBHJetEdot", ClusterSMBHJetEdot);
    sec.write("ClusterSMBHKineticFraction", ClusterSMBHKineticFraction);
    sec.write("ClusterSMBHJetAngleTheta", ClusterSMBHJetAngleTheta);
    sec.write("ClusterSMBHJetAnglePhi", ClusterSMBHJetAnglePhi);
    sec.write("ClusterSMBHJetPrecessionPeriod", ClusterSMBHJetPrecessionPeriod);
    sec.write("ClusterSMBHCalculateGasMass", ClusterSMBHCalculateGasMass);
    sec.write("ClusterSMBHFeedbackSwitch", ClusterSMBHFeedbackSwitch);
    sec.write("ClusterSMBHEnoughColdGas", ClusterSMBHEnoughColdGas);
    sec.write("ClusterSMBHAccretionTime", ClusterSMBHAccretionTime);
    sec.write("ClusterSMBHJetDim", ClusterSMBHJetDim);
    sec.write("ClusterSMBHAccretionEpsilon", ClusterSMBHAccretionEpsilon);
    sec.write("ClusterSMBHDiskRadius", ClusterSMBHDiskRadius);
    sec.write("ClusterSMBHBCG", ClusterSMBHBCG);
    sec.write("ClusterSMBHMass", ClusterSMBHMass);
    sec.write("EllipticalGalaxyRe", EllipticalGalaxyRe);
  }

  /* ==========================================================================
     16. Active Particles & SmartStar
     ========================================================================== */
  {
    enzo::ParamSection sec(fptr, "Active Particles & SmartStar");
    for (int i = 0; i < EnabledActiveParticlesCount; i++) {
      sec.write("AppendActiveParticleType", EnabledActiveParticles[i]->particle_name.c_str());
    }
    sec.write("ActiveParticleDensityThreshold", ActiveParticleDensityThreshold);
    sec.write("SmartStarAccretion", SmartStarAccretion);
    sec.write("SmartStarFeedback", SmartStarFeedback);
    sec.write("SmartStarEddingtonCap", SmartStarEddingtonCap);
    sec.write("SmartStarBHFeedback", SmartStarBHFeedback);
    sec.write("SmartStarBHRadiativeFeedback", SmartStarBHRadiativeFeedback);
    sec.write("SmartStarBHJetFeedback", SmartStarBHJetFeedback);
    sec.write("SmartStarBHThermalFeedback", SmartStarBHThermalFeedback);
    sec.write("SmartStarStellarRadiativeFeedback", SmartStarStellarRadiativeFeedback);
    sec.write("SmartStarJetVelocity", SmartStarJetVelocity);
    sec.write("SmartStarSuperEddingtonAdjustment", SmartStarSuperEddingtonAdjustment);
    sec.write("SmartStarSpin", SmartStarSpin);
    sec.write("SmartStarSMSLifetime", SmartStarSMSLifetime);
    sec.write("SmartStarSVMSeeding", SmartStarSVMSeeding);
    sec.write_if_set("SmartStarSVMModelFile", SmartStarSVMModelFile);
    sec.write_if_set("SmartStarSVMSubset", SmartStarSVMSubset);
    sec.write("SmartStarSVMThreshold", SmartStarSVMThreshold);
    sec.write("SmartStarSVMApertureRadiusPc", SmartStarSVMApertureRadiusPc);
    sec.write("SmartStarSVMPromoteDirectBH", SmartStarSVMPromoteDirectBH);
    sec.write("SmartStarSMSWindFeedback", SmartStarSMSWindFeedback);
    sec.write("SmartStarSMSMassLossMode", SmartStarSMSMassLossMode);
    sec.write_if_set("SmartStarSMSYieldsFilename", SmartStarSMSYieldsFilename);
    sec.write("SmartStarSMSWindVelocityKmS", SmartStarSMSWindVelocityKmS);
    sec.write("NuclearCutoutTrigger", NuclearCutoutTrigger);
    sec.write("NuclearCutoutSMSMassMsun", NuclearCutoutSMSMassMsun);
    sec.write("NuclearCutoutMdotMsunYr", NuclearCutoutMdotMsunYr);
    sec.write("NuclearCutoutNSCSigmaMsunPc2", NuclearCutoutNSCSigmaMsunPc2);
    sec.write("NuclearCutoutLbolErgS", NuclearCutoutLbolErgS);
    sec.write("NuclearCutoutColumnNHCm2", NuclearCutoutColumnNHCm2);
    sec.write("NuclearCutoutMinIntervalMyr", NuclearCutoutMinIntervalMyr);
    sec.write("NuclearCutoutRadiusPc", NuclearCutoutRadiusPc);
    sec.write_if_set("NuclearCutoutManifestFilename", NuclearCutoutManifestFilename);
  }

  /* ==========================================================================
     17. Radiation & Radiative Transfer
     ========================================================================== */
  {
    enzo::ParamSection sec(fptr, "Radiation & Radiative Transfer");
    sec.write("RadiationFieldType", RadiationFieldType);
    sec.write("TabulatedLWBackground", TabulatedLWBackground);
    sec.write("LymanWernerTableFile", RadiationData.LymanWernerTableFile
                                          ? RadiationData.LymanWernerTableFile
                                          : "LW_J21.in");
    sec.write("HM12PhotoratesFile",
              RateData.HM12PhotoratesFile ? RateData.HM12PhotoratesFile : "hm12_photorates.dat");
    sec.write("AdjustUVBackground", AdjustUVBackground);
    sec.write("AdjustUVBackgroundHighRedshift", AdjustUVBackgroundHighRedshift);
    sec.write("SetUVBAmplitude", SetUVBAmplitude);
    sec.write("SetHeIIHeatingScale", SetHeIIHeatingScale);
    sec.write("RadiationFieldLevelRecompute", RadiationFieldLevelRecompute);
    sec.write("RadiationFieldRedshift", RadiationFieldRedshift);
    sec.write("RadiationShield", RadiationData.RadiationShield);
    sec.write("RadiationSpectrumNormalization", CoolData.f3);
    sec.write("RadiationSpectrumSlope", CoolData.alpha0);
    sec.write("CoolDataf0to3", CoolData.f0to3);
    sec.write("RadiationRedshiftOn", CoolData.RadiationRedshiftOn);
    sec.write("RadiationRedshiftOff", CoolData.RadiationRedshiftOff);
    sec.write("RadiationRedshiftFullOn", CoolData.RadiationRedshiftFullOn);
    sec.write("RadiationRedshiftDropOff", CoolData.RadiationRedshiftDropOff);
    // Discrete radiative transfer, X-ray ionization/heating, and FLD/emissivity hooks.
    sec.write("RadiativeTransfer", RadiativeTransfer);
    sec.write("RadiationXRaySecondaryIon", RadiationXRaySecondaryIon);
    sec.write("RadiationXRayComptonHeating", RadiationXRayComptonHeating);
    sec.write("RadiativeTransferFLD", RadiativeTransferFLD);
#ifdef TRANSFER
    sec.write_if_set("RadHydroParamfile", MetaData.RadHydroParameterFname);
#endif
    sec.write("ImplicitProblem", ImplicitProblem);
#ifdef EMISSIVITY
    sec.write("StarMakerEmissivityField", StarMakerEmissivityField);
    sec.write("uv_param", uv_param);
#endif
  }
#ifdef TRANSFER
  if (RadiativeTransferWriteParameters(fptr) == FAIL) {
    ENZO_FAIL("Error in RadiativeTransferWriteParameters.\n");
  }
  if (ProblemType == 50) {
    if (WritePhotonSources(fptr, MetaData.Time) == FAIL) {
      ENZO_FAIL("Error in WritePhotonSources.\n");
    }
  }
#endif

  /* ==========================================================================
     18. Additional Physics (Cosmic Rays, Conduction, Shocks, SGS, Fuzzy DM)
     ========================================================================== */
  {
    enzo::ParamSection sec(fptr, "Additional Physics (CR, Conduction, Shocks, SGS, Fuzzy DM)");
    sec.write("CRModel", CRModel);
    sec.write("CRDiffusion", CRDiffusion);
    sec.write("CRHeating", CRHeating);
    sec.write("CRStreaming", CRStreaming);
    sec.write("CRStreamVelocityFactor", CRStreamVelocityFactor);
    sec.write("CRStreamStabilityFactor", CRStreamStabilityFactor);
    sec.write("CRkappa", CRkappa);
    sec.write("CRCourantSafetyNumber", CRCourantSafetyNumber);
    sec.write("CRFeedback", CRFeedback);
    sec.write("CRdensFloor", CRdensFloor);
    sec.write("CRmaxSoundSpeed", CRmaxSoundSpeed);
    sec.write("CRgamma", CRgamma);
    sec.write("CosmologySimulationUniformCR", CosmologySimulationUniformCR);
    sec.write("IsotropicConduction", IsotropicConduction);
    sec.write("AnisotropicConduction", AnisotropicConduction);
    sec.write("IsotropicConductionSpitzerFraction", IsotropicConductionSpitzerFraction);
    sec.write("AnisotropicConductionSpitzerFraction", AnisotropicConductionSpitzerFraction);
    sec.write("ConductionCourantSafetyNumber", ConductionCourantSafetyNumber);
    sec.write("SpeedOfLightTimeStepLimit", SpeedOfLightTimeStepLimit);
    sec.write("ConductionDynamicRebuildHierarchy", ConductionDynamicRebuildHierarchy);
    sec.write("ConductionDynamicRebuildMinLevel", ConductionDynamicRebuildMinLevel);
    sec.write("ShockMethod", ShockMethod);
    sec.write("ShockTemperatureFloor", ShockTemperatureFloor);
    sec.write("StorePreShockFields", StorePreShockFields);
    sec.write("FindShocksOnlyOnOutput", FindShocksOnlyOnOutput);
    // Subgrid-scale (SGS) turbulence filter/closure coefficients and fuzzy dark matter params.
    sec.write("UseSGSModel", UseSGSModel);
    sec.write("SGSFilterWidth", SGSFilterWidth);
    sec.write("SGSFilterStencil", SGSFilterStencil);
    sec.write_array("SGSFilterWeights", SGSFilterWeights, 4);
    sec.write("SGScoeffERS2M2Star", SGScoeffERS2M2Star);
    sec.write("SGScoeffEVStarEnS2Star", SGScoeffEVStarEnS2Star);
    sec.write("SGScoeffEnS2StarTrace", SGScoeffEnS2StarTrace);
    sec.write("SGScoeffNLemfCompr", SGScoeffNLemfCompr);
    sec.write("SGScoeffNLu", SGScoeffNLu);
    sec.write("SGScoeffNLuNormedEnS2Star", SGScoeffNLuNormedEnS2Star);
    sec.write("SGScoeffNLb", SGScoeffNLb);
    sec.write("SGScoeffSSu", SGScoeffSSu);
    sec.write("SGScoeffSSb", SGScoeffSSb);
    sec.write("SGScoeffSSemf", SGScoeffSSemf);
    sec.write("QuantumPressure", QuantumPressure);
    sec.write("FDMCollapseAbsorbingBoundary", FDMCollapseAbsorbingBoundary);
    sec.write("FDMMass", FDMMass);
  }

  /* ==========================================================================
     19. Inline Analysis, Python, & libyt
     ========================================================================== */
  {
    enzo::ParamSection sec(fptr, "Inline Analysis, Python, & libyt");
    sec.write("InlineHaloFinder", InlineHaloFinder);
    sec.write("HaloFinderSubfind", HaloFinderSubfind);
    sec.write("HaloFinderCycleSkip", HaloFinderCycleSkip);
    sec.write("HaloFinderRunAfterOutput", HaloFinderRunAfterOutput);
    sec.write("HaloFinderOutputParticleList", HaloFinderOutputParticleList);
    sec.write("HaloFinderMinimumSize", HaloFinderMinimumSize);
    sec.write("HaloFinderLinkingLength", HaloFinderLinkingLength);
    sec.write("HaloFinderTimestep", HaloFinderTimestep);
    sec.write("HaloFinderLastTime", HaloFinderLastTime);
    sec.write("PythonTopGridSkip", PythonTopGridSkip);
    sec.write("PythonSubcycleSkip", PythonSubcycleSkip);
    sec.write("PythonReloadScript", PythonReloadScript);
#ifdef USE_PYTHON
    sec.write("NumberOfPythonCalls", NumberOfPythonCalls);
    sec.write("NumberOfPythonTopGridCalls", NumberOfPythonTopGridCalls);
    sec.write("NumberOfPythonSubcycleCalls", NumberOfPythonSubcycleCalls);
#endif
#ifdef USE_LIBYT
    sec.write("NumberOfLibytCalls", NumberOfLibytCalls);
    sec.write("NumberOfLibytTopGridCalls", NumberOfLibytTopGridCalls);
    sec.write("NumberOfLibytSubcycleCalls", NumberOfLibytSubcycleCalls);
    sec.write("libyt_script_name", libyt_script_name);
    sec.write("libyt_fig_basename", libyt_fig_basename);
    sec.write("CycleSkipLibytCall", CycleSkipLibytCall);
    sec.write("CycleLastLibytCall", CycleLastLibytCall);
    sec.write("TimeLastLibytCall", TimeLastLibytCall);
    sec.write("dtLibytCall", dtLibytCall);
#endif
  }

  /* ==========================================================================
     20. Problem-Specific Parameters
     ========================================================================== */
  {
    enzo::ParamSection sec(fptr, "Problem-Specific Parameters");
    sec.write("StringKick", StringKick);
    sec.write("StringKickDimension", StringKickDimension);
    sec.write("ShearingBoxProblemType", ShearingBoxProblemType);
    sec.write("ShearingVelocityDirection", ShearingVelocityDirection);
    sec.write("ShearingBoxAngularVelocity", AngularVelocity);
    sec.write("ShearingBoxVelocityGradient", VelocityGradient);
    sec.write("GalaxySimulationRPSWind", GalaxySimulationRPSWind);
    sec.write("GalaxySimulationRPSWindShockSpeed", GalaxySimulationRPSWindShockSpeed);
    sec.write("GalaxySimulationRPSWindDelay", GalaxySimulationRPSWindDelay);
    sec.write("GalaxySimulationRPSWindDensity", GalaxySimulationRPSWindDensity);
    sec.write("GalaxySimulationRPSWindTotalEnergy", GalaxySimulationRPSWindTotalEnergy);
    sec.write("GalaxySimulationRPSWindPressure", GalaxySimulationRPSWindPressure);
    sec.write_array("GalaxySimulationRPSWindVelocity", GalaxySimulationRPSWindVelocity, rank);
    sec.write("GalaxySimulationPreWindDensity", GalaxySimulationPreWindDensity);
    sec.write("GalaxySimulationPreWindTotalEnergy", GalaxySimulationPreWindTotalEnergy);
    sec.write_array("GalaxySimulationPreWindVelocity", GalaxySimulationPreWindVelocity, rank);
  }

  /* ==========================================================================
     21. Diagnostics, OOC Boundary, Time Actions, & Provenance Metadata
     ========================================================================== */
  {
    enzo::ParamSection sec(fptr, "Diagnostics, OOC Boundary, Time Actions, & Provenance Metadata");
    sec.write("Debug1", debug1);
    sec.write("Debug2", debug2);
    sec.write("TimingCycleSkip", TimingCycleSkip);
#ifdef OOC_BOUNDARY
    sec.write("ExternalBoundaryTypeIO", ExternalBoundaryTypeIO);
    sec.write("ExternalBoundaryValueIO", ExternalBoundaryValueIO);
    sec.write("SimpleConstantBoundary", SimpleConstantBoundary);
#endif
    for (dim = 0; dim < MAX_TIME_ACTIONS; dim++) {
      if (TimeActionType[dim] > 0) {
        sec.write_indexed("TimeActionType", dim, TimeActionType[dim]);
        if (ComovingCoordinates)
          sec.write_indexed_full("TimeActionRedshift", dim, TimeActionRedshift[dim]);
        else
          sec.write_indexed_full("TimeActionTime", dim, TimeActionTime[dim]);
        sec.write_indexed("TimeActionParameter", dim, TimeActionParameter[dim]);
      }
    }
    const time_t ID = time(NULL);
    sec.write("CurrentTimeIdentifier", int(ID));
    sec.write_if_set("MetaDataIdentifier", MetaData.MetaDataIdentifier);
    sec.write_if_set("MetaDataSimulationUUID", MetaData.SimulationUUID);
#ifdef USE_UUID
    char dset_uuid[MAX_LINE_LENGTH];
    get_uuid(dset_uuid);
    sec.write("MetaDataDatasetUUID", dset_uuid);
#endif
    sec.write_if_set("MetaDataRestartDatasetUUID", MetaData.RestartDatasetUUID);
    sec.write_if_set("MetaDataInitialConditionsUUID", MetaData.InitialConditionsUUID);
    sec.write("VersionNumber", VERSION);
  }

  /* Step 3: Restore parameters temporarily converted to output/physical units. */

  if (UsePhysicalUnit) {
    StarMakerOverDensityThreshold /= rhou;
    if (SinkMergeDistance > 1.0)
      SinkMergeDistance /= lenu;
    DensityFloor /= rhou;
    TemperatureFloor /= tempu;
    IsothermalSoundSpeed /= velu;
    MustRefineParticlesMinimumMass /= massu;
  }
  MustRefineParticlesMinimumMass /= mrp_mass_scale;

  return SUCCESS;
}
